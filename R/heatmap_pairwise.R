#' Pairwise distance heatmap
#'
#' Plot a square heatmap from either a full symmetric distance matrix or a tidy
#' tibble of distances. Rows and columns can optionally be reordered using
#' either an explicit ordering vector or a function that computes an ordering
#' (e.g. hierarchical clustering). Dendrograms can be added to the heatmap with
#' [heatmap_add_dendro()]. Note that any decoration (e.g. axis labels, fill
#' scale) should be added to the heatmap before adding dendrograms, as the
#' latter will modify the plot structure and make it difficult to add further
#' customization afterwards.
#'
#' @param x A square numeric matrix OR a data.frame/tibble with 3 columns:
#'   names1, names2, value (half-matrix representation). The tidy output of
#'   [pairwise_pop_fst()] for data grouped by several variables, which has
#'   one column per grouping variable for each member of a pair (e.g.
#'   `population_1`, `sex_1`, `population_2`, `sex_2`, `value`), is also
#'   accepted: the names are the values of the grouping variables pasted with
#'   ".".
#'
#' @param order Optional ordering specification. Can be:
#' \itemize{
#'   \item `NULL` (default): preserve the existing order (for a tidy
#'     tibble, the order in which the names first appear in the pairs,
#'     i.e. the order of the individuals or groups for the outputs of the
#'     `pairwise_*` functions).
#'   \item A character vector containing all row/column names in the desired
#'     order.
#'   \item A function taking the matrix `x` as input and returning either:
#'     \itemize{
#'       \item an ordering vector of indices, or
#'       \item an object with an `order` component (e.g. from
#'         [stats::hclust()]).
#'     }
#' }
#' @seealso [heatmap_add_dendro()]
#' @return A ggplot object.
#'
#' @export
#'
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # With a pairwise matrix:
#' fst_dist <- example_gt %>%
#'   group_by(population) %>%
#'   pairwise_pop_fst(method = "Nei87", type = "pairwise")
#'
#' heatmap_pairwise(fst_dist)
#'
#' # Explicit ordering
#' heatmap_pairwise(
#'   fst_dist,
#'   order = rev(rownames(fst_dist))
#' ) +
#'   ggplot2::scale_fill_viridis_c()
#'
#' # Hierarchical clustering
#' heatmap_pairwise(
#'   fst_dist,
#'   order = function(x) {
#'     stats::hclust(stats::as.dist(x), method = "complete")
#'   }
#' )
#'
#' # With a tidy tibble of distances:
#' fst_tidy <- example_gt %>%
#'   group_by(population) %>%
#'   pairwise_pop_fst(method = "Nei87", type = "tidy")
#'
#' heatmap_pairwise(fst_tidy)
#'
#' heatmap_pairwise(
#'   fst_tidy,
#'   order = function(x) {
#'     stats::hclust(stats::as.dist(x))
#'   }
#' )
#'
heatmap_pairwise <- function(x,
                             order = NULL) {
  # ============================================================
  # Input validation
  # ============================================================

  if (!is.matrix(x) && !is.data.frame(x)) {
    stop("x must be a matrix or a data frame.")
  }

  # ============================================================
  # CASE 1: long-format input (half matrix, as generated with "tidy")
  # ============================================================

  if (is.data.frame(x)) {
    # pairs of groups defined by several grouping variables (e.g. the tidy
    # output of pairwise_pop_fst()) have k columns for the first group of
    # each pair (ending in "_1"), k for the second (ending in "_2"), and the
    # value: combine each set of columns into a single name
    n_name_cols <- (ncol(x) - 1) / 2
    if (ncol(x) > 3 && n_name_cols == round(n_name_cols) &&
      all(grepl("_1$", colnames(x)[seq_len(n_name_cols)])) &&
      all(grepl("_2$", colnames(x)[n_name_cols + seq_len(n_name_cols)])) &&
      identical(
        sub("_1$", "", colnames(x)[seq_len(n_name_cols)]),
        sub("_2$", "", colnames(x)[n_name_cols + seq_len(n_name_cols)])
      )) {
      x <- data.frame(
        names_1 = .group_labels(x[seq_len(n_name_cols)]),
        names_2 = .group_labels(x[n_name_cols + seq_len(n_name_cols)]),
        value = x[[ncol(x)]]
      )
    }

    # pairwise_dist(as_matrix = FALSE) returns a 4-column pairwise_tbl with
    # an extra n_loci column; drop n_loci so autoplot(pairwise_dist(...)) works
    if (ncol(x) == 4L && identical(colnames(x)[4L], "n_loci") &&
          grepl("1$", colnames(x)[1L]) && grepl("2$", colnames(x)[2L])) {
      x <- x[, 1:3, drop = FALSE]
    }

    if (ncol(x) != 3) {
      stop("Data frame must have 3 columns: names_1, names_2, value.")
    }

    if (!(grepl("1$", colnames(x)[1])) || !(grepl("2$", colnames(x)[2]))) {
      stop("First two columns must end in '1' and '2'.")
    }

    df <- x
    colnames(df)[1:3] <- c("from", "to", "value")
    # ids may be factors (e.g. from group_keys()), which pmin/pmax can't handle
    df$from <- as.character(df$from)
    df$to <- as.character(df$to)

    # keep the existing order, i.e. the order in which the names first appear
    # in the pairs (for the outputs of the pairwise_* functions, the order of
    # the individuals or groups, as in the matrix they are tidied from)
    ids <- unique(c(rbind(df$from, df$to)))
    n <- length(ids)

    if (nrow(df) != n * (n - 1) / 2) {
      stop("Expected n*(n-1)/2 rows for half-matrix representation.")
    }

    # Check for duplicate pairs without string-delimiter collisions
    pair_tbl <- vctrs::data_frame(
      a = pmin(df$from, df$to),
      b = pmax(df$from, df$to)
    )
    if (vctrs::vec_duplicate_any(pair_tbl)) {
      stop(
        "Duplicate pairs found in input data. ",
        "Each unordered pair must appear only once."
      )
    }

    # Check that no entry is a diagonal (i.e. from and to are never the same)
    if (any(df$from == df$to)) {
      stop("the data.frame should not include values for the diagonal")
    }

    mat <- matrix(
      NA_real_,
      n,
      n,
      dimnames = list(ids, ids)
    )

    i <- match(df$from, ids)
    j <- match(df$to, ids)

    mat[cbind(i, j)] <- df$value
    mat[cbind(j, i)] <- df$value

    diag(mat) <- NA_real_

    x <- mat
  }

  # ============================================================
  # CASE 2: matrix input (as generated with "pairwise")
  # ============================================================

  if (is.matrix(x)) {
    if (nrow(x) != ncol(x)) {
      stop("Matrix must be square.")
    }

    if (is.null(rownames(x))) {
      rownames(x) <- seq_len(nrow(x))
    }

    if (is.null(colnames(x))) {
      colnames(x) <- seq_len(ncol(x))
    }

    if (!identical(rownames(x), colnames(x))) {
      stop("Row and column names must match.")
    }
  }

  n <- nrow(x)
  ids <- rownames(x)

  # ============================================================
  # Optional ordering
  # ============================================================

  if (!is.null(order)) {
    # ------------------------------------------------------------
    # Explicit ordering vector
    # ------------------------------------------------------------

    if (is.vector(order) && !is.function(order)) {
      if (length(order) != n) {
        stop("order vector must have length equal to nrow(x).")
      }

      if (!setequal(order, ids)) {
        stop("order vector must contain exactly the row/column names.")
      }

      ord <- match(order, ids)

      # ------------------------------------------------------------
      # Ordering function
      # ------------------------------------------------------------
    } else if (is.function(order)) {
      # make sure there are no NA/NaN values
      d <- stats::as.dist(x)

      if (anyNA(d) || any(is.nan(d))) {
        stop("Cannot compute ordering with NA or NaN values.")
      }

      ord_obj <- order(x)

      # object with $order component
      if (is.list(ord_obj)) {
        # check that the list has a component named "order"
        if (!"order" %in% names(ord_obj)) {
          stop(
            "Ordering function returned a list without an 'order' component."
          )
        }
        ord <- ord_obj$order

        # raw ordering vector
      } else {
        ord <- ord_obj
      }

      if (!is.numeric(ord)) {
        stop("Ordering function must return numeric indices.")
      }

      if (length(ord) != n) {
        stop("Ordering vector has incorrect length.")
      }

      if (!setequal(ord, seq_len(n))) {
        stop("Ordering vector must contain indices 1:n exactly once.")
      }
    } else {
      stop("order must be NULL, a vector, or a function.")
    }

    x <- x[ord, ord]
    ids <- ids[ord]
  }

  # ============================================================
  # Long format for ggplot
  # ============================================================

  df_plot <- expand.grid(
    row = seq_len(n),
    col = seq_len(n)
  )

  df_plot$value <- x[cbind(df_plot$row, df_plot$col)]

  # ============================================================
  # Plot
  # ============================================================
  p <- ggplot2::ggplot(
    df_plot,
    ggplot2::aes(
      x = .data$col,
      y = .data$row,
      fill = .data$value
    )
  ) +
    ggplot2::geom_tile() +
    ggplot2::coord_fixed() +
    ggplot2::scale_x_continuous(
      breaks = seq_len(n),
      labels = ids,
      expand = c(0, 0)
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq_len(n),
      labels = ids,
      expand = c(0, 0)
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(
        angle = -60,
        hjust = 0,
        vjust = 1
      )
    )
  attr(p, "order_fun") <- order
  # store the output of the ordering function (e.g. an hclust object), so
  # that heatmap_add_dendro() can reuse the clustering that ordered the plot
  if (is.function(order)) {
    attr(p, "order_obj") <- ord_obj
  }
  return(p)
}
