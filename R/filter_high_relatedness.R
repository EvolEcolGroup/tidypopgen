#' Filter individuals based on a relationship threshold
#'
#' This function takes a matrix of x by y individuals containing relatedness
#' coefficients and returns the maximum set of individuals that contains no
#' relationships above the given threshold.
#'
#'
#' @param matrix a square symmetric matrix of individuals containing
#'   relationship coefficients
#' @param .x a [`gen_tibble`] object
#' @param kings_threshold a threshold over which
#' @param verbose boolean whether to report to screen
#' @details Individuals are removed greedily, as in
#'   `caret::findCorrelation()`: individuals are considered in order of
#'   decreasing mean relatedness, and for each pair related above
#'   `kings_threshold`, the first individual is removed if its mean
#'   relatedness is larger than the mean of the remaining matrix without the
#'   second individual, and the second one otherwise. No pair above the
#'   threshold is left, but the set of individuals kept is not guaranteed to
#'   be the largest possible.
#'
#'   Missing relationship coefficients (e.g. KING kinship for pairs of
#'   individuals with no loci genotyped in both) are not evidence of
#'   relatedness: such pairs are treated as not related, with a warning.
#' @return a list where '1' is individual ID's to retain, '2' is individual ID's
#'   to remove, and '3' is a boolean where individuals to keep are TRUE and
#'   individuals to remove are FALSE
#' @rdname filter_high_relatedness
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # Calculate relationship matrix
#' king_matrix <- example_gt %>% pairwise_king(as_matrix = TRUE)
#'
#' # Filter individuals with threshold above 0.2
#' filter_high_relatedness(king_matrix, example_gt, kings_threshold = 0.2)
filter_high_relatedness <-
  function(matrix, .x = NULL, kings_threshold = NULL, verbose = FALSE) {
    if (is.null(kings_threshold) || !is.numeric(kings_threshold) ||
          length(kings_threshold) != 1L || !is.finite(kings_threshold)) {
      stop("kings_threshold must be a single finite numeric value")
    }
    # get number of individuals
    var_num <- dim(matrix)[1]

    # append row and col names
    if (is.null(dimnames(matrix))) {
      if (is.null(.x)) {
        colnames(matrix) <- seq_len(ncol(matrix))
        row.names(matrix) <- seq_len(nrow(matrix))
      } else {
        colnames(matrix) <- (.x)$id
        row.names(matrix) <- (.x)$id
      }
    }

    # get individual names
    var_names <- dimnames(matrix)[[1]]

    # if there are 0 or 1 individuals
    if (var_num == 0L) {
      return(list(character(0), character(0), logical(0)))
    }
    if (var_num == 1L) {
      return(list(var_names, character(0), TRUE))
    }

    # missing kinship (e.g. no loci genotyped in both individuals) is not
    # evidence of relatedness, so such pairs are treated as not related; we
    # warn, as these pairs could not be compared
    n_missing <- sum(is.na(matrix[upper.tri(matrix)]))
    if (n_missing > 0) {
      warning(
        n_missing, " pairs of individuals have missing kinship (e.g. no loci ",
        "genotyped in both), so they could not be compared, and are not ",
        "treated as related"
      )
    }

    # note that we do not take the absolute value of each relationship, as
    # negative kinship coefficients indicate unrelated individuals

    # re-ordered columns based on average relatedness
    original_order <- 1:var_num

    # function to calculate average relatedness (falling back to finite
    # entries if +Inf and -Inf cancel to NaN)
    average_corr <- function(x) {
      m <- mean(x, na.rm = TRUE)
      if (is.nan(m) && any(!is.na(x))) {
        n_pos <- sum(x == Inf, na.rm = TRUE)
        n_neg <- sum(x == -Inf, na.rm = TRUE)
        if (n_pos > n_neg) {
          return(Inf)
        } else if (n_neg > n_pos) {
          return(-Inf)
        }
        fin <- x[is.finite(x)]
        return(if (length(fin) > 0L) mean(fin) else 0)
      }
      m
    }
    tmp <- matrix

    # remove self-relatedness (diagonal)
    diag(tmp) <- NA

    # calculate average relatedness and a new order
    max_abs_cor_order <-
      order(apply(tmp, 2, average_corr), decreasing = TRUE)

    # re-order individuals in matrix based on relatedness
    matrix <- matrix[max_abs_cor_order, max_abs_cor_order]

    # record new order
    new_order <- original_order[max_abs_cor_order]
    rm(tmp)

    # initialize new variables
    col_to_delete <- rep(FALSE, var_num)
    matrix2 <- matrix
    diag(matrix2) <- NA

    # which relationships are above the threshold (missing kinship, e.g. no
    # loci genotyped in both individuals, is not evidence of relatedness)
    is_above <- function(x) !is.na(x) & x > kings_threshold
    # number of relationships above the threshold among the individuals that
    # have not been removed; rather than scanning the whole matrix at every
    # iteration (which costs O(n^3) overall), this count is updated whenever
    # an individual is removed
    n_above <- sum(is_above(matrix2))
    # number of relationships above the threshold in row and column k of
    # matrix2 (i.e. those lost when individual k is removed; the diagonal is
    # NA, so nothing is counted twice)
    n_above_k <- function(matrix2, k) {
      sum(is_above(matrix2[k, ])) + sum(is_above(matrix2[, k]))
    }

    # maintain per-row finite sums/counts and +/-Inf counts so mn2 =
    # average_corr(matrix2[-j, ]) runs in O(n) instead of O(n^2), lowering
    # worst-case runtime from O(n^3) to O(n^2) while handling Inf/-Inf safely
    alive <- rep(TRUE, var_num)
    fin_mat <- is.finite(matrix2)
    row_cnt <- as.integer(rowSums(fin_mat))
    fin_vals <- matrix2
    fin_vals[!fin_mat] <- 0
    row_sum <- rowSums(fin_vals)
    rm(fin_mat, fin_vals)
    row_pos_inf <- as.integer(rowSums(matrix2 == Inf, na.rm = TRUE))
    row_neg_inf <- as.integer(rowSums(matrix2 == -Inf, na.rm = TRUE))

    mean_from_counts <- function(s_sum, s_cnt, s_pos, s_neg) {
      if (s_pos > 0L && s_neg > 0L) {
        return(NaN)
      }
      if (s_pos > 0L) {
        return(Inf)
      }
      if (s_neg > 0L) {
        return(-Inf)
      }
      if (s_cnt > 0L) s_sum / s_cnt else NaN
    }

    # loop through each individual; for each pair (i, j) related above
    # kings_threshold, one of the two is removed. As in
    # caret::findCorrelation(), the mean relatedness of individual i is
    # compared with the mean relatedness of the remaining matrix without row
    # j (not with the mean relatedness of individual j): i is removed if its
    # mean is larger, and j otherwise. This is a greedy heuristic: it leaves
    # no pair above the threshold, but does not guarantee to keep the largest
    # possible set of individuals
    for (i in 1:(var_num - 1)) {
      if (n_above == 0) {
        if (verbose) {
          message("All correlations <=", kings_threshold, "\n")
        }
        break()
      }
      if (col_to_delete[i]) {
        next
      }
      # the individuals after i (that have not been removed) whose
      # relationship with i is above the threshold; removing one of them
      # does not affect the others, so they can all be found at once
      js <- (i + 1):var_num
      js <- js[!col_to_delete[js] & is_above(matrix[i, js])]
      for (j in js) {
        # stop comparing i once it has been removed
        if (col_to_delete[i]) {
          break()
        }
        # the mean relatedness of individual i (O(n) direct), and of the
        # remaining matrix without row j (O(n) from alive row totals)
        mn1 <- average_corr(matrix2[i, ])
        tot_sum <- sum(row_sum[alive]) - row_sum[j]
        tot_cnt <- sum(row_cnt[alive]) - row_cnt[j]
        tot_pos <- sum(row_pos_inf[alive]) - row_pos_inf[j]
        tot_neg <- sum(row_neg_inf[alive]) - row_neg_inf[j]
        mn2 <- mean_from_counts(tot_sum, tot_cnt, tot_pos, tot_neg)
        # guard against floating-point subtraction drift on near-ties
        if (is.finite(mn1) && is.finite(mn2) &&
              abs(mn1 - mn2) <= 1e-12 * max(1, abs(mn1), abs(mn2))) {
          mn2 <- average_corr(matrix2[-j, ])
        }
        if (verbose) {
          message(
            "Compare row",
            new_order[i],
            " and column ",
            new_order[j],
            "with corr ",
            round(matrix[i, j], 3),
            "\n"
          )
        }
        if (verbose) {
          message("  Means: ", round(mn1, 3), "vs", round(mn2, 3))
        }
        del_k <- if (isTRUE(mn1 > mn2)) i else j
        col_to_delete[del_k] <- TRUE
        alive[del_k] <- FALSE
        n_above <- n_above - n_above_k(matrix2, del_k)
        other <- which(alive)
        if (length(other) > 0L) {
          col_k <- matrix2[other, del_k]
          is_fin <- is.finite(col_k)
          if (any(is_fin)) {
            idx <- other[is_fin]
            row_sum[idx] <- row_sum[idx] - col_k[is_fin]
            row_cnt[idx] <- row_cnt[idx] - 1L
          }
          is_pos <- !is.na(col_k) & (col_k == Inf)
          if (any(is_pos)) {
            row_pos_inf[other[is_pos]] <- row_pos_inf[other[is_pos]] - 1L
          }
          is_neg <- !is.na(col_k) & (col_k == -Inf)
          if (any(is_neg)) {
            row_neg_inf[other[is_neg]] <- row_neg_inf[other[is_neg]] - 1L
          }
        }
        row_sum[del_k] <- 0
        row_cnt[del_k] <- 0L
        row_pos_inf[del_k] <- 0L
        row_neg_inf[del_k] <- 0L
        matrix2[del_k, ] <- NA
        matrix2[, del_k] <- NA
        if (verbose) {
          message(" so flagging column", new_order[del_k], "\n")
        }
      }
    }

    # return variable names (indexed by position so duplicate IDs are handled
    # accurately)
    keep_orig <- logical(var_num)
    keep_orig[new_order] <- !col_to_delete
    passed_filter <- var_names[new_order][!col_to_delete]
    to_remove <- var_names[!keep_orig]

    return(list(passed_filter, to_remove, keep_orig))
  }
