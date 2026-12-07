#' Create a Quality Control report for individuals
#'
#' Return QC information to assess individuals (Observed heterozygosity and
#' missingness).
#'
#' Providing the parameter kings_threshold will return two additional columns,
#' 'id' containing the ID of individuals, and 'to_keep' a logical vector
#' describing whether the individual should be removed to retain the largest
#' possible set of individuals with no relationships above the threshold. The
#' calculated pairwise KING relationship matrix is also returned as an attribute
#' of 'to_keep'. The kings_threshold parameter can be either a numeric KING
#' kinship coefficient or a string of either "first" or "second", to remove any
#' first degree or second degree relationships from the dataset. This second
#' option is similar to using  --unrelated --degree 1 or --unrelated --degree 2
#' in KING. For pseudohaploid data, only missingness and ploidy are reported.
#'
#' @param .x either a [`gen_tibble`] object or a grouped [`gen_tibble`] (as
#'   obtained by using [dplyr::group_by()]). If grouped by more than one
#'   variable, the `group` column holds the values of the grouping variables
#'   pasted with "." (e.g. `pop1.F`).
#' @param kings_threshold an optional numeric giving a KING kinship coefficient,
#' or one of:
#'   - "first": removing first degree relatives, equivalent to a kinship
#'   coefficient of 0.177 or more
#'   - "second": removing second degree relatives, equivalent to a kinship
#'   coefficient of 0.088 or more
#' @param n_cores number of cores to be used, it defaults to
#'   [tidypopgen_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param ... further arguments to pass
#' @returns If no kings_threshold is provided, a tibble with 2 elements: het_obs
#'   and missingness. If kings_threshold is provided, a tibble with 4 elements:
#'   het_obs, missingness, id and to_keep. For pseudohaploid data, a tibble with
#'   ploidy and missingness.
#' @rdname qc_report_indiv
#' @export
#' @examples
#' # Create a gen_tibble of lobster genotypes
#' bed_file <-
#'   system.file("extdata", "lobster", "lobster.bed", package = "tidypopgen")
#' example_gt <- gen_tibble(bed_file,
#'   backingfile = tempfile("lobsters"),
#'   quiet = TRUE
#' )
#'
#' # Get QC report for individuals
#' example_gt %>% qc_report_indiv()
#'
#' # Get QC report with kinship filtering
#' example_gt %>% qc_report_indiv(kings_threshold = "first")
qc_report_indiv <- function(.x, ...) {
  UseMethod("qc_report_indiv", .x)
}


#' @export
#' @rdname qc_report_indiv
qc_report_indiv.gen_tbl <- function(.x, kings_threshold = NULL,
                                    n_cores = tidypopgen_cores(), ...) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # only the autosomal loci (and pseudo-autosomal regions) are used
  # (see gt_chromosome_types())
  .x <- .gt_autosomes_only(.x, loci_cols = "big_index")
  rlang::check_dots_empty()

  if (show_ploidy(.x) == -2) {
    if (!is.null(kings_threshold)) {
      stop("KING kinship estimates are not supported for pseudohaploid data.")
    }
    qc_report <- qc_report_indiv_pseudohaploid(.x, n_cores = n_cores)
    return(qc_report)
  }


  if (!is.null(kings_threshold)) {
    if (kings_threshold %in% c("first", "second")) {
      if (kings_threshold == "first") {
        kings_threshold <- 0.177
      } else if (kings_threshold == "second") {
        kings_threshold <- 0.088
      }
    } else if (!is.numeric(kings_threshold)) {
      stop("kings_threshold must be a numeric or one of 'first' or 'second'")
    }
  }

  n_loci <- nrow(show_loci(.x))
  qc_report <- .x %>%
    indiv_het_obs(as_counts = TRUE, n_cores = n_cores) %>%
    as_tibble() %>%
    reframe(
      het_obs = .data$het_n / (n_loci - .data$na_n),
      missingness = .data$na_n / n_loci
    )
  if (!is.null(kings_threshold)) {
    # calculate the kinship matrix
    king <- pairwise_king(.x, as_matrix = TRUE, n_cores = n_cores)

    relatives <- filter_high_relatedness(
      matrix = king,
      .x = .x,
      kings_threshold = kings_threshold,
      ...
    )

    qc_report$to_keep <- relatives[[3]]
    qc_report$id <- .x$id
    attr(qc_report$to_keep, "king") <- king
  }
  class(qc_report) <- c("qc_report_indiv", class(qc_report))
  return(qc_report)
}

qc_report_indiv_pseudohaploid <- function(.x, n_cores) {
  qc_report <- .x %>%
    ungroup() %>%
    reframe(
      missingness = indiv_missingness(.x, n_cores = n_cores),
      ploidy = indiv_ploidy(.x),
      id = .x$id
    )
  class(qc_report) <- c("qc_report_indiv", class(qc_report))
  return(qc_report)
}


#' @export
#' @rdname qc_report_indiv
qc_report_indiv.grouped_gen_tbl <- function(.x, kings_threshold = NULL,
                                            n_cores = tidypopgen_cores(),
                                            ...) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # only the autosomal loci (and pseudo-autosomal regions) are used
  # (see gt_chromosome_types())
  .x <- .gt_autosomes_only(.x, loci_cols = "big_index")
  rlang::check_dots_empty()

  if (show_ploidy(.x) == -2) {
    if (!is.null(kings_threshold)) {
      stop("KING kinship estimates are not supported for pseudohaploid data.")
    }
    qc_report <- qc_report_indiv_pseudohaploid(.x, n_cores = n_cores)
    return(qc_report)
  }

  if (!is.null(kings_threshold)) {
    if (is.numeric(kings_threshold)) {
      kings_threshold <- kings_threshold
    } else if (!is.numeric(kings_threshold) && !kings_threshold %in% c("first", "second")) { # nolint
      stop("kings_threshold must be a numeric or one of 'first' or 'second'")
    } else {
      kings_threshold <- match.arg(kings_threshold, c("first", "second"))
    }

    if (kings_threshold == "first") {
      kings_threshold <- 0.177
    } else if (kings_threshold == "second") {
      kings_threshold <- 0.088
    }
  }

  n_loci <- nrow(show_loci(.x))
  qc_report <- .x %>%
    ungroup() %>%
    indiv_het_obs(as_counts = TRUE, n_cores = n_cores) %>%
    as_tibble() %>%
    reframe(
      het_obs = .data$het_n / (n_loci - .data$na_n),
      missingness = .data$na_n / n_loci
    ) %>%
    mutate(id = .x$id)
  # re-group according to original .x grouping
  qc_report$group <- .group_of_rows(.x)

  if (!is.null(kings_threshold)) {
    # find grouping levels
    groups <- .group_info(.x)
    # empty groups (which only exist if the user asked for them) have no
    # individuals to compare, and are left out
    non_empty <- groups$sizes > 0

    # calculate the kinship matrix for each population (packing the
    # genotypes of all individuals once, and comparing only the pairs within
    # each population)
    king <- .pairwise_king_by_group(.x, n_cores = n_cores)
    names(king) <- groups$labels
    king <- king[non_empty]

    # create relatives, an empty list
    relatives <- vector("list")

    # remove individuals using filter_high_relatedness for each population
    indivs_to_keep <- function(relatives, king) {
      for (i in seq_along(king)) {
        output <- filter_high_relatedness(
          king[[i]],
          kings_threshold = kings_threshold
        )
        # add the output to the list
        relatives[[i]] <- output[[3]]
        names(relatives)[i] <- names(king)[i]
      }
      return(relatives) # nolint
    }

    relatives <- indivs_to_keep(relatives, king)

    # relatives are in group order; assign each group's flags to its rows
    to_keep <- logical(nrow(.x))
    rows <- dplyr::group_rows(.x)[non_empty]
    for (i in seq_along(rows)) {
      to_keep[rows[[i]]] <- relatives[[i]]
    }
    # add to_remove
    qc_report$to_keep <- to_keep
    attr(qc_report$to_keep, "king") <- king
  }

  class(qc_report) <- c("qc_report_indiv", class(qc_report))
  return(qc_report)
}


#' Autoplots for `qc_report_indiv` objects
#'
#' For `qc_report_indiv`, the following types of plots are available:
#' - `scatter`: a plot of missingness and observed heterozygosity within
#' individuals.
#' - `relatedness`: a histogram of paired kinship coefficients
#' - `histogram`: for gen_tibbles containing pseudohaploid data, a histogram
#' of missingness, split by ploidy.
#'
#' `autoplot` produces simple plots to quickly inspect an object. They are not
#' customisable; we recommend that you use `ggplot2` to produce publication
#' ready plots.
#'
#' @param object an object of class `qc_report_indiv`
#' @param type the type of plot (`scatter`,`relatedness`,`histogram`)
#' @param miss_threshold a threshold for the accepted rate of missingness within
#'   individuals
#' @param kings_threshold an optional numeric, a threshold of relatedness for
#'   the sample
#' @param ... not currently used.
#' @returns a `ggplot2` object. For `relatedness` plots of a report created
#'   from a grouped [`gen_tibble`], a named list of `ggplot2` objects, one for
#'   each group.
#' @export
#' @examples
#' # Create a gen_tibble of lobster genotypes
#' bed_file <-
#'   system.file("extdata", "lobster", "lobster.bed", package = "tidypopgen")
#' example_gt <- gen_tibble(bed_file,
#'   backingfile = tempfile("lobsters"),
#'   quiet = TRUE
#' )
#'
#' # Create QC report for individuals
#' indiv_report <- example_gt %>% qc_report_indiv()
#'
#' # Autoplot missingness and observed heterozygosity
#' autoplot(indiv_report, type = "scatter", miss_threshold = 0.1)
#'
#' # Create QC report with kinship filtering
#' indiv_report_rel <-
#'   example_gt %>% qc_report_indiv(kings_threshold = "second")
#'
#' # Autoplot relatedness
#' autoplot(indiv_report_rel, type = "relatedness", kings_threshold = "second")
#'
autoplot.qc_report_indiv <- function(
  object,
  type = c("scatter", "relatedness", "histogram"),
  miss_threshold = 0.05,
  kings_threshold = NULL,
  ...
) {
  rlang::check_dots_empty()

  if (!is.null(kings_threshold)) {
    if (is.numeric(kings_threshold)) {
      kings_threshold <- kings_threshold
    } else if (!is.numeric(kings_threshold) && !kings_threshold %in% c("first", "second")) { # nolint
      stop("kings_threshold must be a numeric or one of 'first' or 'second'")
    } else {
      kings_threshold <- match.arg(kings_threshold, c("first", "second"))
    }


    if (kings_threshold == "first") {
      kings_threshold <- 0.177
    } else if (kings_threshold == "second") {
      kings_threshold <- 0.088
    }
  }

  type <- match.arg(type)

  if (type == "scatter") {
    if ("ploidy" %in% colnames(object)) {
      stop("Scatter plot is not available for pseudohaploid data")
    }
    report_plot <- autoplot_qc_report_indiv(
      object,
      miss_threshold = miss_threshold
    )
  } else if (type == "relatedness") {
    if ("ploidy" %in% colnames(object)) {
      stop("Relatedness plot is not available for pseudohaploid data")
    }
    if (!"to_keep" %in% colnames(object)) {
      stop(
        "Relatedness plot requires a qc_report_indiv created with ",
        "`kings_threshold`"
      )
    }
    report_plot <- autoplot_qc_report_indiv_king(
      object,
      kings_threshold = kings_threshold
    )
  } else if (type == "histogram") {
    if (!"ploidy" %in% colnames(object)) {
      stop("Histogram plot is only available for pseudohaploid data.")
    }
    report_plot <- autoplot_qc_report_indiv_box(
      object
    )
  }
  return(report_plot)
}

autoplot_qc_report_indiv <- function(object, miss_threshold) {
  mean_val <- mean(object$het_obs)
  sd_val <- stats::sd(object$het_obs)

  upper <- mean_val + 3 * (sd_val)
  lower <- mean_val - 3 * (sd_val)

  mid_upper <- mean_val + 2 * (sd_val)
  mid_lower <- mean_val - 2 * (sd_val)

  report_plot <- ggplot2::ggplot(
    object,
    ggplot2::aes(
      x = .data$missingness,
      y = .data$het_obs
    )
  ) +
    ggplot2::geom_point() +
    ggplot2::labs(
      x = "Missingness",
      y = "Observed Heterozygosity",
      title = "Heterozygosity and missingness by individual"
    ) +
    ggplot2::geom_vline(xintercept = miss_threshold, lty = 2, col = "red") +
    ggplot2::geom_hline(
      yintercept = c(upper, lower, mid_upper, mid_lower),
      lty = 2,
      col = "blue"
    )
  return(report_plot)
}

autoplot_qc_report_indiv_king <- function(
  object,
  kings_threshold
) {
  if (
    inherits(attr(object$to_keep, "king"), "matrix") ||
      inherits(attr(object$to_keep, "king"), "array")
  ) {
    p <- king_hist_plot(attr(object$to_keep, "king"), kings_threshold)
  } else if (inherits(attr(object$to_keep, "king"), "list")) {
    # by group

    # apply plotting function to each kings matrix in the list
    p <- lapply(
      FUN = king_hist_plot, X = attr(object$to_keep, "king"),
      kings_threshold = kings_threshold
    )
  }

  return(p)
}

king_hist_plot <- function(object, kings_threshold) {
  king <- as.data.frame(object)
  num_samples <- nrow(king)
  king$row <- colnames(king)

  # format into 3 columns: ID1, ID2, and their relatedness coefficient
  king <- tidyr::pivot_longer(
    king,
    cols = !row,
    names_to = "Column",
    values_to = "Value"
  )
  king <- dplyr::filter(king, king$row < king$Column)
  colnames(king) <- c("ID1", "ID2", "kinship")

  # remove duplication from the new df
  king_sorted <- king %>%
    mutate(
      row_min = pmin(.data$ID1, .data$ID2),
      row_max = pmax(.data$ID1, .data$ID2)
    ) %>%
    dplyr::select(-dplyr::all_of(c("ID1", "ID2"))) %>%
    distinct(.data$row_min, .data$row_max, .keep_all = TRUE) %>%
    rename("ID1" = "row_min", "ID2" = "row_max")

  # remove cases of individuals relatedness with themselves
  king_sorted <- king_sorted %>% filter(.data$ID1 != .data$ID2)

  # add a check for correct number of pairs
  total_pairs <- num_samples * (num_samples - 1) / 2

  if (total_pairs != nrow(king_sorted)) {
    stop("Relatedness matrix must be symmetric ")
  }

  p <- ggplot2::ggplot(king_sorted, ggplot2::aes(x = .data$kinship)) +
    ggplot2::geom_histogram(bins = 40) +
    ggplot2::labs(
      x = "KING robust kinship estimator",
      y = "Number of pairs",
      title = "Distribution of paired kinship coefficients"
    ) +
    ggplot2::geom_vline(xintercept = kings_threshold, lty = 2, col = "red")
  return(p)
}

autoplot_qc_report_indiv_box <- function(object) {
  object$ploidy <- as.factor(object$ploidy)

  # split by ploidy
  pseudo <- object %>% filter(.data$ploidy == 1)
  dip <- object %>% filter(.data$ploidy == 2)

  pseudo_plot <- ggplot2::ggplot(
    pseudo,
    ggplot2::aes(x = .data$missingness)
  ) +
    ggplot2::geom_histogram() +
    ggplot2::labs(
      x = "Missingness",
      y = "Number of individuals",
      title = "Pseudohaploid data"
    )

  # if there is no diploid data, return only the pseudohaploid plot
  if (nrow(dip) == 0) {
    p <- pseudo_plot
    return(p)
  }

  dip_plot <- ggplot2::ggplot(
    dip,
    ggplot2::aes(x = .data$missingness)
  ) +
    ggplot2::geom_histogram() +
    ggplot2::labs(
      x = "Missingness",
      y = "Number of individuals",
      title = "Diploid data"
    )

  p <- patchwork::wrap_plots(pseudo_plot, dip_plot, ncol = 2)

  return(p)
}

# a data frame that has lost the class of its tibble (e.g. a gen_tibble
# returned by pick() or reframe()): restore the class and dispatch again
#' @export
#' @noRd
qc_report_indiv.data.frame <- function(.x, ...) {
  qc_report_indiv(restore_genotypes_tbl(.x, "qc_report_indiv"), ...)
}

# a grouped data frame that has lost the class of its tibble (e.g. a grouped
# gen_tibble returned by summarise()): restore the class and dispatch again
#' @export
#' @noRd
qc_report_indiv.grouped_df <- function(.x, ...) {
  qc_report_indiv(restore_genotypes_tbl(.x, "qc_report_indiv"), ...)
}
