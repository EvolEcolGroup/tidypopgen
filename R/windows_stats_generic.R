#' Estimate window statistics from per locus estimates
#'
#' This function is mostly designed for developers: it is a general function to
#' estimate window statistics from per locus estimates. This function takes a
#' vector of per locus estimates, and aggregates them by sum or mean per window.
#' To compute specific quantities directly from a `gen_tibble`, use the
#' appropriate `window_*` functions, e.g [windows_pairwise_pop_fst()] to compute
#' pairwise Fst.
#'
#' @param .x A vector containing the per locus estimates.
#' @param loci_table a dataframe including at least a column 'chromosome', and
#'   additionally a column 'position' if `size_unit` is "bp".
#' @param operator The operator to use for the window statistics. Either "mean",
#'   "sum" or "custom" to use a custom function `.f`.
#' @param window_size The size of the window to use for the estimates.
#' @param step_size The step size to use for the windows.
#' @param size_unit Either "snp" or "bp". If "snp", the window size and step
#'   size are in number of SNPs. If "bp", the window size and step size are in
#'   base pairs.
#' @param min_loci The minimum number of loci required to calculate a window
#'   statistic. If the number of loci in a window is less than this, the window
#'   statistic will be NA.
#' @param complete Should the function be evaluated on complete windows only? If
#'   FALSE, the default, then partial computations will be allowed at the end of
#'   the chromosome.
#' @param f a custom function to use for the window statistics. This function
#'   should take a vector of locus estimates and return a single value.
#' @param ... Additional arguments to be passed to the custom operator function.
#' @returns A tibble with columns: 'chromosome', 'start', 'end', 'stats', and
#'   'n_loci'. The 'stats' column contains the mean of the per locus estimates
#'   in the window, and 'n_loci' contains the number of loci in the window.
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' miss_by_locus <- loci_missingness(example_gt)
#'
#' # Calculate mean missingness across windows
#' windows_stats_generic(miss_by_locus,
#'   loci_table = show_loci(example_gt),
#'   operator = "mean", window_size = 1000,
#'   step_size = 1000, size_unit = "bp",
#'   min_loci = 1, complete = FALSE
#' )
#'
windows_stats_generic <- function(.x, loci_table,
                                  operator = c("mean", "sum", "custom"),
                                  window_size, step_size,
                                  size_unit = c("snp", "bp"), min_loci = 1,
                                  complete = FALSE,
                                  f = NULL, ...) {
  size_unit <- match.arg(size_unit)
  operator <- match.arg(operator)
  if (operator == "custom") {
    if (is.null(f)) {
      stop("If operator is 'custom', f must be provided.")
    }
  }
  # check the loci table and the arguments that define the windows
  .check_window_args(
    loci_table,
    n_values = length(.x),
    window_size = window_size,
    step_size = step_size,
    size_unit = size_unit,
    min_loci = min_loci,
    complete = complete
  )
  # define the windows on each chromosome, and find the loci in each window
  # (this is done once, rather than scanning the whole loci table for each
  # chromosome)
  win <- .window_definitions(
    loci_table,
    window_size = window_size,
    step_size = step_size,
    size_unit = size_unit,
    locus_windows = FALSE
  )
  # sum the values in each window (in the order of the loci, as runner does)
  win_sums <- window_sums_cpp(
    matrix(as.numeric(.x), ncol = 1),
    loci = win$loci,
    lo = win$lo,
    hi = win$hi,
    long_double = FALSE
  )
  win_sum <- win_sums$sum[, 1]
  win_n <- win_sums$n[, 1]

  if (operator != "custom") {
    # the mean (or sum) of the non-missing values; windows with no
    # values are NA (as in runner::mean_run() and runner::sum_run())
    if (operator == "mean") {
      stat <- win_sum / win_n
    } else {
      stat <- win_sum
    }
    stat[win_n == 0] <- NA
  } else {
    # apply the custom function directly over the precomputed [lo, hi) slices
    # (0-based half-open indices into win$loci), returning NA on empty or
    # incomplete (when complete = TRUE) windows without invoking f()
    n_win <- length(win$lo)
    if (n_win == 0L) {
      stat <- logical(0)
    } else {
      x_ord <- if (identical(win$loci, seq_along(.x))) .x else .x[win$loci]
      lo <- win$lo
      hi <- win$hi
      comp <- win$complete
      stat_list <- vector("list", n_win)
      for (w in seq_len(n_win)) {
        if ((complete && !comp[w]) || lo[w] >= hi[w]) {
          stat_list[[w]] <- NA
        } else {
          stat_list[[w]] <- f(x_ord[seq.int(lo[w] + 1L, hi[w])], ...)
        }
      }
      stat <- unlist(stat_list, use.names = FALSE)
    }
  }
  # the number of loci with a non-missing value in each window (NA for
  # windows without loci)
  n_loci <- win_n
  n_loci[win$hi == win$lo] <- NA
  # if we only want complete windows, set incomplete ones to NA (as done by
  # na_pad in runner)
  if (complete) {
    stat[!win$complete] <- NA
    n_loci[!win$complete] <- NA
  }

  results <- win$windows
  results$stat <- stat
  results$n_loci <- n_loci
  # set values to NA if .n less then min_loci
  results$stat[results$n_loci < min_loci] <- NA

  return(results)
}

# Check the arguments that define windows (shared by the windows functions);
# n_values is the number of values (one per locus) to be summarised
.check_window_args <- function(loci_table, n_values, window_size, step_size,
                               size_unit, min_loci, complete) {
  # check that loci_table has the columns needed for this size_unit
  .check_loci_table_units(loci_table, size_unit)

  # check that complete is a boolean
  if (!is.logical(complete) || length(complete) != 1L || is.na(complete)) {
    stop("complete must be a boolean (logical).")
  }

  # check the loci_table has same number of rows as x
  if (nrow(loci_table) != n_values) {
    stop("loci_table must have the same number of rows as x.")
  }

  # check that window_size and step_size are single finite positive integers
  if (!is.numeric(window_size) || length(window_size) != 1L ||
        !is.finite(window_size) || window_size <= 0 ||
        window_size != floor(window_size)) {
    stop("window_size must be positive (a single whole number).")
  }
  if (!is.numeric(step_size) || length(step_size) != 1L ||
        !is.finite(step_size) || step_size <= 0 ||
        step_size != floor(step_size)) {
    stop("step_size must be positive (a single whole number).")
  }
  # check that min_loci is a single finite positive number
  if (!is.numeric(min_loci) || length(min_loci) != 1L ||
        !is.finite(min_loci) || min_loci <= 0) {
    stop("min_loci must be positive (a single finite positive number).")
  }
  # check that min_loci is less than window_size
  if (min_loci > window_size) {
    stop("min_loci must be less than window_size.")
  }
  invisible(TRUE)
}

#' Define windows along each chromosome, and find the loci in each window
#'
#' Internal function used by the windows functions. On each chromosome (in the
#' order in which they appear in `loci_table`), windows are defined by their
#' end (`at`): the first window ends at the first multiple of `window_size`
#' that is not smaller than the index of the first locus, and windows then
#' move by `step_size` until the last locus is covered. As in `runner`, a
#' window ending at `at` includes the loci whose index (the position for
#' `size_unit = "bp"`, or the rank of the locus on its chromosome for
#' `size_unit = "snp"`) is in `(at - window_size, at]`.
#'
#' @param loci_table a loci table, with columns `chromosome` and (for
#'   `size_unit = "bp"`) `position`, sorted by position within each
#'   chromosome
#' @param window_size the size of the windows
#' @param step_size the step between windows
#' @param size_unit either "snp" or "bp"
#' @param locus_windows whether to return `locus_first` and `locus_last`
#'   (only needed by kernels that add each locus to its windows; they take 8
#'   bytes per locus)
#' @returns a list with elements:
#' - `windows`: a tibble with the `chromosome`, `start` and `end` of each
#'   window
#' - `windows_chrom`: the chromosome (as an index into `chrom_first`) of each
#'   window
#' - `loci`: the (1-based) indices of the loci, ordered by chromosome (in the
#'   order of the chromosomes, and of the loci table within each chromosome).
#'   When the loci of each chromosome are adjacent in the loci table (as
#'   usual), this is `seq_len(nrow(loci_table))`, kept as a compact sequence
#'   that takes no memory
#' - `chrom_first`, `chrom_last`: the loci of chromosome `i` are
#'   `loci[chrom_first[i]:chrom_last[i]]`
#' - `lo`, `hi`: window `w` includes the loci `loci[(lo[w] + 1):hi[w]]` (i.e.
#'   `lo` and `hi` are the 0-based, half-open range of the window in `loci`)
#' - `complete`: whether each window lies within the range of the loci of its
#'   chromosome (used to implement `complete = TRUE`)
#' - `locus_first`, `locus_last`: (only if `locus_windows = TRUE`) for each
#'   locus (in the order of the loci table), the first and last window that
#'   include it (0-based, with `locus_last < locus_first` if the locus is not
#'   in any window)
#' @keywords internal
#' @noRd
.window_definitions <- function(loci_table, window_size, step_size,
                                size_unit = c("snp", "bp"),
                                locus_windows = TRUE) {
  size_unit <- match.arg(size_unit)
  chrom <- loci_table$chromosome
  n_loci <- length(chrom)

  # group loci by chromosome in order of appearance (C++ fast path for factor,
  # integer and ASCII character chromosomes; R fallback for other types)
  grp <- chromosome_groups_cpp(chrom, as_character = TRUE, need_id = FALSE)
  if (!is.null(grp)) {
    chromosomes <- grp$chromosomes
    chrom_first <- grp$chrom_first
    chrom_last <- grp$chrom_last
    contiguous <- grp$contiguous
    loci_cpp <- if (contiguous) integer(0) else grp$loci
    loci <- if (contiguous) seq_len(n_loci) else grp$loci
  } else {
    chromosomes <- .chromosomes_in_order(chrom)
    n_chrom <- length(chromosomes)
    chrom_id <- .chromosome_index(chrom, chromosomes)
    contiguous <- !is.unsorted(chrom_id)
    if (contiguous) {
      loci <- seq_along(chrom_id)
      loci_cpp <- integer(0)
    } else {
      loci <- order(chrom_id, method = "radix")
      loci_cpp <- loci
    }
    chrom_n <- tabulate(chrom_id, nbins = n_chrom)
    rm(chrom_id)
    chrom_last <- cumsum(chrom_n)
    chrom_first <- chrom_last - chrom_n + 1L
    if (is.factor(chromosomes)) {
      chromosomes <- as.character(chromosomes)
    }
  }

  # define windows across all chromosomes in two linear C++ passes
  is_bp <- (size_unit == "bp")
  wd <- window_definitions_cpp(
    position = if (is_bp) loci_table$position else NULL,
    loci = loci_cpp,
    chrom_first = chrom_first,
    chrom_last = chrom_last,
    n_loci = n_loci,
    window_size = as.numeric(window_size),
    step_size = as.numeric(step_size),
    is_bp = is_bp,
    locus_windows = locus_windows
  )

  # avoid copying the chromosome vector when every chromosome has 1 window
  win_chrom <- if (isTRUE(wd$all_one_window)) {
    chromosomes
  } else {
    rep(chromosomes, wd$n_windows)
  }
  res <- list(
    windows = tibble::new_tibble(
      list(
        chromosome = win_chrom,
        start = wd$start,
        end = wd$end
      ),
      nrow = length(wd$start)
    ),
    windows_chrom = wd$windows_chrom,
    loci = loci,
    chrom_first = chrom_first,
    chrom_last = chrom_last,
    lo = wd$lo,
    hi = wd$hi,
    complete = wd$complete
  )
  if (locus_windows) {
    res$locus_first <- wd$locus_first
    res$locus_last <- wd$locus_last
  }
  res
}

# The chromosomes in order of appearance, i.e. unique(chrom). Uses the C++
# single-pass path for factor, integer and ASCII character vectors (avoiding
# hashing millions of contigs), falling back to unique(vec_unrep()) otherwise.
.chromosomes_in_order <- function(chrom) {
  grp <- chromosome_groups_cpp(chrom, as_character = FALSE, need_id = FALSE)
  if (!is.null(grp)) {
    return(grp$chromosomes)
  }
  unique(vctrs::vec_unrep(chrom)$key)
}

# The chromosome of each locus, as an index into the chromosomes in order of
# appearance (chromosomes, i.e. unique(chrom)). For factors, we find the
# index of each level, and index it with the factor (which uses its integer
# codes without copying them), as matching factors would convert them to
# character vectors (with one element per locus, which are large for big
# datasets)
.chromosome_index <- function(chrom,
                              chromosomes = NULL) {
  if (is.null(chromosomes)) {
    grp <- chromosome_groups_cpp(chrom, as_character = FALSE, need_id = TRUE)
    if (!is.null(grp)) {
      return(grp$chrom_id)
    }
    chromosomes <- .chromosomes_in_order(chrom)
  }
  if (is.factor(chrom)) {
    level_index <- match(seq_along(levels(chrom)), as.integer(chromosomes))
    chrom_id <- level_index[chrom]
    # missing chromosomes have a missing code
    if (anyNA(chromosomes)) {
      chrom_id[is.na(chrom_id)] <- which(is.na(chromosomes))
    }
    chrom_id
  } else {
    match(chrom, chromosomes)
  }
}

# Check that a loci_table has the columns needed to define windows or blocks
# in a given size_unit ("snp" only needs 'chromosome', "bp" also needs
# 'position', and "cM" also needs a non-zero 'genetic_dist')
.check_loci_table_units <- function(loci_table, size_unit) {
  # if size_unit is snp, check that loci_table has column chromosome
  # else we also need position (or genetic_dist)
  if (size_unit == "snp") {
    if (!all(c("chromosome") %in% colnames(loci_table))) {
      stop(
        "loci_table must contain column 'chromosome' when ",
        "size_unit is 'snp'."
      )
    }
  } else if (size_unit == "bp") {
    if (!all(c("chromosome", "position") %in% colnames(loci_table))) {
      stop(
        "loci_table must contain columns 'chromosome' and 'position' ",
        "when size_unit is 'bp'."
      )
    }
    if (anyNA(loci_table$position)) {
      stop("'position' can not contain NAs when size_unit is 'bp'.")
    }
  } else if (size_unit == "cM") {
    if (!all(c("chromosome", "genetic_dist") %in% colnames(loci_table))) {
      stop(
        "loci_table must contain columns 'chromosome' and 'genetic_dist' ",
        "when size_unit is 'cM'."
      )
    }
    if (all(loci_table$genetic_dist == 0, na.rm = TRUE)) {
      stop(
        "all values of 'genetic_dist' are 0: genetic distances are needed ",
        "when size_unit is 'cM'."
      )
    }
    if (anyNA(loci_table$genetic_dist)) {
      stop("'genetic_dist' can not contain NAs when size_unit is 'cM'.")
    }
  }
  invisible(TRUE)
}

# The long ("tidy") table of a matrix of values with one row per window and one
# named column per statistic, as given by tidyr::pivot_longer() (whose fixed
# cost is large when there are few windows). windows is a data frame with the
# `chromosome`, `start` and `end` of each window.
.windows_as_tidy <- function(windows, values) {
  n_stats <- ncol(values)
  # (the values of a window are consecutive)
  value <- t(values)
  dimnames(value) <- NULL
  dim(value) <- NULL
  tibble::new_tibble(
    list(
      chromosome = vctrs::vec_rep_each(windows$chromosome, n_stats),
      start = vctrs::vec_rep_each(windows$start, n_stats),
      end = vctrs::vec_rep_each(windows$end, n_stats),
      stat_name = vctrs::vec_rep(colnames(values), nrow(values)),
      value = value
    ),
    nrow = length(value)
  )
}
