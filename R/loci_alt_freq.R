#' Estimate allele frequencies at each locus
#'
#' Allele frequencies can be estimates as minimum allele frequencies (MAF) with
#' `loci_maf()` or the frequency of the alternate allele (with
#' `loci_alt_freq()`). The latter are in line with the genotypes matrix (e.g. as
#' extracted by [`show_loci()`]). Most users will be in interested in the MAF,
#' but the raw frequencies might be useful when computing aggregated statistics.
#' Both `loci_maf()` and `loci_alt_freq()` have efficient methods to support
#' grouped `gen_tibble` objects. These can return a tidied tibble, a list, or a
#' matrix.
#'
#' Frequencies are computed for data of any ploidy (diploid, pseudohaploid,
#' polyploid or mixed-ploidy, grouped or not): each individual contributes as
#' many alleles as its ploidy (see [indiv_ploidy()]), and pseudohaploids a
#' single allele.
#'
#' @details When a `gen_tibble` has loci on sex chromosomes or mtDNA (recognised
#'   from their names or declared with [gt_set_chromosome_types()]), allele
#'   counts follow sex-specific ploidy (matching PLINK's 0/2 coding of
#'   hemizygous calls):
#'   - **Autosomes and PAR:** unchanged (each individual contributes its full
#'     ploidy).
#'   - **X (or Z in ZW systems):** the homogametic sex (females on X, males on
#'     Z) contributes its full ploidy (two alleles for diploids); the
#'     heterogametic sex (males on X, females on Z) is hemizygous and
#'     contributes one allele (0/2 coded as 0/1 alt, heterozygous calls treated
#'     as missing); individuals of unknown sex (or without a `sex` column) are
#'     excluded (0 valid alleles; groups or datasets with no eligible
#'     individuals return `NA`), with an informative message.
#'   - **Y (or W in ZW systems):** only the heterogametic sex (males on Y,
#'     females on W) contributes one allele (heterozygous calls treated as
#'     missing); the homogametic sex and individuals of unknown sex are excluded
#'     (0 valid alleles; groups or datasets with no eligible individuals return
#'     `NA`).
#'   - **MT:** all individuals are haploid (one allele each, heterozygous calls
#'     treated as missing), regardless of sex.
#'
#'   Pass the `gen_tibble` (rather than its `genotypes` column alone) so that
#'   the `sex` column can be used on X, Y, Z and W (for example, compute a
#'   mask with `loci_maf(dplyr::ungroup(gt)) > 0.2` before passing it to
#'   `select_loci_if()`, since `select_loci_if(loci_maf(genotypes) > 0.2)` only
#'   sees the bare `genotypes` column); see [indiv_sex_check()] to check or
#'   infer sex from sex-chromosome genotypes. To treat a sex chromosome or
#'   mtDNA as an autosome instead, declare it with
#'   `gt_set_chromosome_types()`.
#'
#' @param .x a vector of class `vctrs_bigSNP` (usually the `genotypes` column of
#'   a [`gen_tibble`] object), or a [`gen_tibble`].
#' @param .col the column to be used when a tibble (or grouped tibble is passed
#'   directly to the function). This defaults to "genotypes" and can only take
#'   that value. There is no need for the user to set it, but it is included to
#'   resolve certain tidyselect operations.
#' @param as_counts boolean defining whether the count of alternate and valid
#'   (i.e. total number) alleles (rather than the frequencies) should be
#'   returned. It defaults to FALSE (i.e. frequencies are returned by default).
#' @param n_cores number of cores to be used, it defaults to
#'   [tidypopgen_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param block_size maximum number of loci read at once.
#' @param type type of object to return, if using grouped method. One of "tidy",
#'   "list", or "matrix". Default is "tidy".
#'   Data can be grouped by more than one variable: groups are then labelled
#'   by the values of the grouping variables pasted with "." (e.g. `pop1.F`),
#'   and the "tidy" output has one column per grouping variable rather than a
#'   single `group` column. The `group` column, or the columns of the
#'   grouping variables, keep the type of the grouping variables (e.g. a
#'   factor keeps its levels), so that groups stay in their order when the
#'   output is sorted or plotted.
#' @param ... other arguments passed to specific methods, currently unused.
#' @returns a vector of frequencies, one per locus, if `as_counts = FALSE`;
#' else a matrix of two columns, the count of alternate alleles and the count
#' valid alleles (i.e. the sum of alternate and reference). For a grouped
#' [`gen_tibble`], the values of each group, as given by `type`: a tibble with
#' one row per locus and group ("tidy"), a list with one element per group
#' ("list"), or a matrix with loci in rows and groups in columns ("matrix").
#' With `as_counts = TRUE`, the tibble has the columns `n_alt` and `n_valid`
#' instead of `value`, each element of the list is the two-column matrix of
#' its group, and "matrix" gives a list of two matrices, `n_alt` and
#' `n_valid`.
#' @rdname loci_alt_freq
#' @export
#' @examples
#' \dontshow{
#' data.table::setDTthreads(2)
#' RhpcBLASctl::blas_set_num_threads(2)
#' RhpcBLASctl::omp_set_num_threads(2)
#' }
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # For alternate allele frequency
#' example_gt %>% loci_alt_freq()
#'
#' # For alternate allele frequency per locus per population
#' example_gt %>%
#'   group_by(population) %>%
#'   loci_alt_freq()
#' # alternatively, return a list of populations with their frequencies
#' example_gt %>%
#'   group_by(population) %>%
#'   loci_alt_freq(type = "list")
#' # or a matrix with populations in columns and loci in rows
#' example_gt %>%
#'   group_by(population) %>%
#'   loci_alt_freq(type = "matrix")
#' # or within reframe (not recommended, as it much less efficient
#' # than using it directly as shown above)
#' library(dplyr)
#' example_gt %>%
#'   group_by(population) %>%
#'   reframe(alt_freq = loci_alt_freq(genotypes))

#' # For MAF
#' example_gt %>% loci_maf()
#'
#' # For minor allele frequency per locus per population
#' example_gt %>%
#'   group_by(population) %>%
#'   loci_maf()
#' # alternatively, return a list of populations with their frequencies
#' example_gt %>%
#'   group_by(population) %>%
#'   loci_maf(type = "list")
#' # or a matrix with populations in columns and loci in rows
#' example_gt %>%
#'   group_by(population) %>%
#'   loci_maf(type = "matrix")
#'
loci_alt_freq <- function(.x,
                          .col = "genotypes",
                          as_counts = FALSE,
                          n_cores, block_size, type, ...) {
  UseMethod("loci_alt_freq", .x)
}

#' @export
#' @rdname loci_alt_freq
loci_alt_freq.tbl_df <- function(
  .x,
  .col = "genotypes",
  as_counts = FALSE,
  # multicore is used by openMP within the
  # freq cpp function
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(nrow(.x), 1),
  # the bigapply that splits in blocks is not
  # multithreaded, as we use the multiple threads
  # for openMP
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # dispatch on the genotypes column: vctrs_bigSNP for a gen_tibble, or the
  # genotypes of objects from other packages (e.g. genotype likelihoods)
  stopifnot_has_genotypes(.x)
  .col <- rlang::enquo(.col) %>%
    rlang::quo_get_expr() %>%
    rlang::as_string()
  # confirm that .col is "genotypes"
  if (.col != "genotypes") {
    stop("loci_alt_freq only works with the genotypes column")
  }
  if (inherits(.x$genotypes, "vctrs_bigSNP")) {
    rlang::check_dots_empty()
    return(.loci_alt_freq_bigsnp(
      .x$genotypes,
      as_counts = as_counts,
      n_cores = n_cores,
      block_size = block_size,
      tbl = .x
    ))
  }
  loci_alt_freq(.x$genotypes,
    as_counts = as_counts,
    n_cores = n_cores, block_size = block_size, ...
  )
}


#' @export
#' @rdname loci_alt_freq
loci_alt_freq.vctrs_bigSNP <- function(
  .x,
  .col = "genotypes",
  as_counts = FALSE,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(length(.x), 1),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()
  .loci_alt_freq_bigsnp(
    .x,
    as_counts = as_counts,
    n_cores = n_cores,
    block_size = block_size,
    tbl = NULL
  )
}

# Shared implementation for ungrouped loci_alt_freq() on a vctrs_bigSNP
# (`tbl` is the parent gen_tibble when available, so its `sex` column can be
# used on X/Y/Z/W; purely autosomal/PAR data take the fast path directly).
.loci_alt_freq_bigsnp <- function(.x, as_counts, n_cores, block_size,
                                  tbl = NULL, as_maf = FALSE, plan = FALSE) {
  # rows (individuals) that we want to use
  rows_to_keep <- vctrs::vec_data(.x)
  # no individuals (e.g. an empty group in group_map()): no valid alleles
  # (returned before block_size, which is not defined for no individuals,
  # is evaluated)
  if (length(rows_to_keep) == 0) {
    return(.alt_freq_no_indiv(.x, as_counts))
  }
  if (isFALSE(plan)) {
    locus_types <- non_autosomal_locus_types(.x)
    plan <- if (is.null(locus_types)) {
      NULL
    } else {
      .sex_class_plan(.x, locus_types, tbl = tbl)
    }
  }
  if (is.null(plan)) {
    # purely autosomal/PAR fast path: zero extra allocations or sex lookups
    freq <- grouped_alt_freq_cpp(
      BM = .gt_get_fbm(.x),
      rowInd = rows_to_keep,
      colInd = attr(.x, "loci")$big_index,
      groupIds = integer(length(rows_to_keep)),
      ngroups = 1L,
      ploidy = indiv_ploidy(.x),
      is_pseudohaploid = is_pseudohaploid(.x),
      ncores = n_cores,
      as_counts = as_counts,
      block_size = block_size,
      freq_only = TRUE,
      as_maf = as_maf
    )
  } else {
    freq <- grouped_alt_freq_classes_cpp(
      BM = .gt_get_fbm(.x),
      rowInd = rows_to_keep,
      colInd = attr(.x, "loci")$big_index,
      groupIds = integer(length(rows_to_keep)),
      ngroups = 1L,
      locusClass = plan$locus_class,
      indivMode = plan$indiv_mode,
      ncores = n_cores,
      as_counts = as_counts,
      block_size = block_size,
      freq_only = TRUE,
      as_maf = as_maf
    )
  }
  if (as_counts) {
    colnames(freq) <- c("n_alt", "n_valid")
  } else {
    # a vector rather than a one-column matrix
    dim(freq) <- NULL
  }
  freq
}

#' @export
#' @rdname loci_alt_freq
loci_alt_freq.grouped_gen_tbl <- function(
  .x,
  .col = "genotypes",
  as_counts = FALSE,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(nrow(.x), 1),
  type = c("tidy", "list", "matrix"),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  .col <- rlang::enquo(.col) %>%
    rlang::quo_get_expr() %>%
    rlang::as_string()
  # confirm that .col is "genotypes"
  if (.col != "genotypes") {
    stop("loci_alt_freq only works with the genotypes column")
  }

  rlang::check_dots_empty()
  type <- match.arg(type)
  groups <- .group_info(.x)
  n_groups <- groups$n

  # any ploidy (diploid, pseudohaploid, polyploid or mixed): each individual
  # contributes as many alleles as its ploidy (see grouped_alt_freq()). For
  # the tidy output, the kernel returns the values in the order of its rows
  # (by_locus)
  by_locus <- type == "tidy"
  freq_mat <- grouped_alt_freq(
    .x,
    as_counts = as_counts,
    n_cores = n_cores,
    block_size = block_size,
    by_locus = by_locus,
    groups = groups
  )

  if (as_counts && by_locus) {
    # the counts of alternate and valid alleles, each in the order of the
    # rows of the tidy output
    return(format_grouped_counts(
      n_alt = freq_mat$n_alt,
      n_valid = freq_mat$n_valid,
      groups = groups,
      loci_names = loci_names(.x),
      type = type,
      by_locus = TRUE
    ))
  }
  if (as_counts) {
    # the alternate allele counts are in the first n_groups columns, and the
    # valid allele counts in the next n_groups (drop = FALSE keeps them as
    # matrices with a single group)
    return(format_grouped_counts(
      n_alt = freq_mat[, seq_len(n_groups), drop = FALSE],
      n_valid = freq_mat[, n_groups + seq_len(n_groups), drop = FALSE],
      groups = groups,
      loci_names = loci_names(.x),
      type = type
    ))
  }

  freq_mat <- format_grouped_output(
    out_mat = freq_mat,
    group_ids = groups$labels,
    loci_names = loci_names(.x),
    type = type,
    group_keys = groups$keys,
    by_locus = by_locus
  )
  return(freq_mat)
}

#' @rdname loci_alt_freq
#' @export
loci_maf <- function(.x,
                     .col = "genotypes",
                     n_cores, block_size, type, ...) {
  UseMethod("loci_maf", .x)
}

#' @export
#' @rdname loci_alt_freq
loci_maf.tbl_df <- function(
  .x,
  .col = "genotypes",
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(nrow(.x), 1),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # dispatch on the genotypes column (see loci_alt_freq.tbl_df)
  stopifnot_has_genotypes(.x)
  .col <- rlang::enquo(.col) %>%
    rlang::quo_get_expr() %>%
    rlang::as_string()
  # confirm that .col is "genotypes"
  if (.col != "genotypes") {
    stop("loci_maf only works with the genotypes column")
  }
  if (inherits(.x$genotypes, "vctrs_bigSNP")) {
    rlang::check_dots_empty()
    return(.loci_alt_freq_bigsnp(
      .x$genotypes,
      as_counts = FALSE,
      n_cores = n_cores,
      block_size = block_size,
      tbl = .x,
      as_maf = TRUE
    ))
  }
  loci_maf(.x$genotypes, n_cores = n_cores, block_size = block_size, ...)
}

#' @export
#' @rdname loci_alt_freq
loci_maf.vctrs_bigSNP <- function(
  .x,
  .col = "genotypes",
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(length(.x), 1),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()
  .loci_alt_freq_bigsnp(
    .x,
    as_counts = FALSE,
    n_cores = n_cores,
    block_size = block_size,
    tbl = NULL,
    as_maf = TRUE
  )
}

#' @export
#' @rdname loci_alt_freq
loci_maf.grouped_gen_tbl <- function(
  .x,
  .col = "genotypes",
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(nrow(.x), 1),
  type = c("tidy", "list", "matrix"),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  .col <- rlang::enquo(.col) %>%
    rlang::quo_get_expr() %>%
    rlang::as_string()
  # confirm that .col is "genotypes"
  if (.col != "genotypes") {
    stop("loci_maf only works with the genotypes column")
  }

  rlang::check_dots_empty()
  type <- match.arg(type)
  groups <- .group_info(.x)
  # matrix of minor allele frequencies (loci x groups), folded directly in C++,
  # or, for the tidy output, a vector in the order of its rows (by_locus)
  by_locus <- type == "tidy"
  freq_mat <- grouped_alt_freq(
    .x,
    as_counts = FALSE,
    n_cores = n_cores,
    block_size = block_size,
    by_locus = by_locus,
    as_maf = TRUE,
    groups = groups
  )

  freq_mat <- format_grouped_output(
    out_mat = freq_mat,
    group_ids = groups$labels,
    loci_names = loci_names(.x),
    type = type,
    group_keys = groups$keys,
    by_locus = by_locus
  )
  return(freq_mat)
}

# The output of loci_alt_freq() when there are no individuals (e.g. an empty
# group in group_map()): no valid alleles at any locus, so the frequencies are
# NA (as for loci without valid alleles), and the counts are zero
.alt_freq_no_indiv <- function(.x, as_counts) {
  n_loci <- length(attr(.x, "loci")$big_index)
  if (as_counts) {
    cbind(n_alt = numeric(n_loci), n_valid = numeric(n_loci))
  } else {
    rep(NA_real_, n_loci)
  }
}

# function to estimate frequencies for each group: it returns a plain matrix
# with one row per locus and one column per group of frequencies or, if
# as_counts = TRUE, with the alternate allele counts in the first n_groups
# columns and the valid allele counts in the next n_groups columns. It works
# for any ploidy, as loci_alt_freq.vctrs_bigSNP(): each individual contributes
# as many alleles as its ploidy (indiv_ploidy(), so groups can mix ploidies),
# and pseudohaploids half their 0/2 dosage. With by_locus = TRUE, the
# frequencies are a plain vector with the groups of each locus next to each
# other, the order of the rows of the tidy output (see
# format_grouped_output()), and the counts a list of two such vectors, n_alt
# and n_valid
grouped_alt_freq <- function(.x,
                             as_counts = FALSE,
                             n_cores,
                             block_size,
                             by_locus = FALSE,
                             as_maf = FALSE,
                             groups = NULL) {
  if (is.null(groups)) {
    group_ids <- dplyr::group_indices(.x) - 1L
    n_groups <- dplyr::n_groups(.x)
  } else {
    group_ids <- groups$ids
    n_groups <- groups$n
  }
  locus_types <- non_autosomal_locus_types(.x$genotypes)
  if (is.null(locus_types)) {
    # purely autosomal/PAR fast path: zero extra allocations or sex lookups
    return(grouped_alt_freq_cpp(
      BM = .gt_get_fbm(.x),
      rowInd = .gt_fbm_rows(.x),
      colInd = .gt_fbm_cols(.x),
      groupIds = group_ids,
      ngroups = n_groups,
      ploidy = indiv_ploidy(.x),
      is_pseudohaploid = is_pseudohaploid(.x),
      ncores = n_cores,
      as_counts = as_counts,
      block_size = block_size,
      freq_only = TRUE,
      by_locus = by_locus,
      as_maf = as_maf
    ))
  }
  plan <- .sex_class_plan(.x$genotypes, locus_types, tbl = .x)
  grouped_alt_freq_classes_cpp(
    BM = .gt_get_fbm(.x),
    rowInd = .gt_fbm_rows(.x),
    colInd = .gt_fbm_cols(.x),
    groupIds = group_ids,
    ngroups = n_groups,
    locusClass = plan$locus_class,
    indivMode = plan$indiv_mode,
    ncores = n_cores,
    as_counts = as_counts,
    block_size = block_size,
    freq_only = TRUE,
    by_locus = by_locus,
    as_maf = as_maf
  )
}

#' Function to format the matrix for grouped operations
#'
#' This function is used to format the matrix for grouped operations
#'
#' Loci names are only added where they are needed: for "tidy", they become
#' the `loci` column; for "matrix", they become the row names of a
#' [matrix_int_names()] object (so integer names stay integers); "list" has
#' no loci names.
#'
#' @param out_mat a matrix of the output (loci in rows, groups in columns), or
#'   a vector (for a single group or a single locus)
#' @param group_ids a vector of group ids (labels)
#' @param loci_names a vector of loci names
#' @param type a string indicating the type of output
#' @param group_keys optionally, the group keys (a tibble with one row per
#'   group and one column per grouping variable, as [dplyr::group_keys()]);
#'   the "tidy" output then has the values of the grouping variables (keeping
#'   their type, e.g. a factor keeps its levels), in one column per grouping
#'   variable if there are several, rather than the labels in a single
#'   `group` column
#' @param by_locus if TRUE (only for "tidy"), `out_mat` is a plain vector
#'   with the groups of each locus next to each other (as returned by the
#'   cpp kernels with `by_locus = TRUE`), i.e. already in the order of the
#'   rows of the tidy output, which uses it as its `value` column as it is
#' @returns the data formatted as a tibble, list, or matrix
#' @keywords internal
#' @noRd
format_grouped_output <- function(out_mat, group_ids, loci_names, type,
                                  group_keys = NULL, by_locus = FALSE) {
  # use the group labels as names (factors and numbers would otherwise fail
  # as matrix column names, or be used as column positions in tidyselect)
  group_ids <- as.character(group_ids)
  n_loci <- length(loci_names)
  n_groups <- length(group_ids)

  if (type == "tidy") {
    n_rows <- as.double(n_loci) * as.double(n_groups)
    if (n_rows > .Machine$integer.max) {
      stop(
        "Tidy output would have ", format(n_rows, scientific = FALSE),
        " rows (", n_loci, " loci x ", n_groups, " groups), which exceeds ",
        "the maximum number of rows supported by a tibble (2^31 - 1). ",
        "Use type = 'matrix' or type = 'list' instead."
      )
    }
    # build the long tibble directly, with one row per locus and group (loci
    # in the outer loop, as given by tidyr::pivot_longer()), rather than
    # casting the matrix to a data.frame and pivoting it, which makes several
    # copies of the data. The kernels can return the values in this order
    # (by_locus), as a plain vector that is used as it is (no copy of a
    # vector with tens of millions of values); otherwise, once the matrix is
    # transposed, each of its rows (a locus) becomes n_groups consecutive
    # values (this also works if out_mat is a vector, i.e. a single group or
    # a single locus)
    if (by_locus) {
      values <- out_mat
    } else {
      values <- t(out_mat)
      # drop all attributes (dim, dimnames, any class) to get a plain vector
      # (values is not shared, so this happens in place)
      attributes(values) <- NULL
    }
    if (!is.null(group_keys) && ncol(group_keys) > 1) {
      # one column per grouping variable (as dplyr::summarise())
      if (!any(names(group_keys) %in% c("loci", "value"))) {
        group_cols <- lapply(group_keys, rep, times = n_loci)
        loci <- rep(loci_names, each = n_groups)
        return(tibble::new_tibble(
          c(list(loci = loci), group_cols, list(value = values)),
          nrow = as.integer(n_rows)
        ))
      }
      return(dplyr::bind_cols(
        tibble::tibble(loci = rep(loci_names, each = n_groups)),
        group_keys[rep(seq_len(n_groups), times = n_loci), , drop = FALSE],
        tibble::tibble(value = values)
      ))
    }
    # a single group column, with the values of the grouping variable (keeping
    # its type, e.g. a factor keeps its levels), or the labels if the keys are
    # not given
    if (is.null(group_keys)) {
      group_col <- group_ids
    } else {
      group_col <- group_keys[[1]]
    }
    # the columns are built before the loci column, which is made last: with
    # millions of loci, each of these long vectors can trigger a garbage
    # collection, which has to go through every element of the character
    # columns built so far (a few distinct values for the groups, but one
    # per locus for the loci names, i.e. tens of millions of strings)
    group <- rep(group_col, times = n_loci)
    loci <- rep(loci_names, each = n_groups)
    return(tibble::new_tibble(
      list(loci = loci, group = group, value = values),
      nrow = as.integer(n_rows)
    ))
  }

  if (is.vector(out_mat)) {
    # names are added below, so that integer loci names are not cast to
    # characters
    out_mat <- matrix(
      out_mat,
      nrow = n_loci,
      ncol = n_groups
    )
  }
  if (type == "list") {
    # return a list to mimic a group_map
    lapply(seq_len(ncol(out_mat)), function(i) out_mat[, i])
  } else if (type == "matrix") {
    # return a matrix_int_names, so that integer loci names are preserved
    matrix_int_names(out_mat, row_names = loci_names, col_names = group_ids)
  }
}

# format the counts of alternate and valid alleles of each group (two
# matrices, with one row per locus and one column per group), as given by
# type: "tidy", a tibble with one row per locus and group, as for the
# frequencies, but with the columns n_alt and n_valid rather than value;
# "list", one matrix per group with the columns n_alt and n_valid, as
# loci_alt_freq(as_counts = TRUE) on each group (i.e. as group_map());
# "matrix", a list of the two matrices, n_alt and n_valid, with loci in rows
# and groups in columns. `groups` is the output of .group_info(). With
# by_locus = TRUE (only for "tidy"), n_alt and n_valid are plain vectors
# already in the order of the rows of the tidy output (see
# format_grouped_output())
format_grouped_counts <- function(n_alt, n_valid, groups, loci_names, type,
                                  by_locus = FALSE) {
  if (type == "tidy") {
    n_loci <- length(loci_names)
    n_groups <- length(groups$labels)
    n_rows <- as.double(n_loci) * as.double(n_groups)
    if (n_rows > .Machine$integer.max) {
      stop(
        "Tidy output would have ", format(n_rows, scientific = FALSE),
        " rows (", n_loci, " loci x ", n_groups, " groups), which exceeds ",
        "the maximum number of rows supported by a tibble (2^31 - 1). ",
        "Use type = 'matrix' or type = 'list' instead."
      )
    }
    if (by_locus) {
      n_alt_values <- n_alt
      n_valid_values <- n_valid
    } else {
      n_alt_values <- t(n_alt)
      attributes(n_alt_values) <- NULL
      n_valid_values <- t(n_valid)
      attributes(n_valid_values) <- NULL
    }
    gk <- groups$keys
    if (is.null(gk) || ncol(gk) <= 1L) {
      group_col <- if (is.null(gk)) as.character(groups$labels) else gk[[1L]]
      group <- rep(group_col, times = n_loci)
      loci <- rep(loci_names, each = n_groups)
      return(tibble::new_tibble(
        list(
          loci = loci, group = group,
          n_alt = n_alt_values, n_valid = n_valid_values
        ),
        nrow = as.integer(n_rows)
      ))
    }
    if (!any(names(gk) %in% c("loci", "n_alt", "n_valid"))) {
      group_cols <- lapply(gk, rep, times = n_loci)
      loci <- rep(loci_names, each = n_groups)
      return(tibble::new_tibble(
        c(
          list(loci = loci),
          group_cols,
          list(n_alt = n_alt_values, n_valid = n_valid_values)
        ),
        nrow = as.integer(n_rows)
      ))
    }
    counts <- format_grouped_output(
      out_mat = n_alt,
      group_ids = groups$labels,
      loci_names = loci_names,
      type = "tidy",
      group_keys = gk,
      by_locus = by_locus
    )
    return(dplyr::bind_cols(
      counts[-ncol(counts)],
      tibble::tibble(n_alt = counts[[ncol(counts)]], n_valid = n_valid_values)
    ))
  }
  if (type == "list") {
    # one two-column matrix per group, as the ungrouped method
    return(lapply(seq_len(ncol(n_alt)), function(i) {
      cbind(n_alt = n_alt[, i], n_valid = n_valid[, i])
    }))
  }
  # type == "matrix": the two matrices, named by loci and groups
  list(
    n_alt = format_grouped_output(
      out_mat = n_alt,
      group_ids = groups$labels,
      loci_names = loci_names,
      type = "matrix"
    ),
    n_valid = format_grouped_output(
      out_mat = n_valid,
      group_ids = groups$labels,
      loci_names = loci_names,
      type = "matrix"
    )
  )
}

# a grouped data frame that has lost the class of its tibble (e.g. a grouped
# gen_tibble returned by summarise()): restore the class and dispatch again
#' @export
#' @noRd
loci_alt_freq.grouped_df <- function(.x, ...) {
  loci_alt_freq(restore_genotypes_tbl(.x, "loci_alt_freq"), ...)
}

# a grouped data frame that has lost the class of its tibble (e.g. a grouped
# gen_tibble returned by summarise()): restore the class and dispatch again
#' @export
#' @noRd
loci_maf.grouped_df <- function(.x, ...) {
  loci_maf(restore_genotypes_tbl(.x, "loci_maf"), ...)
}
