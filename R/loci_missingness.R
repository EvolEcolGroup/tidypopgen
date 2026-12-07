#' Estimate missingness at each locus
#'
#' Estimate the rate of missingness at each locus. This function has an
#' efficient method to support grouped `gen_tibble` objects, which can return a
#' tidied tibble, a list, or a matrix.
#'
#' @details When a `gen_tibble` has loci on sex chromosomes or mtDNA (recognised
#'   from their names or declared with [gt_set_chromosome_types()]),
#'   missingness follows sex-specific ploidy (matching PLINK's 0/2 coding of
#'   hemizygous calls):
#'   - **Autosomes and PAR:** all individuals are eligible; missing genotypes
#'     are `NA`.
#'   - **X (or Z in ZW systems):** individuals of known sex are eligible (for
#'     the heterogametic sex, males on X and females on Z, heterozygous haploid
#'     calls are also counted as missing); individuals of unknown sex (or
#'     without a `sex` column) are excluded from both the missing count and the
#'     denominator (returning `0` counts and `NaN` rates when no individuals are
#'     eligible), with an informative message.
#'   - **Y (or W in ZW systems):** only the heterogametic sex (males on Y,
#'     females on W) is eligible (heterozygous haploid calls are counted as
#'     missing); the homogametic sex and individuals of unknown sex are excluded
#'     from both the missing count and the denominator. When no individuals in a
#'     group (or dataset) are eligible, counts are `0` and rates are `NaN` (as
#'     for empty groups).
#'   - **MT:** all individuals are eligible and haploid (heterozygous calls are
#'     counted as missing), regardless of sex.
#'
#'   Pass the `gen_tibble` (rather than its `genotypes` column alone) so that
#'   the `sex` column can be used on X, Y, Z and W; see [indiv_sex_check()] to
#'   check or infer sex from sex-chromosome genotypes. To treat a sex
#'   chromosome or mtDNA as an autosome instead, declare it with
#'   `gt_set_chromosome_types()`.
#'
#' @param .x a vector of class `vctrs_bigSNP` (usually the `genotypes` column of
#'   a [`gen_tibble`] object), or a [`gen_tibble`].
#' @param .col the column to be used when a tibble (or grouped tibble is passed
#' directly to the function). This defaults to "genotypes" and can only take
#' that value. There is no need for the user to set it, but it is included to
#' resolve certain tidyselect operations.
#' @param as_counts boolean defining whether the count of NAs (rather than the
#'   rate) should be returned. It defaults to FALSE (i.e. rates are returned by
#'   default).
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
#' @param ... other arguments passed to specific methods.
#' @returns a vector of frequencies, one per locus
#' @rdname loci_missingness
#' @export
#' @examplesIf all(rlang::is_installed(c("RhpcBLASctl", "data.table")))
#' \dontshow{
#' data.table::setDTthreads(2)
#' RhpcBLASctl::blas_set_num_threads(2)
#' RhpcBLASctl::omp_set_num_threads(2)
#' }
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # For missingness
#' example_gt %>% loci_missingness()
#'
#' # For missingness per locus per population
#' example_gt %>%
#'   group_by(population) %>%
#'   loci_missingness()
#' # alternatively, return a list of populations with their missingness
#' example_gt %>%
#'   group_by(population) %>%
#'   loci_missingness(type = "list")
#' # or a matrix with populations in columns and loci in rows
#' example_gt %>%
#'   group_by(population) %>%
#'   loci_missingness(type = "matrix")
#' # or within reframe (not recommended, as it much less efficient
#' # than using it directly as shown above)
#' example_gt %>%
#'   group_by(population) %>%
#'   reframe(missing = loci_missingness(genotypes))
#'
loci_missingness <- function(.x, .col = "genotypes", as_counts = FALSE,
                             n_cores = tidypopgen_cores(),
                             block_size, type, ...) {
  UseMethod("loci_missingness", .x)
}

#' @export
#' @rdname loci_missingness
loci_missingness.tbl_df <- function(
  .x,
  .col = "genotypes",
  as_counts = FALSE,
  n_cores = tidypopgen_cores(),
  # the bigapply that splits in blocks is not
  # multithreaded, as we use the multiple
  # threads for openMP,
  block_size = bigstatsr::block_size(nrow(.x), 1), # nolint
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  stopifnot_has_genotypes(.x)
  .col <- rlang::enquo(.col) %>%
    rlang::quo_get_expr() %>%
    rlang::as_string()
  # confirm that .col is "genotypes"
  if (.col != "genotypes") {
    stop("loci_missingness only works with the genotypes column")
  }
  if (inherits(.x$genotypes, "vctrs_bigSNP")) {
    rlang::check_dots_empty()
    return(.loci_missingness_bigsnp(
      .x$genotypes,
      as_counts = as_counts,
      n_cores = n_cores,
      block_size = block_size,
      tbl = .x
    ))
  }
  loci_missingness(
    .x$genotypes,
    as_counts = as_counts,
    block_size = block_size,
    n_cores = n_cores,
    ...
  )
}


#' @export
#' @rdname loci_missingness
loci_missingness.vctrs_bigSNP <- function(
  .x,
  .col = "genotypes",
  as_counts = FALSE,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(length(.x), 1), # nolint
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()
  .loci_missingness_bigsnp(
    .x,
    as_counts = as_counts,
    n_cores = n_cores,
    block_size = block_size,
    tbl = NULL
  )
}

# Shared implementation for ungrouped loci_missingness() on a vctrs_bigSNP
# (`tbl` is the parent gen_tibble when available, so its `sex` column can be
# used on X/Y/Z/W; purely autosomal/PAR data take the fast path directly).
.loci_missingness_bigsnp <- function(.x, as_counts, n_cores, block_size,
                                     tbl = NULL) {
  # get the FBM
  geno_fbm <- .gt_get_fbm(.x)
  # rows (individuals) that we want to use
  rows_to_keep <- vctrs::vec_data(.x)
  # no individuals (e.g. an empty group in group_map()): no missing
  # genotypes, and the proportion is NaN, as for empty groups in the grouped
  # method
  if (length(rows_to_keep) == 0) {
    n_na <- integer(length(attr(.x, "loci")$big_index))
    if (!as_counts) {
      n_na <- n_na / 0
    }
    return(n_na)
  }
  locus_types <- non_autosomal_locus_types(.x)
  if (is.null(locus_types)) {
    # purely autosomal/PAR fast path: zero extra allocations or sex lookups
    if (length(rows_to_keep) > 1) {
      n_na <- .loci_n_missing(
        geno_fbm,
        rows = rows_to_keep,
        cols = attr(.x, "loci")$big_index,
        n_cores = n_cores,
        block_size = block_size
      )
      if (!as_counts) {
        n_na <- n_na / length(rows_to_keep)
      }
    } else {
      # if we have a single individual
      n_na <- geno_fbm[rows_to_keep, attr(.x, "loci")$big_index]
      n_na <- as.integer(is.na(n_na))
    }
    return(n_na)
  }
  plan <- .sex_class_plan(.x, locus_types, tbl = tbl)
  n_na <- grouped_missingness_classes_cpp(
    BM = geno_fbm,
    rowInd = rows_to_keep,
    colInd = attr(.x, "loci")$big_index,
    groupIds = integer(length(rows_to_keep)),
    ngroups = 1L,
    locusClass = plan$locus_class,
    indivMode = plan$indiv_mode,
    ncores = n_cores,
    as_counts = as_counts,
    block_size = block_size,
    int_counts = as_counts
  )
  # a vector rather than a one-column matrix
  dim(n_na) <- NULL
  n_na
}

#' @export
#' @rdname loci_missingness
loci_missingness.grouped_gen_tbl <- function(
  .x,
  .col = "genotypes",
  as_counts = FALSE,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(nrow(.x), 1), # nolint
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
    stop("loci_missingness only works with the genotypes column")
  }

  rlang::check_dots_empty()
  type <- match.arg(type)
  # count the missing genotypes at each locus for each group, dividing them by
  # the size of each group unless we want counts (the cpp code reads the FBM
  # directly, in blocks of block_size loci, and fills a single matrix; openMP
  # is used for parallelisation). For the tidy output, the kernel returns
  # the values in the order of its rows (by_locus, see
  # format_grouped_output())
  by_locus <- type == "tidy"
  locus_types <- non_autosomal_locus_types(.x$genotypes)
  if (is.null(locus_types)) {
    # purely autosomal/PAR fast path: zero extra allocations or sex lookups
    na_mat <- grouped_missingness_cpp( # nolint
      BM = .gt_get_fbm(.x),
      rowInd = .gt_fbm_rows(.x),
      colInd = .gt_fbm_cols(.x),
      groupIds = dplyr::group_indices(.x) - 1L,
      ngroups = dplyr::n_groups(.x),
      ncores = n_cores,
      as_counts = as_counts,
      block_size = block_size,
      by_locus = by_locus
    )
  } else {
    plan <- .sex_class_plan(.x$genotypes, locus_types, tbl = .x)
    na_mat <- grouped_missingness_classes_cpp(
      BM = .gt_get_fbm(.x),
      rowInd = .gt_fbm_rows(.x),
      colInd = .gt_fbm_cols(.x),
      groupIds = dplyr::group_indices(.x) - 1L,
      ngroups = dplyr::n_groups(.x),
      locusClass = plan$locus_class,
      indivMode = plan$indiv_mode,
      ncores = n_cores,
      as_counts = as_counts,
      block_size = block_size,
      by_locus = by_locus
    )
  }

  groups <- .group_info(.x)
  na_mat <- format_grouped_output(
    out_mat = na_mat,
    group_ids = groups$labels,
    loci_names = loci_names(.x),
    type = type,
    group_keys = groups$keys,
    by_locus = by_locus
  )

  return(na_mat)
}

# The number of missing genotypes at each locus (cols, the columns of the
# FBM), over the individuals in rows (the rows of the FBM), as an integer
# vector. The cpp code counts them for groups, here a single one, reading the
# FBM directly in blocks of block_size loci, using openMP for
# parallelisation, and returns them as integers (int_counts = TRUE)
.loci_n_missing <- function(geno_fbm, rows, cols, n_cores,
                            block_size = 100000) {
  n_na <- grouped_missingness_cpp(
    BM = geno_fbm,
    rowInd = rows,
    colInd = cols,
    groupIds = integer(length(rows)),
    ngroups = 1L,
    ncores = n_cores,
    as_counts = TRUE,
    block_size = block_size,
    int_counts = TRUE
  )
  # a vector rather than a one-column matrix (in place: n_na is not shared)
  dim(n_na) <- NULL
  n_na
}

# a grouped data frame that has lost the class of its tibble (e.g. a grouped
# gen_tibble returned by summarise()): restore the class and dispatch again
#' @export
#' @noRd
loci_missingness.grouped_df <- function(.x, ...) {
  loci_missingness(restore_genotypes_tbl(.x, "loci_missingness"), ...)
}
