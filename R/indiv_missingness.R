#' Estimate individual missingness
#'
#' Estimate missingness for each individual (i.e. the frequency of missing
#' genotypes in an individual).
#'
#' On a grouped [`gen_tibble`], missingness is computed for all the
#' individuals in a single pass over the genotypes (it does not depend on the
#' groups), and returned in the order of the rows. Within a grouped
#' `mutate()` or `summarise()`, `dplyr` calls `indiv_missingness()` on the
#' genotypes of each group in turn: this gives the same values, but reads the
#' genotypes once for each group. With many groups and large datasets,
#' compute it on the whole grouped tibble instead (e.g.
#' `grouped_gt$missingness <- indiv_missingness(grouped_gt)`), or before
#' grouping.
#'
#' @param .x a vector of class `vctrs_bigSNP` (usually the `genotype` column of
#'   a [`gen_tibble`] object), or a [`gen_tibble`] (grouped or not).
#' @param as_counts boolean defining whether the count of NAs (rather than the
#'   rate) should be returned. It defaults to FALSE (i.e. rates are returned by
#'   default).
#' @param block_size number of loci in each block of the computation (user
#'   interrupts are checked between blocks). It is rounded down to a
#'   multiple of 4 loci per thread, with at least 4 loci per thread.
#' @param n_cores number of cores to be used, it defaults to
#'   [bigstatsr::nb_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores]).
#' @param ... currently unused.
#' @returns a vector of missingness, one per individuals in the
#'   [`gen_tibble`]
#' @rdname indiv_missingness
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' example_gt %>% indiv_missingness()
#'
#' # For missingness as counts:
#' example_gt %>% indiv_missingness(as_counts = TRUE)
#'
indiv_missingness <- function(.x, as_counts, block_size,
                              n_cores = bigstatsr::nb_cores(), ...) {
  UseMethod("indiv_missingness", .x)
}

#' @export
#' @rdname indiv_missingness
indiv_missingness.tbl_df <- function(
  .x,
  as_counts = FALSE,
  block_size = bigstatsr::block_size(nrow(.x), 1), # nolint
  n_cores = bigstatsr::nb_cores(),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  stopifnot_has_genotypes(.x)
  # extract the column and hand it over to its method
  indiv_missingness(
    .x$genotypes,
    as_counts = as_counts,
    block_size = block_size,
    n_cores = n_cores,
    ...
  )
}

#' @export
#' @rdname indiv_missingness
indiv_missingness.grouped_gen_tbl <- function(
  .x,
  as_counts = FALSE,
  block_size = bigstatsr::block_size(nrow(.x), 1), # nolint
  n_cores = bigstatsr::nb_cores(),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  stopifnot_has_genotypes(.x)
  # missingness does not depend on the groups: compute it for all the
  # individuals in a single pass over the genotypes (the whole column), in
  # the order of the rows
  indiv_missingness(
    .x$genotypes,
    as_counts = as_counts,
    block_size = block_size,
    n_cores = n_cores,
    ...
  )
}

# (no method for grouped_df: missingness does not depend on the groups, so
# other grouped tibbles, including those of other packages built on
# tidypopgen, use the tbl_df method, which hands their genotypes column over
# to its method)

# a data frame that has lost the class of its tibble (e.g. a gen_tibble
# returned by pick() or reframe()): restore the class and dispatch again
#' @export
#' @noRd
indiv_missingness.data.frame <- function(.x, ...) {
  indiv_missingness(restore_genotypes_tbl(.x, "indiv_missingness"), ...)
}

#' @export
#' @rdname indiv_missingness
indiv_missingness.vctrs_bigSNP <- function(
  .x,
  as_counts = FALSE,
  block_size = bigstatsr::block_size(length(.x), 1), # nolint
  n_cores = bigstatsr::nb_cores(),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()
  # get the FBM
  X <- attr(.x, "fbm") # nolint
  # rows (individuals) that we want to use
  rows_to_keep <- vctrs::vec_data(.x)

  # count heterozygotes and nas of each individual over all the loci in one
  # call: the cpp code reads the FBM directly, using openMP for
  # parallelisation over the loci, in blocks of block_size loci, checking for
  # user interrupts between blocks. It returns a matrix of 2 rows (count_het,
  # count_na) and n_individuals columns; only the counts of missing genotypes
  # are used, which do not depend on the ploidy, so a single ploidy is given
  # for all individuals (a single lookup table, the fastest path of the
  # kernel)
  row_na <- gt_ind_hetero(
    BM = X,
    rowInd = rows_to_keep,
    colInd = attr(.x, "loci")$big_index,
    ploidy = rep(2, length(rows_to_keep)),
    ncores = n_cores,
    block_size = block_size
  )[2, ] # get the second row (count_na)
  if (!as_counts) {
    row_na <- row_na / count_loci(.x)
  }
  row_na
}
