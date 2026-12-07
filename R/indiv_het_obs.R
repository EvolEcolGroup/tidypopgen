#' Estimate individual observed heterozygosity
#'
#' Estimate observed heterozygosity (H_obs) for each individual (i.e. the
#' frequency of loci that are heterozygous in an individual). A locus is
#' heterozygous whenever the dosage of the alternate allele is neither zero
#' nor the individual's own ploidy, so this works for diploid, polyploid, and
#' mixed-ploidy [`gen_tibble`] objects alike (each individual is evaluated
#' against its own ploidy, so individuals of differing ploidy can be mixed
#' freely).
#'
#' On a grouped [`gen_tibble`], heterozygosity is computed for all the
#' individuals in a single pass over the genotypes (it does not depend on the
#' groups), and returned in the order of the rows. Within a grouped
#' `mutate()` or `summarise()`, `dplyr` calls `indiv_het_obs()` on the
#' genotypes of each group in turn: this gives the same values, but reads the
#' genotypes once for each group. With many groups and large datasets,
#' compute it on the whole grouped tibble instead (e.g.
#' `grouped_gt$het_obs <- indiv_het_obs(grouped_gt)`), or before grouping.
#'
#' @param .x a vector of class `vctrs_bigSNP` (usually the `genotype` column of
#'   a [`gen_tibble`] object), or a [`gen_tibble`] (grouped or not).
#' @param as_counts logical, if `TRUE`, return a matrix with two columns:
#'  the number of heterozygotes and the number of missing values for each
#'  individual. These quantities can be useful to compute more complex
#'  quantities.
#' @param n_cores number of cores to be used, it defaults to
#'   [tidypopgen_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param ... currently unused.
#' @returns either:
#'  - a vector of heterozygosities, one per individuals in the [`gen_tibble`]
#'  - a matrix with two columns, where the first is the number of heterozygous
#'    loci for each individual and the second is the number of missing values
#'    for each individual
#' @rdname indiv_het_obs
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' example_gt %>% indiv_het_obs()
#'
#' # For observed heterozygosity as counts:
#' example_gt %>% indiv_het_obs(as_counts = TRUE)
#'
indiv_het_obs <- function(.x, as_counts = FALSE,
                          n_cores = tidypopgen_cores(), ...) {
  UseMethod("indiv_het_obs", .x)
}

#' @export
#' @rdname indiv_het_obs
indiv_het_obs.tbl_df <- function(.x, as_counts = FALSE,
                                 n_cores = tidypopgen_cores(), ...) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  stopifnot_has_genotypes(.x)
  # extract the column and hand it over to its method
  indiv_het_obs(.x$genotypes, as_counts = as_counts, n_cores = n_cores, ...)
}

#' @export
#' @rdname indiv_het_obs
indiv_het_obs.grouped_gen_tbl <- function(.x, as_counts = FALSE,
                                          n_cores = tidypopgen_cores(),
                                          ...) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  stopifnot_has_genotypes(.x)
  # heterozygosity does not depend on the groups: compute it for all the
  # individuals in a single pass over the genotypes (the whole column), in
  # the order of the rows
  indiv_het_obs(.x$genotypes, as_counts = as_counts, n_cores = n_cores, ...)
}

# (no method for grouped_df: heterozygosity does not depend on the groups, so
# other grouped tibbles, including those of other packages built on
# tidypopgen, use the tbl_df method, which hands their genotypes column over
# to its method)

# a data frame that has lost the class of its tibble (e.g. a gen_tibble
# returned by pick() or reframe()): restore the class and dispatch again
#' @export
#' @noRd
indiv_het_obs.data.frame <- function(.x, ...) {
  indiv_het_obs(restore_genotypes_tbl(.x, "indiv_het_obs"), ...)
}

#' @export
#' @rdname indiv_het_obs
indiv_het_obs.vctrs_bigSNP <- function(.x, as_counts = FALSE,
                                       n_cores = tidypopgen_cores(), ...) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # only the autosomal loci (and pseudo-autosomal regions) are used
  # (see gt_chromosome_types())
  .x <- .gt_autosomes_only(.x, loci_cols = "big_index")
  rlang::check_dots_empty()
  stopifnot_no_pseudohaploid(.x)
  # get the FBM
  X <- attr(.x, "fbm") # nolint
  # rows (individuals) that we want to use
  rows_to_keep <- vctrs::vec_data(.x)

  # heterozygosity is an individual-level property, so each individual is
  # compared with its own ploidy (this works for mixed-ploidy gen_tibbles
  # too); with a single ploidy (e.g. diploid data), the kernel uses a single
  # lookup table, its fastest path
  ploidy <- indiv_ploidy(.x)
  # count the heterozygous and missing genotypes of each individual over all
  # the loci in one call: the cpp code reads the FBM directly, using openMP
  # for parallelisation over the loci, in blocks of loci (as many as
  # bigstatsr's block size), checking for user interrupts between blocks;
  # returns a matrix of 2 rows (count_het, count_na) and n_individuals columns
  this_col_1_na <- gt_ind_hetero(
    BM = X,
    rowInd = rows_to_keep,
    colInd = attr(.x, "loci")$big_index,
    ploidy = ploidy,
    ncores = n_cores,
    block_size = bigstatsr::block_size(length(rows_to_keep), 1)
  )
  if (!as_counts) {
    # use the number of selected loci, not the number of columns in the FBM
    n_loci <- length(attr(.x, "loci")$big_index)
    return(this_col_1_na[1, ] / (n_loci - this_col_1_na[2, ]))
  } else {
    this_col_1_na <- t(this_col_1_na)
    colnames(this_col_1_na) <- c("het_n", "na_n")
    return(this_col_1_na)
  }
}
