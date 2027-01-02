#' Estimate individual missingness
#'
#' Estimate missingness for each individual (i.e. the proportion or count of
#' missing genotypes in an individual).
#'
#' By default (`sex_chromosomes = FALSE`), only autosomal loci and
#' pseudo-autosomal regions (PAR) are used, leaving out sex chromosomes (X, Y,
#' Z, W) and mtDNA (MT) with a message (see [gt_chromosome_types()]). This
#' matches [qc_report_indiv()] and ensures individuals of different sexes are
#' compared on the same set of diploid loci.
#'
#' When `sex_chromosomes = TRUE`, sex chromosomes and mtDNA are included using
#' sex-specific eligibility:
#' * Homogametic individuals (females in XY, males in ZW) are evaluated on
#'   autosomes, PAR, X/Z and MT, and excluded from Y/W (so absent Y/W calls do
#'   not inflate their missingness).
#' * Heterogametic individuals (males in XY, females in ZW) are evaluated on
#'   all chromosome classes; heterozygous genotypes on hemizygous chromosomes
#'   (X/Z, Y/W and MT) are counted as missing.
#' * Individuals with unknown `sex` (or when `indiv_missingness()` is called
#'   on a bare `genotypes` column without `sex`) are excluded from X, Y, Z and
#'   W (with a message) and evaluated on autosomes, PAR and MT only.
#' * On MT, heterozygous genotypes are counted as missing for all individuals.
#' * Individuals with zero eligible loci receive `NaN` when `as_counts = FALSE`
#'   and `0` when `as_counts = TRUE`.
#'
#' With `sex_chromosomes = TRUE`, results are equivalent to PLINK's `--missing`
#' on a fileset already cleaned with `--set-hh-missing --set-mixed-mt-missing
#' --make-bed`, for known-sex individuals.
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
#' @param .x a vector of class `vctrs_bigSNP` (usually the `genotypes` column
#'   of a [`gen_tibble`] object), or a [`gen_tibble`] (grouped or not).
#' @param as_counts boolean defining whether the count of missing genotypes
#'   (rather than the proportion) should be returned. Defaults to `FALSE`.
#' @param block_size number of loci in each block of the computation (user
#'   interrupts are checked between blocks). It is rounded down to a
#'   multiple of 4 loci per thread, with at least 4 loci per thread.
#' @param n_cores number of cores to be used, it defaults to
#'   [tidypopgen_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param sex_chromosomes boolean defining whether sex chromosomes (X, Y, Z, W)
#'   and mtDNA (MT) should be included using sex-specific eligibility rules
#'   (see Details). Defaults to `FALSE` (autosomal and PAR loci only).
#' @param ... currently unused.
#' @returns a vector of missingness, one value per individual in the
#'   [`gen_tibble`].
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
                              n_cores = tidypopgen_cores(),
                              sex_chromosomes = FALSE, ...) {
  UseMethod("indiv_missingness", .x)
}

#' @export
#' @rdname indiv_missingness
indiv_missingness.tbl_df <- function(
  .x,
  as_counts = FALSE,
  block_size = bigstatsr::block_size(nrow(.x), 1), # nolint
  n_cores = tidypopgen_cores(),
  sex_chromosomes = FALSE,
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  stopifnot_has_genotypes(.x)
  if (!inherits(.x$genotypes, "vctrs_bigSNP")) {
    # genotypes of another package: hand the column over to its method
    if (missing(sex_chromosomes)) {
      return(indiv_missingness(
        .x$genotypes,
        as_counts = as_counts, block_size = block_size, n_cores = n_cores, ...
      ))
    }
    return(indiv_missingness(
      .x$genotypes,
      as_counts = as_counts, block_size = block_size, n_cores = n_cores,
      sex_chromosomes = sex_chromosomes, ...
    ))
  }
  check_sex_chromosomes_arg(sex_chromosomes)
  if (!sex_chromosomes) {
    # only the autosomal loci (and pseudo-autosomal regions) are used
    # (see gt_chromosome_types())
    .x <- .gt_autosomes_only(.x, loci_cols = "big_index")
  }
  indiv_missingness_vec(
    .x$genotypes,
    as_counts = as_counts,
    block_size = block_size,
    n_cores = n_cores,
    sex_chromosomes = sex_chromosomes,
    tbl = .x,
    ...
  )
}

#' @export
#' @rdname indiv_missingness
indiv_missingness.grouped_gen_tbl <- function(
  .x,
  as_counts = FALSE,
  block_size = bigstatsr::block_size(nrow(.x), 1), # nolint
  n_cores = tidypopgen_cores(),
  sex_chromosomes = FALSE,
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  stopifnot_has_genotypes(.x)
  check_sex_chromosomes_arg(sex_chromosomes)
  if (!sex_chromosomes) {
    # only the autosomal loci (and pseudo-autosomal regions) are used
    # (see gt_chromosome_types())
    .x <- .gt_autosomes_only(.x, loci_cols = "big_index")
  }
  # missingness does not depend on the groups: compute it for all the
  # individuals in a single pass over the genotypes (the whole column), in
  # the order of the rows
  indiv_missingness_vec(
    .x$genotypes,
    as_counts = as_counts,
    block_size = block_size,
    n_cores = n_cores,
    sex_chromosomes = sex_chromosomes,
    tbl = .x,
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
  n_cores = tidypopgen_cores(),
  sex_chromosomes = FALSE,
  ...
) {
  check_sex_chromosomes_arg(sex_chromosomes)
  if (!sex_chromosomes) {
    .x <- .gt_autosomes_only(.x, loci_cols = "big_index")
  }
  indiv_missingness_vec(
    .x,
    as_counts = as_counts,
    block_size = block_size,
    n_cores = n_cores,
    sex_chromosomes = sex_chromosomes,
    tbl = NULL,
    ...
  )
}

indiv_missingness_vec <- function(
  .x,
  as_counts = FALSE,
  block_size = bigstatsr::block_size(length(.x), 1), # nolint
  n_cores = tidypopgen_cores(),
  sex_chromosomes = FALSE,
  tbl = NULL,
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()
  # get the FBM
  X <- attr(.x, "fbm") # nolint
  # rows (individuals) that we want to use
  rows_to_keep <- vctrs::vec_data(.x)

  if (sex_chromosomes) {
    locus_types <- non_autosomal_locus_types(.x)
    if (!is.null(locus_types)) {
      plan <- .sex_class_plan(.x, locus_types, tbl = tbl)
      res <- gt_ind_missingness_classes_cpp(
        BM = X,
        rowInd = rows_to_keep,
        colInd = attr(.x, "loci")$big_index,
        locusClass = plan$locus_class,
        indivMode = plan$indiv_mode,
        ncores = n_cores,
        block_size = block_size
      )
      if (as_counts) {
        return(res[1L, ])
      }
      return(res[1L, ] / res[2L, ])
    }
  }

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

check_sex_chromosomes_arg <- function(sex_chromosomes) {
  if (!is.logical(sex_chromosomes) || length(sex_chromosomes) != 1L ||
        is.na(sex_chromosomes)) {
    stop("'sex_chromosomes' should be TRUE or FALSE", call. = FALSE)
  }
  invisible(TRUE)
}
