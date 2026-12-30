#' Test Hardy-Weinberg equilibrium at each locus
#'
#' Return the p-value from an exact test of Hardy-Weinberg equilibrium (HWE).
#'
#' On autosomes and pseudo-autosomal regions (PAR), this computes the diploid
#' exact test of Wigginton et al. (2005), with the mid-p adjustment of
#' Graffelman & Moreno (2013) when `mid_p = TRUE`.
#'
#' On sex chromosomes (X in XY systems, Z in ZW systems; see
#' [gt_chromosome_types()]), this computes the exact test of Graffelman & Weir
#' (2016), combining diploid genotype counts from homogametic individuals
#' (females on X, males on Z) with haploid allele counts from heterogametic
#' individuals (males on X, females on Z, treating any heterozygous haploid
#' call as missing). Individuals with unknown `sex` are excluded on X/Z (with
#' a message), and groups without homogametic genotypes (which have no
#' heterozygotes to test) return `NA`. On haploid
#' non-recombining chromosomes (Y, W and MT), HWE is not defined and `NA` is
#' returned. The X-chromosome test is equivalent to PLINK 2's `.hardy.x` test
#' (except that PLINK 2 gives a p-value of 1, or a mid-p value of 0.5, to loci
#' without homogametic genotypes).
#'
#' @references Wigginton JE, Cutler DJ, Abecasis GR (2005) A note on exact
#'   tests of Hardy-Weinberg equilibrium. American Journal of Human Genetics
#'   76:887-893. \doi{10.1086/429864}
#'
#'   Graffelman J, Moreno V (2013) The mid p-value in exact tests for
#'   Hardy-Weinberg equilibrium. Statistical Applications in Genetics and
#'   Molecular Biology 12:433-448. \doi{10.1515/sagmb-2012-0039}
#'
#'   Graffelman J, Weir BS (2016) Testing for Hardy-Weinberg equilibrium at
#'   biallelic genetic markers on the X chromosome. Heredity 116:558-568.
#'   \doi{10.1038/hdy.2016.20}
#'
#' @param .x a vector of class `vctrs_bigSNP` (usually the `genotypes` column of
#'   a [`gen_tibble`] object), or a [`gen_tibble`].
#' @param .col the column to be used when a tibble (or grouped tibble is passed
#' directly to the function). This defaults to "genotypes" and can only take
#' that value. There is no need for the user to set it, but it is included to
#' resolve certain tidyselect operations.
#' @param n_cores number of cores to be used, it defaults to
#'   [tidypopgen_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param block_size maximum number of loci read at once.
#' @param mid_p boolean on whether the mid-p value should be computed. Default
#'   is TRUE, as in PLINK.
#' @param type type of object to return, if using grouped method. One of "tidy",
#'   "list", or "matrix". Default is "tidy".
#'   Data can be grouped by more than one variable: groups are then labelled
#'   by the values of the grouping variables pasted with "." (e.g. `pop1.F`),
#'   and the "tidy" output has one column per grouping variable rather than a
#'   single `group` column. The `group` column, or the columns of the
#'   grouping variables, keep the type of the grouping variables (e.g. a
#'   factor keeps its levels), so that groups stay in their order when the
#'   output is sorted or plotted.
#' @param ... not used.
#' @returns a vector of probabilities from HWE exact test, one per locus. For
#'   a grouped [`gen_tibble`], empty groups (e.g. from
#'   `group_by(.drop = FALSE)`) are NA.
#' @author the C++ algorithm was written by Christopher Chang for PLINK 1.90,
#'   based on original code by Jan Wigginton (the code was released under GPL3).
#' @rdname loci_hwe
#' @export
#' @examples
#' \dontshow{
#' data.table::setDTthreads(2)
#' RhpcBLASctl::blas_set_num_threads(2)
#' RhpcBLASctl::omp_set_num_threads(2)
#' }
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # For HWE
#' example_gt %>% loci_hwe()
#'
#' # For loci_hwe per locus per population, use reframe
#' example_gt %>%
#'   group_by(population) %>%
#'   reframe(loci_hwe = loci_hwe(genotypes))
#'
loci_hwe <- function(.x, .col = "genotypes", ...) {
  UseMethod("loci_hwe", .x)
}


#' @export
#' @rdname loci_hwe
loci_hwe.tbl_df <- function(
  .x,
  .col = "genotypes",
  mid_p = TRUE,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(nrow(.x), 1),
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
    stop("loci_hwe only works with the genotypes column")
  }
  if (!inherits(.x$genotypes, "vctrs_bigSNP")) {
    # genotypes of another package: hand the column over to its method
    return(loci_hwe(
      .x$genotypes,
      mid_p = mid_p, n_cores = n_cores, block_size = block_size, ...
    ))
  }
  loci_hwe_vec(
    .x$genotypes,
    mid_p = mid_p, n_cores = n_cores,
    block_size = block_size, tbl = .x, ...
  )
}


#' @export
#' @rdname loci_hwe
loci_hwe.vctrs_bigSNP <- function(
  .x,
  .col = "genotypes",
  mid_p = TRUE,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(length(.x), 1),
  ...
) {
  loci_hwe_vec(
    .x,
    mid_p = mid_p, n_cores = n_cores,
    block_size = block_size, tbl = NULL, ...
  )
}

loci_hwe_vec <- function(
  .x,
  mid_p = TRUE,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(length(.x), 1),
  tbl = NULL,
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()
  stopifnot_diploid(.x)
  # rows (individuals) that we want to use
  rows_to_keep <- vctrs::vec_data(.x)
  # as long as we have more than one individual
  if (length(rows_to_keep) > 1) {
    locus_types <- non_autosomal_locus_types(.x)
    if (is.null(locus_types)) {
      # purely autosomal/PAR fast path: zero extra allocations or sex lookups
      hwe_p <- gt_grouped_hwe(
        BM = attr(.x, "fbm"),
        rowInd = rows_to_keep,
        colInd = attr(.x, "loci")$big_index,
        groupIds = rep(0L, length(rows_to_keep)),
        ngroups = 1,
        midp = mid_p,
        ncores = n_cores,
        block_size = block_size
      )
    } else {
      plan <- .sex_class_plan(.x, locus_types, tbl = tbl)
      hwe_p <- gt_grouped_hwe_classes_cpp(
        BM = attr(.x, "fbm"),
        rowInd = rows_to_keep,
        colInd = attr(.x, "loci")$big_index,
        groupIds = rep(0L, length(rows_to_keep)),
        ngroups = 1,
        locusClass = plan$locus_class,
        indivMode = plan$indiv_mode,
        midp = mid_p,
        ncores = n_cores,
        block_size = block_size
      )
    }
    # drop the dimensions of the one column matrix (without copying it)
    dim(hwe_p) <- NULL
  } else if (length(rows_to_keep) == 0) {
    # no individuals (e.g. an empty group in group_map()), so no genotypes to
    # test, as for empty groups in the grouped method
    hwe_p <- rep(NA_real_, length(attr(.x, "loci")$big_index))
  } else {
    # if we have a single individual
    stop("Not implemented for a single individual")
  }
  hwe_p
}


#' @export
#' @rdname loci_hwe
loci_hwe.grouped_gen_tbl <- function(
  .x,
  .col = "genotypes",
  mid_p = TRUE,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(nrow(.x), 1), # nolint
  type = c("tidy", "list", "matrix"),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  stopifnot_diploid(.x)

  .col <- rlang::enquo(.col) %>%
    rlang::quo_get_expr() %>%
    rlang::as_string()
  # confirm that .col is "genotypes"
  if (.col != "genotypes") {
    stop("loci_hwe only works with the genotypes column")
  }

  rlang::check_dots_empty()
  type <- match.arg(type)
  # count genotypes and test HWE at each locus for each group (the cpp code
  # reads the FBM directly, in blocks of block_size loci, and fills a single
  # matrix; openMP is used for parallelisation). For the tidy output, the
  # kernel returns the p-values in the order of its rows (by_locus, see
  # format_grouped_output())
  by_locus <- type == "tidy"
  locus_types <- non_autosomal_locus_types(.x$genotypes)
  if (is.null(locus_types)) {
    # purely autosomal/PAR fast path: zero extra allocations or sex lookups
    hwe_mat <- gt_grouped_hwe( # nolint
      BM = .gt_get_fbm(.x),
      rowInd = .gt_fbm_rows(.x),
      colInd = .gt_fbm_cols(.x),
      groupIds = dplyr::group_indices(.x) - 1L,
      ngroups = dplyr::n_groups(.x),
      midp = mid_p,
      ncores = n_cores,
      block_size = block_size,
      by_locus = by_locus
    )
  } else {
    plan <- .sex_class_plan(.x$genotypes, locus_types, tbl = .x)
    hwe_mat <- gt_grouped_hwe_classes_cpp(
      BM = .gt_get_fbm(.x),
      rowInd = .gt_fbm_rows(.x),
      colInd = .gt_fbm_cols(.x),
      groupIds = dplyr::group_indices(.x) - 1L,
      ngroups = dplyr::n_groups(.x),
      locusClass = plan$locus_class,
      indivMode = plan$indiv_mode,
      midp = mid_p,
      ncores = n_cores,
      block_size = block_size,
      by_locus = by_locus
    )
  }

  groups <- .group_info(.x)
  # empty groups have no genotypes to test, so they are NA (rather than the
  # p-value of a test on zero counts)
  if (any(groups$sizes == 0)) {
    if (by_locus) {
      # the groups of each locus are next to each other, so the logical
      # index of the empty groups is repeated over the loci
      hwe_mat[rep_len(groups$sizes == 0, length(hwe_mat))] <- NA_real_
    } else {
      hwe_mat[, groups$sizes == 0] <- NA_real_
    }
  }
  hwe_mat <- format_grouped_output(
    out_mat = hwe_mat,
    group_ids = groups$labels,
    loci_names = loci_names(.x),
    type = type,
    group_keys = groups$keys,
    by_locus = by_locus
  )
  return(hwe_mat)
}

# a grouped data frame that has lost the class of its tibble (e.g. a grouped
# gen_tibble returned by summarise()): restore the class and dispatch again
#' @export
#' @noRd
loci_hwe.grouped_df <- function(.x, ...) {
  loci_hwe(restore_genotypes_tbl(.x, "loci_hwe"), ...)
}
