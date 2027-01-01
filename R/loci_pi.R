#' Estimate nucleotide diversity (pi) at each locus
#'
#' Estimate nucleotide diversity (\eqn{\pi}) at each locus, accounting for
#' missing values.
#'
#' Nucleotide diversity is estimated as
#'
#' \deqn{
#' \pi = \frac{c_0 c_1}{n(n - 1)/2},
#' }
#'
#' where:
#' \itemize{
#'   \item \eqn{c_0} is the number of observed copies of allele 0,
#'   \item \eqn{c_1} is the number of observed copies of allele 1,
#'   \item \eqn{n = c_0 + c_1} is the total number of non-missing allele
#'     copies at the locus.
#' }
#'
#' Missing values
#' are accommodated by computing \eqn{n}, \eqn{c_0}, and \eqn{c_1} using only
#' non-missing genotype data. For polyploid data, each individual contributes
#' a number of allele copies equal to its ploidy.
#'
#' This corresponds to the unbiased gene diversity estimator of
#' Nei and Roychoudhury (1974) and is applicable to diploid, polyploid
#' mixed-ploidy, and pseudohaploid `gen_tibble` objects alike.
#'
#' On sex chromosomes (X, Y, Z, W) and the mitochondrial genome (MT; see
#' [gt_chromosome_types()]), allele counts use sex-specific / haploid ploidy:
#' homogametic individuals contribute their full ploidy on X/Z and are excluded
#' on Y/W, heterogametic individuals contribute one allele on X/Z and Y/W
#' (with heterozygous haploid calls treated as missing), and all individuals
#' contribute one allele on MT. Individuals with unknown `sex` are excluded on
#' X, Y, Z and W (with a message).
#'
#' Pi is computed from the allele counts however small the sample, so it is
#' defined whenever there are at least two valid allele copies at a locus
#' (\eqn{n \ge 2}), and `NA` otherwise (e.g. at a locus where the only
#' valid genotype is that of a single haploid or pseudohaploid individual,
#' or where all genotypes are missing). A single diploid individual thus has
#' a pi of 1 at loci where it is heterozygous and 0 where it is homozygous,
#' whether it is alone in an ungrouped [`gen_tibble`] or forms a group of
#' its own in a grouped one.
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
#' @returns a vector of frequencies, one per locus
#' @rdname loci_pi
#' @export
#' @examplesIf all(rlang::is_installed(c("RhpcBLASctl", "data.table")))
#' \dontshow{
#' data.table::setDTthreads(2)
#' RhpcBLASctl::blas_set_num_threads(2)
#' RhpcBLASctl::omp_set_num_threads(2)
#' }
#' example_gt <- load_example_gt("grouped_gen_tbl")
#'
#' # For pi
#' example_gt %>% loci_pi()
#'
#' # For pi per locus per population
#' example_gt %>%
#'   group_by(population) %>%
#'   loci_pi()
#' # alternatively, return a list of populations with their pi
#' example_gt %>%
#'   group_by(population) %>%
#'   loci_pi(type = "list")
#' # or a matrix with populations in columns and loci in rows
#' example_gt %>%
#'   group_by(population) %>%
#'   loci_pi(type = "matrix")
#' # or within reframe (not recommended, as it much less efficient
#' # than using it directly as shown above)
#' example_gt %>%
#'   group_by(population) %>%
#'   reframe(pi = loci_pi(genotypes))
loci_pi <- function(.x, .col = "genotypes", n_cores, block_size, type, ...) {
  UseMethod("loci_pi", .x)
}

#' @export
#' @rdname loci_pi
loci_pi.tbl_df <- function(
  .x,
  .col = "genotypes",
  # multicore is used by openMP within the
  # freq cpp function
  n_cores = tidypopgen_cores(),
  # the bigapply that splits in blocks is not
  # multithreaded, as we use the multiple threads
  # for openMP
  block_size = bigstatsr::block_size(nrow(.x), 1),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # TODO this is a hack to deal with the class being dropped when going
  # through group_map
  stopifnot_has_genotypes(.x)
  .col <- rlang::enquo(.col) %>%
    rlang::quo_get_expr() %>%
    rlang::as_string()
  # confirm that .col is "genotypes"
  if (.col != "genotypes") {
    stop("loci_pi only works with the genotypes column")
  }
  if (!inherits(.x$genotypes, "vctrs_bigSNP")) {
    # genotypes of another package: hand the column over to its method
    return(loci_pi(.x$genotypes,
      n_cores = n_cores, block_size = block_size, ...
    ))
  }
  loci_pi_vec(
    .x$genotypes,
    n_cores = n_cores, block_size = block_size, tbl = .x, ...
  )
}


#' @export
#' @rdname loci_pi
loci_pi.vctrs_bigSNP <- function(
  .x,
  .col = "genotypes",
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(length(.x), 1),
  ...
) {
  loci_pi_vec(
    .x,
    n_cores = n_cores, block_size = block_size, tbl = NULL, ...
  )
}

loci_pi_vec <- function(
  .x,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(length(.x), 1),
  tbl = NULL,
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()

  # get the FBM
  geno_fbm <- attr(.x, "fbm")
  # rows (individuals) that we want to use
  rows_to_keep <- vctrs::vec_data(.x)
  # no individuals (e.g. an empty group in group_map()): no valid alleles,
  # so pi is NA at every locus (returned before block_size, which is not
  # defined for no individuals, is evaluated)
  if (length(rows_to_keep) == 0) {
    return(rep(NA_real_, length(attr(.x, "loci")$big_index)))
  }
  locus_types <- non_autosomal_locus_types(.x)
  if (is.null(locus_types)) {
    # purely autosomal/PAR fast path: zero extra allocations or sex lookups
    pi <- gt_grouped_pi(
      BM = geno_fbm,
      rowInd = rows_to_keep,
      colInd = attr(.x, "loci")$big_index,
      groupIds = integer(length(rows_to_keep)),
      ngroups = 1L,
      ploidy = indiv_ploidy(.x),
      is_pseudohaploid = is_pseudohaploid(.x),
      ncores = n_cores,
      block_size = block_size
    )
  } else {
    plan <- .sex_class_plan(.x, locus_types, tbl = tbl)
    pi <- gt_grouped_pi_classes_cpp(
      BM = geno_fbm,
      rowInd = rows_to_keep,
      colInd = attr(.x, "loci")$big_index,
      groupIds = integer(length(rows_to_keep)),
      ngroups = 1L,
      locusClass = plan$locus_class,
      indivMode = plan$indiv_mode,
      ncores = n_cores,
      block_size = block_size
    )
  }
  # a vector rather than a one-column matrix (in place: pi is not shared)
  dim(pi) <- NULL
  pi
}

#' @export
#' @rdname loci_pi
loci_pi.grouped_gen_tbl <- function(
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
    stop("loci_pi only works with the genotypes column")
  }
  rlang::check_dots_empty()
  type <- match.arg(type)

  geno_fbm <- .gt_get_fbm(.x)
  # rows (individuals) that we want to use
  rows_to_keep <- .gt_fbm_rows(.x)

  # The cpp code reads the FBM directly, in blocks of block_size loci, and
  # fills a single matrix (rather than binding the matrices from each
  # block); openMP uses multiple cores in the cpp code. It computes pi from
  # the allele counts of each group, also for groups of a single individual
  # (NA at loci with fewer than two valid allele copies). Pseudohaploid
  # samples retain 0/2 dosage storage despite contributing one allele, which
  # the kernel accounts for (with is_pseudohaploid).
  # For the tidy output, the kernel returns pi in the order of its rows
  # (by_locus, see format_grouped_output())
  by_locus <- type == "tidy"
  locus_types <- non_autosomal_locus_types(.x$genotypes)
  if (is.null(locus_types)) {
    # purely autosomal/PAR fast path: zero extra allocations or sex lookups
    pi_mat <- gt_grouped_pi(
      BM = geno_fbm,
      rowInd = rows_to_keep,
      colInd = .gt_fbm_cols(.x),
      groupIds = dplyr::group_indices(.x) - 1L,
      ngroups = dplyr::n_groups(.x),
      ploidy = indiv_ploidy(.x),
      is_pseudohaploid = is_pseudohaploid(.x),
      ncores = n_cores,
      block_size = block_size,
      by_locus = by_locus
    )
  } else {
    plan <- .sex_class_plan(.x$genotypes, locus_types, tbl = .x)
    pi_mat <- gt_grouped_pi_classes_cpp(
      BM = geno_fbm,
      rowInd = rows_to_keep,
      colInd = .gt_fbm_cols(.x),
      groupIds = dplyr::group_indices(.x) - 1L,
      ngroups = dplyr::n_groups(.x),
      locusClass = plan$locus_class,
      indivMode = plan$indiv_mode,
      ncores = n_cores,
      block_size = block_size,
      by_locus = by_locus
    )
  }

  groups <- .group_info(.x)
  pi_mat <- format_grouped_output(
    out_mat = pi_mat,
    group_ids = groups$labels,
    loci_names = loci_names(.x),
    type = type,
    group_keys = groups$keys,
    by_locus = by_locus
  )
  return(pi_mat)
}

# a grouped data frame that has lost the class of its tibble (e.g. a grouped
# gen_tibble returned by summarise()): restore the class and dispatch again
#' @export
#' @noRd
loci_pi.grouped_df <- function(.x, ...) {
  loci_pi(restore_genotypes_tbl(.x, "loci_pi"), ...)
}
