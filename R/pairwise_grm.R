#' Compute the Genomic Relationship Matrix for a `gen_tibble` object
#'
#' This function computes the Genomic Relationship Matrix (GRM), with one of
#' two estimators.
#'
#' With `method = "WG17"` (the default), the GRM is estimated by computing the
#' pairwise kinship coefficients (coancestries) between all pairs of
#' individuals from a matrix of Allele Sharing following the approach of Weir
#' and Goudet 2017 based on beta estimators). The GRM is twice the coancestry
#' matrix (e.g. as estimated by `hierfstat::beta.dosage()` with `inb=FALSE`).
#' Every locus has the same weight, and relatedness is measured relative to
#' the average pair of individuals.
#'
#' With `method = "plink"`, the GRM is the variance-standardised relationship
#' matrix of PLINK 1.9 (`plink --make-rel`), the matrix whose eigenvectors are
#' the principal components of `plink --pca` and of [gt_pca()]:
#' \eqn{G_{ij} = \sum_l z_{il} z_{jl} / n_{ij}}, with standardised genotypes
#' \eqn{z_{il} = (g_{il} - 2p_l) / \sqrt{2p_l(1-p_l)}} (so that rare variants
#' count more), missing genotypes set to 0, and \eqn{n_{ij}} the number of
#' loci genotyped in both individuals. Pairs with no locus genotyped in both
#' are `NaN`. See [gt_pca()] for details.
#'
#' @param x a `gen_tibble` object.
#' @param allele_sharing_mat optional, the matrix of Allele Sharing returned by
#'   [pairwise_allele_sharing()] with `as_matrix=TRUE`. As a number of
#'   statistics can be derived from the Allele Sharing matrix, it is sometimes
#'   more efficient to pre-compute this matrix.
#' @param block_size `r lifecycle::badge("deprecated")` not used: the
#'   blocks of loci are chosen internally (for the allele sharing matrix, all
#'   the loci are compared in a single pass; with `method = "plink"`, blocks
#'   are chosen as in [gt_pca()]).
#' @param n_cores number of cores to be used for the computation of the
#'   allele sharing matrix, or of the relationship matrix with
#'   `method = "plink"` (when the BLAS also uses at most `n_cores` threads, see
#'   [gt_pca()]); it defaults to [tidypopgen_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param method the estimator: `"WG17"` (Weir and Goudet 2017, the default)
#'   or `"plink"` (PLINK 1.9's variance-standardised matrix).
#' @param engine with `method = "plink"`, the matrix products: `"auto"`,
#'   `"blas"` (double precision), `"blas_single"` or `"internal"` (single
#'   precision), as in [gt_pca()] (see its Speed section). The default is the
#'   option `tidypopgen.grm_engine` if it is set, and `"auto"` otherwise.
#' @returns a matrix of GR between all pairs of individuals
#' @export
#' @seealso [hierfstat::beta.dosage()], [gt_pca()]
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # Compute the GRM from the allele sharing matrix
#' example_gt %>% pairwise_grm()
#'
#' # To calculate using a precomputed allele sharing matrix, use:
#' allele_sharing <- example_gt %>% pairwise_allele_sharing(as_matrix = TRUE)
#' example_gt %>% pairwise_grm(allele_sharing_mat = allele_sharing)
#'
#' # The variance-standardised matrix of PLINK 1.9, as used by gt_pca()
#' example_gt %>% pairwise_grm(method = "plink")
pairwise_grm <- function(
  x,
  allele_sharing_mat = NULL,
  block_size = lifecycle::deprecated(),
  n_cores = tidypopgen_cores(),
  method = c("WG17", "plink"),
  engine = getOption("tidypopgen.grm_engine", "auto")
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # block_size is deprecated (the blocks of loci are chosen internally)
  if (lifecycle::is_present(block_size)) {
    lifecycle::deprecate_soft(
      "1.2.0", "pairwise_grm(block_size)",
      details = "The blocks of loci are chosen internally."
    )
  }
  method <- match.arg(method)
  engine <- match.arg(engine, grm_engines)
  if (method == "plink") {
    if (!is.null(allele_sharing_mat)) {
      stop("'allele_sharing_mat' is only used with method = 'WG17'")
    }
    # only the autosomal loci (and pseudo-autosomal regions) are used
    # (see gt_chromosome_types())
    x <- .gt_autosomes_only(x, loci_cols = "big_index")
    stopifnot_diploid(x)
    # the BLAS (dsyrk) uses at most n_cores threads (sgemm, one thread in each
    # of n_cores threads)
    local_blas_threads(n_cores)
    scaling <- pca_scaling(x, fun_scaling = NULL, n_cores = n_cores)
    grm <- grm_plink(x,
      center = scaling$center, scale = scaling$scale, n_cores = n_cores,
      block_size = grm_block_size(nrow(x)),
      engine = grm_engine(engine)
    )
    # the counts of missing genotypes and of pairs with no locus genotyped in
    # both (NaN in the matrix) are only used by gt_pca()
    attr(grm, "n_missing") <- NULL
    attr(grm, "n_empty") <- NULL
    dimnames(grm) <- list(x$id, x$id)
    # add a class to indicate this is a pairwise matrix
    if (!inherits(grm, "pairwise_matrix")) {
      class(grm) <- c("pairwise_matrix", class(grm))
    }
    return(grm)
  }
  if (is.null(allele_sharing_mat)) {
    # only the autosomal loci (and pseudo-autosomal regions) are used
    # (see gt_chromosome_types())
    x <- .gt_autosomes_only(x, loci_cols = "big_index")
    stopifnot_diploid(x)
    allele_sharing_mat <- pairwise_allele_sharing(
      x,
      as_matrix = TRUE,
      n_cores = n_cores
    )
  }
  mii <- diag(allele_sharing_mat)
  diag(allele_sharing_mat) <- NA
  mb <- mean(allele_sharing_mat, na.rm = TRUE)
  diag(allele_sharing_mat) <- mii
  # estimate the pairwise kinship (coancestries)
  coa <- (allele_sharing_mat - mb) / (1 - mb)
  # add a class to indicate this is a pairwise matrix
  if (!inherits(coa, "pairwise_matrix")) {
    class(coa) <- c("pairwise_matrix", class(coa))
  }
  return(coa * 2)
}
