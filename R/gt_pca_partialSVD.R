#' PCA for `gen_tibble` objects by partial SVD
#'
#' @description
#' `r lifecycle::badge("deprecated")`
#'
#' This function is deprecated: use [gt_pca()], whose default method gives the
#' same results on complete or imputed genotypes (it uses imputed genotypes
#' only if the `gen_tibble` is set to use them, see [gt_set_imputed()]), is
#' faster, and handles missing genotypes as PLINK does.
#'
#' This function performs Principal Component Analysis on a `gen_tibble`, by
#' partial SVD through the eigen decomposition of the covariance. It works well
#' if the number of individuals is much smaller than the number of loci;
#' otherwise, [gt_pca_randomSVD()] is a better option. This function is a
#' wrapper for [bigstatsr::big_SVD()].
#'
#' With up to a few thousand individuals, this is usually much faster than
#' [gt_pca_randomSVD()] (on 1,043 individuals and 643,733 loci, about 31 s
#' on one core against about 175 s). The covariance between individuals is
#' kept in memory, which takes 8 bytes per pair of individuals (about 0.2 GB
#' for 5,000 individuals, and 3.2 GB for 20,000); with many more
#' individuals, [gt_pca_randomSVD()] uses much less memory.
#'
#' The genotypes are read in blocks of loci, decoded as doubles, of about
#' 1 GB (set by `options(bigstatsr.block.sizeGB)`). A smaller size reduces the
#' memory used, at the cost of some speed: on the same data, blocks of
#' 0.25 GB (`options(bigstatsr.block.sizeGB = 0.25)`) reduced the peak memory
#' from about 2.0 to 0.6 GB, and took about 25% longer.
#'
#' @param x a `gen_tbl` object
#' @param k Number of singular vectors/values to compute. Default is `10`.
#'   **This algorithm should be used to compute a few singular vectors/values.**
#' @param fun_scaling Usually this  can be left unset, as it defaults to
#'   [bigsnpr::snp_scaleBinom()], which is the appropriate function for
#'   biallelic SNPs. Alternatively it is possible to use  custom function (see
#'   [bigsnpr::snp_autoSVD()] for details.
#' @param total_var a boolean indicating whether to compute the total variance
#'   of the matrix. Default is `TRUE`. Using `FALSE` will speed up computation,
#'   but the total variance will not be stored in the output (and thus it will
#'   not be possible to assign a proportion of variance explained to the
#'   components).
#' @returns a `gt_pca` object, which is a subclass of `bigSVD`; this is an S3
#'   list with elements: A named list (an S3 class "big_SVD") of
#' - `d`, the eigenvalues (singular values, i.e. as variances),
#' - `u`, the scores for each sample on each component (the left singular
#'    vectors)
#' - `v`, the loadings (the right singular vectors)
#' - `center`, the centering vector,
#' - `scale`, the scaling vector,
#' - `method`, a string defining the method (in this case 'partialSVD'),
#' - `call`, the call that generated the object.
#' - `square_frobenius`, used to compute the proportion of variance explained
#'    by the components (optional)
#'
#' @note Rather than accessing these elements directly, it is better to use
#' `tidy` and `augment`. See [`gt_pca_tidiers`].
#'
#' @note Monomorphic markers must be removed before PCA is computed. The error
#' message 'Error: some variables have zero scaling; remove them before
#' attempting to scale.' indicates that monomorphic markers are present.
#' @export
#' @seealso [bigstatsr::big_SVD()] which this function wraps.
#' @examples
#' # Create a gen_tibble of lobster genotypes
#' bed_file <-
#'   system.file("extdata", "lobster", "lobster.bed", package = "tidypopgen")
#' lobsters <- gen_tibble(bed_file,
#'   backingfile = tempfile("lobsters"),
#'   quiet = TRUE
#' )
#'
#' # Remove monomorphic loci and impute
#' lobsters <- lobsters %>% select_loci_if(loci_maf(genotypes) > 0)
#' lobsters <- gt_impute_simple(lobsters, method = "mode")
#'
#' # Create PCA object, including total variance
#' gt_pca_partialSVD(lobsters,
#'   k = 10,
#'   total_var = TRUE
#' )
#' # Change number of components and exclude total variance
#' gt_pca_partialSVD(lobsters,
#'   k = 5,
#'   total_var = FALSE
#' )
#' @family gt_pca_functions
# nolint start
gt_pca_partialSVD <- function(
  # nolint end
  x,
  k = 10,
  fun_scaling = bigsnpr::snp_scaleBinom(),
  total_var = TRUE
) {
  stopifnot_gen_tibble(x)
  # only the autosomal loci (and pseudo-autosomal regions) are used
  # (see gt_chromosome_types())
  x <- .gt_autosomes_only(x)
  # the default scaling is that of diploid (or pseudohaploid) data; data of
  # higher ploidy need their own scaling
  if (missing(fun_scaling)) {
    stopifnot_dip_pseudo(x)
    stopifnot_diploid_code256(x)
  }
  lifecycle::deprecate_soft("1.1.0", "gt_pca_partialSVD()", "gt_pca()")
  # a scaling given by the user (see scaling_lookup())
  custom_scaling <- !missing(fun_scaling)
  if (gt_has_imputed(x) && gt_uses_imputed(x) == FALSE) {
    gt_set_imputed(x, set = TRUE)
    on.exit(gt_set_imputed(x, set = FALSE), add = TRUE)
  }
  if (!custom_scaling && is_pseudohaploid(x)) {
    fun_scaling <- pseudohaploid_scaling(x, n_cores = 1L)
    custom_scaling <- TRUE
  }
  # the SVD needs complete genotypes: bigstatsr's check samples the whole
  # backing matrix (including individuals and loci that x does not use), so
  # turn it off; the scaling, computed once for all the loci, checks the
  # genotypes of x exactly (see scaling_lookup())
  local_no_bigstatsr_checks()
  fun_scaling <- scaling_lookup(x, fun_scaling,
    what = "gt_pca_partialSVD()",
    custom_scaling = custom_scaling
  )
  X <- attr(x$genotypes, "fbm") # convenient pointer #nolint
  x_ind_col <- show_loci(x)$big_index
  x_ind_row <- vctrs::vec_data(x$genotypes)

  # big_SVD() leaks a temporary FBM (an n x n crossproduct): keep it in a
  # private directory, deleted on exit (see with_private_fbm_dir())
  this_svd <- with_private_fbm_dir(bigstatsr::big_SVD(
    X, # nolint
    k = k,
    ind.row = x_ind_row,
    ind.col = x_ind_col,
    fun.scaling = fun_scaling,
    block.size = bigstatsr::block_size(nrow(X))
  )) # TODO check that this is correct and expose it, maybe create convenience
  # function to get the values
  # add names to the scores (to match them to data later)
  row.names(this_svd$u) <- x$id
  this_svd$v <- matrix_int_names(this_svd$v)
  row_names(this_svd$v) <- loci_names(x)
  this_svd$method <- "partialSVD"
  this_svd$call <- match.call()
  this_svd$loci <- show_loci(x)
  class(this_svd) <- c("gt_pca", class(this_svd))
  if (total_var) {
    this_svd$square_frobenius <- square_frobenius(
      X,
      x_ind_row,
      x_ind_col,
      center = this_svd$center,
      scale = this_svd$scale
    )
  }
  # the genotypes were complete (or imputed, if x has imputed genotypes)
  pca_set_genotypes(this_svd, imputed = gt_has_imputed(x), missing = FALSE)
}
