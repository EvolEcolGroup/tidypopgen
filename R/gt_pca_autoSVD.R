#' PCA controlling for LD for `gen_tibble` objects
#'
#' This function performs Principal Component Analysis on a `gen_tibble`, using
#' a fast truncated SVD with initial pruning and then iterative removal of
#' long-range LD regions. This function is a wrapper for
#' [bigsnpr::snp_autoSVD()]
#'
#' The genotypes must be complete or imputed (see [gt_impute_simple()];
#' imputed genotypes are used automatically). Missing genotypes give an
#' error (with a custom `fun_scaling` that does not depend on the
#' genotypes, they are only looked for in a sample of them, as in
#' `bigsnpr`).
#'
#' Using gt_pca_autoSVD requires a reasonably large dataset, as the function
#' iteratively removes regions of long range LD. If you encounter: 'Error in
#' rollmean(): Parameter 'size' is too large.', `roll_size` exceeds the number
#' of variants on at least one of your chromosomes. Try reducing 'roll_size' to
#' avoid this error.
#'
#' @note rather than accessing these elements directly, it is better to use
#' `tidy` and `augment`. See [`gt_pca_tidiers`].
#'
#' @note Monomorphic markers must be removed before PCA is computed. The error
#' message 'Error: some variables have zero scaling; remove them before
#' attempting to scale.' indicates that monomorphic markers are present.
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
#' @param roll_size Radius of rolling windows to smooth log-p-values. Default is
#'   `50`.
#' @param int_min_size Minimum number of consecutive outlier SNPs in order to be
#'   reported as long-range LD region. Default is `20`.
#' @param verbose Output some information on the iterations? Default is `TRUE`.
#' @param thr_r2 Threshold over the squared correlation between two SNPs.
#'   Default is `0.2`. Use `NA` if you want to skip the clumping step. size
#' @param use_positions a boolean on whether the position is used to define
#'   `size`, or whether the size should be in number of SNPs. Default is TRUE
#' @param size For one SNP, window size around this SNP to compute correlations.
#'   Default is 100 / thr_r2 for clumping (0.2 -> 500; 0.1 -> 1000; 0.5 -> 200).
#'   If not providing infos.pos (NULL, the default), this is a window in number
#'   of SNPs, otherwise it is a window in kb (genetic distance). I recommend
#'   that you provide the positions if available.
#' @param alpha_tukey Default is `0.05`. The type-I error rate in outlier
#'   detection (that is further corrected for multiple testing).
#' @param min_mac Minimum minor allele count (MAC) for variants to be included.
#'   Default is `10`.
#' @param max_iter Maximum number of iterations of outlier detection. Default is
#'   `5`.
#' @param n_cores Number of cores used, it defaults to [tidypopgen_cores()].
#'   As the randomised SVD of
#'   [bigsnpr::snp_autoSVD()] runs one more process than its number of cores
#'   (to coordinate the others), it is given `n_cores - 1` cores (or one,
#'   with fewer than 3 cores), so that at most `n_cores` are used; its
#'   clumping also runs on these cores.
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @returns a `gt_pca` object, which is a subclass of `bigSVD`; this is an S3
#'   list with elements: A named list (an S3 class "big_SVD") of
#' - `d`, the eigenvalues (singular values, i.e. as variances),
#' - `u`, the scores for each sample on each component
#'   (the left singular vectors)
#' - `v`, the loadings (the right singular vectors)
#' - `center`, the centering vector,
#' - `scale`, the scaling vector,
#' - `method`, a string defining the method (in this case 'autoSVD'),
#' - `call`, the call that generated the object.
#' - `loci`, the loci used after long range LD removal.
#'
#' and the attributes `imputed` and `missing` (see [gt_pca()]).
#' @seealso [bigsnpr::snp_autoSVD()]  which this function wraps.
#' @export
#' @examplesIf all(rlang::is_installed(c("RhpcBLASctl", "data.table")))
#' \dontshow{
#' data.table::setDTthreads(2)
#' RhpcBLASctl::blas_set_num_threads(2)
#' RhpcBLASctl::omp_set_num_threads(2)
#' }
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
#' show_loci(lobsters)$chromosome <- "1"
#'
#' # Create PCA object, including total variance
#' gt_pca_autoSVD(lobsters,
#'   k = 10,
#'   roll_size = 20,
#'   total_var = TRUE
#' )
#' # Change number of components and exclude total variance
#' gt_pca_autoSVD(lobsters,
#'   k = 5,
#'   roll_size = 20,
#'   total_var = FALSE
#' )
#' @family gt_pca_functions
# nolint start
gt_pca_autoSVD <- function(
  # nolint end
  x,
  k = 10,
  fun_scaling = bigsnpr::snp_scaleBinom(),
  thr_r2 = 0.2,
  use_positions = TRUE,
  size = 100 / thr_r2,
  roll_size = 50,
  int_min_size = 20,
  alpha_tukey = 0.05,
  min_mac = 10,
  max_iter = 5,
  n_cores = tidypopgen_cores(),
  verbose = TRUE,
  total_var = TRUE
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  stopifnot_gen_tibble(x)
  # only the autosomal loci (and pseudo-autosomal regions) are used
  # (see gt_chromosome_types())
  x <- .gt_autosomes_only(x)
  stopifnot_dip_pseudo(x)
  stopifnot_diploid_code256(x)
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) ||
        k != round(k) || k < 1L) {
    stop("'k' must be a positive integer")
  }
  k <- as.integer(k)
  if (k < 2L && max_iter >= 1) {
    stop("gt_pca_autoSVD() requires 'k' >= 2 (or 'max_iter = 0')")
  }
  if (anyNA(show_loci(x)$chromosome)) {
    stop("gt_pca_autoSVD() does not support missing values in chromosome")
  }
  # a scaling given by the user (see scaling_lookup())
  custom_scaling <- !missing(fun_scaling)
  if (gt_has_imputed(x) && gt_uses_imputed(x) == FALSE) {
    gt_set_imputed(x, set = TRUE)
    on.exit(gt_set_imputed(x, set = FALSE), add = TRUE)
  }
  if (!custom_scaling && is_pseudohaploid(x)) {
    fun_scaling <- pseudohaploid_scaling(x, n_cores)
    custom_scaling <- TRUE
  }
  if (n_cores > 1) {
    # Remove checking for two levels of parallelism
    .old_opt <- getOption("bigstatsr.check.parallel.blas", TRUE)
    options(bigstatsr.check.parallel.blas = FALSE)
    on.exit(options(bigstatsr.check.parallel.blas = .old_opt), add = TRUE)
  }
  # the SVD needs complete genotypes: bigsnpr's check samples the whole
  # backing matrix (including individuals and loci that x does not use), so
  # turn it off; the scaling, computed once for all the loci, checks the
  # genotypes of x (see scaling_lookup()); snp_autoSVD() removes
  # loci with too few copies of the minor allele (min_mac) before scaling,
  # so loci with a zero scale are left to it
  # (keeping bigstatsr's check of n_cores)
  local_no_bigstatsr_checks(n_cores = n_cores)
  fun_scaling <- scaling_lookup(x, fun_scaling,
    what = "gt_pca_autoSVD()", check_zero = FALSE, n_cores = n_cores,
    custom_scaling = custom_scaling
  )

  X <- attr(x$genotypes, "fbm") # convenient pointer #nolint
  x_ind_col <- show_loci(x)$big_index
  x_ind_row <- vctrs::vec_data(x$genotypes)
  # we need to create a chromosome vector that is as long as
  # the complete bigsnp object
  infos_chr <- rep(1L, ncol(X))

  chr_int <- cast_chromosome_to_int(show_loci(x)$chromosome)
  if (anyNA(chr_int)) {
    stop("gt_pca_autoSVD() could not convert all chromosomes to integers")
  }
  infos_chr[.gt_fbm_cols(x)] <- chr_int
  # chromosomes have to be positive numbers: shift the codes so that the
  # smallest one is 1
  if (min(infos_chr) < 1L) {
    infos_chr <- infos_chr - min(infos_chr) + 1L
  }
  infos_pos <- NULL
  if (use_positions) {
    is_loci_table_ordered(x, error_on_false = TRUE)
    infos_pos <- rep(0, ncol(X))
    infos_pos[.gt_fbm_cols(x)] <- show_loci(x)$position
  }
  # TODO
  # Do we want to use the code from loci_clump to create chromosomes and
  # positions (it is a bit neater)

  tryCatch(
    expr = {
      # snp_autoSVD() leaks a temporary FBM per chromosome (in its clumping
      # step): keep them in a private directory, deleted on exit, so that
      # their names cannot clash with other .bk files (see
      # with_private_fbm_dir())
      this_svd <- with_private_fbm_dir(bigsnpr::snp_autoSVD(
        X, # nolint
        infos.chr = infos_chr,
        infos.pos = infos_pos,
        ind.row = .gt_fbm_rows(x),
        ind.col = .gt_fbm_cols(x),
        # (which also turns off bigstatsr's checks in the workers)
        fun.scaling = fun_scaling,
        thr.r2 = thr_r2,
        size = size,
        k = k,
        roll.size = roll_size,
        int.min.size = int_min_size,
        alpha.tukey = alpha_tukey,
        min.mac = min_mac,
        max.iter = max_iter,
        # its randomised SVD runs 1 + ncores processes: use at most n_cores
        # cores (see svd_n_cores())
        ncores = svd_n_cores(n_cores),
        verbose = verbose
      ))
    },
    error = function(e) {
      if (grepl("Parameter 'size' is too large.",
        e$message,
        fixed = TRUE
      )) {
        stop(
          "'Error in rollmean(): Parameter 'size' is too large.'
          roll_size exceeds the number of variants on at least one of your
          chromosomes. Try reducing 'roll_size' to avoid this error. "
        )
      } else {
        stop(e)
      }
    }
  )

  # add names to the scores (to match them to data later)
  row.names(this_svd$u) <- x$id
  this_svd$method <- "autoSVD"
  this_svd$call <- match.call()
  # subset the loci table to have only the snps of interest, in the order of
  # the columns used for the svd (which is not necessarily the order of the
  # loci table), so that it matches the loadings, center and scale
  ind_col_svd <- attr(this_svd, "subset")
  this_svd$loci <-
    show_loci(x)[match(ind_col_svd, x_ind_col), ]
  # add loci names to the loadings (as integers if the names are integers)
  this_svd$v <- matrix_int_names(this_svd$v, row_names = this_svd$loci$name)
  class(this_svd) <- c("gt_pca", class(this_svd))
  if (total_var) {
    this_svd$square_frobenius <- square_frobenius(
      X, # nolint
      x_ind_row,
      ind_col_svd,
      center = this_svd$center,
      scale = this_svd$scale
    )
  }
  # the genotypes were complete (or imputed, if x has imputed genotypes)
  pca_set_genotypes(this_svd, imputed = gt_has_imputed(x), missing = FALSE)
}
