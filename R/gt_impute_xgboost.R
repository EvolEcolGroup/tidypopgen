#' Imputation based XGBoost
#'
#' This function provides a simple imputation algorithm for `gen_tibble`
#' objects based on local XGBoost models.
#'
#' This function is a wrapper around [bigsnpr::snp_fastImpute()]. The error
#' rates from the xgboost, if appended, can be retrieved with
#' `attr(x$genotypes, "imputed_errors")` where `x` is the `gen_tibble`.
#'
#' @param x a [gen_tibble] with missing data
#' @param alpha Type-I error for testing correlations. Default is `1e-4`.
#' @param size Number of neighbour SNPs to be possibly included in the model
#'   imputing this particular SNP. Default is `200`.
#' @param p_train Proportion of non missing genotypes that are used for training
#'   the imputation model while the rest is used to assess the accuracy of
#'   this imputation model. Default is `0.8`.
#' @param n_cor Number of rows that are used to estimate correlations.
#'   Default uses them all.
#' @param seed An integer, for reproducibility. Default doesn't use seeds.
#' @param n_cores the number of cores to be used.
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param append_error boolean, should the xgboost error estimates be appended
#' as an attribute to the genotype column of
#' the gen_tibble. If TRUE (the default), a matrix of two rows (the number
#' of missing values, and the error estimate) and as many columns as the number
#' of loci will be appended to the gen_tibble.
#' attr(missing_gt$genotypes, "imputed_errors")
#' @returns a [gen_tibble] with imputed genotypes
#' @export
#' @seealso [bigsnpr::snp_fastImpute()] which this function wraps.
#' @examplesIf rlang::is_installed(c("xgboost", "RhpcBLASctl", "data.table"))
#' \dontshow{
#' data.table::setDTthreads(2)
#' RhpcBLASctl::blas_set_num_threads(2)
#' RhpcBLASctl::omp_set_num_threads(2)
#' }
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # Impute the gen_tibble
#' example_gt <- example_gt %>% gt_impute_xgboost()
#'
#' # And we can check it has been imputed
#' example_gt %>% gt_has_imputed()
gt_impute_xgboost <- function(
  x,
  alpha = 1e-4,
  size = 200,
  p_train = 0.8,
  n_cor = nrow(x),
  seed = NA,
  n_cores = tidypopgen_cores(),
  append_error = TRUE
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # xgboost (from version 3) runs parts of its work, such as its predictions,
  # on OpenMP's default number of threads (all the cores) rather than on the
  # threads that bigsnpr gives it: make that default n_cores during the call
  local_omp_threads(n_cores)
  if (n_cores > 1) {
    # Remove checking for two levels of parallelism
    .old_opt <- getOption("bigstatsr.check.parallel.blas", TRUE)
    options(bigstatsr.check.parallel.blas = FALSE)
    on.exit(options(bigstatsr.check.parallel.blas = .old_opt), add = TRUE)
  }

  if (nrow(x) != nrow(attr(x$genotypes, "fbm"))) {
    stop(
      "The number of individuals in the gen_tibble does not match the",
      " number of rows in the file backing matrix. Before imputing, use",
      " gt_update_backingfile to update your file backing matrix."
    )
  }

  if (count_loci(x) != ncol(attr(x$genotypes, "fbm"))) {
    stop(
      "The number of loci in the gen_tibble does not match the number of ",
      "columns in the file backing matrix. Before imputing, use ",
      "gt_update_backingfile to update your file backing matrix."
    )
  }

  if (gt_has_imputed(x)) {
    stop("object x is already imputed; use `gt_set_imputed(x, set = TRUE)`")
  }
  # imputed values would be stored in the bytes used by phased genotypes
  if (is_phased(x)) {
    stop(
      "phased genotypes can not be imputed; to impute the genotypes ",
      "without their phase, read the data with gen_tibble()"
    )
  }

  # imputation needs diploid (or pseudohaploid) data; diploid individuals
  # stored with the code256 of data of higher ploidy (e.g. selected from
  # mixed-ploidy data) can be stored as diploid data
  stopifnot_dip_pseudo(x)
  stopifnot_diploid_code256(x)
  if (
    !identical(attr(x$genotypes, "fbm")$code256, bigsnpr::CODE_012)
  ) {
    # nolint start
    if (
      identical(
        attr(x$genotypes, "fbm")$code256,
        bigsnpr::CODE_IMPUTE_PRED
      ) ||
        identical(
          attr(x$genotypes, "fbm")$code256,
          bigsnpr::CODE_DOSAGE
        )
    ) {
      # nolint end
      stop("object x is already imputed, but attr(x, 'imputed') is null")
    } else {
      stop("object x uses a code256 that is not compatible with imputation")
    }
  }

  # the chromosomes need to be in the order of the columns of the FBM, which
  # is not necessarily the order of the loci table
  infos_chr <- integer(count_loci(x))
  infos_chr[show_loci(x)$big_index] <-
    cast_chromosome_to_int(show_loci(x)$chromosome)
  infos <- bigsnpr::snp_fastImpute(
    attr(x$genotypes, "fbm"), # this needs subsetting
    infos.chr = infos_chr,
    alpha = alpha,
    size = size,
    p.train = p_train,
    n.cor = n_cor,
    seed = seed,
    ncores = n_cores
  )

  attr(x$genotypes, "imputed") <- "xgboost"
  if (append_error) {
    attr(x$genotypes, "imputed_errors") <- infos[]
  }
  # TODO add a message if append_error = FALSE - something like
  # “an FBM has been generated in the temp directory,
  # and this can be found here : ...”
  gt_set_imputed(x, set = FALSE)
  x
}

# Make OpenMP's default number of threads (omp_get_max_threads(), used by
# code that does not give its number of threads, such as parts of xgboost)
# at most n_cores until `envir` exits; a default already at most n_cores is
# left as it is. tidypopgen's own OpenMP code always gives its number of
# threads, so it is not affected. Set with RhpcBLASctl, which shares the
# OpenMP runtime of the packages in the session (nothing is done without
# OpenMP).
# @param n_cores the number of cores the function uses (from check_n_cores())
# @param envir the frame whose exit restores the default
# @returns the default before, invisibly (NA if unknown)
# @keywords internal
# @noRd
local_omp_threads <- function(n_cores, envir = parent.frame()) {
  old <- tryCatch(RhpcBLASctl::omp_get_max_threads(), error = function(e) NA)
  if (length(old) != 1 || is.na(old) || old <= n_cores) {
    return(invisible(old))
  }
  RhpcBLASctl::omp_set_num_threads(n_cores)
  # restore the default when envir exits (add = TRUE keeps its own on.exit()
  # code)
  do.call(base::on.exit,
    list(bquote(RhpcBLASctl::omp_set_num_threads(.(old))), add = TRUE),
    envir = envir
  )
  invisible(old)
}
