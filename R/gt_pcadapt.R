#' pcadapt analysis on a `gen_tibble` object
#'
#' pcadapt is an algorithm that detects genetic markers under selection. It is
#' based on the principal component analysis (PCA) of the genotypes of the
#' individuals. The method is described in Luu et al. (2017). See the R package
#' `pcadapt`, which provides extensive documentation and examples.
#'
#' The statistics are those of [bigsnpr::snp_pcadapt()]: for each locus, the
#' t-scores of the regressions of its genotypes on each of the `k` principal
#' components, their robust Mahalanobis distance (as [bigutilsr::dist_ogk()];
#' with `k = 1`, the squared deviation of the t-score from the median of the
#' t-scores of all the loci tested), and the genomic control of these
#' statistics (as [bigsnpr::snp_gc()]). tidypopgen computes them with its own
#' code: the t-scores read each genotype once, and sum the scores only over
#' the individuals with a genotype other than 0 and over those with a missing
#' genotype (bigsnpr does 3 `k` multiply-adds for every genotype); the robust
#' scales, reweighted Mahalanobis distances and genomic control are computed
#' in parallel with fast single-pass medians and without intermediate full-size
#' copies. The results match bigsnpr's up to floating-point rounding.
#'
#' The genotypes tested are those that the PCA was computed on:
#' - with a PCA of genotypes with missing values (the default method of
#'   [gt_pca()], which compares individuals over the loci genotyped in both,
#'   as PLINK does), the genotypes of `x` with their missing values; imputed
#'   genotypes are not used.
#' - with a PCA of complete or imputed genotypes, the imputed genotypes of
#'   `x` if it has any (see [gt_impute_simple()]; they are used
#'   automatically), and otherwise its genotypes with their missing values.
#'
#' With missing genotypes, each locus is tested on the individuals genotyped
#' at it, as in the `pcadapt` package. Loci with more than a fraction
#' `max_missing` of their genotypes missing (by default, more than half), or
#' genotyped in fewer than 3 individuals (the minimum for a t-score), are not
#' tested, and get `NA` statistics: with few individuals genotyped, their
#' t-scores have heavy tails, which the normal approximation of `bigsnpr`
#' turns into tiny p-values at the top of the rankings of the loci.
#'
#' Loci with the same genotype in every individual genotyped can not be
#' tested, and give an error.
#' @references Luu, K., Bazin, E., & Blum, M. G. B. (2017). pcadapt: an R
#'   package to perform genome scans for selection based on principal
#'   component analysis. Molecular Ecology Resources, 17(1), 67–77.
#'   \doi{10.1111/1755-0998.12592}
#'
#'   Maronna, R. A., & Zamar, R. H. (2002). Robust estimates of location and
#'   dispersion for high-dimensional datasets. Technometrics, 44(4), 307–317.
#'   \doi{10.1198/004017002188618509}
#' @param x A `gen_tibble` object, of diploid or pseudohaploid individuals.
#' @param pca a [`gt_pca`] object, as returned by [gt_pca()], of the
#'   individuals of `x` (see Details for missing genotypes).
#' @param k Number of principal components to use in the analysis.
#' @param n_cores Number of cores to use (also the most threads of the BLAS
#'   during the call).
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param max_missing the largest fraction of missing genotypes at a locus for
#'   it to be tested (see Details); loci with more get `NA` statistics.
#'   Default is `0.5`. The fraction is that given by [loci_missingness()]
#'   without imputed genotypes; it is zero when the imputed genotypes are
#'   used (with a PCA of complete or imputed genotypes, see Details).
#' @returns An object of subclass `gt_pcadapt`, a subclass of `mhtest`.
#' @export
#' @seealso [bigsnpr::snp_pcadapt()], whose statistics this function computes.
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
#' # Remove monomorphic loci
#' lobsters <- lobsters %>% select_loci_if(loci_maf(genotypes) > 0)
#'
#' # Create PCA object (the lobsters have some missing genotypes, which do not
#' # need to be imputed)
#' pca <- gt_pca(lobsters)
#'
#' # Create a gt_pcadapt object
#' gt_pcadapt(lobsters, pca, k = 2)
gt_pcadapt <- function(x, pca, k, n_cores = tidypopgen_cores(),
                       max_missing = 0.5) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # the BLAS (in bigsnpr's robust distances) uses at most n_cores threads
  local_blas_threads(n_cores)
  # only the autosomal loci (and pseudo-autosomal regions) are used
  # (see gt_chromosome_types())
  x <- .gt_autosomes_only(x)
  stopifnot_gen_tibble(x)
  # the statistics are those of diploid dosages (0, 1 or 2), as is the PCA
  # of gt_pca(); with higher ploidy, a dosage of 3 would be read as missing
  # (as in bigsnpr, where the code 3 means a missing genotype)
  stopifnot_dip_pseudo(x)
  stopifnot_max_missing(max_missing)
  if (!inherits(pca, "gt_pca")) {
    stop("pca must be a gt_pca object")
  }
  # check that k is a positive integer
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) ||
        k < 1 || k != round(k)) {
    stop("k must be a positive integer")
  }
  k <- as.integer(k)
  # check that k is not larger than the number of components in pca
  if (k > ncol(pca$v)) {
    stop("K must be less than or equal to the number of components in pca")
  }
  # check that the scores are in the same order as the individuals in x
  if (
    !is.null(rownames(pca$u)) &&
      !identical(rownames(pca$u), as.character(x$id))
  ) {
    stop("the individuals in 'x' do not correspond to those in 'pca'")
  }
  # the genotypes to test: those the PCA was computed on
  pca_missing <- isTRUE(attr(pca, "missing"))
  if (pca_missing) {
    # a PCA of genotypes with missing values: test them (without imputed
    # genotypes); each locus is then tested on the individuals genotyped at
    # it, as in the pcadapt package
    if (gt_has_imputed(x) && gt_uses_imputed(x)) {
      gt_set_imputed(x, set = FALSE)
      on.exit(gt_set_imputed(x, set = TRUE), add = TRUE)
    }
  } else if (gt_has_imputed(x) && gt_uses_imputed(x) == FALSE) {
    # a PCA of complete or imputed genotypes: use the imputed genotypes, if
    # x has any (otherwise, its missing genotypes are handled as with a PCA
    # of missing genotypes)
    gt_set_imputed(x, set = TRUE)
    on.exit(gt_set_imputed(x, set = FALSE), add = TRUE)
  }
  x_ind_col <- show_loci(x)$big_index
  x_ind_row <- vctrs::vec_data(x$genotypes)

  # the t-scores of the regression of the genotypes of each locus on each of
  # the k components, over the individuals genotyped at the locus (as the
  # pcadapt package and bigsnpr's snp_pcadapt() do), in one pass over the
  # genotypes that also counts the missing ones (see pcadapt_tscores_cpp()).
  # Only the loci genotyped in enough individuals are tested: with at most a
  # fraction max_missing of missing genotypes (as loci_missingness()
  # computes it), and at least 3 individuals (the t-scores are of simple
  # regressions on each component, with n - 2 degrees of freedom); the
  # others get NA (the kernel applies the same rule).
  # (With complete or imputed genotypes, all the loci are tested.)
  n_ind <- length(x_ind_row)
  tscores <- pcadapt_tscores_cpp(
    BM = .gt_get_fbm(x),
    rowInd = x_ind_row,
    colInd = x_ind_col,
    U = pca$u[, 1:k, drop = FALSE],
    max_missing = max_missing,
    ncores = n_cores
  )
  n_missing <- attr(tscores, "n_missing")
  attr(tscores, "n_missing") <- NULL
  tested <- n_missing / n_ind <= max_missing & n_ind - n_missing >= 3
  if (!any(tested)) {
    stop(
      "no locus is genotyped in enough individuals to be tested: at most ",
      "a fraction 'max_missing' of missing genotypes, and at least 3 ",
      "individuals, are needed"
    )
  }
  if (!all(tested)) {
    tscores <- pcadapt_subset_rows_cpp(tscores, tested, ncores = n_cores)
  }

  # the statistics of the loci tested
  res <- tryCatch(
    .pcadapt_from_tscores(tscores, n_cores = n_cores),
    error = function(e) {
      # loci with the same genotype in every individual have no variance,
      # and so undefined (NA) t-scores, which the robust distance reports as
      # "You can't have missing values in 'U'" (#179), or, with k = 1, the
      # genomic control as "invalid 'xmin' value": look for them (only after
      # an error) and say which they are
      stopifnot_variable_loci(x, x_ind_row, x_ind_col[tested],
        names = loci_names(x)[tested]
      )
      stop(e)
    }
  )
  if (!all(tested)) {
    # the loci not tested get NA statistics (the robust distances and the
    # genomic control, in the attributes of res, are those of the loci tested)
    score_all <- rep(NA_real_, length(tested))
    score_all[tested] <- res$score
    all_res <- structure(
      list(score = score_all),
      names = "score",
      row.names = c(NA_integer_, -length(tested)),
      class = class(res)
    )
    extra_attrs <- setdiff(
      names(attributes(res)),
      c("names", "row.names", "class")
    )
    for (a in extra_attrs) {
      attr(all_res, a) <- attr(res, a)
    }
    res <- all_res
  }

  # add the loci table to the object
  attr(res, "loci") <- show_loci(x)
  class(res) <- c("gt_pcadapt", class(res))
  # Return the result
  return(res)
}

# The statistics of pcadapt from the t-scores of the loci (the end of
# bigsnpr's snp_pcadapt(), after its multLinReg()): the robust Mahalanobis
# distance of the t-scores of each locus (with k = 1, the squared deviation
# from their median), as an `mhtest` object whose `predict` attribute gives
# the log10 p-values of a chi-squared distribution with k degrees of
# freedom, with the genomic control of bigsnpr::snp_gc().
# @param tscores the loci x k matrix of t-scores
# @param n_cores the number of cores
# @keywords internal
# @noRd
.pcadapt_from_tscores <- function(tscores, n_cores) {
  k <- ncol(tscores)
  dist <- if (k == 1) {
    med <- ogk_median_range_cpp(tscores, na_rm = FALSE)[["median"]]
    (drop(tscores) - med)^2
  } else {
    .dist_ogk(tscores, n_cores = n_cores)
  }
  # (the function that bigsnpr builds, with k written in its body, so that
  # the object is the same as snp_pcadapt()'s)
  fun_pred <- eval(parse(text = sprintf(
    "function(xtr) {
       stats::pchisq(xtr, df = %d, lower.tail = FALSE, log.p = TRUE) / log(10)
     }", k
  )))
  environment(fun_pred) <- baseenv()
  gwas <- structure(
    list(score = dist),
    names = "score",
    row.names = c(NA_integer_, -length(dist)),
    class = c("mhtest", "data.frame"),
    transfo = identity,
    predict = fun_pred
  )
  .snp_gc(gwas)
}

# Genomic control of an `mhtest` object, matching bigsnpr::snp_gc() exactly
# without na.omit() on a large data.frame or sorting copies of the scores.
# @param gwas an `mhtest` data.frame with `score`, `transfo` and `predict`
# @param tol tolerance passed to stats::uniroot() (same default as bigsnpr)
# @keywords internal
# @noRd
.snp_gc <- function(gwas, tol = 1e-8) {
  transfo <- attr(gwas, "transfo")
  scores <- gwas[["score"]]
  # Compute exact median and range of non-NA transformed scores in one C++ pass
  if (identical(transfo, identity)) {
    stats_vec <- ogk_median_range_cpp(scores, na_rm = TRUE)
  } else {
    scores_obs <- scores[!is.na(scores)]
    stats_vec <- ogk_median_range_cpp(transfo(scores_obs), na_rm = TRUE)
  }
  pred_fun <- attr(gwas, "predict")
  med_log10 <- log10(0.5)
  f_opt <- function(x) pred_fun(x) - med_log10
  if (stats_vec[["n"]] == 0) {
    stop("invalid 'xmin' value")
  }
  lo <- stats_vec[["min"]]
  hi <- stats_vec[["max"]]
  if (!is.finite(lo) || !is.finite(hi)) {
    stop("invalid 'xmin' value")
  }
  # widen the search interval when all scores are tightly clustered and do
  # not bracket the median quantile
  if (lo >= hi || f_opt(lo) * f_opt(hi) > 0) {
    lo <- min(lo, 0)
    hi <- max(hi, 1)
    while (is.finite(hi) && f_opt(lo) * f_opt(hi) > 0) {
      hi <- hi * 2
    }
  }
  root <- stats::uniroot(
    f_opt,
    interval = c(lo, hi),
    check.conv = TRUE,
    tol = tol
  )$root
  lam_gc <- stats_vec[["median"]] / root
  # Match bigsnpr::snp_gc()'s transfo closure environment (stores lamGC and
  # transfo, with baseenv() parent so large objects are not captured)
  env <- new.env(parent = baseenv())
  env$transfo <- transfo
  env$lamGC <- lam_gc
  attr(gwas, "transfo") <- eval(
    quote(function(x) transfo(x) / lamGC),
    envir = env
  )
  gwas
}

# Stop if some loci have the same genotype in every individual genotyped
# (monomorphic, or heterozygous in every individual, as heavy imputation can
# make them), or are genotyped in fewer than 3 individuals: pcadapt can not
# test them (their t-scores are NA). It reads all the genotypes (one pass),
# so it is only called after the statistics have failed.
# @param x a gen_tibble
# @param ind_row,ind_col the rows and columns of its backing matrix
# @param names the names of the loci of ind_col
# @keywords internal
# @noRd
stopifnot_variable_loci <- function(x, ind_row, ind_col,
                                    names = loci_names(x)) {
  # the counts of each genotype (0, 1 and 2, and missing, NA) at each locus
  counts <- bigstatsr::big_counts(
    .gt_get_fbm(x),
    ind.row = ind_row,
    ind.col = ind_col
  )
  counts <- counts[!is.na(rownames(counts)), , drop = FALSE]
  # loci with a single genotype among the individuals genotyped there, or
  # with fewer than 3 of them (a perfect fit with 2)
  constant <- which(colSums(counts > 0) < 2 | colSums(counts) < 3)
  if (length(constant) > 0) {
    stop(
      "gt_pcadapt() can not test loci with the same genotype in every ",
      "individual, and ", length(constant), " loci are monomorphic or ",
      "heterozygous in every individual (genotyped), or genotyped in fewer ",
      "than 3 individuals (e.g. ",
      paste(utils::head(names[constant], 3), collapse = ", "),
      "): remove them (e.g. with select_loci()); heavy imputation can make ",
      "loci heterozygous in every individual, so remove the loci with many ",
      "missing genotypes before imputing",
      call. = FALSE
    )
  }
}

# The robust Mahalanobis (squared) distances of the rows of the t-scores, as
# bigutilsr::dist_ogk() (with its defaults niter = 2 and beta = 0.9): the
# distances from a reweighted estimate of the location and covariance,
# after two steps of the orthogonalised Gnanadesikan-Kettenring (OGK)
# estimate (Maronna and Zamar 2002). The robust scales of each step are
# computed in parallel and with faster medians (ogk_step_cpp() and
# ogk_dist_cpp()); the rest is bigutilsr's R code. The results are identical
# to bigutilsr's.
# @param tscores the loci x k matrix of t-scores (k > 1)
# @param n_cores the number of cores
# @keywords internal
# @noRd
.dist_ogk <- function(tscores, n_cores) {
  # as bigutilsr's covrob_ogk() (whose argument is U)
  if (anyNA(tscores)) {
    stop("You can't have missing values in 'U'.", call. = FALSE)
  }
  z <- tscores
  for (k in seq_len(2)) {
    # a step of the estimate, as bigutilsr's ogk_step_r()
    step <- ogk_step_cpp(z, ncores = n_cores)
    if (anyNA(step$S)) {
      bad_col <- unique(
        which(is.na(step$S) & upper.tri(step$S), arr.ind = TRUE)[, 2]
      )
      stop(
        sprintf(
          "Problem with columns [%s] of 'U'.", paste(bad_col, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    z <- step$scaled %*% eigen(step$S, symmetric = TRUE)$vectors
  }
  # the reweighted estimate, from the distances of the last step
  d <- ogk_dist_cpp(z, ncores = n_cores)
  df <- ncol(tscores)
  med_d <- ogk_median_range_cpp(d, na_rm = FALSE)[["median"]]
  cdelta <- med_d / stats::qchisq(0.5, df)
  quantile <- stats::qchisq(0.9, df)
  thr <- quantile * cdelta
  if (df < 2L || is.na(thr)) {
    # degenerate cases: fall back to bigutilsr's R lines for identical errors
    u_in <- tscores[d < thr, ]
    wcenter <- colMeans(u_in)
    wcov <- crossprod(sweep(u_in, 2, wcenter, "-")) / nrow(u_in)
    return(stats::mahalanobis(tscores, wcenter, wcov))
  }
  rw <- ogk_reweight_cov_cpp(tscores, d, thr, ncores = n_cores)
  if (rw$n_in <= 1) {
    # (with <= 1 row, as in bigutilsr, tscores[d < thr, ] drops dimensions)
    u_in <- tscores[d < thr, ]
    wcenter <- colMeans(u_in)
    wcov <- crossprod(sweep(u_in, 2, wcenter, "-")) / nrow(u_in)
    return(stats::mahalanobis(tscores, wcenter, wcov))
  }
  # Keep k x k inversion in R so LAPACK singular errors match bigutilsr
  inv_cov <- solve(rw$cov)
  dist <- ogk_mahalanobis_cpp(tscores, rw$center, inv_cov, ncores = n_cores)
  if (!is.null(rownames(tscores))) {
    names(dist) <- rownames(tscores)
  }
  dist
}
