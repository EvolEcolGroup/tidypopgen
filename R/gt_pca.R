#' Principal Component Analysis for `gen_tibble` objects
#'
#' Computes the leading principal components of the genotypes of a
#' `gen_tibble`, with one of two methods. `method = "partial"` (the default)
#' is exact and handles missing genotypes as `plink --pca` (PLINK 1.9) does,
#' without imputation; `method = "random"` needs complete or imputed
#' genotypes, but much less memory, for very large numbers of individuals.
#' For datasets with linkage disequilibrium, [gt_pca_autoSVD()] implements the
#' algorithm of `bigsnpr`, which removes regions of long-range LD and outliers.
#'
#' @section Methods: Both methods compute the leading eigenvectors of the
#'   genetic relationship matrix (GRM) of the standardised genotypes
#'   \eqn{z_{il}} (by default \eqn{z_{il} = (g_{il} - 2p_l) /
#'   \sqrt{2p_l(1-p_l)}}, with \eqn{g_{il}} the number of alternate alleles
#'   and \eqn{p_l} their frequency):
#'
#'   * `"partial"` computes the GRM, then its leading eigenvectors (an exact,
#'     truncated decomposition). It is the method of choice up to some tens of
#'     thousands of individuals: the GRM takes 8 bytes per pair of
#'     individuals (0.2 GB for 5,000 individuals, 3.2 GB for 20,000), and the
#'     time grows with the square of the number of individuals and linearly
#'     with the number of loci.
#'   * `"random"` runs [bigstatsr::big_randomSVD()], which never builds the
#'     GRM: it multiplies blocks of the genotypes by vectors until the
#'     components converge (to `tol`), with memory linear in the numbers of
#'     individuals and loci. It is slower than `"partial"` (e.g. 175 s
#'     against 31 s on 1,043 individuals and 643,733 loci), but works with
#'     any number of individuals.
#'
#'   With complete (or imputed) genotypes, both give the singular value
#'   decomposition of the standardised genotypes, and `"partial"` gives the
#'   same results as the former [gt_pca_partialSVD()].
#'
#' @section Missing genotypes: With `method = "partial"`, missing genotypes
#'   do not need to be imputed: as in PLINK 1.9 (`plink --make-rel`, which
#'   `plink --pca` decomposes), each pair of individuals is compared over the
#'   loci genotyped in both,
#'   \deqn{G_{ij} = \frac{1}{n_{ij}} \sum_l z_{il} z_{jl},}
#'   with \eqn{z_{il} = 0} when \eqn{g_{il}} is missing, \eqn{n_{ij}} the
#'   number of loci genotyped in both individuals, and allele frequencies
#'   from the genotyped individuals. This keeps individuals with many missing
#'   genotypes (e.g. ancient DNA) in place, whereas imputation pulls them
#'   towards the centre of the PCA, or makes missingness an axis of its own.
#'   The results match those of PLINK 1.9, also with very high missingness.
#'   Imputed genotypes are used only if the `gen_tibble` is set to use them
#'   (with [gt_set_imputed()]). Pairs of individuals with no locus genotyped
#'   in both have no defined relationship and give an error: remove the
#'   individuals with the most missing genotypes (see [indiv_missingness()]).
#'   With missing genotypes, the GRM is not necessarily positive
#'   semi-definite; only its largest (positive) eigenvalues are used.
#'
#'   With `method = "random"`, the genotypes must be complete or imputed (see
#'   [gt_impute_simple()]); imputed genotypes are used automatically when
#'   they exist.
#'
#'   The PCA records which genotypes it used (see Value). With missing
#'   genotypes, [gt_pcadapt()] tests each locus on the individuals genotyped
#'   at it, and [gt_dapc()] estimates the loadings of the loci without
#'   counting missing genotypes as 0 (for which it needs the `gen_tibble`).
#'
#' @section Scaling: `fun_scaling = NULL` (the default) uses the binomial
#'   scaling above, as [bigsnpr::snp_scaleBinom()] (and PLINK) do, with the
#'   allele frequencies of the genotyped individuals. A function that returns
#'   a centre and a scale for each locus, such as
#'   [bigsnpr::snp_scaleAlpha()] or [bigstatsr::big_scale()], can be used
#'   instead. A scaling computed from the genotypes (such as these) needs
#'   complete or imputed genotypes, and so does any scaling with `"random"`
#'   (one that does not depend on the genotypes, e.g.
#'   `big_scale(center = FALSE, scale = FALSE)`, works with missing genotypes
#'   with `"partial"`). With `"partial"`, loci
#'   with a zero scale (monomorphic loci) add nothing to the GRM, but are
#'   counted in \eqn{n_{ij}}, as in PLINK (filter them out first); with
#'   `"random"`, they give an error.
#'
#' @section Pseudohaploids: Pseudohaploid individuals (see
#'   [gt_pseudohaploid()]) are coded 0 or 2, and enter the PCA as homozygous
#'   diploids, as in PLINK and `smartpca` with pseudohaploid ancient DNA:
#'   half their dosage is their allele frequency, as for diploids, while the
#'   allele frequencies of the default scaling count one allele per
#'   pseudohaploid (as [loci_alt_freq()] does). With diploid scaling
#'   \eqn{\sqrt{2 p_l (1 - p_l)}}, their off-diagonal GRM entries are unbiased
#'   estimates of pairwise relatedness, but their diagonal self-terms have
#'   expectation 2 rather than \eqn{1 + F_{ST}^{(i)}} (extra binomial sampling
#'   variance from drawing one allele instead of two). With
#'   `method = "partial"`, `pseudohaploid_diag` controls how these diagonal
#'   entries are handled:
#'   * `"none"` (the default): keep the raw diagonal (as PLINK 1.9 does). In
#'     mixed diploid/pseudohaploid datasets, the +1 diagonal excess can inflate
#'     pseudohaploid scores relative to diploids on weaker components (those
#'     with GRM eigenvalues close to 1) and inflates `square_frobenius`.
#'   * `"half"`: halve the pseudohaploid diagonal entries (\eqn{G_{ii} / 2}).
#'     For 0/2 genotypes this equals GCTA's diagonal summand
#'     \eqn{(g_{il}^2 - (1 + 2p_l) g_{il} + 2p_l^2) / (2p_l(1 - p_l))}
#'     averaged over genotyped loci (expectation 1 under Hardy-Weinberg
#'     equilibrium, fourfold lower variance than `"minus_one"`, non-negative,
#'     and compatible with monomorphic loci and custom scalings).
#'   * `"minus_one"`: subtract 1 from the pseudohaploid diagonal entries
#'     (\eqn{G_{ii} - 1}); requires `fun_scaling = NULL`.
#'   * `"one"`: set the pseudohaploid diagonal entries to 1; requires
#'     `fun_scaling = NULL`.
#'
#' @section Speed: With `method = "partial"`, the matrix products of the GRM
#'   take most of the time (their cost grows with the square of the number
#'   of individuals), and one of three engines runs them:
#'   * `engine = "blas_single"`: the single-precision products of the BLAS
#'     library that R uses, when it is OpenBLAS (version 0.3.10 or later,
#'     built for threads, as in most Linux distributions; not on Windows). The
#'     products of panels of the GRM are shared among `n_cores` threads (at
#'     most as many as OpenBLAS was built for, e.g. 64), each
#'     running OpenBLAS on one thread, so that cores of different speeds
#'     (e.g. the performance and efficiency cores of recent Intel CPUs) are
#'     all used, and the results are the same whatever the number of cores.
#'   * `engine = "blas"`: the double-precision products of the BLAS library
#'     that R uses, fastest when it is an optimised one (OpenBLAS, MKL, Apple
#'     Accelerate), but slow with R's reference BLAS (the default on Windows
#'     and in the CRAN builds of R for macOS).
#'   * `engine = "internal"`: the vectorised single-precision products of the
#'     Eigen library, on `n_cores` threads, which do not depend on the BLAS
#'     and are many times faster than R's reference BLAS.
#'
#'   The single-precision engines compute blocks of up to 1,024 loci, summed
#'   in double precision. They are about twice as fast as double precision,
#'   and change the GRM by about 1e-7 (relative), well below the 6
#'   significant digits that PLINK writes and far below the sampling noise of
#'   the GRM: on 16,161 individuals of the AADR (1.2 million loci, 42% of the
#'   genotypes missing), the scores of the first 10 components differed from
#'   those of double precision by at most 2e-6 of their standard deviation.
#'   `engine = "auto"` uses `"blas_single"` when it is available, otherwise
#'   `"blas"` when R uses a known optimised BLAS library (OpenBLAS, MKL, Apple
#'   Accelerate or vecLib, BLIS, ATLAS, Arm Performance Libraries, AMD AOCL,
#'   or FlexiBLAS, as named by [base::extSoftVersion()]), and `"internal"`
#'   otherwise: the choice depends only on the installation, so that it, and
#'   the last digits of the results, are the same in every session. The
#'   engine used is returned in the element `engine` of the result.
#'   The number of loci genotyped in both individuals is counted on
#'   bit-packed genotypes, as in PLINK, before the products. On a laptop with
#'   4 cores and OpenBLAS (`engine = "blas"`), 4,000 individuals and 100,000
#'   loci with 45% missing genotypes took 32 s (62 s with PLINK 1.9), and
#'   1,000 individuals and 300,000 complete loci 7 s (8 s with PLINK, 11 s
#'   with the former [gt_pca_partialSVD()]); with R's reference BLAS
#'   (`engine = "internal"`), 39 s and 12 s. On 16,161 individuals of the
#'   AADR (1.2 million loci, 42% of the genotypes missing), on an Intel
#'   i9-13900 with OpenBLAS, `k = 10` took 782 s with `"blas"` and 458 s with
#'   `"blas_single"` on its 8 performance cores, and 836 s and 311 s on all
#'   its 23 cores.
#'
#' @param x a `gen_tbl` object, with diploid (or pseudohaploid) genotypes
#' @param k the number of principal components to compute. Default is `10`.
#' @param method `"partial"` (the default) or `"random"` (see Methods).
#' @param fun_scaling `NULL` (the default) for the binomial scaling, or a
#'   scaling function (see Scaling).
#' @param n_cores the number of cores. With `"partial"`, they read the
#'   genotypes, count the loci genotyped in both individuals, run the
#'   internal matrix products and compute the loadings of the loci (with
#'   either engine; the results are the same whatever the number of cores);
#'   the BLAS (`engine = "blas"`, and the eigenvectors) uses at most `n_cores`
#'   threads during the call (with `engine = "blas_single"`, one thread in
#'   each of the `n_cores` threads). With `"random"`, they run the
#'   matrix products of [bigstatsr::big_prodVec()] and
#'   [bigstatsr::big_cprodVec()] (in one process); with other `fun_prod` or
#'   `fun_cprod`, the parallel SVD of [bigstatsr::big_randomSVD()] runs on
#'   `n_cores - 1` workers and one more process that coordinates them (or on
#'   one core, with fewer than 3 cores); as the workers run these functions,
#'   bigstatsr's check of two levels of parallelism applies (see
#'   [bigparallelr::assert_cores()]).
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param block_size for `"partial"`, the number of loci decoded at a time
#'   (each block takes 8 bytes per individual and locus). By default, blocks
#'   of about 128 MB (between 1,024 and 16,384 loci).
#' @param engine for `"partial"`, the matrix products: `"auto"`, `"blas"`
#'   (double precision), `"blas_single"` or `"internal"` (single precision;
#'   see Speed). The default is the option `tidypopgen.grm_engine` if it is
#'   set (e.g. `options(tidypopgen.grm_engine = "blas")` for double precision
#'   in every call of the session, also in [pairwise_grm()]), and `"auto"`
#'   otherwise.
#' @param tol for `"random"`, the precision parameter of [RSpectra::svds()].
#'   Default is `1e-4`.
#' @param verbose for `"random"`, should some progress be printed? Default is
#'   `FALSE`.
#' @param fun_prod for `"random"`, a function that takes 6 arguments (in this
#'   order): a matrix-like object `X`, a vector `x`, a vector of row indices
#'   `ind.row` of `X`, a vector of column indices `ind.col` of `X`, a vector
#'   of column centers (corresponding to `ind.col`), and a vector of column
#'   scales (corresponding to `ind.col`), and computes the product of `X`
#'   (subsetted and scaled) with `x`. Default is [bigstatsr::big_prodVec()].
#' @param fun_cprod for `"random"`, the same as `fun_prod`, but for the
#'   *transpose* of `X`. Default is [bigstatsr::big_cprodVec()].
#' @param total_var a boolean indicating whether to compute the total
#'   variance, needed for the proportion of variance explained by each
#'   component (see [`gt_pca_tidiers`]). Default is `TRUE`.
#' @param pseudohaploid_diag for `"partial"`, how to treat the GRM diagonal
#'   entries of pseudohaploid individuals (marked by [gt_pseudohaploid()]):
#'   `"none"` (the default, PLINK 1.9 behaviour), `"half"` (halve their
#'   diagonal entries, equal to GCTA's diagonal summand for 0/2 genotypes),
#'   `"minus_one"` (subtract 1), or `"one"` (set to 1). See Pseudohaploids.
#' @returns a `gt_pca` object, which is a subclass of `big_SVD`; this is an S3
#'   list with elements:
#' - `d`, the singular values (the eigenvalues of the GRM are `d^2 / m`, with
#'   `m` the number of loci, as given by `plink --pca`)
#' - `u`, the scores for each sample on each component (the left singular
#'   vectors, i.e. the eigenvectors of the GRM)
#' - `v`, the loadings (the right singular vectors; with missing genotypes
#'   and `"partial"`, \eqn{Z^T u / d}, with missing genotypes as 0)
#' - `center`, the centering vector
#' - `scale`, the scaling vector
#' - `method`, `"partial"` or `"random"`
#' - `engine`, with `"partial"`, the engine of the matrix products:
#'   `"blas_single"`, `"blas"` or `"internal"` (see Speed)
#' - `pseudohaploid_diag`, with `"partial"`, the diagonal adjustment used for
#'   pseudohaploid individuals (`"none"`, `"half"`, `"minus_one"` or `"one"`)
#' - `call`, the call to the function
#' - `loci`, the loci used
#' - `square_frobenius`, the total variance (with `total_var = TRUE`; with
#'   missing genotypes and `"partial"`, the number of loci times the trace of
#'   the GRM)
#'
#' Two attributes record the genotypes that the PCA was computed on:
#' - `imputed`, `TRUE` if the PCA used imputed genotypes
#' - `missing`, `TRUE` if the genotypes had missing values (only possible
#'   with `"partial"`)
#'
#' PCAs made by earlier versions of `tidypopgen` do not have these
#' attributes; their methods needed complete or imputed genotypes.
#'
#' @note Rather than accessing elements of a `gt_pca` object directly, it is
#'   better to use `tidy` and `augment`. See [`gt_pca_tidiers`].
#' @references Purcell S. et al. (2007) PLINK: a tool set for whole-genome
#'   association and population-based linkage analyses. American Journal of
#'   Human Genetics 81: 559-575.
#'
#'   Chang C.C. et al. (2015) Second-generation PLINK: rising to the challenge
#'   of larger and richer datasets. GigaScience 4: 7.
#'
#'   Privé F., Luu K., Blum M.G.B., McGrath J.J. and Vilhjálmsson B.J. (2020)
#'   Efficient toolkit implementing best practices for principal component
#'   analysis of population genetic data. Bioinformatics 36: 4449-4457.
#'
#'   Yang J., Benyamin B., McEvoy B.P. et al. (2010) Common SNPs explain a
#'   large proportion of the heritability for human height. Nature Genetics
#'   42: 565-569.
#' @seealso [pairwise_grm()] with `method = "plink"` for the GRM itself;
#'   [gt_pca_autoSVD()] for data with linkage disequilibrium.
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#' # the example has missing genotypes, which are compared pairwise
#' gt_pca(example_gt, k = 2)
#'
#' # three simulated populations, with up to 90% missing genotypes
#' set.seed(1)
#' sim_gt <- gt_simulate_bn(
#'   n_indiv = c(20, 20, 20), n_loci = 2000, fst = 0.1,
#'   missing = rep(seq(0, 0.9, length.out = 20), 3)
#' )
#' sim_pca <- gt_pca(sim_gt, k = 2, n_cores = 1)
#' autoplot(sim_pca, type = "scores")
#'
#' # the random method needs complete or imputed genotypes, without
#' # monomorphic loci
#' sim_gt <- select_loci_if(sim_gt, loci_maf(genotypes) > 0)
#' sim_gt <- gt_impute_simple(sim_gt, method = "mode")
#' gt_pca(sim_gt, k = 2, method = "random")
#' @family gt_pca_functions
gt_pca <- function(x, k = 10, method = c("partial", "random"),
                   fun_scaling = NULL, n_cores = tidypopgen_cores(),
                   block_size = NULL,
                   engine = getOption("tidypopgen.grm_engine", "auto"),
                   tol = 1e-4, verbose = FALSE,
                   fun_prod = bigstatsr::big_prodVec,
                   fun_cprod = bigstatsr::big_cprodVec,
                   total_var = TRUE,
                   pseudohaploid_diag = c("none", "half", "minus_one", "one")) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # only the autosomal loci (and pseudo-autosomal regions) are used
  # (see gt_chromosome_types())
  x <- .gt_autosomes_only(x)
  stopifnot_dip_pseudo(x)
  method <- match.arg(method)
  pseudohaploid_diag <- match.arg(pseudohaploid_diag)
  # (the engine is checked here, and resolved for "partial" by grm_engine())
  engine <- match.arg(engine, grm_engines)
  n_ind <- nrow(x)
  if (k < 1 || k > n_ind - 1) {
    stop("'k' should be between 1 and the number of individuals - 1")
  }
  if (method == "random") {
    if (pseudohaploid_diag != "none") {
      stop(
        "'pseudohaploid_diag' correction is only supported with ",
        "method = \"partial\""
      )
    }
    # (pca_random_svd() uses imputed genotypes if they exist; otherwise they
    # must be complete, which its scaling checks)
    # (bigsnpr's binomial scaling counts two alleles per individual, so
    # pseudohaploids get the frequencies of loci_alt_freq(), as with
    # "partial"; that scaling ignores missing genotypes, so all of them are
    # then looked for, as for a custom scaling)
    # (computed after switching on the imputed genotypes, if any, as
    # pca_random_svd() does before the default scaling, so that automatic and
    # explicit activation give the same frequencies)
    pseudo_scaling <- is.null(fun_scaling) && is_pseudohaploid(x)
    if (pseudo_scaling) {
      if (gt_has_imputed(x) && gt_uses_imputed(x) == FALSE) {
        gt_set_imputed(x, set = TRUE)
        on.exit(gt_set_imputed(x, set = FALSE), add = TRUE)
      }
      fun_scaling <- pseudohaploid_scaling(x, n_cores)
    }
    this_pca <- pca_random_svd(x,
      k = k,
      fun_scaling = if (is.null(fun_scaling)) {
        bigsnpr::snp_scaleBinom()
      } else {
        fun_scaling
      },
      tol = tol, verbose = verbose, n_cores = n_cores, fun_prod = fun_prod,
      fun_cprod = fun_cprod, total_var = total_var,
      what = "gt_pca(method = \"random\")",
      hint = "or use method = \"partial\"",
      custom_scaling = !is.null(fun_scaling)
    )
    this_pca$method <- "random"
    this_pca$call <- match.call()
    return(this_pca)
  }

  # method "partial": the GRM, then its leading eigenvectors
  # (imputed genotypes are used only if x is set to use them)
  # "minus_one" and "one" assume unit diploid variance (binomial scaling)
  if (!is.null(fun_scaling) && pseudohaploid_diag %in% c("minus_one", "one")) {
    stop(
      "pseudohaploid_diag = \"", pseudohaploid_diag,
      "\" requires the default binomial scaling (fun_scaling = NULL); ",
      "use \"half\" with a custom 'fun_scaling'"
    )
  }
  # the BLAS (dsyrk, and eigen() or RSpectra) uses at most n_cores threads
  local_blas_threads(n_cores)
  imputed <- gt_has_imputed(x) && gt_uses_imputed(x)
  if (is.null(block_size)) block_size <- grm_block_size(n_ind)
  # the engine of the matrix products ("auto" resolved, see grm_engine())
  engine <- grm_engine(engine)
  scaling <- pca_scaling(x, fun_scaling, n_cores)
  col_ind <- show_loci(x)$big_index
  m <- length(col_ind)
  # (pairs without a locus genotyped in both have no relationship: they are
  # counted before the matrix products, which then are not computed)
  grm <- grm_plink(x,
    center = scaling$center, scale = scaling$scale, n_cores = n_cores,
    block_size = block_size, engine = engine, stop_empty = TRUE
  )
  n_empty <- attr(grm, "n_empty")
  if (n_empty > 0) {
    stop(
      n_empty, " pairs of individuals have no locus genotyped in both; ",
      "remove the individuals with the most missing genotypes"
    )
  }
  # optionally adjust the GRM diagonal entries of pseudohaploid individuals
  # (no-op when pseudohaploid_diag == "none" or no pseudohaploids are present)
  grm <- grm_adjust_pseudohaploid_diag(grm, x, pseudohaploid_diag)
  # the largest eigenvalues (with missing genotypes, some can be negative)
  if (k > n_ind / 4) {
    eig <- eigen(grm, symmetric = TRUE)
    eig$values <- eig$values[seq_len(k)]
    eig$vectors <- eig$vectors[, seq_len(k), drop = FALSE]
  } else {
    eig <- RSpectra::eigs_sym(grm, k, which = "LA")
  }
  if (any(eig$values <= 0)) {
    stop(
      "only ", sum(eig$values > 0), " eigenvalues of the GRM are positive; ",
      "use a smaller 'k'"
    )
  }
  d <- sqrt(eig$values * m)
  u <- eig$vectors
  row.names(u) <- x$id
  # loadings: Z^T u / d, with missing genotypes as 0 (on n_cores threads, in
  # double precision without the BLAS, so that they are the same whatever
  # the number of cores and the engine; see grm_loadings_cpp())
  v <- grm_loadings_cpp(
    BM = .gt_get_fbm(x), rowInd = .gt_fbm_rows(x), colInd = col_ind,
    center = scaling$center, scale = scaling$scale, U = u, d = d,
    block_size = block_size, ncores = n_cores
  )
  v <- matrix_int_names(v)
  row_names(v) <- loci_names(x)
  this_pca <- list(
    d = d, u = u, v = v, center = scaling$center, scale = scaling$scale,
    method = "partial", engine = engine,
    pseudohaploid_diag = pseudohaploid_diag,
    call = match.call(),
    loci = show_loci(x)
  )
  if (total_var) this_pca$square_frobenius <- m * sum(diag(grm))
  class(this_pca) <- c("gt_pca", "big_SVD")
  # record the genotypes the PCA was computed on: imputed or not, and with
  # missing genotypes or not (counted by grm_plink_cpp()), for the functions
  # that treat the two differently (gt_dapc() and gt_pcadapt())
  pca_set_genotypes(this_pca,
    imputed = imputed,
    missing = attr(grm, "n_missing") > 0
  )
}

# Record, as attributes of a gt_pca, whether the PCA used imputed genotypes
# ("imputed") and whether the genotypes it decomposed had missing values
# ("missing"; only possible with method "partial")
pca_set_genotypes <- function(pca, imputed, missing) {
  attr(pca, "imputed") <- imputed
  attr(pca, "missing") <- missing
  pca
}

# Centering and scaling of the loci for method "partial": the binomial
# scaling with the allele frequencies of the genotyped individuals
# (fun_scaling = NULL), or those of a scaling function (which needs complete
# or imputed genotypes). Loci with no genotype, or no scale, get a scale of
# 0, so that they add nothing to the GRM.
pca_scaling <- function(x, fun_scaling, n_cores) {
  if (is.null(fun_scaling)) {
    # on the genotypes column, so that a grouped gen_tibble gives the
    # frequencies of all individuals (not one column per group)
    freq <- loci_alt_freq(x$genotypes, n_cores = n_cores)
    center <- 2 * freq
    scale <- sqrt(2 * freq * (1 - freq))
  } else {
    # bigstatsr's check for missing values samples the whole backing matrix
    # (including individuals and loci that x does not use): turn it off;
    # missing genotypes give missing values in the scaling, checked below
    local_no_bigstatsr_checks()
    scaling <- tryCatch(
      fun_scaling(.gt_get_fbm(x),
        ind.row = .gt_fbm_rows(x),
        ind.col = .gt_fbm_cols(x)
      ),
      error = function(e) {
        # (bigstatsr's own check for missing values is off, so scalings can
        # fail on them with a cryptic error: count them, only now)
        if (any_missing_genotypes(x, n_cores = n_cores)) {
          stop_missing_genotypes("gt_pca() with a custom 'fun_scaling'",
            hint = "or use the default scaling (fun_scaling = NULL)",
            imputed_auto = FALSE
          )
        }
        stop("'fun_scaling' failed: ", conditionMessage(e), call. = FALSE)
      }
    )
    center <- scaling$center
    scale <- scaling$scale
    # missing genotypes give missing values in the scaling (an exact check)
    if (anyNA(center) || anyNA(scale)) {
      stop_missing_genotypes("gt_pca() with a custom 'fun_scaling'",
        hint = "or use the default scaling (fun_scaling = NULL)",
        imputed_auto = FALSE
      )
    }
  }
  center[!is.finite(center)] <- 0
  scale[!is.finite(scale)] <- 0
  list(center = center, scale = scale)
}

# The GRM of method "partial" (and of pairwise_grm(method = "plink")): the
# standardised genotypes are compared over the loci genotyped in both
# individuals, as in PLINK 1.9 (--make-rel). Returns an n x n matrix, NaN for
# pairs with no locus genotyped in both, with the attributes "n_missing" (the
# number of missing genotypes) and "n_empty" (the number of such pairs). With
# stop_empty = TRUE, those pairs are counted first, and if there are any, a
# 0 x 0 matrix with the attributes is returned at once, without the matrix
# products (see grm_plink_cpp()).
grm_plink <- function(x, center, scale, n_cores, block_size, engine,
                      stop_empty = FALSE) {
  # the diploids of mixed-ploidy data keep the code256 of their FBM, which
  # decodes dosages above 2 (the callers have checked that the individuals
  # are diploid or pseudohaploid)
  stopifnot_diploid_code256(x)
  code256 <- .gt_get_fbm(x)$code256
  # only genotypes 0, 1 and 2 (and missing) are supported, not dosages
  if (any(is.finite(code256) & !code256 %in% c(0, 1, 2))) {
    stop(
      "the PLINK relationship matrix needs genotypes 0, 1 and 2, ",
      "not dosages"
    )
  }
  grm_plink_cpp(
    BM = .gt_get_fbm(x), rowInd = .gt_fbm_rows(x),
    colInd = show_loci(x)$big_index, center = center, scale = scale,
    block_size = block_size, ncores = n_cores, engine = engine,
    stop_empty = stop_empty
  )
}

# The binomial scaling of the loci of a gen_tibble with pseudohaploids, for
# method "random" (bigsnpr::snp_scaleBinom() would count two alleles per
# pseudohaploid): centre 2 f and scale sqrt(2 f (1 - f)), with f from
# loci_alt_freq(), as a scaling function of bigstatsr (the values of the
# columns ind.col of the backing matrix). Loci without a scale get 1, so
# that the SVD does not divide by 0 (their centred genotypes are 0).
pseudohaploid_scaling <- function(x, n_cores) {
  freq <- loci_alt_freq(x$genotypes, n_cores = n_cores)
  fbm_cols <- show_loci(x)$big_index
  scale <- sqrt(2 * freq * (1 - freq))
  scale[!is.finite(scale) | scale == 0] <- 1
  function(X, ind.row, ind.col) { # nolint: object_name_linter
    pos <- match(ind.col, fbm_cols)
    data.frame(center = 2 * freq[pos], scale = scale[pos])
  }
}

# Method "random": bigstatsr::big_randomSVD(), using imputed genotypes if they
# exist (also used by the deprecated gt_pca_randomSVD()); `what` and `hint`
# are for the error on missing genotypes (see stop_missing_genotypes()), and
# `custom_scaling` says whether the user gave fun_scaling (see
# scaling_lookup())
pca_random_svd <- function(x, k, fun_scaling, tol, verbose, n_cores,
                           fun_prod, fun_cprod, total_var,
                           what = "gt_pca_randomSVD()", hint = NULL,
                           custom_scaling = TRUE) {
  if (gt_has_imputed(x) && gt_uses_imputed(x) == FALSE) {
    gt_set_imputed(x, set = TRUE)
    on.exit(gt_set_imputed(x, set = FALSE), add = TRUE)
  }
  # bigstatsr refuses n_cores > 1 when the BLAS has several threads (two
  # levels of parallelism), whether or not the parallel code uses the BLAS.
  # bigstatsr's own products use no BLAS, and products given by the user run
  # in this process with fewer than 3 cores (see below), where the BLAS uses
  # at most n_cores threads: the check is turned off for them. Products given
  # by the user on 3 cores or more run in n_cores - 1 workers, each with a
  # BLAS on its default threads: the check is kept for them
  default_prods <- identical(fun_prod, bigstatsr::big_prodVec) &&
    identical(fun_cprod, bigstatsr::big_cprodVec)
  if (n_cores > 1 && (default_prods || svd_n_cores(n_cores) == 1)) {
    .old_opt <- getOption("bigstatsr.check.parallel.blas", TRUE)
    options(bigstatsr.check.parallel.blas = FALSE)
    on.exit(options(bigstatsr.check.parallel.blas = .old_opt), add = TRUE)
  }
  # the BLAS of this process (RSpectra, and products given by the user) uses
  # at most n_cores threads
  local_blas_threads(n_cores)
  # the SVD needs complete genotypes: bigstatsr's check samples the whole
  # backing matrix (including individuals and loci that x does not use), so
  # turn it off; the scaling, computed once for all the loci, checks the
  # genotypes of x (see scaling_lookup())
  # (keeping bigstatsr's check of n_cores)
  local_no_bigstatsr_checks(n_cores = n_cores)
  fun_scaling <- scaling_lookup(x, fun_scaling,
    what = what, hint = hint, n_cores = n_cores,
    custom_scaling = custom_scaling
  )

  X <- attr(x$genotypes, "fbm") # convenient pointer #nolint
  x_ind_col <- show_loci(x)$big_index
  x_ind_row <- vctrs::vec_data(x$genotypes)

  # use at most n_cores cores: the parallel SVD of big_randomSVD() runs
  # 1 + ncores processes (one runs RSpectra, ncores compute the products).
  # With bigstatsr's own products (the default), run its sequential SVD,
  # with the products on n_cores threads in one process (on HGDP650, 1,043
  # individuals and 488,797 loci, 4 cores: 15.1 s, against 17.2 s for the
  # parallel SVD on 1 + 4 processes and 20.9 s on 1 + 3); with products
  # given by the user, run the parallel SVD on n_cores - 1 workers (n_cores
  # processes in all), or the sequential one with fewer than 3 cores
  svd_cores <- svd_n_cores(n_cores)
  if (default_prods) {
    svd_cores <- 1
    prod_cores <- n_cores
    fun_prod <- function(X, x, ind.row, ind.col, center, scale) { # nolint
      bigstatsr::big_prodVec(X, x, ind.row, ind.col,
        center = center, scale = scale, ncores = prod_cores
      )
    }
    fun_cprod <- function(X, x, ind.row, ind.col, center, scale) { # nolint
      bigstatsr::big_cprodVec(X, x, ind.row, ind.col,
        center = center, scale = scale, ncores = prod_cores
      )
    }
  }

  # big_randomSVD() makes a temporary FBM when run in parallel: keep it in a
  # private directory, deleted on exit (see with_private_fbm_dir())
  this_svd <- with_private_fbm_dir(bigstatsr::big_randomSVD(
    X,
    k = k,
    ind.row = .gt_fbm_rows(x),
    ind.col = .gt_fbm_cols(x),
    # (which also turns off bigstatsr's checks in the workers)
    fun.scaling = fun_scaling,
    tol = tol,
    verbose = verbose,
    ncores = svd_cores,
    fun.prod = fun_prod,
    fun.cprod = fun_cprod
  ))
  # add names to the scores (to match them to data later)
  row.names(this_svd$u) <- x$id
  this_svd$v <- matrix_int_names(this_svd$v)
  row_names(this_svd$v) <- loci_names(x)
  this_svd$method <- "randomSVD"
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

# The number of workers for the parallel randomised SVD of bigstatsr
# (big_randomSVD(), also in bigsnpr's snp_autoSVD()) that uses at most n_cores
# cores: it runs 1 + ncores processes (one runs RSpectra, ncores compute the
# products), so n_cores - 1 workers; with fewer than 3 cores, 1 (its
# sequential SVD, in one process)
# @param n_cores the number of cores asked for
# @returns the `ncores` to give to bigstatsr
# @keywords internal
# @noRd
svd_n_cores <- function(n_cores) {
  if (n_cores >= 3) n_cores - 1 else 1
}

# Whether the products of the PLINK relationship matrix (and of the
# projection of predict()) use the BLAS (TRUE) or Eigen (FALSE). For engine
# "auto", the BLAS when R uses an optimised BLAS library, and Eigen otherwise
# (Eigen's products are many times faster than R's reference BLAS). The
# choice is not timed: the two engines agree only to about 1e-7 (Eigen's
# products are in single precision for blocks of loci), so a choice by speed
# could change between sessions, and with it the last digits of the PCA; this
# one depends only on the installation.
# @param engine "auto", "blas" or "internal"
# @returns TRUE for the BLAS, FALSE for Eigen
# @keywords internal
# @noRd
grm_use_blas <- function(engine) {
  if (engine != "auto") {
    return(engine == "blas")
  }
  # the library of R's BLAS, with symbolic links resolved (e.g. macOS's
  # libRblas.dylib, a link to libRblas.vecLib.dylib when R uses vecLib)
  blas_is_optimised(
    normalizePath(extSoftVersion()[["BLAS"]], mustWork = FALSE)
  )
}

# The engines of the products of the PLINK relationship matrix (the argument
# engine of gt_pca() and pairwise_grm())
grm_engines <- c("auto", "blas", "blas_single", "internal")

# The engine of the products of the PLINK relationship matrix of gt_pca() and
# pairwise_grm(method = "plink") (see grm_rank_update() in
# src/gt_grm_plink.cpp): "blas_single" (the single-precision products of R's
# BLAS library, when it is OpenBLAS, see grm_blas_single_available()), "blas"
# (its double-precision products) or "internal" (Eigen's single-precision
# products). "auto" is "blas_single" if it is available, otherwise "blas"
# when R uses an optimised BLAS library and "internal" otherwise (see
# grm_use_blas()): the choice depends only on the installation.
# @param engine "auto", "blas", "blas_single" or "internal"
# @returns "blas", "blas_single" or "internal"; an error for "blas_single"
#   when it is not available
# @keywords internal
# @noRd
grm_engine <- function(engine) {
  engine <- match.arg(engine, grm_engines)
  if (engine == "auto") {
    if (grm_blas_single_available()) {
      return("blas_single")
    }
    return(if (grm_use_blas("auto")) "blas" else "internal")
  }
  if (engine == "blas_single" && !grm_blas_single_available()) {
    stop(
      "engine = \"blas_single\" needs R to use OpenBLAS (0.3.10 or later, ",
      "built for threads) as its BLAS library, on Linux or macOS; R uses ",
      extSoftVersion()[["BLAS"]], ". Use engine = \"blas\" or \"internal\"",
      call. = FALSE
    )
  }
  engine
}

# Whether the path of a BLAS library names an optimised BLAS: OpenBLAS, Intel
# MKL, Apple Accelerate (vecLib), BLIS, ATLAS, Arm Performance Libraries
# (ArmPL), AMD's AOCL, or FlexiBLAS (which loads one of these). The names are
# looked for, without regard to case, in the file name and the name of its
# folder only (e.g. openblas-pthread/libblas.so.3, atlas/libblas.so.3,
# blis-openmp/libblas.so.3, libmkl_rt.so, libRblas.vecLib.dylib), at the
# start of a word or after "lib", so that folders higher up the path (e.g.
# /home/mklein/ or /cvmfs/atlas.cern.ch/) do not count. Apple's frameworks
# are recognised anywhere in the path by their folders Accelerate.framework
# and vecLib.framework, as macOS gives e.g. /System/Library/Frameworks/
# Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/
# libBLAS.dylib (whose folder and file name, A/libBLAS.dylib, name
# nothing). R's reference BLAS (e.g. libRblas.so, or Debian's
# blas/libblas.so.3) and empty or unknown paths are not optimised.
# @param path the path of the library (e.g. extSoftVersion()[["BLAS"]])
# @returns TRUE or FALSE
# @keywords internal
# @noRd
blas_is_optimised <- function(path) {
  # (an empty or missing path is not optimised)
  if (length(path) != 1 || is.na(path) || path == "") {
    return(FALSE)
  }
  optimised <- c(
    "openblas", "mkl", "accelerate", "veclib", "blis", "atlas", "armpl",
    "aocl", "flexiblas"
  )
  # a name at the start of a word (after a character other than a letter),
  # optionally prefixed by "lib"
  pattern <- paste0("(^|[^a-z])(lib)?(", paste(optimised, collapse = "|"), ")")
  # the folder of the library and its file name
  name <- paste(basename(dirname(path)), basename(path), sep = "/")
  # or Apple's frameworks, anywhere in the path (the folder names, not the
  # bare words)
  grepl(pattern, tolower(name)) ||
    grepl("(^|/)(accelerate|veclib)\\.framework(/|$)", tolower(path))
}

# Adjust the GRM diagonal entries of pseudohaploid individuals (marked by
# gt_pseudohaploid(), with indiv_ploidy == 1). Coded 0 or 2 and standardised
# with diploid scale sqrt(2 f (1 - f)), a pseudohaploid has unbiased
# off-diagonal entries, but its expected diagonal entry is 2 (rather than
# 1 + F_ST for a diploid), due to the extra binomial sampling variance of
# drawing one allele instead of two.
# - "none": unchanged (PLINK 1.9 behaviour).
# - "half": G_ii / 2 (equals GCTA's diagonal summand for 0/2 genotypes;
#   expectation 1 under HWE, 4x lower variance than "minus_one", non-negative,
#   and works with monomorphic loci and custom scalings).
# - "minus_one": G_ii - 1.
# - "one": 1.
grm_adjust_pseudohaploid_diag <- function(grm, x, pseudohaploid_diag) {
  if (pseudohaploid_diag == "none" || !is_pseudohaploid(x)) {
    return(grm)
  }
  is_ph <- indiv_ploidy(x) == 1
  if (!any(is_ph)) {
    return(grm)
  }
  if (pseudohaploid_diag == "half") {
    diag(grm)[is_ph] <- diag(grm)[is_ph] / 2
  } else if (pseudohaploid_diag == "minus_one") {
    diag(grm)[is_ph] <- diag(grm)[is_ph] - 1
  } else if (pseudohaploid_diag == "one") {
    diag(grm)[is_ph] <- 1
  }
  grm
}

# Default number of loci per block of the PLINK relationship matrix: about
# 128 MB of doubles, between 1,024 and 16,384 loci
grm_block_size <- function(n_ind) {
  as.integer(min(16384, max(1024, floor(2^27 / (8 * max(n_ind, 1))))))
}
