#' Prune loci based on a Linkage Disequilibrium threshold, as PLINK
#'
#' This function prunes loci in LD as `plink --indep-pairwise` (PLINK 1.9)
#' does, and returns the same loci. A window of `window_size` loci (or of
#' `window_size` kb, with `window_in_kb = TRUE`) moves along each chromosome
#' by `step_size` loci. Within each window, pairs of loci whose squared
#' correlation (r^2) is above `thr_r2` are found in order, and the locus with
#' the lower minor allele frequency of each pair is removed (the later one
#' when their frequencies are equal), until no such pair remains. Loci with
#' no variance (e.g. monomorphic loci) are removed, as in PLINK; but, also as
#' in PLINK, a locus alone on its chromosome, or alone in the first window of
#' its chromosome (with a window in kb), is kept even if it has no variance.
#' Clumping ([loci_ld_clump()]) gives a better spread of loci along the
#' chromosomes.
#'
#' Missing genotypes do not need to be imputed: as in PLINK, r^2 is the
#' squared correlation of the allele counts of two loci over the individuals
#' genotyped at both. Pairs of loci genotyped together in fewer than
#' `min_shared` individuals have no reliable r^2: by default, they are not
#' considered linked (as in PLINK, for which r^2 is then undefined); with
#' `insufficient = "remove"`, the locus with the lower minor allele
#' frequency is removed, as if they were linked. Imputed genotypes are used
#' only if the `gen_tibble` is set to use them (see [gt_set_imputed()]).
#'
#' **Pseudohaploid individuals** (marked with [gt_pseudohaploid()], e.g.
#' ancient DNA with a single read drawn at each locus): a pseudohaploid
#' genotype is one allele, drawn at each locus from either of the two
#' chromosomes, independently of the next locus. The squared correlation of
#' their genotypes is then about a quarter of the r^2 of the diploid
#' genotypes of the same individuals (the covariance of two loci is halved,
#' their variances are not), so that linked loci would rarely pass
#' `thr_r2`. When the
#' individuals include pseudohaploid ones, r^2 is instead the squared
#' covariance of the genotypes (pseudohaploid genotypes counted as 0 or 2)
#' divided by the variances expected from the allele frequencies, 2 p (1 -
#' p) at each locus (capped at 1): it estimates the r^2 of diploid genotypes
#' for pseudohaploid and diploid individuals alike, and their mixtures.
#' Within a population, it equals PLINK's r^2 on diploid data; with
#' population structure (excess homozygosity), it is somewhat larger. In a
#' test with 295 present-day genomes made pseudohaploid, PLINK's r^2 found
#' 4% of the pairs of loci with r^2 above 0.4 in the diploid data, and this
#' r^2 96% (`dev_notes/ld_pseudohaploid.md`). With diploid individuals only,
#' r^2 is PLINK's.
#'
#' **Population structure and admixture** (`pca`): population structure
#' correlates unlinked loci whose allele frequencies differ across populations
#' or ancestry (the two-locus Wahlund effect; Nei and Li 1973), so standard LD
#' pruning disproportionately removes high-\eqn{F_{ST}} markers. With `pca` (a
#' [`gt_pca`] object from [gt_pca()], or a numeric matrix of scores or ancestry
#' proportions such as a `Q` matrix from [get_q_matrix()]), each locus is
#' regressed by least squares on an intercept and the first `n_pca` columns
#' over the individuals genotyped at that locus, and r^2 is the squared
#' correlation of the residuals over the individuals genotyped at both loci
#' (Mangin et al. 2012; Li et al. 2023; Bercovich et al. 2025; `PCAone` matches
#' on complete data, whereas it mean-imputes missing genotypes). As in
#' `PCAone` (Li et al. 2023), `pca` is typically a PCA of all the loci to be
#' pruned, after quality control and before pruning (e.g. [gt_pca()] on the
#' same `gen_tibble`), with `n_pca` chosen from plots of the scores. Include
#' only components capturing population structure (not relatives, local LD
#' blocks or inversions; Price et al. 2008) via `n_pca`; `pca` need not use
#' the same loci as `.x`, and collinear columns (such as the last column of
#' `Q`) are dropped
#' automatically. With pseudohaploid individuals, weighting their squared
#' residuals by `1 / 2` in the variance denominator (with r^2 capped at `1`)
#' removes both the 4-fold deflation and the excess-homozygosity bias. Loci
#' with no raw genotype variance are still pruned as monomorphic. When the
#' scores of the individuals genotyped at a locus are collinear (e.g. a locus
#' not genotyped in a whole population, with near-hard ancestry proportions
#' from a `Q` matrix), the collinear directions (along which the scores vary
#' by less than about 1e-6 of their largest spread) are dropped from its
#' regression, much as [lm()] drops collinear columns. Loci genotyped in no
#' more individuals than the regression has coefficients cannot be
#' estimated, and have no r^2 with any locus: they are kept with
#' `insufficient = "keep"`, and removed with `insufficient = "remove"`
#' (unless alone on their chromosome: such loci are always kept). The
#' coefficients are counted over all the individuals: an intercept and one
#' per column of `pca` used, less the columns collinear over all the
#' individuals (such as the last column of `Q`), even if more directions
#' are dropped at a locus.
#'
#' **Memory:** as in PLINK, r^2 is computed on genotypes packed as bits (64
#' individuals per word), which takes 3 bits per genotype. Pruning packs at
#' most one chromosome at a time, or 64 MB if that is more (e.g. about 1.1
#' GB for 100,000 loci of 30,000 individuals), and often only the loci of a
#' window on each core.
#' With `pca`, a cache of the residuals of loci with missing genotypes takes
#' up to 64 MB more (or 8 bytes per individual per core, if that is more).
#'
#' **Sex chromosomes and mtDNA:** when non-autosomal loci are present (see
#' [gt_chromosome_types()]), genotypes are encoded with sex-specific / haploid
#' ploidy (for both unadjusted and `pca`-adjusted LD, as well as the MAF
#' ranking): on X/Z, homogametic individuals keep diploid 0/1/2 allele counts,
#' heterogametic individuals are coded 0/2 (with heterozygous calls treated as
#' missing; equivalent to PLINK 1.9's `--ld-xchr 2`), so that both sexes have
#' the same expected dosage and r^2 does not depend on which allele is the
#' reference, and individuals with unknown `sex` are excluded (with a
#' message); on Y/W, only heterogametic individuals are used (coded 0/1); on
#' MT, all individuals are coded 0/1 (with heterozygous calls treated as
#' missing). Autosomal and PAR loci are unaffected.
#'
#' Differences from PLINK: all individuals are used (PLINK uses only
#' founders); and loci on chromosome "0" (unplaced) are pruned as those of any
#' other chromosome, whereas PLINK ignores them and lists them in neither its
#' *.prune.in* nor its *.prune.out* file (so that `--extract` with *.prune.in*
#' drops them, but `--exclude` with *.prune.out* keeps them).
#'
#' @param .x a [`gen_tibble`] object
#' @param .col the column to be used when a tibble (or grouped tibble is passed
#'   directly to the function). This defaults to "genotypes" and can only take
#'   that value. There is no need for the user to set it, but it is included to
#'   resolve certain tidyselect operations.
#' @param window_size the size of the window: a number of loci (at least 2),
#'   or, with `window_in_kb = TRUE`, a distance in kb.
#' @param step_size the number of loci by which the window moves (PLINK
#'   recommends 1 with windows in kb). With a window of a number of loci, it
#'   should not be larger than `window_size`.
#' @param thr_r2 the threshold of r^2 above which two loci are linked (at
#'   least 0, and less than 1).
#' @param window_in_kb boolean: is `window_size` a distance in kb (`TRUE`), or
#'   a number of loci (`FALSE`, the default)?
#' @param min_shared the minimum number of individuals genotyped at both loci
#'   for their r^2 to be used. Default is `2`, as in PLINK (with fewer, r^2 is
#'   undefined).
#' @param insufficient what to do with pairs of loci genotyped together in
#'   fewer than `min_shared` individuals: `"keep"` (the default) both loci,
#'   or `"remove"` the one with the lower minor allele frequency, as if they
#'   were linked. With `pca`, a locus genotyped in too few individuals to fit
#'   its regression is kept with `"keep"`, and removed with `"remove"`
#'   (unless alone on its chromosome).
#' @param pca optional [`gt_pca`] object (from [gt_pca()]) or numeric matrix
#'   with one row per individual (e.g. PC scores, or a `Q` matrix from
#'   [get_q_matrix()]) to adjust r^2 for population structure (see Details).
#'   Default is `NULL` (unadjusted PLINK r^2).
#' @param n_pca number of leading columns of `pca` to use; `NULL` (the
#'   default) uses all columns.
#' @param n_cores number of cores to be used: chromosomes are pruned in
#'   parallel, each on one core (as PLINK prunes each chromosome on its
#'   own); the loci kept do not depend on `n_cores`.
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param return_id boolean on whether the id of SNPs to keep should be
#'   returned. It defaults to FALSE, which returns a vector of booleans (TRUE or
#'   FALSE)
#' @param ... currently not used.
#' @returns a boolean vector indicating whether each locus is kept (as the
#'   loci of `plink --indep-pairwise` in the `.prune.in` file), or a vector
#'   of the indices of the loci kept (with `return_id = TRUE`)
#' @references Purcell S. et al. (2007) PLINK: a tool set for whole-genome
#'   association and population-based linkage analyses. American Journal of
#'   Human Genetics 81: 559-575. \doi{10.1086/519795}
#'
#'   Chang C.C. et al. (2015) Second-generation PLINK: rising to the
#'   challenge of larger and richer datasets. GigaScience 4: 7.
#'   \doi{10.1186/s13742-015-0047-8}
#'
#'   Nei M. and Li W.-H. (1973) Linkage disequilibrium in subdivided
#'   populations. Genetics 75: 213-219. \doi{10.1093/genetics/75.1.213}
#'
#'   Price A.L., Weale M.E., Patterson N. et al. (2008) Long-range LD can
#'   confound genome scans in admixed populations. American Journal of Human
#'   Genetics 83: 132-135. \doi{10.1016/j.ajhg.2008.06.005}
#'
#'   Mangin B., Siberchicot A., Nicolas S., Doligez A., This P. and
#'   Cierco-Ayrolles C. (2012) Novel measures of linkage disequilibrium that
#'   correct the bias due to population structure and relatedness. Heredity
#'   108: 285-291. \doi{10.1038/hdy.2011.73}
#'
#'   Li Z., Meisner J. and Albrechtsen A. (2023) Fast and accurate out-of-core
#'   PCA framework for large scale biobank data. Genome Research 33: 1599-1608.
#'   \doi{10.1101/gr.277525.122}
#'
#'   Bercovich U., Rasmussen M.S., Li Z., Wiuf C. and Albrechtsen A. (2025)
#'   Measuring linkage disequilibrium and improvement of pruning and clumping
#'   in structured populations. Genetics 229: iyaf009.
#'   \doi{10.1093/genetics/iyaf009}
#' @seealso [loci_ld_clump()] for clumping; [gt_pca()] and [get_q_matrix()] for
#'   `pca`.
#' @rdname loci_ld_prune
#' @export
#' @examples
#' # (the example has missing genotypes, which do not need to be imputed)
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # as plink --indep-pairwise 4 1 0.2
#' example_gt %>% loci_ld_prune(window_size = 4, step_size = 1, thr_r2 = 0.2)
#' # the indices of the loci kept
#' example_gt %>%
#'   loci_ld_prune(window_size = 4, step_size = 1, thr_r2 = 0.2,
#'     return_id = TRUE
#'   )
#' # ancestry-adjusted pruning accounting for the top 2 principal components
#' pca <- gt_pca(example_gt, k = 3, n_cores = 1)
#' example_gt %>%
#'   loci_ld_prune(
#'     window_size = 4, step_size = 1, thr_r2 = 0.2,
#'     pca = pca, n_pca = 2, n_cores = 1
#'   )
loci_ld_prune <- function(.x, .col = "genotypes", ...) {
  UseMethod("loci_ld_prune", .x)
}

#' @export
#' @rdname loci_ld_prune
loci_ld_prune.tbl_df <- function(.x, .col = "genotypes", ...) {
  stopifnot_has_genotypes(.x)
  .col <- rlang::enquo(.col) %>%
    rlang::quo_get_expr() %>%
    rlang::as_string()
  # confirm that .col is "genotypes"
  if (.col != "genotypes") {
    stop("loci_ld_prune only works with the genotypes column")
  }
  ld_check_pca_ids(.x, ...)
  if (!inherits(.x$genotypes, "vctrs_bigSNP")) {
    # genotypes of another package: hand the column over to its method
    return(loci_ld_prune(ld_genotypes_with_ids(.x), ...))
  }
  loci_ld_prune_vec(ld_genotypes_with_ids(.x), tbl = .x, ...)
}

#' @export
#' @rdname loci_ld_prune
loci_ld_prune.vctrs_bigSNP <- function(
  .x,
  .col = "genotypes",
  window_size,
  step_size,
  thr_r2,
  window_in_kb = FALSE,
  min_shared = 2,
  insufficient = c("keep", "remove"),
  pca = NULL,
  n_pca = NULL,
  n_cores = tidypopgen_cores(),
  return_id = FALSE,
  ...
) {
  loci_ld_prune_vec(
    .x = .x,
    window_size = window_size,
    step_size = step_size,
    thr_r2 = thr_r2,
    window_in_kb = window_in_kb,
    min_shared = min_shared,
    insufficient = insufficient,
    pca = pca,
    n_pca = n_pca,
    n_cores = n_cores,
    return_id = return_id,
    tbl = NULL,
    ...
  )
}

loci_ld_prune_vec <- function(
  .x,
  window_size,
  step_size,
  thr_r2,
  window_in_kb = FALSE,
  min_shared = 2,
  insufficient = c("keep", "remove"),
  pca = NULL,
  n_pca = NULL,
  n_cores = tidypopgen_cores(),
  return_id = FALSE,
  tbl = NULL,
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()
  stopifnot_dip_pseudo(.x)
  # with pseudohaploid individuals, r^2 is that for pseudohaploid data (see
  # Details)
  pseudo <- ld_pseudohaploid(.x)
  insufficient <- match.arg(insufficient)
  stopifnot_min_shared(min_shared)
  if (!is.null(pca)) local_blas_threads(n_cores)
  c_basis <- ld_pca_basis(.x, pca = pca, n_pca = n_pca)
  # check the number of cores (the kernel does not use the BLAS, so two
  # levels of parallelism are not a concern)
  .old_opt <- options(bigstatsr.check.parallel.blas = FALSE)
  on.exit(options(.old_opt), add = TRUE)
  bigparallelr::assert_cores(n_cores)
  # the parameters, checked as PLINK does
  is_count <- function(x) {
    is.numeric(x) && length(x) == 1 && is.finite(x) && x >= 1 && x == round(x)
  }
  if (!is_count(window_size) || (!window_in_kb && window_size < 2)) {
    stop(
      "'window_size' should be an integer of at least 2 (or at least 1 ",
      "with window_in_kb = TRUE)"
    )
  }
  if (!is_count(step_size)) {
    stop("'step_size' should be a positive integer")
  }
  # (PLINK 1.9 accepts a larger step, but its window buffers then overflow:
  # it allocates them for window_size loci, and adds step_size loci to an
  # emptied window, so its results are undefined)
  if (!window_in_kb && step_size > window_size) {
    stop("'step_size' should not be larger than 'window_size'")
  }
  if (window_in_kb && step_size > 1) {
    warning("'step_size' should be 1 when the window is in kb (as in PLINK)")
  }
  valid_thr <- is.numeric(thr_r2) && length(thr_r2) == 1 && !is.na(thr_r2) &&
    thr_r2 >= 0 && thr_r2 < 1
  if (!valid_thr) {
    stop("'thr_r2' should be at least 0, and less than 1")
  }

  # check that the loci have not been resorted
  if (is.unsorted(show_loci(.x)$big_index, strictly = TRUE)) {
    stop(paste(
      "Your loci have been resorted; first save the new file backed",
      "matrix with `gt_update_backing_file()"
    ))
  }
  is_loci_table_ordered(.x, error_on_false = TRUE)

  loci <- show_loci(.x)
  # sex-aware plan when non-autosomal loci are present (NULL on autosomes)
  locus_types <- non_autosomal_locus_types(.x)
  plan <- if (is.null(locus_types)) {
    NULL
  } else {
    .sex_class_plan(.x, locus_types, tbl = tbl)
  }
  # the minor allele frequencies, of the genotyped individuals
  maf <- if (is.null(plan)) {
    loci_maf(.x, n_cores = n_cores)
  } else if (is.null(tbl)) {
    suppressMessages(loci_maf(.x, n_cores = n_cores))
  } else {
    suppressMessages(loci_maf(dplyr::ungroup(tbl), n_cores = n_cores))
  }
  # the chromosomes, as runs of adjacent loci (checked above), each in
  # increasing position, split at PAR/non-PAR and PAR1/PAR2 boundaries;
  # loci with a missing chromosome are in none, so they are not kept
  chrom_runs <- .ld_chrom_runs(.x, loci, plan = plan)
  chrom_end <- cumsum(chrom_runs$times)
  has_chrom <- !is.na(chrom_runs$key)
  # prune each chromosome, the chromosomes in parallel
  keep <- if (is.null(c_basis)) {
    ld_prune_cpp(
      BM = attr(.x, "fbm"),
      rowInd = vctrs::vec_data(.x),
      colInd = loci$big_index,
      chrom_start = (chrom_end - chrom_runs$times)[has_chrom],
      chrom_size = chrom_runs$times[has_chrom],
      pos = loci$position,
      window_size = as.integer(window_size),
      window_kb = window_in_kb,
      step = as.integer(step_size),
      thr = thr_r2,
      maf = maf,
      min_shared = min_shared,
      remove_insufficient = insufficient == "remove",
      pseudohaploid = pseudo,
      ncores = n_cores,
      locus_class = if (is.null(plan)) NULL else plan$locus_class,
      indiv_mode = if (is.null(plan)) NULL else plan$indiv_mode
    )
  } else {
    ld_prune_pca_cpp(
      BM = attr(.x, "fbm"),
      rowInd = vctrs::vec_data(.x),
      colInd = loci$big_index,
      chrom_start = (chrom_end - chrom_runs$times)[has_chrom],
      chrom_size = chrom_runs$times[has_chrom],
      pos = loci$position,
      window_size = as.integer(window_size),
      window_kb = window_in_kb,
      step = as.integer(step_size),
      thr = thr_r2,
      maf = maf,
      min_shared = min_shared,
      remove_insufficient = insufficient == "remove",
      C = c_basis,
      ph_ind = ld_pseudohaploid_ind(.x, pseudo),
      ncores = n_cores,
      locus_class = if (is.null(plan)) NULL else plan$locus_class,
      indiv_mode = if (is.null(plan)) NULL else plan$indiv_mode
    )
  }

  if (return_id) {
    which(keep == 1L)
  } else {
    keep == 1L
  }
}

# Whether the individuals of the genotypes x include pseudohaploid ones
# (marked by gt_pseudohaploid()), whose r^2 is then computed as for
# pseudohaploid data by loci_ld_prune() and loci_ld_clump() (see
# ld_r2_body() in src/ld_bitpacked.cpp)
ld_pseudohaploid <- function(x) {
  is_pseudohaploid(x) &&
    any(attr(x, "fbm_ploidy")[vctrs::vec_data(x)] == 1)
}

# Per-individual pseudohaploid indicator (1L for pseudohaploid, 0L for diploid)
# for ancestry-adjusted LD kernels; empty integer vector when all diploid.
ld_pseudohaploid_ind <- function(x, pseudo) {
  if (!pseudo) {
    return(integer(0))
  }
  as.integer(attr(x, "fbm_ploidy")[vctrs::vec_data(x)] == 1)
}

# Extract individual IDs attached to a `gt_pca` object, matrix rownames, or a
# `q_matrix` object returned by `get_q_matrix()` (`attr(pca, "id")`).
ld_pca_ids <- function(pca) {
  if (inherits(pca, "gt_pca")) {
    rownames(pca$u)
  } else if (is.matrix(pca)) {
    u_names <- rownames(pca)
    if (is.null(u_names)) {
      u_names <- attr(pca, "id")
    }
    u_names
  } else {
    NULL
  }
}

# Check that individual IDs of `pca` match `.x$id` when called on a gen_tibble.
ld_check_pca_ids <- function(x, pca = NULL, ...) {
  if (is.null(pca) || !"id" %in% names(x)) {
    return(invisible(NULL))
  }
  u_names <- ld_pca_ids(pca)
  u_nrow <- if (inherits(pca, "gt_pca")) {
    nrow(pca$u)
  } else if (is.matrix(pca)) {
    nrow(pca)
  } else {
    NULL
  }
  if (
    !is.null(u_names) && identical(u_nrow, nrow(x)) &&
      !identical(as.character(u_names), as.character(x$id))
  ) {
    stop("the individuals in '.x' do not correspond to those in 'pca'")
  }
  invisible(NULL)
}

# The genotypes of a gen_tibble, with the current ids of its individuals
# (attr(, "indiv_id"), checked against those of `pca` by ld_pca_basis()): the
# names of the genotypes keep the ids given when the gen_tibble was created,
# so they are out of date after mutate(id = ...)
ld_genotypes_with_ids <- function(x) {
  geno <- x$genotypes
  if ("id" %in% names(x)) {
    attr(geno, "indiv_id") <- x$id
  }
  geno
}

# Build an orthonormal basis C (n x q, crossprod(C) = I_q, C[, 1] = 1/sqrt(n))
# spanning an intercept and the first `n_pca` columns of `pca` (either a
# `gt_pca` object or a numeric matrix of individual scores / Q proportions).
# Collinear columns (such as the last column of an ADMIXTURE Q matrix whose
# rows sum to 1) are dropped automatically. Returns NULL when `pca` is NULL.
ld_pca_basis <- function(x, pca, n_pca) {
  if (is.null(pca)) {
    if (!is.null(n_pca)) {
      stop("'n_pca' can only be used when 'pca' is supplied")
    }
    return(NULL)
  }
  if (inherits(pca, "gt_admix")) {
    stop(
      "'pca' is a 'gt_admix' object; extract a single Q matrix with ",
      "get_q_matrix()"
    )
  }
  u_names <- ld_pca_ids(pca)
  if (inherits(pca, "gt_pca")) {
    u <- unclass(pca$u)
  } else if (is.matrix(pca) && is.numeric(pca)) {
    u <- unclass(pca)
    attr(u, "id") <- NULL
    attr(u, "group") <- NULL
    storage.mode(u) <- "double"
  } else {
    stop(
      "'pca' should be a 'gt_pca' object or a numeric matrix of ",
      "individual scores"
    )
  }
  n_ind <- length(vctrs::vec_data(x))
  if (nrow(u) != n_ind) {
    stop(
      "'pca' should have one row per individual (", n_ind, ", not ",
      nrow(u), ")"
    )
  }
  # Also check individual IDs when dispatched on `genotypes` by the gen_tibble
  # methods or inside `select_loci_if()` (which attach the current ids as
  # `attr(genotypes, "indiv_id")`), or on a named `vctrs_bigSNP`.
  x_ids <- .resolve_attached_indiv_attr(x, "indiv_id")
  if (is.null(x_ids)) {
    x_ids <- names(x)
  }
  if (
    !is.null(u_names) && !is.null(x_ids) &&
      length(x_ids) == n_ind &&
      !identical(as.character(u_names), as.character(x_ids))
  ) {
    stop("the individuals in '.x' do not correspond to those in 'pca'")
  }
  if (ncol(u) < 1) {
    stop("'pca' should have at least one component")
  }
  if (is.null(n_pca)) {
    n_pca <- ncol(u)
  } else {
    valid_npca <- is.numeric(n_pca) && length(n_pca) == 1 &&
      is.finite(n_pca) && n_pca >= 1 &&
      n_pca <= .Machine$integer.max && n_pca == round(n_pca)
    if (!valid_npca) {
      stop("'n_pca' should be a positive integer")
    }
    if (n_pca > ncol(u)) {
      stop(
        "'n_pca' (", n_pca, ") should not be larger than the number of ",
        "components in 'pca' (", ncol(u), ")"
      )
    }
  }
  u <- u[, seq_len(n_pca), drop = FALSE]
  if (!all(is.finite(u))) {
    stop("'pca' should not contain missing or non-finite values")
  }
  if (n_ind == 0) {
    return(matrix(numeric(0), nrow = 0, ncol = 1))
  }

  # Unit-norm intercept column C[, 1] = 1 / sqrt(n_ind)
  c0 <- rep(1 / sqrt(n_ind), n_ind)
  intercept_only <- function() {
    if (n_ind <= 1L) {
      stop(
        "too few individuals (", n_ind, ") to adjust for 0 component(s); ",
        "at least 2 individuals are needed"
      )
    }
    matrix(c0, nrow = n_ind, ncol = 1L)
  }

  # Pre-scale each non-zero column by its maximum magnitude so constancy and
  # rank checks are scale-invariant and cannot underflow or overflow.
  col_max <- apply(abs(u), 2, max)
  nonzero <- col_max > 0
  if (!any(nonzero)) {
    return(intercept_only())
  }
  u <- sweep(u[, nonzero, drop = FALSE], 2, col_max[nonzero], "/")

  # Drop columns that are constant across individuals up to relative tolerance
  u_cent <- sweep(u, 2, colMeans(u), "-")
  cent_norm <- sqrt(colSums(u_cent^2))
  keep_cols <- cent_norm > 1e-8 * sqrt(colSums(u^2))
  if (!any(keep_cols)) {
    return(intercept_only())
  }

  # First QR pass on centred, unit-norm columns to drop collinear predictors
  # (e.g. the last column of an ADMIXTURE Q matrix whose rows sum to 1)
  u_scaled <- sweep(
    u_cent[, keep_cols, drop = FALSE], 2, cent_norm[keep_cols], "/"
  )
  qr_u <- qr(u_scaled, tol = 1e-8)
  r <- qr_u$rank
  if (r == 0) {
    return(intercept_only())
  }
  q_mat <- qr.Q(qr_u)[, seq_len(r), drop = FALSE]

  # Second QR pass after projecting out c0 guarantees C^T C = I_q
  q_mat <- q_mat - outer(c0, as.vector(crossprod(c0, q_mat)))
  qr_q <- qr(q_mat, tol = 1e-8)
  r2 <- qr_q$rank
  if (r2 == 0) {
    return(intercept_only())
  }
  q_mat <- qr.Q(qr_q)[, seq_len(r2), drop = FALSE]
  c_mat <- cbind(c0, q_mat)
  dimnames(c_mat) <- NULL

  # At least ncol(c_mat) + 1 individuals are required for >= 1 residual df
  if (n_ind <= ncol(c_mat)) {
    n_comp <- ncol(c_mat) - 1L
    stop(
      "too few individuals (", n_ind, ") to adjust for ", n_comp,
      " component(s); at least ", ncol(c_mat) + 1L,
      " individuals are needed"
    )
  }
  c_mat
}
