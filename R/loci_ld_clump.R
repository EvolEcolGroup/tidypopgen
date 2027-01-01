#' Clump loci based on a Linkage Disequilibrium threshold
#'
#' This function uses clumping to remove SNPs at high LD. When used with its
#' default options, clumping based on MAF is similar to standard pruning (as
#' done by PLINK with "--indep-pairwise (size+1) 1 thr.r2", but it results in a
#' better spread of SNPs over the chromosome; see [loci_ld_prune()] for
#' pruning as in PLINK. The algorithm is that of [bigsnpr::snp_clumping()]:
#' the loci of each chromosome are visited in order of importance (`S`), and a
#' locus is kept unless its squared correlation with a more important locus
#' that is kept, within the window, is above `thr_r2`. See
#' https://privefl.github.io/bigsnpr/articles/pruning-vs-clumping.html for more
#' information on the differences between pruning and clumping.
#'
#' Missing genotypes do not need to be imputed: as in PLINK (`--r2`,
#' `--indep-pairwise`), the squared correlation (r^2) of the allele counts of
#' two loci is computed over the individuals genotyped at both. With complete
#' (or imputed) genotypes, the results are those of
#' [bigsnpr::snp_clumping()]. Pairs of loci genotyped together in fewer than
#' `min_shared` individuals have no reliable r^2: by default, both loci are
#' kept (as in PLINK, for which r^2 is then undefined); with `insufficient =
#' "remove"`, the less important locus is removed, as if they were linked.
#' The pairs of loci whose r^2 is undefined because a locus does not vary
#' over the individuals genotyped at both are not linked. Imputed genotypes
#' are used only if the `gen_tibble` is set to use them (see
#' [gt_set_imputed()]).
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
#' or ancestry (the two-locus Wahlund effect; Nei and Li 1973), causing
#' standard clumping to clump unlinked markers. With `pca` (a [`gt_pca`]
#' object from [gt_pca()], or a numeric
#' matrix of scores or ancestry proportions such as a `Q` matrix from
#' [get_q_matrix()]), each locus is regressed by least squares on an intercept
#' and the first `n_pca` columns over its genotyped individuals, and r^2 is the
#' squared correlation of the residuals over the individuals genotyped at both
#' loci (Mangin et al. 2012; Li et al. 2023; Bercovich et al. 2025; `PCAone`
#' matches on complete data, whereas it mean-imputes missing genotypes).
#' `pca` is typically a PCA of all the loci to be clumped, after quality
#' control and before clumping (e.g. [gt_pca()] on the same `gen_tibble`), as
#' in `PCAone` (Li et al. 2023), with `n_pca` chosen from plots of the scores.
#' Include only components capturing population structure (not relatives,
#' local LD blocks or inversions; Price et al. 2008) via `n_pca`; `pca` need
#' not use the same loci as `.x`, and collinear columns (e.g. the last column
#' of `Q`) are dropped automatically. With pseudohaploid individuals, their
#' squared residuals are weighted by `1 / 2` in the variance denominator
#' (with r^2 capped at `1`). Collinear scores among the individuals
#' genotyped at a locus are dropped from its regression, and loci genotyped
#' in too few individuals to fit it follow `insufficient`. The adjustment is
#' the same as for pruning: see the Details of [loci_ld_prune()] for why
#' pseudohaploid squared residuals are weighted, when collinear scores are
#' dropped, and which loci cannot be estimated.
#'
#' **Sex chromosomes and mtDNA:** when non-autosomal loci are present (see
#' [gt_chromosome_types()]), genotypes are encoded with sex-specific / haploid
#' ploidy (for both unadjusted and `pca`-adjusted LD, as well as the default
#' MAF ranking): on X/Z, homogametic individuals keep diploid 0/1/2 allele
#' counts, heterogametic individuals are coded 0/2 (with heterozygous calls
#' treated as missing; equivalent to PLINK 1.9's `--ld-xchr 2`, see
#' [loci_ld_prune()]), and individuals with unknown `sex` are excluded (with a
#' message); on Y/W, only heterogametic individuals are used (coded 0/1); on
#' MT, all individuals are coded 0/1 (with heterozygous calls treated as
#' missing). Autosomal and PAR loci are unaffected.
#'
#' **Memory:** as in PLINK, r^2 is computed on genotypes packed as bits (64
#' individuals per word), which takes 3 bits per genotype. Clumping packs
#' one chromosome at a time, or small chromosomes on all the cores at once
#' up to 64 MB (e.g. about 1.1 GB for a chromosome of 100,000 loci of 30,000
#' individuals). With `pca`, a cache of the residuals of loci with missing
#' genotypes takes up to 64 MB more (or 8 bytes per individual per core, if
#' that is more).
#'
#' @param .x a [`gen_tibble`] object
#' @param .col the column to be used when a tibble (or grouped tibble is passed
#' directly to the function). This defaults to "genotypes" and can only take
#' that value. There is no need for the user to set it, but it is included to
#' resolve certain tidyselect operations.
#' @param thr_r2 Threshold over the squared correlation between two SNPs.
#'   Default is `0.2`.
#' @param S A vector of loci statistics which express the importance of each SNP
#'   (the more important is the SNP, the greater should be the corresponding
#'   statistic).\cr For example, if `S` follows the standard normal
#'   distribution, and "important" means significantly different from 0, you
#'   must use `abs(S)` instead.\cr
#' **If not specified, MAFs are computed and used.**
#' @param size For one SNP, window size around this SNP to compute correlations.
#'   Default is `100 / thr_r2` for clumping (0.2 -> 500; 0.1 -> 1000; 0.5 ->
#'   200). If `use_positions = FALSE`, this is a window in number of SNPs,
#'   otherwise it is a window in kb (genetic distance). Ideally, use positions,
#'   as they provide a more sensible approach.
#' @param use_positions boolean, if TRUE (the default), `size` is in kb, if
#'   FALSE size is the number of SNPs.
#' @param exclude Vector of SNP indices to exclude anyway. For example, can be
#'   used to exclude long-range LD regions (see Price et al. 2008). Another use
#'   can be for thresholding with respect to p-values associated with `S`. The
#'   indices are those of the loci of `.x` (whole numbers between 1 and the
#'   number of loci); a logical vector with one value per locus (`TRUE` for
#'   the loci to exclude) also works. Other values are an error.
#' @param min_shared the minimum number of individuals genotyped at both loci
#'   for their r^2 to be used. Default is `2`, as in PLINK (with fewer, r^2 is
#'   undefined).
#' @param insufficient what to do with pairs of loci genotyped together in
#'   fewer than `min_shared` individuals: `"keep"` (the default) both loci,
#'   or `"remove"` the less important one, as if they were linked. With
#'   `pca`, a locus genotyped in too few individuals to fit its regression is
#'   kept with `"keep"`, and removed with `"remove"` (unless alone on its
#'   chromosome, which is always kept).
#' @param pca optional [`gt_pca`] object (from [gt_pca()]) or numeric matrix
#'   with one row per individual (e.g. PC scores, or a `Q` matrix from
#'   [get_q_matrix()]) to adjust r^2 for population structure (see Details).
#'   Default is `NULL` (unadjusted r^2).
#' @param n_pca number of leading columns of `pca` to use; `NULL` (the
#'   default) uses all columns.
#' @param n_cores number of cores to be used.
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param return_id boolean on whether the id of SNPs to keep should be
#'   returned. It defaults to FALSE, which returns a vector of booleans (TRUE or
#'   FALSE)
#' @param ... currently not used.
#' @return a boolean vector indicating whether the SNP should be kept (if
#'   'return_id = FALSE', the default), else a vector of SNP indices to be kept
#'   (if 'return_id = TRUE')
#' @references Privé F., Aschard H., Ziyatdinov A. and Blum M.G.B. (2018)
#'   Efficient analysis of large-scale genome-wide data with two R packages:
#'   bigstatsr and bigsnpr. Bioinformatics 34: 2781-2787.
#'   \doi{10.1093/bioinformatics/bty185}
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
#' @rdname loci_ld_clump
#' @export
#' @seealso [bigsnpr::snp_clumping()], whose algorithm this function
#'   follows; [loci_ld_prune()] for pruning as in PLINK; [gt_pca()] and
#'   [get_q_matrix()] for `pca`.
#' @examplesIf all(rlang::is_installed(c("RhpcBLASctl", "data.table")))
#' \dontshow{
#' data.table::setDTthreads(2)
#' RhpcBLASctl::blas_set_num_threads(2)
#' RhpcBLASctl::omp_set_num_threads(2)
#' }
#' # (the example has missing genotypes, which do not need to be imputed)
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # To return a boolean vector indicating whether the SNP should be kept
#' example_gt %>% loci_ld_clump()
#' # To return a vector of SNP indices to be kept
#' example_gt %>% loci_ld_clump(return_id = TRUE)
#' # Ancestry-adjusted clumping accounting for the top 2 principal components
#' pca <- gt_pca(example_gt, k = 3, n_cores = 1)
#' example_gt %>% loci_ld_clump(pca = pca, n_pca = 2, n_cores = 1)
#'
loci_ld_clump <- function(.x, .col = "genotypes", ...) {
  UseMethod("loci_ld_clump", .x)
}

#' @export
#' @rdname loci_ld_clump
loci_ld_clump.tbl_df <- function(.x, .col = "genotypes", ...) {
  stopifnot_has_genotypes(.x)
  # check n_cores are available
  .col <- rlang::enquo(.col) %>%
    rlang::quo_get_expr() %>%
    rlang::as_string()
  # confirm that .col is "genotypes"
  if (.col != "genotypes") {
    stop("loci_ld_clump only works with the genotypes column")
  }
  ld_check_pca_ids(.x, ...)
  if (!inherits(.x$genotypes, "vctrs_bigSNP")) {
    # genotypes of another package: hand the column over to its method
    return(loci_ld_clump(ld_genotypes_with_ids(.x), ...))
  }
  loci_ld_clump_vec(ld_genotypes_with_ids(.x), tbl = .x, ...)
}


#' @export
#' @rdname loci_ld_clump
loci_ld_clump.vctrs_bigSNP <- function(
  .x,
  .col = "genotypes",
  S = NULL, # nolint
  thr_r2 = 0.2,
  size = 100 / thr_r2,
  exclude = NULL,
  use_positions = TRUE,
  min_shared = 2,
  insufficient = c("keep", "remove"),
  pca = NULL,
  n_pca = NULL,
  n_cores = tidypopgen_cores(),
  return_id = FALSE,
  ...
) {
  loci_ld_clump_vec(
    .x = .x,
    S = S,
    thr_r2 = thr_r2,
    size = size,
    exclude = exclude,
    use_positions = use_positions,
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

loci_ld_clump_vec <- function(
  .x,
  S = NULL, # nolint
  thr_r2 = 0.2,
  size = 100 / thr_r2,
  exclude = NULL,
  use_positions = TRUE,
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
  valid_thr <- is.numeric(thr_r2) && length(thr_r2) == 1L &&
    is.finite(thr_r2) && thr_r2 >= 0 && thr_r2 < 1
  if (!valid_thr) {
    stop("'thr_r2' should be at least 0, and less than 1")
  }
  valid_size <- is.numeric(size) && length(size) == 1L &&
    is.finite(size) && size > 0
  if (!valid_size) {
    stop("'size' should be a positive finite number")
  }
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

  # check that the loci have not been resorted
  # check that big_index in the loci table is an increasing sequence of indeces
  if (is.unsorted(show_loci(.x)$big_index, strictly = TRUE)) {
    stop(paste(
      "Your loci have been resorted; first save the new file backed",
      "matrix with `gt_update_backing_file()"
    ))
  }
  is_loci_table_ordered(.x, error_on_false = TRUE)

  loci <- show_loci(.x)
  n_loci <- nrow(loci)
  # the loci to exclude: indices of loci (a logical vector with one value
  # per locus, which earlier versions accepted, is turned into indices);
  # other values (out of range, not whole numbers, names) would otherwise
  # exclude nothing, or other loci, without an error
  if (is.logical(exclude) && length(exclude) == n_loci && !anyNA(exclude)) {
    exclude <- which(exclude)
  }
  if (length(exclude) > 0) {
    valid_exclude <- is.numeric(exclude) && !anyNA(exclude) &&
      all(exclude >= 1 & exclude <= n_loci & exclude == round(exclude))
    if (!valid_exclude) {
      stop(
        "'exclude' should be a vector of indices of loci (whole numbers ",
        "between 1 and ", n_loci, "), or a logical vector with one value ",
        "per locus"
      )
    }
  }
  # sex-aware plan when non-autosomal loci are present (NULL on autosomes)
  locus_types <- non_autosomal_locus_types(.x)
  plan <- if (is.null(locus_types)) {
    NULL
  } else {
    .sex_class_plan(.x, locus_types, tbl = tbl)
  }
  # the statistic to prioritise loci: by default, the minor allele
  # frequencies (of the genotyped individuals)
  if (is.null(S)) {
    S <- if (is.null(plan)) { # nolint
      loci_maf(.x, n_cores = n_cores)
    } else if (is.null(tbl)) {
      suppressMessages(loci_maf(.x, n_cores = n_cores))
    } else {
      suppressMessages(loci_maf(dplyr::ungroup(tbl), n_cores = n_cores))
    }
  } else if (length(S) == ncol(attr(.x, "fbm"))) {
    # (one value per column of the backing matrix)
    S <- S[loci$big_index] # nolint
  } else if (length(S) != n_loci) {
    stop("Length of 'S' must equal length(.gt_fbm_cols(.x)) or ncol(FBM).")
  }
  # the loci used: not excluded, and on a chromosome (loci with a missing
  # chromosome are in none, so they are not kept)
  used <- !is.na(loci$chromosome)
  used[exclude] <- FALSE
  used_id <- which(used)
  # the chromosomes, as runs of adjacent loci (checked above), each in
  # increasing position, split at PAR/non-PAR and PAR1/PAR2 boundaries
  chrom_runs <- .ld_chrom_runs(.x, loci, plan = plan, used_id = used_id)
  # the loci of each chromosome in order of importance (as bigsnpr, ties in
  # their order): one radix sort of all the loci, by chromosome and then by
  # decreasing importance
  chrom_code <- rep.int(seq_along(chrom_runs$times), chrom_runs$times)
  ord <- order(chrom_code, S[used_id],
    decreasing = c(FALSE, TRUE), method = "radix"
  )
  # clump each chromosome; the window is in bp, or in loci used (the loci of
  # a chromosome are consecutive among the loci used)
  pos_vec <- if (use_positions) loci$position[used_id] else seq_along(used_id)
  win_size <- if (use_positions) size * 1000 else size
  lc_used <- if (is.null(plan)) NULL else plan$locus_class[used_id]
  im_used <- if (is.null(plan)) NULL else plan$indiv_mode
  keep <- if (is.null(c_basis)) {
    ld_clump_cpp(
      BM = attr(.x, "fbm"),
      rowInd = vctrs::vec_data(.x),
      colInd = loci$big_index[used_id],
      chrom_size = chrom_runs$times,
      ordInd = ord,
      pos = pos_vec,
      size = win_size,
      thr = thr_r2,
      min_shared = min_shared,
      remove_insufficient = insufficient == "remove",
      pseudohaploid = pseudo,
      ncores = n_cores,
      locus_class = lc_used,
      indiv_mode = im_used
    )
  } else {
    ld_clump_pca_cpp(
      BM = attr(.x, "fbm"),
      rowInd = vctrs::vec_data(.x),
      colInd = loci$big_index[used_id],
      chrom_size = chrom_runs$times,
      ordInd = ord,
      pos = pos_vec,
      size = win_size,
      thr = thr_r2,
      min_shared = min_shared,
      remove_insufficient = insufficient == "remove",
      C = c_basis,
      ph_ind = ld_pseudohaploid_ind(.x, pseudo),
      ncores = n_cores,
      locus_class = lc_used,
      indiv_mode = im_used
    )
  }
  to_keep_id <- used_id[keep == 1L]

  if (return_id) {
    to_keep_id
  } else {
    keep_bool <- rep(FALSE, n_loci)
    keep_bool[to_keep_id] <- TRUE
    keep_bool
  }
}

# Check `min_shared`, the minimum number of individuals genotyped at both loci
# for their r^2 to be used (in loci_ld_clump() and loci_ld_prune()). It is
# passed to C++ as an integer, so it can be at most .Machine$integer.max: a
# larger value (or Inf) would become NA there, which sets no minimum at all
stopifnot_min_shared <- function(min_shared) {
  valid <- is.numeric(min_shared) && length(min_shared) == 1 &&
    !is.na(min_shared) && min_shared >= 2 &&
    min_shared <= .Machine$integer.max && min_shared == round(min_shared)
  if (!valid) {
    stop(
      "'min_shared' should be an integer of at least 2 (and at most ",
      ".Machine$integer.max)"
    )
  }
}
