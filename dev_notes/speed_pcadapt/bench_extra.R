# Extra suite of the overnight job "pcadapt" (sourced by bench_run.R through
# BENCH_EXTRA): gt_pcadapt() with k = 5 on the dataset, and on hgdp also on
# a copy with 25% missing genotypes (hgdp_m, made by prep_masked.R).
#
# Untimed set-up, cached in $BENCH_ROOT/pcadapt/data/ by dataset (made with
# the baseline library, $BENCH_ROOT/lib_dev, before the timing):
# - keep_<key>.rds: the loci with at least two genotypes among the
#   individuals genotyped (gt_pcadapt() stops on the others: 48 on hgdp,
#   124,832 on sgdp, 735,183 on rad);
# - pca_<key>.rds: gt_pca(k = 10) of those loci (the default PCA of
#   genotypes with missing values), without its loadings, centres, scales
#   and loci table (gt_pcadapt() uses only the scores, and on sgdp they
#   take 2 GB);
# - ref_<key>_k5.rds: the scores of gt_pcadapt(k = 5) with the baseline
#   library.
#
# Digest: the new t-scores match bigsnpr's up to rounding (the sums are in a
# different order), so the timed functions return (a) whether the NA scores
# are the same and the largest relative difference of the scores from the
# baseline is below 1e-6 (the largest is 1.3e-8, on rad, at loci whose
# genotypes are fitted almost exactly; 0 on sgdp, whose genotypes are
# complete), and (b) the outliers (p < 1e-5, with the genomic control of the
# result); these are identical for the two builds if the results agree up
# to rounding.
pc_dir <- file.path(Sys.getenv("BENCH_ROOT"), "pcadapt", "data")

# a PCA without what gt_pcadapt() does not use and takes much space with
# millions of loci: the loadings (but their number of columns), the centres
# and scales, and the loci table
pc_strip <- function(pca) {
  pca$v <- pca$v[1, , drop = FALSE]
  pca$center <- NULL
  pca$scale <- NULL
  pca$loci <- NULL
  pca
}

# the gen_tibble without the loci gt_pcadapt() can not test, and its PCA
pc_setup <- function(x, key) {
  keep_file <- file.path(pc_dir, paste0("keep_", key, ".rds"))
  pca_file <- file.path(pc_dir, paste0("pca_", key, ".rds"))
  if (!file.exists(keep_file)) {
    cnt <- bigstatsr::big_counts(
      tidypopgen:::.gt_get_fbm(x),
      ind.row = vctrs::vec_data(x$genotypes),
      ind.col = show_loci(x)$big_index
    )
    cnt <- cnt[!is.na(rownames(cnt)), , drop = FALSE]
    saveRDS(which(colSums(cnt > 0) >= 2), keep_file)
  }
  x <- select_loci(x, .sel_arg = dplyr::all_of(readRDS(keep_file)))
  if (!file.exists(pca_file)) {
    pca <- gt_pca(x, k = 10, n_cores = nc)
    saveRDS(pc_strip(pca), pca_file)
  }
  list(x = x, pca = readRDS(pca_file), key = key)
}

# the reference scores (baseline library), made if missing
pc_ref <- function(d, k) {
  ref_file <- file.path(pc_dir, paste0("ref_", d$key, "_k", k, ".rds"))
  if (!file.exists(ref_file)) {
    stopifnot(grepl("lib_dev", find.package("tidypopgen")))
    res <- gt_pcadapt(d$x, d$pca, k = k, n_cores = nc)
    saveRDS(res$score, ref_file)
  }
  readRDS(ref_file)
}

# what the digest compares (see above)
pc_digest <- function(res, ref, k) {
  s <- res$score
  same_na <- identical(is.na(s), is.na(ref))
  rel <- abs(s - ref) / abs(ref)
  close <- same_na && max(rel, na.rm = TRUE) < 1e-6
  lam_gc <- environment(attr(res, "transfo"))$lamGC
  thr <- lam_gc * stats::qchisq(1e-5, df = k, lower.tail = FALSE)
  list(close = close, outliers = which(s > thr))
}

pc_main <- pc_setup(x, dataset)
pc_main_ref5 <- pc_ref(pc_main, 5)
suites$pcadapt <- list(
  pcadapt_k5 = function() {
    res <- gt_pcadapt(pc_main$x, pc_main$pca, k = 5, n_cores = nc)
    pc_digest(res, pc_main_ref5, 5)
  }
)
if (dataset == "hgdp") {
  pc_m <- pc_setup(gt_load(file.path(pc_dir, "hgdp_m.gt")), "hgdp_m")
  pc_m_ref5 <- pc_ref(pc_m, 5)
  suites$pcadapt$pcadapt_masked_k5 <- function() {
    res <- gt_pcadapt(pc_m$x, pc_m$pca, k = 5, n_cores = nc)
    pc_digest(res, pc_m_ref5, 5)
  }
}
