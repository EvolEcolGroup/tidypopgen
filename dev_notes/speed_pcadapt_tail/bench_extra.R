# Extra suite for the speed_pcadapt_tail benchmark (sourced by
# dev_notes/benchmarking/bench_run.R through BENCH_EXTRA):
# - pcadapt_k5: full gt_pcadapt(k = 5) on hgdp, sgdp, rad
# - pcadapt_dist_ogk_k5: .dist_ogk() alone on the precomputed k = 5 t-scores
# - pcadapt_gc_k5: genomic control alone (.snp_gc() on the new branch,
#   bigsnpr::snp_gc() on dev) on the precomputed mhtest object
# - pcadapt_masked_k5: gt_pcadapt(k = 5) on hgdp_m (when dataset == "hgdp"
#   and hgdp_m.gt is present in $BENCH_ROOT/pcadapt/data)
#
# Reuses cached inputs in $BENCH_ROOT/pcadapt/data/ (keep_<key>.rds,
# pca_<key>.rds, ref_<key>_k5.rds) created by dev_notes/speed_pcadapt.
pc_dir <- file.path(Sys.getenv("BENCH_ROOT"), "pcadapt", "data")
dir.create(pc_dir, showWarnings = FALSE, recursive = TRUE)

pc_strip <- function(pca) {
  pca$v <- pca$v[1, , drop = FALSE]
  pca$center <- NULL
  pca$scale <- NULL
  pca$loci <- NULL
  pca
}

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

pc_ref <- function(d, k) {
  ref_file <- file.path(pc_dir, paste0("ref_", d$key, "_k", k, ".rds"))
  if (!file.exists(ref_file)) {
    stopifnot(grepl("lib_dev", find.package("tidypopgen")))
    res <- gt_pcadapt(d$x, d$pca, k = k, n_cores = nc)
    saveRDS(res$score, ref_file)
  }
  readRDS(ref_file)
}

pc_digest <- function(res, ref, k) {
  s <- res$score
  same_na <- identical(is.na(s), is.na(ref))
  rel <- abs(s - ref) / abs(ref)
  close <- same_na && max(rel, na.rm = TRUE) < 1e-6
  lam_gc <- environment(attr(res, "transfo"))$lamGC
  thr <- lam_gc * stats::qchisq(1e-5, df = k, lower.tail = FALSE)
  list(close = close, outliers = which(s > thr))
}

# Precompute t-scores and un-adjusted mhtest object untimed for step timings
pc_prep_steps <- function(d, ref_scores, k) {
  ns <- asNamespace("tidypopgen")
  xa <- suppressMessages(ns$.gt_autosomes_only(d$x))
  rows <- vctrs::vec_data(xa$genotypes)
  cols <- show_loci(xa)$big_index
  ts <- ns$pcadapt_tscores_cpp(
    BM = ns$.gt_get_fbm(xa),
    rowInd = rows,
    colInd = cols,
    U = d$pca$u[, seq_len(k), drop = FALSE],
    max_missing = 0.5,
    ncores = nc
  )
  n_missing <- attr(ts, "n_missing")
  attr(ts, "n_missing") <- NULL
  n_ind <- length(rows)
  tested <- n_missing / n_ind <= 0.5 & n_ind - n_missing >= 3
  if (!all(tested)) {
    ts <- ts[tested, , drop = FALSE]
  }
  dist_ref <- ref_scores[tested]
  fun_pred <- eval(parse(text = sprintf(
    "function(xtr) {
       stats::pchisq(xtr, df = %d, lower.tail = FALSE, log.p = TRUE) / log(10)
     }", k
  )))
  environment(fun_pred) <- baseenv()
  gwas <- structure(
    list(score = dist_ref),
    names = "score",
    row.names = c(NA_integer_, -length(dist_ref)),
    class = c("mhtest", "data.frame"),
    transfo = identity,
    predict = fun_pred
  )
  list(tscores = ts, dist_ref = dist_ref, gwas = gwas)
}

pc_main <- pc_setup(x, dataset)
pc_main_ref5 <- pc_ref(pc_main, 5)
pc_steps5 <- pc_prep_steps(pc_main, pc_main_ref5, 5)
pc_ns <- asNamespace("tidypopgen")

suites$pcadapt <- list(
  pcadapt_k5 = function() {
    res <- gt_pcadapt(pc_main$x, pc_main$pca, k = 5, n_cores = nc)
    pc_digest(res, pc_main_ref5, 5)
  },
  pcadapt_dist_ogk_k5 = function() {
    RhpcBLASctl::blas_set_num_threads(nc)
    d <- pc_ns$.dist_ogk(pc_steps5$tscores, n_cores = nc)
    rel <- max(
      abs(d - pc_steps5$dist_ref) / pmax(abs(pc_steps5$dist_ref), 1e-30)
    )
    list(close = rel < 1e-6, top = utils::head(order(d, decreasing = TRUE), 100L))
  },
  pcadapt_gc_k5 = function() {
    res <- if (exists(".snp_gc", envir = pc_ns, inherits = FALSE)) {
      pc_ns$.snp_gc(pc_steps5$gwas)
    } else {
      bigsnpr::snp_gc(pc_steps5$gwas)
    }
    signif(environment(attr(res, "transfo"))$lamGC, 12)
  }
)

hgdp_m_path <- file.path(pc_dir, "hgdp_m.gt")
if (dataset == "hgdp" && file.exists(hgdp_m_path)) {
  pc_m <- pc_setup(gt_load(hgdp_m_path), "hgdp_m")
  pc_m_ref5 <- pc_ref(pc_m, 5)
  suites$pcadapt$pcadapt_masked_k5 <- function() {
    res <- gt_pcadapt(pc_m$x, pc_m$pca, k = 5, n_cores = nc)
    pc_digest(res, pc_m_ref5, 5)
  }
}
