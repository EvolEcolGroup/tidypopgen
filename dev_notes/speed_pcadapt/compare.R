# Correctness of the new gt_pcadapt() against bigsnpr (what dev's
# gt_pcadapt() runs), on one dataset, in one session of the new library.
#   Rscript compare.R <lib> <dataset> <threads> [k]
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(tidypopgen, lib.loc = args[1]))
dataset <- args[2]
nc <- as.integer(args[3])
k <- if (length(args) > 3) as.integer(args[4]) else 5L
pc_dir <- file.path(Sys.getenv("BENCH_ROOT"), "pcadapt", "data")
x <- switch(dataset,
  hgdp = gt_load(file.path(Sys.getenv("BENCH_DATA"), "hgdp650.gt")),
  hgdp_m = gt_load(file.path(pc_dir, "hgdp_m.gt")),
  sgdp = gt_load(file.path(Sys.getenv("BENCH_ARTICLE_DATA"), "sgdp", "all_subset.gt")),
  rad = gt_load(file.path(Sys.getenv("BENCH_ARTICLE_DATA"), "rad", "rad_default.gt"))
)
x <- select_loci(x, .sel_arg = dplyr::all_of(readRDS(file.path(pc_dir, paste0("keep_", dataset, ".rds")))))
pca <- readRDS(file.path(pc_dir, paste0("pca_", dataset, ".rds")))
xa <- suppressMessages(tidypopgen:::.gt_autosomes_only(x))
G <- tidypopgen:::.gt_get_fbm(xa)
cols <- show_loci(xa)$big_index
rows <- vctrs::vec_data(xa$genotypes)
U <- pca$u[, 1:k, drop = FALSE]
tm <- function(expr) system.time(expr)[["elapsed"]]
RhpcBLASctl::blas_set_num_threads(nc)
options(bigstatsr.check.args = FALSE, bigstatsr.check.parallel.blas = FALSE)

# 1. t-scores: bigsnpr's multLinReg() on the loci tested, and the new kernel
t_new <- tm(ts_new <- tidypopgen:::pcadapt_tscores_cpp(G, rows, cols, U, 0.5, nc))
n_missing <- attr(ts_new, "n_missing")
n_na_ref <- tidypopgen:::.loci_n_missing(G, rows = rows, cols = cols, n_cores = nc)
stopifnot(identical(n_missing, n_na_ref))
tested <- n_missing / length(rows) <= 0.5 & length(rows) - n_missing >= 3
t_old <- tm(ts_old <- bigsnpr:::multLinReg(G, rows, cols[tested], U, ncores = nc))
ts_n <- ts_new[tested, , drop = FALSE]
attr(ts_new, "n_missing") <- NULL
stopifnot(all(is.na(ts_new[!tested, ])))
complete <- n_missing[tested] == 0
abs_d <- abs(ts_n - ts_old)
rel_d <- abs_d / abs(ts_old)
cat(sprintf("%s k=%d: %d loci tested (%d without missing genotypes)\n", dataset, k, sum(tested), sum(complete)))
cat(sprintf("t-scores: time old %.2f new %.2f (t=%d); identical %.4f of values; identical on complete loci: %s\n",
  t_old, t_new, nc, mean(ts_n == ts_old), isTRUE(all(ts_n[complete, ] == ts_old[complete, ]))))
cat(sprintf("t-scores: max abs diff %.3g, max rel diff %.3g\n", max(abs_d), max(rel_d)))

# 2. the robust distance on the same t-scores (bigutilsr vs new): identical?
if (k > 1) {
  t_d_old <- tm(d_old <- bigutilsr::dist_ogk(ts_old))
  t_d_new <- tm(d_new <- tidypopgen:::.dist_ogk(ts_old, nc))
  cat(sprintf("dist_ogk on bigsnpr's t-scores: time old %.2f new %.2f; identical: %s\n",
    t_d_old, t_d_new, identical(d_old, d_new)))
}

# 3. whole results: snp_pcadapt() (dev's computation) vs gt_pcadapt()
t_r_old <- tm(res_old <- bigsnpr::snp_pcadapt(G, U, rows, cols[tested], ncores = nc))
t_r_new <- tm(res_new <- gt_pcadapt(x, pca, k = k, n_cores = nc))
ref_file <- file.path(pc_dir, paste0("ref_", dataset, "_k", k, ".rds"))
if (file.exists(ref_file)) {
  ref <- readRDS(ref_file)
  cat("snp_pcadapt() scores identical to dev's gt_pcadapt():",
      identical(ref[!is.na(ref)], res_old$score), "\n")
}
s_new <- res_new$score[!is.na(res_new$score)]
s_old <- res_old$score
lp_new <- stats::predict(res_new)[!is.na(res_new$score)]
lp_old <- stats::predict(res_old)
lam <- function(r) environment(attr(r, "transfo"))$lamGC
cat(sprintf("whole: time old %.2f new %.2f; scores identical %s; max abs diff %.3g, max rel diff %.3g\n",
  t_r_old, t_r_new, identical(s_new, s_old), max(abs(s_new - s_old)), max(abs(s_new - s_old) / abs(s_old))))
cat(sprintf("lamGC old %.12g new %.12g (rel diff %.3g); log10 p: max abs diff %.3g, max rel diff %.3g\n",
  lam(res_old), lam(res_new), abs(lam(res_new) / lam(res_old) - 1),
  max(abs(lp_new - lp_old)), max(abs(lp_new - lp_old) / abs(lp_old))))
top <- function(s, n) order(s, decreasing = TRUE)[seq_len(n)]
cat("top 1000 ranking identical:", identical(top(s_new, 1000), top(s_old, 1000)),
    "; top 10000 set identical:", setequal(top(s_new, 10000), top(s_old, 10000)), "\n")
q_new <- stats::p.adjust(10^lp_new, method = "BH")
q_old <- stats::p.adjust(10^lp_old, method = "BH")
cat(sprintf("outliers p < 1e-5: old %d, identical %s; q < 0.1: old %d, identical %s\n",
  sum(lp_old < -5), identical(which(lp_new < -5), which(lp_old < -5)),
  sum(q_old < 0.1), identical(which(q_new < 0.1), which(q_old < 0.1))))
