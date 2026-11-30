# Time the steps of the new gt_pcadapt() and of .dist_ogk() on one dataset.
#   Rscript profile_new.R <lib> <dataset> <threads>
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(tidypopgen, lib.loc = args[1]))
dataset <- args[2]
nc <- as.integer(args[3])
pc_dir <- file.path(Sys.getenv("BENCH_ROOT"), "pcadapt", "data")
x <- switch(dataset,
  hgdp = gt_load(file.path(Sys.getenv("BENCH_DATA"), "hgdp650.gt")),
  hgdp_m = gt_load(file.path(pc_dir, "hgdp_m.gt")),
  sgdp = gt_load(file.path(Sys.getenv("BENCH_ARTICLE_DATA"), "sgdp", "all_subset.gt")),
  rad = gt_load(file.path(Sys.getenv("BENCH_ARTICLE_DATA"), "rad", "rad_default.gt"))
)
x <- select_loci(x, .sel_arg = dplyr::all_of(readRDS(file.path(pc_dir, paste0("keep_", dataset, ".rds")))))
pca <- readRDS(file.path(pc_dir, paste0("pca_", dataset, ".rds")))
invisible(loci_missingness(x, n_cores = nc))
RhpcBLASctl::blas_set_num_threads(nc)
tm <- function(expr) system.time(expr)[["elapsed"]]
ns <- asNamespace("tidypopgen")
t <- c()
t["autosomes"] <- tm(xa <- suppressMessages(ns$.gt_autosomes_only(x)))
G <- ns$.gt_get_fbm(xa)
cols <- show_loci(xa)$big_index
rows <- vctrs::vec_data(xa$genotypes)
t["tscores"] <- tm(ts <- ns$pcadapt_tscores_cpp(G, rows, cols, pca$u[, 1:5], 0.5, nc))
nm <- attr(ts, "n_missing"); attr(ts, "n_missing") <- NULL
tested <- nm / length(rows) <= 0.5 & length(rows) - nm >= 3
t["subset"] <- tm(if (!all(tested)) ts <- ts[tested, , drop = FALSE])
t["anyNA"] <- tm(anyNA(ts))
z <- ts
for (k in 1:2) {
  t[paste0("step", k, "_cpp")] <- tm(step <- ns$ogk_step_cpp(z, ncores = nc))
  t[paste0("step", k, "_prod")] <- tm(z <- step$scaled %*% eigen(step$S, symmetric = TRUE)$vectors)
}
t["dist_cpp"] <- tm(d <- ns$ogk_dist_cpp(z, ncores = nc))
t["median_d"] <- tm(cdelta <- stats::median(d) / stats::qchisq(0.5, 5))
t["u_in"] <- tm(u_in <- ts[d < (stats::qchisq(0.9, 5) * cdelta), ])
t["wcov"] <- tm({wcenter <- colMeans(u_in); wcov <- crossprod(sweep(u_in, 2, wcenter, "-")) / nrow(u_in)})
t["mahalanobis"] <- tm(dist <- stats::mahalanobis(ts, wcenter, wcov))
t["dist_ogk_total"] <- tm(dist2 <- ns$.dist_ogk(ts, nc))
stopifnot(identical(dist, dist2))
t["pcadapt_from_tscores"] <- tm(res <- ns$.pcadapt_from_tscores(ts, nc))
t["gt_pcadapt"] <- tm(res2 <- gt_pcadapt(x, pca, k = 5, n_cores = nc))
print(round(t, 3))
cat("m =", nrow(ts), "\n")
