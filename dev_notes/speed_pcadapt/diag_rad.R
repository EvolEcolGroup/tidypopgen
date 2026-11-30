# Which rad loci have the largest differences of t-scores from bigsnpr?
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(tidypopgen, lib.loc = args[1]))
pc_dir <- file.path(Sys.getenv("BENCH_ROOT"), "pcadapt", "data")
x <- gt_load(file.path(Sys.getenv("BENCH_ARTICLE_DATA"), "rad", "rad_default.gt"))
x <- select_loci(x, .sel_arg = dplyr::all_of(readRDS(file.path(pc_dir, "keep_rad.rds"))))
pca <- readRDS(file.path(pc_dir, "pca_rad.rds"))
G <- tidypopgen:::.gt_get_fbm(x)
cols <- show_loci(x)$big_index
rows <- vctrs::vec_data(x$genotypes)
U <- pca$u[, 1:5]
ts_new <- tidypopgen:::pcadapt_tscores_cpp(G, rows, cols, U, 0.5, 4)
nm <- attr(ts_new, "n_missing")
tested <- nm / length(rows) <= 0.5 & length(rows) - nm >= 3
ts_old <- bigsnpr:::multLinReg(G, rows, cols[tested], U, ncores = 4)
ts_n <- ts_new[tested, ]
rel <- abs(ts_n - ts_old) / abs(ts_old)
cat("quantiles of rel diff:\n"); print(quantile(rel, c(0.5, 0.9, 0.99, 0.999, 0.9999, 1)))
cat("loci with rel diff > 1e-10:", sum(rowSums(rel > 1e-10) > 0), "\n")
# r^2 = t^2 / (t^2 + n - 2): near-perfect fits amplify rounding
n_gen <- length(rows) - nm[tested]
r2 <- ts_old^2 / (ts_old^2 + n_gen - 2)
w <- order(rel, decreasing = TRUE)[1:10]
print(data.frame(t_old = ts_old[w], t_new = ts_n[w], rel = rel[w], n_gen = n_gen[(w - 1) %% nrow(ts_old) + 1],
                 one_minus_r2 = 1 - r2[w]))
cat("rel diff by 1 - r^2 class:\n")
cls <- cut(1 - r2, c(0, 1e-12, 1e-9, 1e-6, 1e-3, 1))
print(tapply(rel, cls, max))
print(table(cls))
# a high-precision reference for the worst value (Rmpfr if installed)
