# One timed call of gt_pca(k = 10) on one dataset, in its own R process.
# Arguments: library, label, dataset (.gt), n_cores, engine ("default" for
# the default), output folder. Writes one line to <out>/times.tsv and the
# scores (rounded to 1e-12) to <out>/scores_<label>_<engine>_<data>.rds.
args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]; label <- args[2]; gt_file <- args[3]
n_cores <- as.integer(args[4]); engine <- args[5]; out <- args[6]
suppressPackageStartupMessages(library(tidypopgen, lib.loc = lib))
x <- gt_load(gt_file)
data_name <- sub("\\.gt$", "", basename(gt_file))
load_avg <- readLines("/proc/loadavg")
t0 <- proc.time()
pca <- if (engine == "default") {
  gt_pca(x, k = 10, n_cores = n_cores)
} else {
  gt_pca(x, k = 10, n_cores = n_cores, engine = engine)
}
el <- (proc.time() - t0)[["elapsed"]]
used <- if (is.null(pca$engine)) "blas(dev)" else pca$engine
saveRDS(list(d = pca$d, u = pca$u),
  file.path(out, sprintf("pca_%s_%s_%s_nc%d.rds", label, engine, data_name,
                         n_cores)))
cat(sprintf("%s\t%s\t%s\t%s\t%d\t%.2f\t%s\t%s\n", format(Sys.time()),
  label, data_name, engine, n_cores, el, used, load_avg),
  file = file.path(out, "times.tsv"), append = TRUE)
