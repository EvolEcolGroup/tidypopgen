# Diagnose loci_maf() on SGDP (20.8M loci): time, memory allocated and number
# of garbage collections per call, for one build (1 thread).
#   Rscript diag_maf.R <lib> <label>
a <- commandArgs(TRUE)
# the bench package (on manica01 it was installed in cr_sub/lib_extra)
extra <- Sys.getenv("BENCH_EXTRA_LIB", file.path(Sys.getenv("HOME"),
  "project_temp/claude/tidypopgen/cr_sub/lib_extra"))
.libPaths(c(extra, .libPaths()))
suppressPackageStartupMessages(library(tidypopgen, lib.loc = a[1]))
art_dir <- file.path(Sys.getenv("HOME"), "git/tidypopgen/vignettes/articles/data")
x <- gt_load(file.path(art_dir, "sgdp", "all_subset.gt"))
invisible(loci_maf(x, n_cores = 1))
gc()
b <- bench::mark(
  maf = loci_maf(x, n_cores = 1),
  freq = loci_alt_freq(x, n_cores = 1),
  iterations = 7, check = FALSE, memory = TRUE, filter_gc = FALSE
)
out <- data.frame(build = a[2], expr = as.character(b$expression),
  median_s = as.numeric(b$median), mem_alloc_MB = as.numeric(b$mem_alloc) / 2^20,
  n_gc = b$n_gc, n_itr = b$n_itr)
print(out, row.names = FALSE)
gcs <- b$gc
for (k in seq_along(gcs)) cat(out$expr[k], "gc levels:", paste(colSums(as.matrix(gcs[[k]])), collapse = " "), "\n")
