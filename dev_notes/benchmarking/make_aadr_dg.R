# Make a compact copy of the AADR ".DG" individuals (high-coverage diploid
# genomes, ~2,500 x 1.23M), so that their rows are contiguous in the backing
# file: read in place, a row subset of the 17,468-row AADR file touches every
# page of its 21.5 GB on each pass, which turns every kernel into a memory
# bandwidth test.
#   Rscript make_aadr_dg.R <lib>
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(tidypopgen, lib.loc = args[1]))
data_dir <- Sys.getenv("BENCH_DATA")
out <- file.path(data_dir, "aadr_dg")
if (!file.exists(paste0(out, ".gt"))) {
  x <- gt_load(Sys.getenv("BENCH_AADR_GT"))
  x <- x[grepl("\\.DG$", x$population), ]
  x <- gt_update_backingfile(x, backingfile = out, quiet = TRUE)
  gt_save(x, quiet = TRUE)
}
x <- gt_load(paste0(out, ".gt"))
print(dim(x))
print(table(indiv_ploidy(x)))
print(length(unique(x$population)))
