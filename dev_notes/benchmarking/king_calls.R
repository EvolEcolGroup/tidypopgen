# pairwise_king(x, as_matrix = TRUE) K times on a gen_tibble, as in the
# benchmark (bench_run.R), for hardware counters and profiles.
#   Rscript king_calls.R <lib> <n_cores> <K> <gt file>
a <- commandArgs(TRUE)
suppressPackageStartupMessages(library(tidypopgen, lib.loc = a[1]))
x <- gt_load(a[4])
for (k in seq_len(as.integer(a[3]))) {
  r <- pairwise_king(x, as_matrix = TRUE, n_cores = as.integer(a[2]))
}
cat(digest::digest(r), "\n")
