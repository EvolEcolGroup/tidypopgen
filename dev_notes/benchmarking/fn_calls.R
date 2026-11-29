# Evaluate an R expression K times on the genotypes `g` of a gen_tibble, for
# hardware counters (see count_all.sh and benchmarking.md).
#   Rscript fn_calls.R <lib> <expr> <K> [<gt file>]
# The gt file defaults to $COUNT_GT (e.g. a simulated 50 x 5M dataset, made
# with gen_tibble() from a random 0/1/2/NA matrix, to show per-locus costs).
# Prints a digest of the result, to check that the builds agree.
a <- commandArgs(TRUE)
suppressPackageStartupMessages(library(tidypopgen, lib.loc = a[1]))
gt <- if (length(a) > 3) a[4] else Sys.getenv("COUNT_GT")
x <- gt_load(gt)
g <- x$genotypes
e <- parse(text = a[2])[[1]]
for (k in seq_len(as.integer(a[3]))) r <- eval(e)
cat(digest::digest(r), "\n")
