# Time gt_pseudohaploid() on the AADR with the first 10k or all loci
suppressPackageStartupMessages(library(tidypopgen, lib.loc = Sys.getenv("TPG_LIB")))
tidypopgen_cores(as.integer(Sys.getenv("N_CORES")))
x <- gt_load(Sys.getenv("AADR_GT"))
n <- Sys.getenv("TEST_N")
test_n <- if (n == "all") NULL else as.numeric(n)
t0 <- proc.time()[["elapsed"]]
y <- gt_pseudohaploid(x, test_n_loci = test_n)
el <- proc.time()[["elapsed"]] - t0
cat(sprintf("%s\t%s\t%.3f\t%d\n", n, Sys.getenv("N_CORES"), el,
            sum(indiv_ploidy(y) == 1)))
