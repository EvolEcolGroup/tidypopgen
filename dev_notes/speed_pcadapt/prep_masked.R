# A copy of HGDP650 with missing genotypes, for the pcadapt benchmarks: each
# individual gets a missing rate drawn uniformly in 0.1-0.4 (seeded), and
# each of its genotypes is set to missing with that probability; the loci
# with a single genotype among the individuals genotyped (which gt_pcadapt()
# can not test) are then dropped.
#   Rscript prep_masked.R <lib> <out_dir>
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(tidypopgen, lib.loc = args[1]))
out <- args[2]
x <- gt_load(file.path(Sys.getenv("BENCH_DATA"), "hgdp650.gt"))
# a full copy of the backing matrix, which is then masked in place
x0 <- gt_update_backingfile(x, backingfile = file.path(out, "hgdp_m0"),
                            quiet = TRUE)
G <- tidypopgen:::.gt_get_fbm(x0)
stopifnot(identical(G$code256[1:4], c(0, 1, 2, NA)))
n <- G$nrow
m <- G$ncol
set.seed(42)
rates <- stats::runif(n, 0.1, 0.4)
# blocks of loci: decode, mask, and write back the bytes (3 for missing)
for (j0 in seq(1, m, by = 20000)) {
  cols <- j0:min(m, j0 + 19999)
  v <- G[, cols]
  v[is.na(v)] <- 3
  v[stats::runif(length(v)) < rates] <- 3
  storage.mode(v) <- "integer"
  G[, cols] <- v
}
# drop the loci with a single genotype among those genotyped
cnt <- bigstatsr::big_counts(G)
cnt <- cnt[!is.na(rownames(cnt)), , drop = FALSE]
keep <- which(colSums(cnt > 0) >= 2)
cat("loci dropped:", m - length(keep), "\n")
x_m <- select_loci(x0, .sel_arg = keep)
x_m <- gt_update_backingfile(x_m, backingfile = file.path(out, "hgdp_m"),
                             quiet = TRUE)
gt_save(x_m, quiet = TRUE)
rm(x0, G)
invisible(gc())
unlink(file.path(out, c("hgdp_m0.bk", "hgdp_m0.rds")))
cat("individuals:", nrow(x_m), " loci:", count_loci(x_m), "\n")
cat("missing genotypes:", mean(loci_missingness(x_m, n_cores = 4)), "\n")
print(list.files(out))
