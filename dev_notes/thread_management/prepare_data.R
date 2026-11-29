# Simulated data for the measurements of thread use (threads_cpu.R):
# 4 populations (Balding-Nichols, F = 0.05) of 200 diploids, 150,000 loci on
# 10 chromosomes; a complete copy and one with 5% missing genotypes at random,
# each saved as a .gt file, and the complete copy as a PLINK .bed for the
# reader.
# Usage: Rscript prepare_data.R <library> <output folder>
args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
out <- args[2]
library(tidypopgen, lib.loc = lib)
dir.create(out, showWarnings = FALSE, recursive = TRUE)

set.seed(20261129)
n_pop <- 4
n_per_pop <- 200
n_loci <- 150000
n_chr <- 10
fst <- 0.05
# ancestral frequencies, and population frequencies drawn around them
p_anc <- stats::runif(n_loci, 0.05, 0.95)
geno <- matrix(0L, nrow = n_pop * n_per_pop, ncol = n_loci)
for (k in seq_len(n_pop)) {
  p_k <- stats::rbeta(
    n_loci, p_anc * (1 - fst) / fst, (1 - p_anc) * (1 - fst) / fst
  )
  rows <- (k - 1) * n_per_pop + seq_len(n_per_pop)
  # two alleles per individual and locus
  geno[rows, ] <- matrix(
    stats::rbinom(n_per_pop * n_loci, 2, rep(p_k, each = n_per_pop)),
    nrow = n_per_pop
  )
}
# drop loci that are monomorphic in the whole sample
keep <- colSums(geno) > 0 & colSums(geno) < 2 * nrow(geno)
geno <- geno[, keep]
n_loci <- ncol(geno)

indiv_meta <- data.frame(
  id = paste0("ind", seq_len(nrow(geno))),
  population = rep(paste0("pop", seq_len(n_pop)), each = n_per_pop)
)
chr <- rep(seq_len(n_chr), length.out = n_loci)
chr <- sort(chr)
loci <- data.frame(
  name = paste0("rs", seq_len(n_loci)),
  chromosome = as.character(chr),
  # one locus every 1 to 2 kb within each chromosome
  position = as.integer(stats::ave(
    sample(1000:2000, n_loci, replace = TRUE), chr,
    FUN = cumsum
  )),
  genetic_dist = 0,
  allele_ref = "A",
  allele_alt = "T"
)

complete <- gen_tibble(
  geno,
  indiv_meta = indiv_meta, loci = loci,
  backingfile = file.path(out, "complete"), quiet = TRUE
)
gt_save(complete, quiet = TRUE)
gt_as_plink(complete, file = file.path(out, "complete_plink"))

# 5% of the genotypes missing at random
geno[sample(length(geno), round(0.05 * length(geno)))] <- NA
missing <- gen_tibble(
  geno,
  indiv_meta = indiv_meta, loci = loci,
  backingfile = file.path(out, "missing"), quiet = TRUE
)
gt_save(missing, quiet = TRUE)
cat("individuals:", nrow(geno), " loci:", n_loci, "\n")
