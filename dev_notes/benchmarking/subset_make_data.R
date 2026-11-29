# simulated diploid gen_tibbles (N individuals, 1000 loci, 300 populations),
# saved once and loaded by every build
lib <- commandArgs(TRUE)[1]
out_dir <- commandArgs(TRUE)[2]
suppressPackageStartupMessages(library(tidypopgen, lib.loc = lib))
n_loci <- 1000
for (n_ind in c(1000, 17000)) {
  set.seed(42)
  geno <- matrix(sample(c(0, 1, 2, NA), n_ind * n_loci, replace = TRUE,
                        prob = c(0.4, 0.4, 0.19, 0.01)), nrow = n_ind)
  loci <- data.frame(
    name = paste0("rs", seq_len(n_loci)),
    chromosome = rep(1:10, each = n_loci / 10),
    position = rep(seq_len(n_loci / 10) * 100L, 10),
    genetic_dist = 0,
    allele_ref = "A", allele_alt = "T"
  )
  meta <- data.frame(
    id = paste0("ind", seq_len(n_ind)),
    population = paste0("pop", sample(300, n_ind, replace = TRUE))
  )
  gt <- gen_tibble(geno, loci = loci, indiv_meta = meta, quiet = TRUE,
                   backingfile = file.path(out_dir, paste0("sim_", n_ind)))
  gt_save(gt, quiet = TRUE)
  cat(n_ind, "saved; ploidy", show_ploidy(gt), "\n")
}
