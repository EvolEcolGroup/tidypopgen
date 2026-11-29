# x$genotypes[i] <- NA on single-ploidy data: the label of the others.
# Usage: TPG_LIB=<library> Rscript repro_na_assign.R
suppressPackageStartupMessages({
  library(tidypopgen, lib.loc = Sys.getenv("TPG_LIB"))
  library(dplyr)
})
loci <- data.frame(name = paste0("rs", 1:6), chromosome = "1", position = (1:6) * 1000L,
  genetic_dist = 0, allele_ref = "A", allele_alt = "C")
set.seed(3)
x <- gen_tibble(matrix(stats::rbinom(36, 2, 0.5), 6),
  indiv_meta = data.frame(id = paste0("d", 1:6), population = "a"),
  loci = loci, backingfile = tempfile(), quiet = TRUE)
x$genotypes[1] <- NA
cat("label after x$genotypes[1] <- NA:", show_ploidy(x), "\n")
x <- x[-1, ]
cat("label after dropping that row:", show_ploidy(x), "\n")
r <- tryCatch(dim(pairwise_ibs(x, as_matrix = TRUE)), error = function(e) conditionMessage(e))
cat("pairwise_ibs:", r, "\n")
h <- gen_tibble(matrix(stats::rbinom(36, 1, 0.5), 6),
  indiv_meta = data.frame(id = paste0("h", 1:6), population = "a"),
  loci = loci, ploidy = 1, backingfile = tempfile(), quiet = TRUE)
h$genotypes[[1]] <- NA
cat("haploids: label after genotypes[[1]] <- NA:", show_ploidy(h), "\n")
r <- tryCatch(gt_update_backingfile(x[0, ], quiet = TRUE), error = function(e) conditionMessage(e))
cat("gt_update_backingfile() of an empty gen_tibble:", if (is.character(r)) r else "works", "\n")
