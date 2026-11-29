lib <- Sys.getenv("TPG_LIB")
suppressPackageStartupMessages({library(tidypopgen, lib.loc = lib); library(dplyr)})
loci <- data.frame(name = paste0("rs", 1:6), chromosome = "1", position = (1:6) * 1000L,
  genetic_dist = 0, allele_ref = "A", allele_alt = "C")
set.seed(4)
g1 <- matrix(stats::rbinom(36, 2, 0.5), 6); g1[c(1, 8, 15)] <- NA
g2 <- matrix(stats::rbinom(36, 2, 0.5), 6); g2[c(2, 9)] <- NA
a <- gen_tibble(g1, indiv_meta = data.frame(id = paste0("a", 1:6), population = "a"),
  loci = loci, backingfile = tempfile(), quiet = TRUE)
b <- gen_tibble(g2, indiv_meta = data.frame(id = paste0("b", 1:6), population = "b"),
  loci = loci, backingfile = tempfile(), quiet = TRUE)
a <- gt_impute_simple(a, method = "mode", n_cores = 1)
gt_set_imputed(a, set = TRUE)
m <- rbind(a, b, quiet = TRUE, backingfile = tempfile())
cat("merged: code256 is CODE_IMPUTE_PRED", identical(attr(m$genotypes, "fbm")$code256,
  bigsnpr::CODE_IMPUTE_PRED), "; gt_has_imputed", gt_has_imputed(m),
  "; missing genotypes", sum(is.na(show_genotypes(m))), "\n")
r <- tryCatch(gt_impute_simple(m, n_cores = 1), error = function(e) conditionMessage(e))
cat("gt_impute_simple(merged):", if (is.character(r)) r else "works", "\n")
r2 <- tryCatch(gt_impute_simple(gt_update_backingfile(m, quiet = TRUE), n_cores = 1),
  error = function(e) conditionMessage(e))
cat("after gt_update_backingfile():", if (is.character(r2)) r2 else "works", "\n")
