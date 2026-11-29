# Minimal reproducible examples of the failures found by the harness.
# Usage: TPG_LIB=<library> Rscript repro.R
lib <- Sys.getenv("TPG_LIB", .libPaths()[1])
suppressPackageStartupMessages({
  library(tidypopgen, lib.loc = lib)
  library(dplyr)
})
cat("tidypopgen from", lib, "\n")
show_err <- function(expr) {
  tryCatch(expr, error = function(e) cat("  Error:", conditionMessage(e), "\n"))
}

loci <- data.frame(
  name = paste0("rs", 1:6), chromosome = "1", position = (1:6) * 1000L,
  genetic_dist = 0, allele_ref = "A", allele_alt = "C"
)

# 1. pseudohaploids assigned with vctrs::vec_assign() (rows_update(),
# x[i, ] <- y, vec_assign()) into the diploids of pseudohaploid data -------
dos <- rbind(
  c(1, 0, 2, 1, 2, 0), # i1 diploid
  c(0, 1, 1, 2, 0, 2), # i2 diploid
  c(2, 0, 2, 0, 2, 2), # i3 pseudohaploid (no heterozygotes)
  c(0, 2, 0, 2, 2, 0) # i4 pseudohaploid
)
x <- gen_tibble(dos,
  indiv_meta = data.frame(id = paste0("i", 1:4), population = "a"),
  loci = loci, backingfile = tempfile(), quiet = TRUE
)
x <- gt_pseudohaploid(x, test_n_loci = NULL)
cat("\n1. label", show_ploidy(x), "; indiv_ploidy", indiv_ploidy(x), "\n")
d <- x[1:2, ] # the diploids: label 2
y <- x[3, c("id", "genotypes")] # pseudohaploid i3 ...
y$id <- "i1" # ... replaces i1
u <- rows_update(d, y, by = "id")
cat("rows_update(): label", show_ploidy(u), "(want -2); indiv_ploidy", indiv_ploidy(u), "\n")
cat("loci_alt_freq:", round(loci_alt_freq(u), 3), "\n")
cat("  want (i3 counts one allele, half its 0/2 dosage):",
  round((c(1, 0, 1, 0, 1, 1) + dos[2, ]) / 3, 3), "\n")
cat("indiv_het_obs (want an error for pseudohaploid data):\n")
show_err(print(indiv_het_obs(u)))
u2 <- d
u2[1, ] <- x[3, ]
cat("x[i, ] <- y: label", show_ploidy(u2), "(want -2)\n")
g <- vctrs::vec_assign(d$genotypes, 1L, x$genotypes[3])
cat("vec_assign(): label", show_ploidy(g), "(want -2)\n")
g2 <- d$genotypes
g2[1] <- x$genotypes[3]
cat("[<- method, for comparison: label", show_ploidy(g2), "\n")
s <- u[1, ] # the pseudohaploid alone
cat("its pseudohaploid alone: label", show_ploidy(s), "(want -2); loci_alt_freq",
  loci_alt_freq(s), "(frequencies of 2)\n")
cat("bind_rows() with the other pseudohaploid:\n")
show_err(invisible(bind_rows(s, x[4, ])))
cat("rows_upsert():\n")
y3 <- x[3:4, c("id", "population", "genotypes")]
y3$id <- c("i1", "new")
show_err(invisible(rows_upsert(d, y3, by = "id")))

# 2. gt_pca(method = "partial") refuses the diploids of mixed-ploidy data --
set.seed(2)
pl <- c(2, 2, 2, 2, 2, 4, 4)
dos2 <- t(sapply(pl, function(p) stats::rbinom(6, p, 0.5)))
m <- gen_tibble(dos2,
  indiv_meta = data.frame(id = paste0("m", 1:7), population = "a"),
  loci = loci, ploidy = pl, backingfile = tempfile(), quiet = TRUE
)
dm <- filter(m, indiv_ploidy(genotypes) == 2)
cat("\n2. diploids of mixed data: label", show_ploidy(dm), "\n")
show_err(print(dim(gt_pca(dm, k = 2, n_cores = 1)$u)))
cat("after gt_update_backingfile():\n")
show_err(print(dim(gt_pca(gt_update_backingfile(dm, quiet = TRUE), k = 2,
  n_cores = 1)$u)))

# 3. predict() projects polyploid and mixed-ploidy data -----------------------
set.seed(3)
dip <- gen_tibble(matrix(stats::rbinom(60, 2, 0.5), 10),
  indiv_meta = data.frame(id = paste0("d", 1:10), population = "a"),
  loci = loci, backingfile = tempfile(), quiet = TRUE
)
pca <- gt_pca(dip, k = 2, n_cores = 1)
tet <- gen_tibble(matrix(stats::rbinom(18, 4, 0.5), 3),
  indiv_meta = data.frame(id = paste0("t", 1:3), population = "a"),
  loci = loci, ploidy = 4, backingfile = tempfile(), quiet = TRUE
)
cat("\n3. predict() on tetraploids (label", show_ploidy(tet), "):\n")
show_err(print(predict(pca, new_data = tet)))
cat("predict() on mixed data (label", show_ploidy(m), "):\n")
show_err(print(predict(pca, new_data = m)))
