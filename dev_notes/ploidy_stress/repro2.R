# Status of the failures of the first run (1-5) and new candidate failures,
# on the merged tip. Usage: TPG_LIB=<library> Rscript repro2.R
lib <- Sys.getenv("TPG_LIB", .libPaths()[1])
suppressPackageStartupMessages({
  library(tidypopgen, lib.loc = lib)
  library(dplyr)
})
show_err <- function(expr) {
  tryCatch(expr, error = function(e) cat("  Error:", conditionMessage(e), "\n"))
}
loci <- data.frame(
  name = paste0("rs", 1:6), chromosome = "1", position = (1:6) * 1000L,
  genetic_dist = 0, allele_ref = "A", allele_alt = "C"
)
dos <- rbind(c(1, 0, 2, 1, 2, 0), c(0, 1, 1, 2, 0, 2), c(2, 0, 2, 0, 2, 2), c(0, 2, 0, 2, 2, 0))
x <- gen_tibble(dos, indiv_meta = data.frame(id = paste0("i", 1:4), population = "a"),
  loci = loci, backingfile = tempfile(), quiet = TRUE) |> gt_pseudohaploid(test_n_loci = NULL)
d <- x[1:2, ]

cat("== 1. pseudohaploids into the diploids of pseudohaploid data\n")
y <- x[3, c("id", "genotypes")]
y$id <- "i1"
show_err({u <- rows_update(d, y, by = "id"); cat("  rows_update: label", show_ploidy(u), "\n")})
show_err({u2 <- d; u2[1, ] <- x[3, ]; cat("  x[i, ] <- y: label", show_ploidy(u2), "\n")})
show_err(cat("  vec_assign: label", show_ploidy(vctrs::vec_assign(d$genotypes, 1L, x$genotypes[3])), "\n"))
show_err(cat("  vec_c(.ptype): label", show_ploidy(vctrs::vec_c(x$genotypes[3], .ptype = d$genotypes)), "\n"))
show_err(cat("  rows_append(diploids first): label", show_ploidy(rows_append(d, x[3, ])), "\n"))
ra <- rows_append(x[3, ], d)
cat("  rows_append(pseudohaploids first): label", show_ploidy(ra), "freq", round(loci_alt_freq(ra), 3), "\n")
g <- d$genotypes
g[1] <- x$genotypes[3]
cat("  [<-: label", show_ploidy(g), "\n")
b <- bind_rows(d, x[3, ])
cat("  bind_rows: label", show_ploidy(b), "freq", round(loci_alt_freq(b), 3),
  "(want 0.4 0.2 0.8 0.6 0.6 0.6)\n")
cat("  edge: rows_append(diploids, empty pseudohaploid tibble):\n")
show_err(cat("   label", show_ploidy(rows_append(d, x[0, ])), "\n"))
cat("  edge: rows_append(diploids, pseudohaploid tibble whose rows are NA):\n")
xn <- right_join(x, data.frame(id = "nobody"), by = "id")
cat("   (label of that tibble", show_ploidy(xn), ")\n")
show_err(cat("   label", show_ploidy(rows_append(d, xn)), "\n"))

cat("== 2. predict()\n")
set.seed(3)
dip <- gen_tibble(matrix(stats::rbinom(60, 2, 0.5), 10),
  indiv_meta = data.frame(id = paste0("d", 1:10), population = "a"),
  loci = loci, backingfile = tempfile(), quiet = TRUE)
pca <- gt_pca(dip, k = 2, n_cores = 1)
tet <- gen_tibble(matrix(stats::rbinom(18, 4, 0.5), 3),
  indiv_meta = data.frame(id = paste0("t", 1:3), population = "a"),
  loci = loci, ploidy = 4, backingfile = tempfile(), quiet = TRUE)
show_err(print(predict(pca, new_data = tet)))
set.seed(2)
pl <- c(2, 2, 2, 2, 2, 4, 4)
m <- gen_tibble(t(sapply(pl, function(p) stats::rbinom(6, p, 0.5))),
  indiv_meta = data.frame(id = paste0("m", 1:7), population = "a"),
  loci = loci, ploidy = pl, backingfile = tempfile(), quiet = TRUE)
show_err(print(predict(pca, new_data = m)))
dm <- filter(m, indiv_ploidy(genotypes) == 2)
um <- gt_update_backingfile(dm, quiet = TRUE)
p1 <- predict(pca, new_data = dm)
p2 <- predict(pca, new_data = um)
cat("  predict on the diploids of mixed data, high code vs CODE_012 identical:",
  isTRUE(all.equal(unname(p1), unname(p2))), "\n")

cat("== 3. gt_pca(partial) and pairwise_grm(plink) on the diploids of mixed data\n")
show_err(gt_pca(dm, k = 2, n_cores = 1))
show_err(pairwise_grm(dm, method = "plink", n_cores = 1))
cat("  after gt_update_backingfile:", dim(gt_pca(um, k = 2, n_cores = 1)$u),
  dim(pairwise_grm(um, method = "plink", n_cores = 1)), "\n")

cat("== 4. NA rows\n")
dn <- right_join(dm, data.frame(id = c(dm$id, "ghost")), by = "id")
cat("  indiv_ploidy:", indiv_ploidy(dn), "\n")
show_err(loci_alt_freq(dn))

cat("== 5. rbind() of imputed data\n")
set.seed(4)
g1 <- matrix(stats::rbinom(36, 2, 0.5), 6); g1[c(1, 8, 15)] <- NA
g2 <- matrix(stats::rbinom(36, 2, 0.5), 6); g2[c(2, 9)] <- NA
a <- gen_tibble(g1, indiv_meta = data.frame(id = paste0("a", 1:6), population = "a"),
  loci = loci, backingfile = tempfile(), quiet = TRUE)
b2 <- gen_tibble(g2, indiv_meta = data.frame(id = paste0("b", 1:6), population = "b"),
  loci = loci, backingfile = tempfile(), quiet = TRUE)
a <- gt_impute_simple(a, method = "mode", n_cores = 1)
gt_set_imputed(a, set = TRUE)
mm <- rbind(a, b2, quiet = TRUE, backingfile = tempfile())
raw <- attr(mm$genotypes, "fbm")$copy(code = as.numeric(0:255))[, ]
cat("  merged CODE_012:", identical(attr(mm$genotypes, "fbm")$code256, bigsnpr::CODE_012),
  "; missing:", sum(is.na(show_genotypes(mm))), "(want 5); bytes:", sort(unique(as.vector(raw))), "\n")
show_err({mi <- gt_impute_simple(mm, n_cores = 1); cat("  imputable again: TRUE\n")})

cat("== 6. new: genotypes[i] <- NA on single-ploidy data\n")
for (nm in c("dip", "tet")) {
  z <- get(nm)
  z$genotypes[1] <- NA
  cat("  ", nm, ": label after genotypes[1] <- NA:", show_ploidy(z), "(was", show_ploidy(get(nm)), ")\n")
  z2 <- get(nm)
  z2$genotypes[[2]] <- NA
  cat("  ", nm, ": label after genotypes[[2]] <- NA:", show_ploidy(z2), "\n")
  z3 <- z[-1, ]
  cat("  ", nm, ": ... and after dropping the NA row:", show_ploidy(z3), "\n")
}
z <- dip
z$genotypes[1] <- NA
z <- z[-1, ]
show_err(print(dim(pairwise_ibs(z, as_matrix = TRUE))))
show_err(print(dim(gt_pca(z, k = 2, n_cores = 1)$u)))
show_err(print(length(indiv_het_obs(z))))

cat("== 7. gt_as_plink(type = 'ped'/'raw') on the diploids of mixed data\n")
for (ty in c("ped", "raw")) {
  f <- tempfile()
  r <- tryCatch(gt_as_plink(dm, file = f, type = ty), error = function(e) e)
  if (inherits(r, "error")) {
    cat("  ", ty, "error:", conditionMessage(r), "\n")
  } else {
    r2 <- gt_as_plink(um, file = tempfile(), type = ty)
    l1 <- readLines(r)
    l2 <- readLines(r2)
    cat("  ", ty, "same as after gt_update_backingfile:", identical(l1, l2), "\n")
  }
}
