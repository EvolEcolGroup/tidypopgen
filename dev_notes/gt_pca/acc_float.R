# The AADR GRM (individuals with >= 30k loci) with a single-precision engine
# (products over sub-blocks of 1,024 loci, summed in double) against the
# double-precision BLAS GRM saved by pca_breakdown.R, and the PCA (k = 10)
# of each. Environment: ENGINE ("internal", the default, or "blas_single"
# where R uses OpenBLAS). The run of 29 Nov 2026 (gt_pca.md) used the
# internal engine of dev 1.1.0.9003, whose grm_plink() took
# use_blas = FALSE instead of engine = "internal".
suppressPackageStartupMessages(library(tidypopgen, lib.loc = Sys.getenv("TPG_LIB")))
ns <- asNamespace("tidypopgen")
nc <- as.integer(Sys.getenv("NC", "23"))
x <- gt_load(Sys.getenv("GT"))
geno <- readRDS("aadr_genotyped_per_indiv.rds")
keep <- geno >= 30000
x <- x[keep, ]
n <- nrow(x)
m <- nrow(show_loci(x))
bigparallelr::set_blas_ncores(nc)
scaling <- ns$pca_scaling(x, NULL, nc)
t0 <- proc.time()
gf <- ns$grm_plink(x, center = scaling$center, scale = scaling$scale,
  n_cores = nc, block_size = ns$grm_block_size(n),
  engine = Sys.getenv("ENGINE", "internal"))
cat("float GRM (engine", Sys.getenv("ENGINE", "internal"), "):",
    (proc.time() - t0)[["elapsed"]], "s\n")
attributes(gf) <- list(dim = c(n, n))
writeBin(as.vector(gf), "grm_aadr30k_float.bin")
gd <- matrix(readBin("grm_aadr30k.bin", "double", n = n * n), n, n)
lt <- lower.tri(gd, diag = TRUE)
d <- (gf - gd)[lt]
ref <- gd[lt]
dg <- diag(gf) - diag(gd)
off <- lower.tri(gd)
cat(sprintf("GRM entries: max |diff| %.2e, RMS diff %.2e, max |diff| on diagonal %.2e\n",
  max(abs(d)), sqrt(mean(d^2)), max(abs(dg))))
cat(sprintf("off-diagonal entries: SD %.3e, median |entry| %.3e; diagonal: median %.4f\n",
  sd(gd[off]), median(abs(gd[off])), median(diag(gd))))
# sampling noise of an entry, about 1 / sqrt(n_ij) for unrelated pairs; n_ij
# approximated by geno_i geno_j / m
gk <- geno[keep]
nij <- outer(gk, gk) / m
cat(sprintf("approx. sampling SD of entries (1/sqrt(n_ij)): median %.2e, min %.2e\n",
  median(1 / sqrt(nij[off])), min(1 / sqrt(nij[off]))))
cat(sprintf("max |diff| / sampling SD: %.2e\n", max(abs((gf - gd)[off]) * sqrt(nij[off]))))
rm(nij, d, ref); invisible(gc())
k <- 10
ed <- RSpectra::eigs_sym(gd, k, which = "LA")
ef <- RSpectra::eigs_sym(gf, k, which = "LA")
cat("eigenvalues (double):", signif(ed$values, 8), "\n")
cat("eigenvalues, relative diff:", signif((ef$values - ed$values) / ed$values, 2), "\n")
sgn <- sign(colSums(ed$vectors * ef$vectors))
uf <- sweep(ef$vectors, 2, sgn, "*")
sd_ <- sqrt(ed$values * m)
sc_d <- sweep(ed$vectors, 2, sd_, "*")
sc_f <- sweep(uf, 2, sqrt(ef$values * m), "*")
cat("scores, max |diff| / SD of the PC:",
  signif(apply(abs(sc_f - sc_d), 2, max) / apply(sc_d, 2, sd), 2), "\n")
cat("scores, 1 - correlation:", signif(1 - diag(cor(sc_f, sc_d)), 2), "\n")
# the same comparison for a reference perturbation of the same GRM: the
# eigen solver itself, run with a different starting vector
set.seed(1)
ed2 <- RSpectra::eigs_sym(gd, k, which = "LA", opts = list(initvec = rnorm(n)))
u2 <- sweep(ed2$vectors, 2, sign(colSums(ed$vectors * ed2$vectors)), "*")
cat("eigen solver restart (double GRM), scores max |diff| / SD:",
  signif(apply(abs(sweep(u2, 2, sqrt(ed2$values * m), "*") - sc_d), 2, max) / apply(sc_d, 2, sd), 2), "\n")
