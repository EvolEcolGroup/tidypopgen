# The steps of gt_pca(method = "partial") on a gen_tibble, timed one by one
# (the code of gt_pca() at 1.1.0.9003-9006). Environment: TPG_LIB (the -O2
# library), GT (the .gt file), NC (n_cores), K (components, default 10),
# MIN_GENO (keep the individuals with at least this many loci genotyped),
# SAVE_GRM (a file for the GRM), ENGINE ("blas", the default, which gives the
# double-precision reference that acc_float.R reads, as the runs of 29 Nov
# did with dev's "auto"; "auto" for the current default). The runs of 29 Nov 2026 (gt_pca.md) used
# dev 1.1.0.9003, whose grm_plink() took use_blas (from grm_use_blas())
# instead of engine (from grm_engine()).
suppressPackageStartupMessages(
  library(tidypopgen, lib.loc = Sys.getenv("TPG_LIB"))
)
nc <- as.integer(Sys.getenv("NC", "8"))
k <- as.integer(Sys.getenv("K", "10"))
ns <- asNamespace("tidypopgen")
tm <- function(label, expr) {
  t0 <- proc.time()
  val <- force(expr)
  el <- proc.time() - t0
  cat(sprintf("%-22s elapsed %8.2f s  user %9.1f s  (%s)\n", label,
              el[["elapsed"]], el[["user.self"]] + el[["user.child"]],
              format(Sys.time(), "%H:%M:%S")))
  val
}
cat("load:", system("uptime", intern = TRUE), "\n")
x <- tm("gt_load", gt_load(Sys.getenv("GT")))
x <- tm("autosomes_only", ns$.gt_autosomes_only(x))
min_geno <- as.numeric(Sys.getenv("MIN_GENO", "0"))
if (min_geno > 0) {
  geno <- readRDS("aadr_genotyped_per_indiv.rds")
  x <- tm("filter individuals", x[geno >= min_geno, ])
}
cat("n =", nrow(x), " m =", nrow(show_loci(x)), " n_cores =", nc,
    " BLAS threads before:", bigparallelr::get_blas_ncores(), "\n")
bigparallelr::set_blas_ncores(nc)
bs <- ns$grm_block_size(nrow(x))
engine <- ns$grm_engine(Sys.getenv("ENGINE", "blas"))
cat("block_size =", bs, " engine =", engine, "\n")
scaling <- tm("scaling (freqs)", ns$pca_scaling(x, NULL, nc))
col_ind <- show_loci(x)$big_index
m <- length(col_ind)
grm <- tm("grm_plink (num+den)", ns$grm_plink(x,
  center = scaling$center, scale = scaling$scale, n_cores = nc,
  block_size = bs, engine = engine
))
cat("missing genotypes:", attr(grm, "n_missing"),
    sprintf("(%.1f%%)", 100 * attr(grm, "n_missing") / (as.numeric(nrow(x)) * m)), "\n")
n_empty <- tm("nan check", sum(is.nan(grm[lower.tri(grm)])))
cat("pairs with no locus genotyped in both:", n_empty, "
")
if (nzchar(Sys.getenv("SAVE_GRM"))) tm("save grm", writeBin(as.vector(grm), Sys.getenv("SAVE_GRM")))
eig <- tm("eigs_sym", RSpectra::eigs_sym(grm, k, which = "LA"))
d <- sqrt(eig$values * m)
v <- tm("loadings", ns$grm_loadings_cpp(
  BM = ns$.gt_get_fbm(x), rowInd = ns$.gt_fbm_rows(x), colInd = col_ind,
  center = scaling$center, scale = scaling$scale, U = eig$vectors, d = d,
  block_size = bs, ncores = nc
))
v <- tm("loci names on v", {
  v <- ns$matrix_int_names(v); row_names(v) <- loci_names(x); v
})
tm("frobenius", m * sum(diag(grm)))
cat("eigenvalues:", signif(eig$values, 8), "\n")
cat("load:", system("uptime", intern = TRUE), "\n")
