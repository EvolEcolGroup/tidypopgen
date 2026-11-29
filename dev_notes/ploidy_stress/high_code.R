# The diploids of mixed-ploidy data keep the code256 of the mixed FBM (0-4,
# missing = 5). Every function that accepts them must give the same result
# as on the same individuals stored as plain diploid data
# (gt_update_backingfile(), CODE_012). Usage: Rscript high_code.R
source(file.path(Sys.getenv("STRESS_DIR", "dev_notes/ploidy_stress"), "setup.R"))
set.seed(11)
pl <- rep(c(2, 2, 4), 10)
pseudo_run <- isTRUE(commandArgs(trailingOnly = TRUE)[1] == "pseudo")
if (pseudo_run) {
  # pseudohaploids among the diploids
  m <- make_gt("hc", pl, pseudo = rep(c(FALSE, TRUE, FALSE), 10))
  source(file.path(Sys.getenv("STRESS_DIR", "dev_notes/ploidy_stress"), "ops.R"))
  d <- op_pseudohaploid(dplyr::filter(m, indiv_ploidy(genotypes) == 2))
} else {
  m <- make_gt("hc", pl)
  d <- dplyr::filter(m, indiv_ploidy(genotypes) == 2)
}
u <- gt_update_backingfile(d, backingfile = tempfile("hcu_"), quiet = TRUE)
cat("labels", attr(d$genotypes, "ploidy"), attr(u$genotypes, "ploidy"),
  "; max code", max(attr(d$genotypes, "fbm")$code256, na.rm = TRUE),
  max(attr(u$genotypes, "fbm")$code256, na.rm = TRUE), "\n")
pca_ref <- gt_pca(u, k = 2, n_cores = 1)
dg <- dplyr::group_by(d, population)
ug <- dplyr::group_by(u, population)
fns <- list(
  loci_hwe = function(x) loci_hwe(x, n_cores = 1),
  indiv_inbreeding = function(x) indiv_inbreeding(x),
  indiv_het_obs = function(x) indiv_het_obs(x),
  pairwise_king = function(x) pairwise_king(x, as_matrix = TRUE, n_cores = 1),
  pairwise_ibs = function(x) pairwise_ibs(x, as_matrix = TRUE),
  pairwise_ibs_af = function(x) pairwise_ibs(x, as_matrix = TRUE, missing_correction = "allele_freq"),
  pairwise_grm = function(x) pairwise_grm(x, n_cores = 1),
  pairwise_allele_sharing = function(x) pairwise_allele_sharing(x, as_matrix = TRUE),
  windows_indiv_roh = function(x) windows_indiv_roh(x, window_snp = 5, min_snp = 3, min_kb = 1, n_cores = 1),
  loci_ld_clump = function(x) loci_ld_clump(x, thr_r2 = 0.2, size = 10, n_cores = 1),
  qc_report_loci = function(x) qc_report_loci(x, n_cores = 1),
  qc_report_indiv = function(x) qc_report_indiv(x),
  loci_pi = function(x) loci_pi(x),
  pop_fis = function(x) pop_fis(dplyr::group_by(x, population)),
  pop_het_exp = function(x) pop_het_exp(dplyr::group_by(x, population)),
  pop_het_obs = function(x) pop_het_obs(dplyr::group_by(x, population)),
  pairwise_pop_fst = function(x) pairwise_pop_fst(dplyr::group_by(x, population)),
  pairwise_pop_fst_hudson = function(x) pairwise_pop_fst(dplyr::group_by(x, population), method = "Hudson"),
  loci_alt_freq_grouped = function(x) loci_alt_freq(dplyr::group_by(x, population), type = "matrix"),
  gt_extract_f2 = function(x) {
    dir <- tempfile("f2hc_")
    gt_extract_f2(dplyr::group_by(x, population), outdir = dir, blgsize = 1000,
      maxmiss = 1, n_cores = 1, quiet = TRUE)
    admixtools::read_f2(dir)
  },
  pop_tajimas_d = function(x) pop_tajimas_d(dplyr::group_by(x, population)),
  pop_sfs = function(x) pop_sfs(dplyr::group_by(x, population)),
  gt_pca_random = function(x) {
    full <- loci_names(x)[colSums(is.na(show_genotypes(x))) == 0]
    abs(gt_pca(select_loci(x, dplyr::all_of(full)), k = 2, method = "random", n_cores = 1)$u)
  },
  predict = function(x) predict(pca_ref, new_data = x),
  gt_as_plink_ped = function(x) readLines(gt_as_plink(x, file = tempfile(), type = "ped")),
  indiv_missingness = function(x) indiv_missingness(x),
  loci_missingness = function(x) loci_missingness(x)
)
for (f in names(fns)) {
  a <- try_quiet(fns[[f]](d))
  b <- try_quiet(fns[[f]](u))
  status <- if (inherits(a, "error") && inherits(b, "error")) {
    paste("both error:", conditionMessage(a), "|", conditionMessage(b))
  } else if (inherits(a, "error")) {
    paste("ERROR on the high code only:", conditionMessage(a))
  } else if (inherits(b, "error")) {
    paste("error on CODE_012 only:", conditionMessage(b))
  } else {
    strip <- function(z) {
      if (is.data.frame(z)) z <- as.data.frame(lapply(z, function(v) if (is.numeric(v)) v else as.character(v)))
      z <- unclass(z)
      if (is.list(z)) z <- unlist(z[vapply(z, is.numeric, logical(1))])
      as.numeric(z)
    }
    same <- if (is.character(a)) identical(a, b) else
      isTRUE(all.equal(strip(a), strip(b), tolerance = 1e-6, check.attributes = FALSE))
    if (same) "same" else "DIFFERENT"
  }
  cat(sprintf("%-25s %s\n", f, status))
}
