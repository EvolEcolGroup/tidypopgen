# Test fixture for ancestry-adjusted loci_ld_prune() and loci_ld_clump(): a
# small structured 4-population diploid dataset with physical LD chains, exact
# MAF ties, and the outputs of PCAone (--print-r2, --ld-r2 pruning, and --clump
# clumping across multiple windows and thresholds).
#
# 64 diploid individuals across 4 structured populations (16 each), two
# chromosomes of 50 SNPs (100 SNPs in total, 2 kb apart) with multi-SNP LD
# chains and exact MAF ties (identical and allele-flipped).
#
# The checked-in outputs were made with PCAone v0.9.0 (the -P workflow of
# --print-r2, --ld-r2 and --clump needs v0.8.0 or later; earlier versions
# take residual files instead). Run from the package root, with PCAone
# v0.9.0 on the PATH (or in PCAONE):
#   PCAONE=/path/to/PCAone \
#     Rscript data-raw/validate/create_pcaone_ld_test_data.R
pcaone <- Sys.getenv("PCAONE", "PCAone")
# check the version of PCAone before anything else
ver_line <- system2(pcaone, "--help", stdout = TRUE)[1]
if (!grepl("(v0.9.0)", ver_line, fixed = TRUE)) {
  stop("this fixture was made with PCAone v0.9.0, not: ", ver_line)
}
devtools::load_all(quiet = TRUE)
# the files are written in a temporary folder, and replace those of the
# tests only when every step has succeeded
final_dir <- "tests/testthat/testdata/pcaone_ld"
out_dir <- tempfile("pcaone_ld_")
# (in R's temporary folder, removed when R exits)
dir.create(out_dir)

set.seed(202612)
sim_gt <- gt_simulate_bn(
  n_indiv = c(16, 16, 16, 16),
  n_loci = 150,
  fst = c(0.08, 0.15, 0.22, 0.30),
  backingfile = tempfile()
)
geno <- show_genotypes(sim_gt)
for (j in seq(1, 146, by = 5)) {
  for (off in 1:3) {
    flip <- stats::rbinom(nrow(geno), 1, 0.06 * off) == 1
    geno[!flip, j + off] <- geno[!flip, j]
  }
}
keep_poly <- colMeans(geno) / 2 >= 0.08 & colMeans(geno) / 2 <= 0.92
geno <- geno[, keep_poly][, 1:100]
# Exact MAF ties (identical and allele-flipped)
geno[, 16] <- geno[, 15]
geno[, 36] <- 2L - geno[, 35]

n <- nrow(geno)
m <- ncol(geno)
loci_df <- data.frame(
  name = paste0("snp", seq_len(m)),
  chromosome = rep(1:2, each = m / 2),
  position = rep(seq_len(m / 2) * 2000L, 2),
  genetic_dist = 0,
  allele_ref = "A",
  allele_alt = "G"
)
gt <- gen_tibble(
  x = geno,
  indiv_meta = data.frame(
    id = paste0("ind", seq_len(n)),
    population = sim_gt$population
  ),
  loci = loci_df,
  backingfile = tempfile(),
  quiet = TRUE
)
bfile <- file.path(out_dir, "pcaone_ld")
gt_as_plink(gt, file = paste0(bfile, ".bed"), type = "bed")

# 1. Exact GRM PCA (-d 3 -k 5)
pcs_pref <- file.path(out_dir, "pcs")
stopifnot(system2(
  pcaone,
  c("-b", bfile, "-d", "3", "-k", "5", "-n", "1", "-o", pcs_pref)
) == 0)

# 2. Pairwise ancestry-adjusted R2 (-k 3, within 15 kb)
r2_pref <- file.path(out_dir, "r2_k3")
stopifnot(system2(
  pcaone,
  c("-b", bfile, "-P", pcs_pref, "-k", "3", "--print-r2",
    "--ld-bp", "15000", "-n", "1", "-o", r2_pref)
) == 0)
# Store uncompressed plain text for tiny, fast test reads
r2_tab <- utils::read.table(paste0(r2_pref, ".ld.gz"), header = TRUE)
utils::write.table(
  r2_tab, paste0(r2_pref, ".ld"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
unlink(paste0(r2_pref, c(".ld.gz", ".log")))

# 3. Ancestry-adjusted LD pruning (-k 3, two window/threshold settings)
prune_cfg <- list(
  prune_w15kb_r02 = c("0.2", "15000"),
  prune_w40kb_r05 = c("0.5", "40000")
)
for (nm in names(prune_cfg)) {
  pr_pref <- file.path(out_dir, nm)
  stopifnot(system2(
    pcaone,
    c("-b", bfile, "-P", pcs_pref, "-k", "3",
      "--ld-r2", prune_cfg[[nm]][1],
      "--ld-bp", prune_cfg[[nm]][2],
      "-n", "1", "-o", pr_pref)
  ) == 0)
  kept <- utils::read.table(paste0(pr_pref, ".ld.prune.in"))[[2]]
  writeLines(kept, paste0(pr_pref, ".in"))
  unlink(paste0(pr_pref, c(".ld.prune.in", ".ld.prune.out", ".log")))
}

# 4. Ancestry-adjusted LD clumping (-k 3, two window/threshold settings)
set.seed(404)
pvals <- 10^(-stats::runif(m, 0.5, 8))
assoc_file <- file.path(out_dir, "assoc.tsv")
utils::write.table(
  data.frame(
    CHR = loci_df$chromosome,
    SNP = loci_df$name,
    BP = loci_df$position,
    P = signif(pvals, 8)
  ),
  assoc_file, sep = "\t", row.names = FALSE, quote = FALSE
)
clump_cfg <- list(
  clump_w15kb_r02 = c("0.2", "15000"),
  clump_w40kb_r05 = c("0.5", "40000")
)
for (nm in names(clump_cfg)) {
  cl_pref <- file.path(out_dir, nm)
  stopifnot(system2(
    pcaone,
    c("-b", bfile, "-P", pcs_pref, "-k", "3",
      "--clump", assoc_file,
      "--clump-p1", "1", "--clump-p2", "1",
      "--clump-r2", clump_cfg[[nm]][1],
      "--clump-bp", clump_cfg[[nm]][2],
      "-n", "1", "-o", cl_pref)
  ) == 0)
  cl_tab <- utils::read.table(paste0(cl_pref, ".p0.clump"), header = TRUE)
  writeLines(sort(cl_tab$SNP, method = "radix"), paste0(cl_pref, ".in"))
  unlink(paste0(cl_pref, c(".p0.clump", ".log")))
}

writeLines(ver_line, file.path(out_dir, "pcaone_version.txt"))
# Keep only .eigvecs from pcs.*
unlink(paste0(pcs_pref, c(".eigvals", ".eigvecs2", ".loadings", ".log",
                          ".mbim", ".sigvals")))

# every step succeeded: replace the files of the tests
dir.create(final_dir, showWarnings = FALSE, recursive = TRUE)
unlink(list.files(final_dir, full.names = TRUE))
stopifnot(all(file.copy(list.files(out_dir, full.names = TRUE), final_dir)))
