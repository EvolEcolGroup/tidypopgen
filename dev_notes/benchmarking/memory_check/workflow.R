# The workflow of the memory check (see README.md): a standard analysis of
# HGDP650, from the PLINK files to population statistics and export, one
# step after another. Each step writes its name to current_step before it
# starts, and a line to steps.csv when it ends (its time, and a hash of its
# result to compare builds), so that a step killed for going over the memory
# cap is known. run_check.sh runs it under the cap.
#
# Usage: Rscript workflow.R <lib> <bed> <populations> <out_dir> <n_cores>
args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
bed <- args[2]
pops_file <- args[3]
out_dir <- args[4]
n_cores <- as.integer(args[5])
suppressPackageStartupMessages(library(tidypopgen, lib.loc = lib))
work <- file.path(out_dir, "work")
steps_csv <- file.path(out_dir, "steps.csv")
cat("step,seconds,hash\n", file = steps_csv)

# run one step: log its name, time it, and record a hash of its result (a
# digest of the result that depends on the data, not on file paths)
step <- function(name, expr, digest = identity) {
  cat(name, "\n", sep = "", file = file.path(out_dir, "current_step"),
    append = TRUE)
  t0 <- proc.time()[["elapsed"]]
  value <- expr
  seconds <- proc.time()[["elapsed"]] - t0
  cat(sprintf("%s,%.2f,%s\n", name, seconds, rlang::hash(digest(value))),
    file = steps_csv, append = TRUE)
  invisible(value)
}

# read the PLINK files (writes the backing file)
hgdp <- step("gen_tibble",
  gen_tibble(bed, backingfile = file.path(work, "hgdp"), n_cores = n_cores,
    quiet = TRUE),
  digest = function(x) list(show_loci(x)$name, loci_alt_freq(x$genotypes))
)
pops <- utils::read.delim(pops_file)
hgdp$population <- pops$population[match(hgdp$id, pops$Id)]
hgdp <- dplyr::group_by(hgdp, population)

# quality control of individuals and loci, then filtering of loci
qc_indiv <- step("qc_report_indiv",
  qc_report_indiv(hgdp, n_cores = n_cores)
)
qc_loci <- step("qc_report_loci", qc_report_loci(hgdp, n_cores = n_cores))
hgdp <- step("select_loci_if",
  select_loci_if(hgdp, qc_loci$maf > 0.05 & qc_loci$missingness < 0.05),
  digest = function(x) show_loci(x)$name
)

# per-individual statistics and relatedness, on all the loci left
het <- step("indiv_het_obs", indiv_het_obs(hgdp, n_cores = n_cores))
king <- step("pairwise_king",
  pairwise_king(dplyr::ungroup(hgdp), as_matrix = TRUE, n_cores = n_cores)
)

# population statistics
fst <- step("pairwise_pop_fst",
  pairwise_pop_fst(hgdp, method = "Hudson", n_cores = n_cores)
)

# linkage disequilibrium: pruning, then clumping (kept)
pruned <- step("loci_ld_prune",
  loci_ld_prune(hgdp, window_size = 50, step_size = 5, thr_r2 = 0.2,
    n_cores = n_cores)
)
clumped <- step("loci_ld_clump",
  loci_ld_clump(hgdp, thr_r2 = 0.2, n_cores = n_cores)
)
hgdp <- select_loci_if(hgdp, clumped)

# PCA and DAPC
pca <- step("gt_pca", gt_pca(hgdp, k = 10, n_cores = n_cores),
  digest = function(x) round(x$d, 6)
)
dapc <- step("gt_dapc",
  gt_dapc(pca, pop = as.factor(hgdp$population), data = hgdp,
    n_cores = n_cores),
  digest = function(x) list(round(x$eig, 6), round(x$posterior, 6))
)

# a new backing file of the loci left, imputation, export and saving
hgdp <- step("gt_update_backingfile",
  gt_update_backingfile(hgdp, backingfile = file.path(work, "hgdp_clumped"),
    quiet = TRUE),
  digest = function(x) loci_alt_freq(x$genotypes)
)
hgdp <- step("gt_impute_simple",
  gt_impute_simple(hgdp, method = "mode", n_cores = n_cores),
  digest = function(x) {
    gt_set_imputed(x, set = TRUE)
    on.exit(gt_set_imputed(x, set = FALSE))
    loci_alt_freq(x$genotypes)
  }
)
plink_file <- step("gt_as_plink",
  gt_as_plink(hgdp, file = file.path(work, "hgdp_export"), type = "bed"),
  digest = function(x) tools::md5sum(x)[[1]]
)
saved <- step("gt_save", gt_save(hgdp, quiet = TRUE),
  digest = function(x) NULL
)
hgdp <- step("gt_load", gt_load(saved[1]),
  digest = function(x) loci_alt_freq(x$genotypes)
)
cat("done\n", file = file.path(out_dir, "current_step"), append = TRUE)
