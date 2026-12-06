# Verify bit-for-bit identical() parity between two installed tidypopgen
# libraries (typically dev vs speed_windows_tajima) across windows_*(),
# jackknife_*(), .window_definitions(), .jackknife_block_ids(), and
# .jackknife_weighted().
#
# Usage:
#   Rscript dev_notes/speed_windows_tajima/verify_parity.R <lib_dev> <lib_new>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript verify_parity.R <lib_dev> <lib_new>")
}
lib_dev <- normalizePath(args[1], mustWork = TRUE)
lib_new <- normalizePath(args[2], mustWork = TRUE)

tmp_dir <- tempfile("verify_wtaj_")
dir.create(tmp_dir, recursive = TRUE)
on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

worker_script <- file.path(tmp_dir, "worker.R")
writeLines(c(
  'args <- commandArgs(trailingOnly = TRUE)',
  'lib <- args[1]',
  'out_file <- args[2]',
  'work_dir <- args[3]',
  'suppressPackageStartupMessages(library(tidypopgen, lib.loc = lib))',
  'stopifnot(normalizePath(dirname(find.package("tidypopgen"))) == normalizePath(lib))',
  'results <- list()',
  '',
  '# 1. Small grouped gen_tibble with missing genotypes, empty group, multi-var',
  'set.seed(101)',
  'n_ind <- 18L',
  'n_loci <- 40L',
  'mat <- matrix(sample(c(0L, 1L, 2L, NA_integer_), n_ind * n_loci, replace = TRUE, prob = c(0.45, 0.3, 0.15, 0.1)), nrow = n_ind)',
  'mat[1:6, 5] <- NA_integer_',
  'mat[, 12] <- 0L',
  'mat[, 25] <- NA_integer_',
  'loci_df <- data.frame(',
  '  name = paste0("rs", seq_len(n_loci)),',
  '  chromosome = factor(rep(c("chr2", "chr1", "chr3", "chr4"), c(12, 15, 1, 12)), levels = c("chr1", "chr2", "chr3", "chr4", "chr_unused")),',
  '  position = c(sort(sample(1:500, 12, replace = TRUE)), sort(sample(100:800, 15, replace = TRUE)), 50L, sort(sample(1:300, 12, replace = TRUE))),',
  '  genetic_dist = c(seq(0, 2.2, length.out = 12), seq(0, 3.0, length.out = 15), 0.1, seq(0, 1.8, length.out = 12)),',
  '  allele_ref = "A",',
  '  allele_alt = "T"',
  ')',
  'indiv_df <- data.frame(',
  '  id = paste0("id", seq_len(n_ind)),',
  '  population = factor(rep(c("p1", "p2", "p3"), each = 6L), levels = c("p1", "p2", "p3", "p_empty")),',
  '  sex = rep(c("F", "M"), length.out = n_ind)',
  ')',
  'gt <- gen_tibble(x = mat, loci = loci_df, indiv_meta = indiv_df, allow_duplicates = TRUE, backingfile = file.path(work_dir, "gt1"), quiet = TRUE)',
  'gt_g <- dplyr::group_by(gt, population)',
  'gt_ge <- dplyr::group_by(gt, population, .drop = FALSE)',
  'gt_g2 <- dplyr::group_by(gt, population, sex)',
  'gt_one <- dplyr::group_by(dplyr::filter(gt, population == "p1"), population)',
  '',
  'for (unit in c("snp", "bp")) {',
  '  ws_list <- if (unit == "snp") list(c(3, 1), c(4, 2), c(5, 5), c(3, 6), c(1, 1)) else list(c(100, 50), c(100, 100), c(80, 150), c(200, 70))',
  '  for (ws_st in ws_list) {',
  '    ws <- ws_st[1]; st <- ws_st[2]',
  '    for (comp in c(FALSE, TRUE)) {',
  '      for (ml in c(1, min(2, ws))) {',
  '        tag <- sprintf("taj_%s_%d_%d_c%d_m%d", unit, ws, st, comp, ml)',
  '        results[[paste0(tag, "_ug_1c")]] <- windows_pop_tajimas_d(gt, window_size = ws, step_size = st, size_unit = unit, min_loci = ml, complete = comp, n_cores = 1L)',
  '        results[[paste0(tag, "_ug_2c")]] <- windows_pop_tajimas_d(gt, window_size = ws, step_size = st, size_unit = unit, min_loci = ml, complete = comp, n_cores = 2L)',
  '        results[[paste0(tag, "_one")]] <- windows_pop_tajimas_d(gt_one, window_size = ws, step_size = st, size_unit = unit, min_loci = ml, complete = comp, n_cores = 1L)',
  '        for (tp in c("matrix", "tidy", "list")) {',
  '          results[[paste0(tag, "_g_", tp, "_1c")]] <- windows_pop_tajimas_d(gt_g, type = tp, window_size = ws, step_size = st, size_unit = unit, min_loci = ml, complete = comp, n_cores = 1L)',
  '          results[[paste0(tag, "_g_", tp, "_2c")]] <- windows_pop_tajimas_d(gt_g, type = tp, window_size = ws, step_size = st, size_unit = unit, min_loci = ml, complete = comp, n_cores = 2L)',
  '          results[[paste0(tag, "_ge_", tp)]] <- windows_pop_tajimas_d(gt_ge, type = tp, window_size = ws, step_size = st, size_unit = unit, min_loci = ml, complete = comp, n_cores = 2L)',
  '          results[[paste0(tag, "_g2_", tp)]] <- windows_pop_tajimas_d(gt_g2, type = tp, window_size = ws, step_size = st, size_unit = unit, min_loci = ml, complete = comp, n_cores = 2L)',
  '        }',
  '      }',
  '    }',
  '    results[[sprintf("fst_%s_%d_%d", unit, ws, st)]] <- windows_pairwise_pop_fst(gt_g, window_size = ws, step_size = st, size_unit = unit, n_cores = 2L)',
  '    results[[sprintf("pbs_%s_%d_%d", unit, ws, st)]] <- windows_nwise_pop_pbs(gt_g, window_size = ws, step_size = st, size_unit = unit, n_cores = 2L)',
  '  }',
  '}',
  '',
  '# 2. Jackknife across snp, bp, cM',
  'for (unit in c("snp", "bp", "cM")) {',
  '  bs <- if (unit == "snp") 3 else if (unit == "bp") 120 else 0.7',
  '  tag <- sprintf("jk_%s", unit)',
  '  results[[paste0(tag, "_ug_1c")]] <- jackknife_pop_tajimas_d(gt, block_size = bs, size_unit = unit, n_cores = 1L)',
  '  results[[paste0(tag, "_ug_2c")]] <- jackknife_pop_tajimas_d(gt, block_size = bs, size_unit = unit, n_cores = 2L)',
  '  results[[paste0(tag, "_one")]] <- jackknife_pop_tajimas_d(gt_one, block_size = bs, size_unit = unit, n_cores = 1L)',
  '  for (tp in c("matrix", "tidy", "list")) {',
  '    results[[paste0(tag, "_g_", tp, "_1c")]] <- jackknife_pop_tajimas_d(gt_g, type = tp, block_size = bs, size_unit = unit, n_cores = 1L)',
  '    results[[paste0(tag, "_g_", tp, "_2c")]] <- jackknife_pop_tajimas_d(gt_g, type = tp, block_size = bs, size_unit = unit, n_cores = 2L)',
  '    results[[paste0(tag, "_ge_", tp)]] <- jackknife_pop_tajimas_d(gt_ge, type = tp, block_size = bs, size_unit = unit, n_cores = 2L)',
  '    results[[paste0(tag, "_g2_", tp)]] <- jackknife_pop_tajimas_d(gt_g2, type = tp, block_size = bs, size_unit = unit, n_cores = 2L)',
  '  }',
  '  results[[paste0(tag, "_fst")]] <- jackknife_pairwise_pop_fst(gt_g, block_size = bs, size_unit = unit, n_cores = 2L)',
  '  results[[paste0(tag, "_pbs")]] <- jackknife_nwise_pop_pbs(gt_g, block_size = bs, size_unit = unit, n_cores = 2L)',
  '  results[[paste0(tag, "_gen")]] <- jackknife_stats_generic(loci_missingness(gt), show_loci(gt), operator = "mean", block_size = bs, size_unit = unit)',
  '}',
  '',
  '# 3. Internal helpers on tricky chromosome types (non-contiguous, NAs, int, char, numeric)',
  'wd_fn <- tidypopgen:::.window_definitions',
  'jb_fn <- tidypopgen:::.jackknife_block_ids',
  'co_fn <- tidypopgen:::.chromosomes_in_order',
  'ci_fn <- tidypopgen:::.chromosome_index',
  'chrom_cases <- list(',
  '  fac_noncontig = factor(c("2", "2", "1", NA, "2", "1", "1", NA), levels = c("1", "2", "3")),',
  '  int_sorted = c(1L, 1L, 2L, 3L, 3L, 3L, 5L, 5L),',
  '  int_unsorted = c(3L, 3L, 1L, 1L, 2L, 2L, 2L, 4L),',
  '  int_noncontig = c(2L, 1L, NA_integer_, 2L, 1L, NA_integer_, 3L, 1L),',
  '  chr_noncontig = c("b", "a", NA_character_, "b", "a", NA_character_, "c", "a"),',
  '  chr_nonascii = c("ch\u00e91", "ch\u00e91", "chr2", "ch\u00e91", "chr2", "chr2", "chr3", "chr3"),',
  '  num_dbl = c(2.0, 2.0, 1.0, 1.0, 2.0, 1.0, 3.0, 3.0)',
  ')',
  'for (nm in names(chrom_cases)) {',
  '  ch <- chrom_cases[[nm]]',
  '  lt <- data.frame(chromosome = ch, position = c(10L, 20L, 15L, 30L, 40L, 25L, 5L, 50L), genetic_dist = c(0.1, 0.2, 0.15, 0.3, 0.4, 0.25, 0.05, 0.5))',
  '  # make positions sorted within each chromosome for window_definitions',
  '  lt_s <- lt',
  '  lt_s$position <- seq_len(nrow(lt)) * 10L',
  '  results[[paste0("co_", nm)]] <- co_fn(ch)',
  '  results[[paste0("ci_", nm)]] <- ci_fn(ch)',
  '  results[[paste0("wd_snp_", nm)]] <- wd_fn(lt_s, 2, 1, "snp", locus_windows = TRUE)',
  '  results[[paste0("wd_bp_", nm)]] <- wd_fn(lt_s, 25, 15, "bp", locus_windows = TRUE)',
  '  results[[paste0("wd_gap_", nm)]] <- wd_fn(lt_s, 10, 25, "bp", locus_windows = TRUE)',
  '  results[[paste0("wd_dblpos_", nm)]] <- wd_fn(transform(lt_s, position = as.numeric(position)), 25, 15, "bp", locus_windows = FALSE)',
  '  results[[paste0("jb_snp_", nm)]] <- jb_fn(lt, 2, "snp")',
  '  results[[paste0("jb_bp_", nm)]] <- jb_fn(lt, 20, "bp")',
  '  results[[paste0("jb_cm_", nm)]] <- jb_fn(lt, 0.2, "cM")',
  '}',
  '',
  '# 4. Many-contig RAD-like fixture (20k contigs, factor and integer chromosomes)',
  'set.seed(202)',
  'n_c <- 20000L',
  'lpc <- sample(1:3, n_c, replace = TRUE, prob = c(0.65, 0.25, 0.10))',
  'nl_rad <- sum(lpc)',
  'mat_rad <- matrix(sample(c(0L, 1L, 2L, NA_integer_), 16L * nl_rad, replace = TRUE, prob = c(0.5, 0.3, 0.1, 0.1)), nrow = 16L)',
  'pos_rad <- as.integer(unlist(lapply(lpc, function(k) sort(sample.int(400L, k)))))',
  'loci_rad_fac <- data.frame(name = paste0("r", seq_len(nl_rad)), chromosome = structure(rep(seq_len(n_c), lpc), levels = paste0("ctg_", seq_len(n_c)), class = "factor"), position = pos_rad, genetic_dist = 0, allele_ref = "A", allele_alt = "G")',
  'indiv_rad <- data.frame(id = paste0("s", 1:16), population = rep(paste0("g", 1:4), each = 4L))',
  'gt_rad <- gen_tibble(x = mat_rad, loci = loci_rad_fac, indiv_meta = indiv_rad, backingfile = file.path(work_dir, "rad_fac"), quiet = TRUE) |> dplyr::group_by(population)',
  'results$rad_fac_win_snp <- windows_pop_tajimas_d(gt_rad, window_size = 100, step_size = 50, size_unit = "snp", n_cores = 2L)',
  'results$rad_fac_win_bp <- windows_pop_tajimas_d(gt_rad, window_size = 200, step_size = 100, size_unit = "bp", n_cores = 2L)',
  'results$rad_fac_jk_snp <- jackknife_pop_tajimas_d(gt_rad, block_size = 10000, size_unit = "snp", n_cores = 2L)',
  'results$rad_fac_jk_bp <- jackknife_pop_tajimas_d(gt_rad, block_size = 200, size_unit = "bp", n_cores = 2L)',
  'results$rad_fac_fst_snp <- windows_pairwise_pop_fst(gt_rad, window_size = 100, step_size = 50, size_unit = "snp", n_cores = 2L)',
  'results$rad_fac_wsg_bp <- windows_stats_generic(loci_missingness(dplyr::ungroup(gt_rad)), show_loci(gt_rad), operator = "mean", window_size = 200, step_size = 100, size_unit = "bp")',
  '',
  '# Integer chromosomes (chromosomes_as_int style)',
  'gt_rad_int <- gt_rad',
  'attr(gt_rad_int$genotypes, "loci")$chromosome <- as.integer(show_loci(gt_rad)$chromosome)',
  'results$rad_int_win_snp <- windows_pop_tajimas_d(gt_rad_int, window_size = 100, step_size = 50, size_unit = "snp", n_cores = 2L)',
  'results$rad_int_win_bp <- windows_pop_tajimas_d(gt_rad_int, window_size = 200, step_size = 100, size_unit = "bp", n_cores = 2L)',
  'results$rad_int_jk_snp <- jackknife_pop_tajimas_d(gt_rad_int, block_size = 10000, size_unit = "snp", n_cores = 2L)',
  'results$rad_fac_win_snp_1c <- windows_pop_tajimas_d(gt_rad, window_size = 100, step_size = 50, size_unit = "snp", n_cores = 1L)',
  'results$rad_fac_win_snp_4c <- windows_pop_tajimas_d(gt_rad, window_size = 100, step_size = 50, size_unit = "snp", n_cores = 4L)',
  'results$rad_fac_jk_snp_1c <- jackknife_pop_tajimas_d(gt_rad, block_size = 10000, size_unit = "snp", n_cores = 1L)',
  'results$rad_fac_jk_snp_4c <- jackknife_pop_tajimas_d(gt_rad, block_size = 10000, size_unit = "snp", n_cores = 4L)',
  '',
  '# 5. Few-chromosome many-loci HGDP-like fixture (exercises multi-locus runs)',
  'set.seed(303)',
  'n_l_hg <- 12000L',
  'mat_hg <- matrix(sample(c(0L, 1L, 2L, NA_integer_), 24L * n_l_hg, replace = TRUE, prob = c(0.5, 0.3, 0.15, 0.05)), nrow = 24L)',
  'loci_hg <- data.frame(name = paste0("h", seq_len(n_l_hg)), chromosome = factor(rep(paste0("chr", 1:4), each = 3000L)), position = rep(seq_len(3000L) * 1000L, 4L), genetic_dist = 0, allele_ref = "C", allele_alt = "T")',
  'indiv_hg <- data.frame(id = paste0("hi", 1:24), population = rep(paste0("pop", 1:6), each = 4L))',
  'gt_hg <- gen_tibble(x = mat_hg, loci = loci_hg, indiv_meta = indiv_hg, backingfile = file.path(work_dir, "hg"), quiet = TRUE) |> dplyr::group_by(population)',
  'results$hg_win_snp_1c <- windows_pop_tajimas_d(gt_hg, window_size = 100, step_size = 50, size_unit = "snp", n_cores = 1L)',
  'results$hg_win_snp_4c <- windows_pop_tajimas_d(gt_hg, window_size = 100, step_size = 50, size_unit = "snp", n_cores = 4L)',
  'results$hg_win_bp <- windows_pop_tajimas_d(gt_hg, window_size = 100000, step_size = 50000, size_unit = "bp", n_cores = 4L)',
  'results$hg_jk_snp <- jackknife_pop_tajimas_d(gt_hg, block_size = 500, size_unit = "snp", n_cores = 4L)',
  'results$hg_jk_bp <- jackknife_pop_tajimas_d(gt_hg, block_size = 500000, size_unit = "bp", n_cores = 4L)',
  '',
  '# 6. Unsorted positions inside a contiguous chromosome for .jackknife_block_ids',
  'lt_unsort <- data.frame(chromosome = factor(c("c1", "c1", "c1", "c1", "c2", "c2")), position = c(250L, 50L, 260L, 60L, 120L, 20L), genetic_dist = c(2.5, 0.5, 2.6, 0.6, 1.2, 0.2))',
  'results$jb_unsort_bp <- jb_fn(lt_unsort, 100, "bp")',
  'results$jb_unsort_cm <- jb_fn(lt_unsort, 1, "cM")',
  '',
  '# 7. Pseudohaploid windows & jackknife',
  'gt_ps <- gt_pseudohaploid(dplyr::ungroup(gt), test_n_loci = NULL) |> dplyr::group_by(population)',
  'results$ps_win_snp <- windows_pop_tajimas_d(gt_ps, window_size = 4, step_size = 2, size_unit = "snp", n_cores = 2L)',
  'results$ps_jk_snp <- jackknife_pop_tajimas_d(gt_ps, block_size = 4, size_unit = "snp", n_cores = 2L)',
  '',
  'saveRDS(results, out_file)',
  'cat(sprintf("Saved %d results for %s\\n", length(results), lib))'
), worker_script)

res_dev_file <- file.path(tmp_dir, "res_dev.rds")
res_new_file <- file.path(tmp_dir, "res_new.rds")
dir.create(file.path(tmp_dir, "w_dev"))
dir.create(file.path(tmp_dir, "w_new"))

s1 <- system2("Rscript", c(worker_script, lib_dev, res_dev_file, file.path(tmp_dir, "w_dev")))
stopifnot(s1 == 0L)
s2 <- system2("Rscript", c(worker_script, lib_new, res_new_file, file.path(tmp_dir, "w_new")))
stopifnot(s2 == 0L)

res_dev <- readRDS(res_dev_file)
res_new <- readRDS(res_new_file)
stopifnot(identical(names(res_dev), names(res_new)))

n_fail <- 0L
for (nm in names(res_dev)) {
  if (!identical(res_dev[[nm]], res_new[[nm]])) {
    n_fail <- n_fail + 1L
    cat(sprintf("MISMATCH in %s:\n", nm))
    print(all.equal(res_dev[[nm]], res_new[[nm]], tolerance = 0))
  }
}
if (n_fail > 0L) {
  stop(sprintf("%d / %d parity checks FAILED", n_fail, length(res_dev)))
}
cat(sprintf("ALL %d / %d parity checks PASSED with identical()!\n", length(res_dev), length(res_dev)))
