# Regression tests for sex-chromosome, polyploidy, mixed-ploidy, CODE_DOSAGE,
# and VCF/PLINK/Ancestry bug fixes (B01-B24, B26-B27, B29-B31, B55.1).

make_cr_gt <- function(geno, loci, indiv_meta, ploidy = 2L, td = NULL) {
  if (is.null(td)) {
    td <- tempfile("cr_gt_")
    dir.create(td, recursive = TRUE)
  }
  gen_tibble(
    geno,
    loci = loci,
    indiv_meta = indiv_meta,
    ploidy = ploidy,
    backingfile = tempfile("bk_", tmpdir = td),
    quiet = TRUE
  )
}

make_sex_gt <- function(td) {
  # 4 females + 4 males, 4 autosomes + 3 X + 2 Y + 2 MT
  geno <- matrix(
    c(
      # autosomes (4)     X (3)      Y (2)    MT (2)
      0, 1, 2, 0,         0, 1, 2,   NA, NA,  0, 2,
      1, 2, 0, 1,         1, 2, 0,   NA, NA,  2, 0,
      2, 0, 1, 2,         2, 0, 1,   NA, NA,  0, 0,
      0, 2, 1, 0,         0, 1, 2,   NA, NA,  2, 2,
      1, 1, 0, 2,         0, 2, 0,   0,  2,   0, 2,
      2, 0, 1, 1,         2, 0, 2,   2,  0,   2, 0,
      0, 2, 2, 0,         0, 2, 2,   0,  0,   0, 2,
      1, 0, 1, 2,         2, 0, 0,   2,  2,   2, 2
    ),
    nrow = 8L,
    ncol = 11L,
    byrow = TRUE
  )
  loci <- data.frame(
    name = paste0("rs", seq_len(11L)),
    chromosome = c(
      rep("1", 4L), rep("X", 3L), rep("Y", 2L), rep("MT", 2L)
    ),
    position = c(
      100L, 200L, 300L, 400L,
      1000L, 2000L, 3000L,
      500L, 600L,
      10L, 20L
    ),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(
    id = paste0("ind", seq_len(8L)),
    population = rep(c("p1", "p2"), times = 4L),
    sex = c(rep("female", 4L), rep("male", 4L))
  )
  make_cr_gt(geno, loci, indiv, td = td)
}

test_that("B01: write_sfs respects sex chroms, pure X, mixed X+Y, Y boot", {
  td <- tempfile("b01_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_sex_gt(td)
  gt_g <- gt %>% dplyr::group_by(population)
  sfs_auto <- suppressMessages(pop_sfs(gt_g, type = "array"))
  out_auto <- file.path(td, "auto")
  expect_message(
    write_sfs(gt_g, out_dir = out_auto, format = "fastsimcoal2"),
    "sex|autosomal|mitochondrial",
    ignore.case = TRUE
  )
  f_auto <- list.files(
    out_auto, pattern = "^p1_MAFpop0\\.obs$", full.names = TRUE
  )
  expect_equal(length(f_auto), 1L)
  vals_auto <- as.numeric(
    strsplit(trimws(readLines(f_auto[1L])[3L]), "\\s+")[[1L]]
  )
  # Pop 1 has 4 diploid individuals -> 8 autosomal alleles -> 9 bins
  expect_equal(length(vals_auto), 9L)
  expect_equal(sum(vals_auto), 4)

  # Pure X: each pop has 2 females (4) + 2 males (2) = 6 alleles -> 7 bins each
  gt_x <- gt_g %>% select_loci(5:7)
  out_x <- file.path(td, "x_only")
  suppressMessages(write_sfs(gt_x, out_dir = out_x, format = "fastsimcoal2"))
  f_x <- list.files(
    out_x, pattern = "^p1_MAFpop0\\.obs$", full.names = TRUE
  )
  vals_x <- as.numeric(strsplit(trimws(readLines(f_x[1L])[3L]), "\\s+")[[1L]])
  expect_equal(length(vals_x), 7L)
  expect_equal(sum(vals_x), 3)

  # Mixed non-autosomal X + Y must error
  gt_xy <- gt_g %>% select_loci(5:9)
  expect_error(
    write_sfs(gt_xy, out_dir = file.path(td, "xy"), format = "fastsimcoal2")
  )

  # Non-recombining Y bootstrap warns
  gt_y <- gt_g %>% select_loci(8:9)
  expect_warning(
    suppressMessages(
      write_sfs(
        gt_y,
        out_dir = file.path(td, "y_boot"),
        format = "fastsimcoal2",
        n_bootstrap = 2L,
        bootstrap_block_size = 1L,
        bootstrap_size_unit = "snp"
      )
    ),
    "recombin",
    ignore.case = TRUE
  )
})

test_that("B02: PCA-adjusted LD avoids over-scaling pseudohaploids on X/Y", {
  td <- tempfile("b02_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  set.seed(42L)
  n_ind <- 24L
  # Build 2 correlated Y loci in males
  g1 <- sample(c(0L, 2L), n_ind, replace = TRUE)
  g2 <- g1
  g2[c(1L, 5L, 9L)] <- 2L - g2[c(1L, 5L, 9L)]
  geno_y2 <- rbind(cbind(g1, g2), matrix(c(0L, 0L, 2L, 2L), 2L, 2L))
  loci_y <- data.frame(
    name = c("y1", "y2"),
    chromosome = c("Y", "Y"),
    position = c(100L, 200L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv2 <- data.frame(
    id = paste0("m", seq_len(n_ind + 2L)),
    sex = rep("male", n_ind + 2L)
  )
  gt_dip2 <- make_cr_gt(geno_y2, loci_y, indiv2, ploidy = 2L, td = td)

  # Build pseudohaploid dataset: rows 1:24 have 0/2 on autosome (pseudohaploid),
  # rows 25:26 have 1 on autosome (diploid) -> gt_pseudohaploid sets ploidy=-2
  geno_mix <- cbind(c(rep(0L, n_ind), 1L, 1L), geno_y2)
  loci_mix <- data.frame(
    name = c("a1", "y1", "y2"),
    chromosome = c("1", "Y", "Y"),
    position = c(10L, 100L, 200L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  gt_ph_all <- make_cr_gt(geno_mix, loci_mix, indiv2, ploidy = 2L, td = td)
  gt_ph_all <- suppressMessages(gt_pseudohaploid(gt_ph_all))
  gt_ph_y <- gt_ph_all %>% select_loci(2:3)

  scores <- matrix(seq_len(n_ind + 2L) / (n_ind + 2L), ncol = 1L)
  rownames(scores) <- indiv2$id
  # True partial r^2 on Y is ~0.58; with 4x inflation bug in lib_dev, thr_r2 =
  # 0.90 still prunes y2! With the fix, y2 is kept at thr_r2 = 0.90.
  keep_dip <- loci_ld_prune(
    gt_dip2, window_size = 10L, step_size = 1L, thr_r2 = 0.90, pca = scores
  )
  keep_ph <- loci_ld_prune(
    gt_ph_y, window_size = 10L, step_size = 1L, thr_r2 = 0.90, pca = scores
  )
  expect_identical(keep_dip, c(TRUE, TRUE))
  expect_identical(keep_ph, keep_dip)

  # Also check X chromosome with heterogametic males marked pseudohaploid
  loci_x <- loci_mix
  loci_x$chromosome <- c("1", "X", "X")
  gt_x_dip <- make_cr_gt(geno_mix, loci_x, indiv2, ploidy = 2L, td = td) %>%
    select_loci(2:3)
  gt_x_ph <- make_cr_gt(geno_mix, loci_x, indiv2, ploidy = 2L, td = td)
  gt_x_ph <- suppressMessages(gt_pseudohaploid(gt_x_ph)) %>% select_loci(2:3)
  keep_x_dip <- loci_ld_prune(
    gt_x_dip, window_size = 10L, step_size = 1L, thr_r2 = 0.90, pca = scores
  )
  keep_x_ph <- loci_ld_prune(
    gt_x_ph, window_size = 10L, step_size = 1L, thr_r2 = 0.90, pca = scores
  )
  expect_identical(keep_x_dip, c(TRUE, TRUE))
  expect_identical(keep_x_ph, keep_x_dip)
})

test_that("B03: unadjusted LD on X with pseudohaploid does not inflate r^2", {
  td <- tempfile("b03_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  n_m <- 20L
  x1 <- rep(c(0L, 2L), times = n_m / 2L)
  x2 <- x1
  x2[c(1L, 2L, 3L, 4L)] <- 2L - x2[c(1L, 2L, 3L, 4L)]
  # r = 0.6 -> r^2 = 0.36; in lib_dev, bug inflates by ((22 + 20) / 22)^2 ~ 3.64
  # -> r^2 ~ 1.31, wrongly pruning x2 even at thr_r2 = 0.80!
  geno <- cbind(
    c(1L, 1L, rep(0L, n_m)),
    c(0L, 2L, x1),
    c(0L, 2L, x2)
  )
  loci <- data.frame(
    name = c("a1", "x1", "x2"),
    chromosome = c("1", "X", "X"),
    position = c(10L, 100L, 200L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(
    id = paste0("i", seq_len(n_m + 2L)),
    sex = c("female", "female", rep("male", n_m))
  )
  gt <- make_cr_gt(geno, loci, indiv, ploidy = 2L, td = td)
  gt <- suppressMessages(gt_pseudohaploid(gt)) %>% select_loci(2:3)
  keep <- loci_ld_prune(gt, window_size = 10L, step_size = 1L, thr_r2 = 0.80)
  expect_identical(keep, c(TRUE, TRUE))
})

test_that("B04: windows_pairwise_pop_fst uses both_valid = TRUE", {
  td <- tempfile("b04_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Pure Y dataset: pop1 has 1 male (n_al = 1) at locus 1 (fixed ref in both
  # pops -> num = NaN, den = 0), and fixed opposite alleles at locus 2
  # (num = 1, den = 1). With both_valid = FALSE (lib_dev), mean(num)/mean(den)
  # = 1.0 / 0.5 = 2.0 > 1! With both_valid = TRUE (lib_new), Fst = 1.0.
  geno <- matrix(
    c(
      0,  0,
      NA, 0,
      0,  2,
      0,  2
    ),
    nrow = 4L,
    ncol = 2L,
    byrow = TRUE
  )
  loci <- data.frame(
    name = c("y1", "y2"),
    chromosome = c("Y", "Y"),
    position = c(100L, 200L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(
    id = paste0("m", 1:4),
    population = c("p1", "p1", "p2", "p2"),
    sex = rep("male", 4L)
  )
  gt <- make_cr_gt(geno, loci, indiv, td = td) %>% dplyr::group_by(population)
  win <- windows_pairwise_pop_fst(
    gt,
    method = "Hudson",
    size_unit = "snp",
    window_size = 2L,
    step_size = 2L,
    min_loci = 1L
  )
  gw <- pairwise_pop_fst(gt, method = "Hudson", type = "pairwise")
  expect_equal(win$fst_p1.p2[1L], unname(gw[1L, 2L]))
  expect_lte(win$fst_p1.p2[1L], 1.0 + 1e-12)
})

test_that("B05: Fst guards non-finite num/den on fractional CODE_DOSAGE", {
  td <- tempfile("b05_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Construct CODE_DOSAGE FBM with 1 fractional individual on locus 1
  # (n_al = 1 -> t_h = Inf on lib_dev -> poisons whole-genome Fst!)
  geno <- matrix(
    c(
      0, 0, 2,
      NA, 0, 2,
      2, 2, 0,
      2, 2, 0
    ),
    nrow = 4L,
    ncol = 3L,
    byrow = TRUE
  )
  loci <- data.frame(
    name = c("y1", "y2", "y3"),
    chromosome = c("Y", "Y", "Y"),
    position = c(100L, 200L, 300L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(
    id = paste0("m", 1:4),
    population = c("p1", "p1", "p2", "p2"),
    sex = rep("male", 4L)
  )
  gt <- make_cr_gt(geno, loci, indiv, td = td) %>% dplyr::group_by(population)
  fbm <- tidypopgen:::.gt_get_fbm(gt)
  fbm$code256 <- bigsnpr::CODE_DOSAGE
  # Byte 54 decodes to 0.50 under CODE_DOSAGE (4 + 50 = 54)
  fbm[1L, 1L] <- as.raw(54L)

  fst_h <- pairwise_pop_fst(gt, method = "Hudson", type = "pairwise")
  expect_true(is.finite(fst_h[1L, 2L]))
  expect_equal(fst_h[1L, 2L], 1.0, tolerance = 1e-12)
})

test_that("B06: declared PAR splits in windows & ROH when sex_chrom=FALSE", {
  td <- tempfile("b06_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # 2 autosomes on "1", 2 on "PAR1", plus X with PAR1 (4 SNPs), non-PAR X (2),
  # PAR2 (4 SNPs) separated by 155 Mb
  n_ind <- 6L
  geno <- matrix(0L, nrow = n_ind, ncol = 14L)
  geno[, 1:4] <- c(0L, 2L, 0L, 2L, 1L, 1L)
  loci <- data.frame(
    name = paste0("s", 1:14),
    chromosome = c("1", "1", "PAR1", "PAR1", rep("X", 10L)),
    position = c(
      100L, 200L,
      100L, 200L,
      100L, 300L, 500L, 700L,
      50000000L, 50000500L,
      155000100L, 155000300L, 155000500L, 155000700L
    ),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(
    id = paste0("i", seq_len(n_ind)),
    population = rep(c("p1", "p2"), each = 3L),
    sex = rep(c("female", "male"), times = 3L)
  )
  gt <- make_cr_gt(geno, loci, indiv, td = td)
  gt <- gt_set_chromosome_types(
    gt,
    par = data.frame(
      chromosome = c("X", "X"),
      start = c(1L, 155000000L),
      end = c(1000L, 155001000L)
    )
  )

  # 1. Windows on bp must NOT emit 15,000+ bogus empty windows across X gap,
  #    and must NOT collide with existing chromosome "PAR1"
  win_td <- suppressMessages(
    windows_pop_tajimas_d(
      gt,
      size_unit = "bp",
      window_size = 10000L,
      step_size = 10000L,
      min_loci = 1L
    )
  )
  expect_lt(nrow(win_td), 20L)
  expect_gte(length(unique(win_td$chromosome)), 4L)

  # 2. windows_indiv_roh(sex_chromosomes = FALSE) must split PAR1 & PAR2
  #    so chromosome_length on PAR is ~1.2 kb, NOT 155 Mb!
  roh <- suppressMessages(
    windows_indiv_roh(
      gt %>% select_loci(c(1:2, 5:14)),
      sex_chromosomes = FALSE,
      window_snp = 3L,
      min_snp = 3L,
      min_kb = 0.1,
      max_kb_per_snp = 1000,
      max_gap_kb = 1000000,
      max_het = 0L,
      window_missing = 0L
    )
  )
  expect_true(all(roh$length_bp < 5000))
  expect_true(all(attr(roh, "chromosome_length")$length_bp < 5000))
})

test_that("B07: windows_indiv_roh(sex_chromosomes=TRUE) splits PAR1 and PAR2", {
  td <- tempfile("b07_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # PAR1: 4 hom SNPs, non-PAR X: 2 het SNPs (only females), PAR2: 4 hom SNPs
  # Gap between PAR1 and PAR2 is 50 kb < max_gap_kb (500 kb), so in lib_dev
  # males scanned on par_idx bridge PAR1+PAR2 into a single 50 kb run -> froh>1!
  geno <- matrix(0L, nrow = 2L, ncol = 10L)
  geno[1L, 5:6] <- 1L
  loci <- data.frame(
    name = paste0("x", 1:10),
    chromosome = rep("X", 10L),
    position = c(
      100L, 200L, 300L, 400L,
      20000L, 30000L,
      50100L, 50200L, 50300L, 50400L
    ),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(id = c("f1", "m1"), sex = c("female", "male"))
  gt <- make_cr_gt(geno, loci, indiv, td = td)
  gt <- gt_set_chromosome_types(
    gt,
    par = data.frame(
      chromosome = c("X", "X"),
      start = c(1L, 50000L),
      end = c(1000L, 51000L)
    )
  )
  roh <- windows_indiv_roh(
    gt,
    sex_chromosomes = TRUE,
    window_snp = 3L,
    min_snp = 3L,
    min_kb = 0.1,
    max_kb_per_snp = 1000,
    max_gap_kb = 500,
    max_het = 0L,
    window_missing = 0L
  )
  male_runs <- roh[roh$id == "m1", ]
  expect_true(all(male_runs$length_bp < 5000))
  expect_equal(nrow(male_runs), 2L)
  froh <- gt_roh_froh(roh)
  expect_lte(max(froh$froh, na.rm = TRUE), 1.0 + 1e-12)
})

test_that("B08: LD prune and clump split chrom_runs at PAR boundaries", {
  td <- tempfile("b08_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Identical genotypes on SNP 1 (PAR1), SNP 2 (non-PAR X), and SNP 3 (PAR2)
  # Must NOT prune/clump across PAR / non-PAR boundaries!
  g <- c(0L, 2L, 0L, 2L, 0L, 2L, 0L, 2L)
  geno <- cbind(g, g, g)
  loci <- data.frame(
    name = c("p1", "x1", "p2"),
    chromosome = c("X", "X", "X"),
    position = c(100L, 2000L, 5000L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(
    id = paste0("i", 1:8),
    sex = rep(c("female", "male"), each = 4L)
  )
  gt <- make_cr_gt(geno, loci, indiv, td = td)
  gt <- gt_set_chromosome_types(
    gt,
    par = data.frame(
      chromosome = c("X", "X"),
      start = c(1L, 4000L),
      end = c(1000L, 6000L)
    )
  )
  expect_identical(
    loci_ld_prune(gt, window_size = 10L, step_size = 1L, thr_r2 = 0.2),
    c(TRUE, TRUE, TRUE)
  )
  expect_identical(
    loci_ld_clump(gt, thr_r2 = 0.2, size = 10L, use_positions = FALSE),
    c(TRUE, TRUE, TRUE)
  )

  # Even when non-PAR X is dropped (PAR1 + PAR2 only), they stay separate!
  gt_par <- gt %>% select_loci(c(1L, 3L))
  expect_identical(
    loci_ld_prune(gt_par, window_size = 10L, step_size = 1L, thr_r2 = 0.2),
    c(TRUE, TRUE)
  )
})

test_that("B09: gt_impute_xgboost separates PAR1 and PAR2 on X", {
  skip_if_not_installed("xgboost")
  td <- tempfile("b09_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # 1 SNP in PAR1 and 1 SNP in PAR2 (all loci are PAR).
  # In lib_dev, both share chr_int = 1L (or aren't split when all PAR), so
  # xgboost treats them as predictors for each other; in lib_new, each PAR
  # region has its own chr_int (1 SNP each) -> 0 predictors -> fallback message!
  geno <- matrix(
    c(
      0, 0,
      2, 2,
      0, 0,
      2, 2,
      1, 1,
      0, 0,
      2, 2,
      NA, 2,
      0, NA,
      2, 2
    ),
    nrow = 10L,
    ncol = 2L,
    byrow = TRUE
  )
  loci <- data.frame(
    name = c("par1_s1", "par2_s1"),
    chromosome = c("X", "X"),
    position = c(100L, 155000100L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(
    id = paste0("i", 1:10),
    sex = rep(c("female", "male"), each = 5L)
  )
  gt <- make_cr_gt(geno, loci, indiv, td = td)
  gt <- gt_set_chromosome_types(
    gt,
    par = data.frame(
      chromosome = c("X", "X"),
      start = c(1L, 155000000L),
      end = c(1000L, 155001000L)
    )
  )
  expect_message(
    gt_imp <- gt_impute_xgboost(gt, size = 10L, n_cor = 1L),
    "without neighbours|most common",
    ignore.case = TRUE
  )
  gt_imp <- gt_set_imputed(gt_imp, TRUE)
  expect_false(anyNA(show_genotypes(gt_imp)))
})

test_that("B10: gt_fix_sex_genotypes(reimpute='none') clears stale bytes", {
  td <- tempfile("b10_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  geno <- matrix(
    c(
      0, 1, 2,
      NA, 1, 0,
      2, 0, 2,
      0, 1, 0
    ),
    nrow = 4L,
    ncol = 3L,
    byrow = TRUE
  )
  loci <- data.frame(
    name = c("a1", "x1", "x2"),
    chromosome = c("1", "X", "X"),
    position = c(10L, 100L, 200L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(
    id = paste0("i", 1:4),
    sex = c("female", "female", "male", "male")
  )
  gt <- make_cr_gt(geno, loci, indiv, td = td)
  gt <- gt_impute_simple(gt)
  fixed <- gt_fix_sex_genotypes(
    gt,
    reimpute_method = "none",
    max_incoherent_rate = 1,
    backingfile = file.path(td, "fixed_b10"),
    quiet = TRUE
  )
  fbm <- tidypopgen:::.gt_get_fbm(fixed)
  raw_vals <- fbm$copy(code = as.numeric(0:255))[]
  expect_false(any(raw_vals >= 4))
  expect_false(gt_has_imputed(fixed))
})

test_that("B11: gt_impute_xgboost handles all-female dataset with Y loci", {
  skip_if_not_installed("xgboost")
  td <- tempfile("b11_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  set.seed(2L)
  geno <- cbind(
    matrix(sample(c(0L, 1L, 2L), 10L * 4L, replace = TRUE), 10L, 4L),
    matrix(NA_integer_, 10L, 3L)
  )
  geno[1L, 1L] <- NA_integer_
  loci <- data.frame(
    name = c(paste0("a", 1:4), paste0("y", 1:3)),
    chromosome = c(rep("1", 4L), rep("Y", 3L)),
    position = c(100L * 1:4, 100L * 1:3),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(
    id = paste0("f", 1:10),
    sex = rep("female", 10L)
  )
  gt <- make_cr_gt(geno, loci, indiv, td = td)
  gt_imp <- suppressWarnings(
    suppressMessages(gt_impute_xgboost(gt, size = 10L))
  )
  expect_true(gt_has_imputed(gt_imp))
  # Autosome imputed, female Y stays NA
  mat <- show_genotypes(gt_set_imputed(gt_imp, TRUE))
  expect_false(is.na(mat[1L, 1L]))
  expect_true(all(is.na(mat[, 5:7])))
})

test_that("B12: pseudohaploid imputation avoids hets & x_counts_fn uses 0.5x", {
  td <- tempfile("b12_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # 1. gt_impute_simple on autosomes must NOT impute het (1) onto pseudohaploid
  geno <- matrix(
    c(
      1, 1,
      1, 1,
      1, 1,
      0, 2,
      NA, 0
    ),
    nrow = 5L,
    ncol = 2L,
    byrow = TRUE
  )
  loci <- data.frame(
    name = c("a1", "a2"),
    chromosome = c("1", "1"),
    position = c(10L, 20L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(id = paste0("i", 1:5))
  gt <- make_cr_gt(geno, loci, indiv, ploidy = 2L, td = td)
  gt <- suppressMessages(gt_pseudohaploid(gt))
  gt_imp <- gt_impute_simple(gt, method = "mode")
  ph_val <- show_genotypes(gt_set_imputed(gt_imp, TRUE))[5L, 1L]
  expect_true(ph_val %in% c(0, 2))

  # 2. gt_fix_sex_genotypes x_counts_fn: 0.5x weight for homogametic pseudo
  # 1 dip F = 0 (2 ref), 2 ph F = 2 (2 * 1 = 2 alt), 1 M = 0 (1 ref)
  # True totals: ref = 3, alt = 2 -> mode = 0.
  # lib_dev double-counts ph females: ref = 3, alt = 4 -> wrongly imputes 2!
  geno_x <- matrix(
    c(
      1, 0,
      0, 2,
      0, 2,
      1, 0,
      1, 1
    ),
    nrow = 5L,
    ncol = 2L,
    byrow = TRUE
  )
  loci_x <- data.frame(
    name = c("a1", "x1"),
    chromosome = c("1", "X"),
    position = c(10L, 100L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv_x <- data.frame(
    id = paste0("x", 1:5),
    sex = c("female", "female", "female", "male", "male")
  )
  gt_x <- make_cr_gt(geno_x, loci_x, indiv_x, ploidy = 2L, td = td)
  gt_x <- suppressMessages(gt_pseudohaploid(gt_x))
  gt_x <- gt_impute_simple(gt_x, method = "mode")
  fixed_x <- gt_fix_sex_genotypes(
    gt_x,
    reimpute_method = "mode",
    max_incoherent_rate = 1,
    backingfile = file.path(td, "fix_b12"),
    quiet = TRUE
  )
  expect_equal(show_genotypes(gt_set_imputed(fixed_x, TRUE))[5L, 2L], 0)
})

test_that("B13: user-supplied ancestral and allele_freqs slice with sex loci", {
  td <- tempfile("b13_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_sex_gt(td)
  anc <- rep("A", count_loci(gt))
  sfs_u <- suppressMessages(pop_sfs(gt, folded = FALSE, ancestral = anc))
  expect_equal(sum(sfs_u$n_sites), 4)

  bs_u <- suppressMessages(
    bootstrap_pop_sfs(
      gt,
      folded = FALSE,
      ancestral = anc,
      n_bootstrap = 2L,
      block_size = 2L,
      size_unit = "snp"
    )
  )
  expect_equal(length(unique(bs_u$replicate)), 2L)

  out_dir <- file.path(td, "b13_sfs")
  suppressMessages(
    write_sfs(
      gt %>% dplyr::group_by(population),
      out_dir = out_dir,
      format = "fastsimcoal2",
      folded = FALSE,
      ancestral = anc
    )
  )
  expect_true(length(list.files(out_dir, pattern = "\\.obs$")) >= 1L)

  af <- rep(0.25, count_loci(gt))
  ibs <- suppressMessages(
    pairwise_ibs(
      gt,
      missing_correction = "allele_freq",
      allele_freqs = af,
      as_matrix = TRUE
    )
  )
  expect_equal(dim(ibs), c(nrow(gt), nrow(gt)))
})

test_that("B14: gt_set_imputed returns gen_tibble and validates set", {
  td <- tempfile("b14_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_sex_gt(td)
  gt <- gt_impute_simple(gt)
  res <- gt_set_imputed(gt, set = FALSE)
  expect_s3_class(res, "gen_tbl")
  expect_identical(res$id, gt$id)
  expect_identical(res$sex, gt$sex)
  expect_error(gt_set_imputed(gt, set = NA))
  expect_error(gt_set_imputed(gt, set = c(TRUE, FALSE)))
})

test_that("B15: PLINK & VCF export handle sidecar chroms, ped, MT, and 0-row", {
  td <- tempfile("b15_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # 1. gt_as_plink(type = "ped", chromosomes_as_int = TRUE) encodes X/Y/MT
  gt <- make_sex_gt(td)
  ped_base <- file.path(td, "out_ped")
  gt_as_plink(gt, file = ped_base, type = "ped", chromosomes_as_int = TRUE)
  map_lines <- read.table(paste0(ped_base, ".map"), stringsAsFactors = FALSE)
  expect_true(all(map_lines$V1 %in% c(1L, 23L, 24L, 26L)))

  # 2. plink_chromosome_codes doesn't wipe sex chroms when contig > INT_MAX
  gt_big <- make_sex_gt(td)
  l_big <- show_loci(gt_big)
  l_big$chromosome <- as.character(l_big$chromosome)
  l_big$chromosome[1L] <- "3000000000"
  show_loci(gt_big) <- l_big
  codes <- suppressWarnings(tidypopgen:::plink_chromosome_codes(gt_big))
  expect_false(any(is.na(codes)))
  expect_true(all(codes[5:7] == 23L))

  # 3. gt_as_vcf validates sex BEFORE creating/truncating file
  gt_badsex <- make_sex_gt(td)
  gt_badsex$sex[1L] <- "bogus_sex"
  vcf_fail <- file.path(td, "should_not_create.vcf")
  expect_error(gt_as_vcf(gt_badsex, file = vcf_fail))
  expect_false(file.exists(vcf_fail))

  # 4. gt_as_vcf on MT-only does not choke on bad/missing sex
  gt_mt <- gt_badsex %>% select_loci(10:11)
  vcf_mt <- file.path(td, "mt_only.vcf")
  gt_as_vcf(gt_mt, file = vcf_mt)
  expect_true(file.exists(vcf_mt))

  # 5. gt_as_vcf on 0-row tibble has no trailing tab after FORMAT
  vcf_zero <- file.path(td, "zero_row.vcf")
  gt_as_vcf(gt[0L, ], file = vcf_zero)
  hdr <- grep("^#CHROM", readLines(vcf_zero), value = TRUE)
  expect_false(grepl("\t$", hdr))

  # 6. Sidecar chromosome names resolved in gt_as_vcf and plink_chromosome_codes
  vcf_in <- file.path(td, "sidecar_in.vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2",
    "chr1\t10\tr1\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1",
    "chr23\t20\tr2\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1",
    "chrX\t30\tr3\tA\tG\t.\tPASS\t.\tGT\t0/0\t1"
  ), vcf_in)
  gt_sc <- gen_tibble(
    vcf_in,
    chromosomes_as_int = TRUE,
    backingfile = file.path(td, "sc_bk"),
    quiet = TRUE
  )
  gt_sc$sex <- c("female", "male")
  sc_codes <- tidypopgen:::plink_chromosome_codes(gt_sc)
  expect_identical(sc_codes[1:2], c(1L, 23L))
  vcf_sc_out <- file.path(td, "sidecar_out.vcf")
  gt_as_vcf(gt_sc, file = vcf_sc_out)
  body_sc <- grep("^#", readLines(vcf_sc_out), invert = TRUE, value = TRUE)
  expect_identical(
    vapply(strsplit(body_sc, "\t"), `[`, character(1L), 1L),
    c("chr1", "chr23", "chrX")
  )
})

test_that("B16: packedancestry reads all-female .ind and allele_ref == 'X'", {
  td <- tempfile("b16_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  geno <- matrix(c(0L, 1L, 2L, 0L, 1L, 2L), nrow = 3L, ncol = 2L)
  pref <- file.path(td, "anc_b16")
  geno_file <- paste0(pref, ".geno")
  write_packed_geno(geno, geno_file)
  loci_df <- data.frame(
    name = c("s1", "s2"),
    chromosome = c(1L, 1L),
    genetic_dist = c(0, 0),
    position = c(100L, 200L),
    allele_ref = c("X", "A"),
    allele_alt = c("G", "X")
  )
  utils::write.table(
    loci_df, paste0(pref, ".snp"),
    quote = FALSE, row.names = FALSE, col.names = FALSE
  )
  indiv_df <- data.frame(
    id = c("001", "T", "F"),
    sex = c("F", "F", "F"),
    population = c("F", "T", "p1")
  )
  utils::write.table(
    indiv_df, paste0(pref, ".ind"),
    quote = FALSE, row.names = FALSE, col.names = FALSE
  )
  gt_anc <- gen_tibble(
    geno_file,
    backingfile = file.path(td, "anc_bk"),
    quiet = TRUE
  )
  expect_identical(as.character(gt_anc$id), c("001", "T", "F"))
  expect_identical(as.character(gt_anc$sex), c("female", "female", "female"))
  expect_true(is.na(show_loci(gt_anc)$allele_ref[1L]))
  expect_true(is.na(show_loci(gt_anc)$allele_alt[2L]))
})

test_that("B17: .fam parsing handles NA/quotes/0/-9 and .gt_sex handles -9", {
  td <- tempfile("b17_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  fam_file <- file.path(td, "test.fam")
  writeLines(c(
    "fam1 ind#1 0 0 0 -9",
    "fam1 ind'2 0 0 -9 -9",
    "fam1 NA 0 0 0 -9"
  ), fam_file)
  meta <- tidypopgen:::indiv_meta_from_fam(fam_file)
  expect_equal(nrow(meta), 3L)
  expect_false("sex" %in% names(meta))

  # .gt_sex accepts -9 and "-9" as NA
  gt <- make_sex_gt(td)[1:3, ]
  gt$sex <- c(1L, 2L, -9L)
  expect_identical(tidypopgen:::.gt_sex(gt), c(1L, 2L, NA_integer_))
  gt$sex <- c("1", "2", "-9")
  expect_identical(tidypopgen:::.gt_sex(gt), c(1L, 2L, NA_integer_))
})

test_that("B18: select_loci_if preserves sex alignment under subset/reorder", {
  td <- tempfile("b18_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_sex_gt(td)
  gt_sub_m <- gt %>%
    select_loci_if(loci_missingness(genotypes[5:8]) == 0)
  expect_true(all(c("rs8", "rs9") %in% show_loci(gt_sub_m)$name))

  gt_rev <- gt %>%
    select_loci_if(loci_missingness(genotypes[8:1]) < 0.5)
  expect_true(all(c("rs8", "rs9") %in% show_loci(gt_rev)$name))
})

test_that("B19: find_suspicious_x_loci keeps sidecar names lookup-compatible", {
  td <- tempfile("b19_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  vcf_in <- file.path(td, "b19.vcf")
  hdr <- c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    paste(
      c(
        "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
        "FORMAT", paste0("f", 1:4), paste0("m", 1:4)
      ),
      collapse = "\t"
    )
  )
  rows <- character(10L)
  for (j in seq_len(10L)) {
    gts <- if (j == 1L) {
      rep("0/1", 8L)
    } else {
      c("0/1", "0/0", "1/1", "0/1", "0/0", "1/1", "0/0", "1/1")
    }
    rows[j] <- paste(
      c(
        "chrX", j * 100L, paste0("rsX", j), "A", "G", ".", "PASS", ".", "GT",
        gts
      ),
      collapse = "\t"
    )
  }
  writeLines(c(hdr, rows), vcf_in)
  gt <- gen_tibble(
    vcf_in,
    chromosomes_as_int = TRUE,
    backingfile = file.path(td, "b19_bk"),
    quiet = TRUE
  )
  gt$sex <- c(rep("female", 4L), rep("male", 4L))
  sc <- suppressMessages(indiv_sex_check(gt))
  susp <- attr(sc, "suspicious_x_loci")
  expect_true(!is.null(susp) && nrow(susp) >= 1L)
  expect_true("rsX1" %in% susp$name)
  expect_true("chrX" %in% susp$chromosome)
})

test_that("B20: NA ploidy in .sex_class_plan and NA_INTEGER modes in C++", {
  td <- tempfile("b20_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_sex_gt(td)
  gt_na <- gt[c(1L, NA_integer_, 5L), ]
  lt <- tidypopgen:::loci_type_index(gt_na$genotypes)
  expect_error(
    tidypopgen:::.sex_class_plan(gt_na$genotypes, lt, tbl = gt_na),
    "missing individuals|NA row",
    ignore.case = TRUE
  )

  # C++ NA_INTEGER mode guards in all 3 class kernels
  fbm <- tidypopgen:::.gt_get_fbm(gt)
  bad_mode <- matrix(c(2L, NA_integer_, rep(2L, 6L)), nrow = 8L, ncol = 1L)
  expect_error(
    tidypopgen:::gt_ind_missingness_classes_cpp(
      BM = fbm, rowInd = seq_len(8L), colInd = seq_len(4L),
      locusClass = integer(4L), indivMode = bad_mode,
      ncores = 1L, block_size = 100
    )
  )
  expect_error(
    tidypopgen:::loci_qc_classes_cpp(
      BM = fbm, rowInd = seq_len(8L), colInd = seq_len(4L),
      groupIds = rep(0L, 8L), ngroups = 1L,
      locusClass = integer(4L), indivMode = bad_mode,
      hwe = TRUE, midp = FALSE, ncores = 1L, block_size = 100
    )
  )
  expect_error(
    tidypopgen:::gt_grouped_hwe_classes_cpp(
      BM = fbm, rowInd = seq_len(8L), colInd = seq_len(4L),
      groupIds = rep(0L, 8L), ngroups = 1L,
      locusClass = integer(4L), indivMode = bad_mode,
      midp = FALSE, ncores = 1L, block_size = 100
    )
  )
})

test_that("B21: chr_set Inf, preserved empty groups, and gt_assign_sex sf", {
  td <- tempfile("b21_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_sex_gt(td)
  expect_error(gt_set_chromosome_types(gt, chr_set = Inf))

  # Preserved empty group stays intact after gt_set_chromosome_types
  gt_g <- gt %>%
    dplyr::mutate(
      population = factor(population, levels = c("p1", "p2", "p3"))
    ) %>%
    dplyr::group_by(population, .drop = FALSE)
  gt_g2 <- gt_set_chromosome_types(gt_g, chr_set = "human")
  expect_equal(nrow(dplyr::group_data(gt_g2)), 3L)

  # gt_assign_sex preserves gen_tbl-over-sf class order
  if (requireNamespace("sf", quietly = TRUE)) {
    gt_sf <- gt_add_sf(
      gt %>% dplyr::mutate(lon = seq_len(nrow(gt)), lat = seq_len(nrow(gt))),
      coords = c("lon", "lat")
    )
    gt_asg <- gt_assign_sex(gt_sf, on_mismatch = "overwrite", quiet = TRUE)
    expect_identical(class(gt_asg)[1L], "gen_tbl")
  }
})

test_that("B22.2: mixed-ploidy VCF with leading X warns on male ploidy", {
  td <- tempfile("b22_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  vcf_in <- file.path(td, "mix_x.vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tf2n\tf4n\tm_hemi",
    "X\t100\ts1\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/0/1/1\t1",
    "X\t200\ts2\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1/1/1\t0"
  ), vcf_in)
  expect_warning(
    gen_tibble(vcf_in, backingfile = file.path(td, "cpp_bk"), quiet = TRUE),
    "ploidy|haploid|hemizygous",
    ignore.case = TRUE
  )
  if (requireNamespace("vcfR", quietly = TRUE)) {
    expect_warning(
      gen_tibble(
        vcf_in,
        parser = "vcfR",
        backingfile = file.path(td, "vcfr_bk"),
        quiet = TRUE
      ),
      "ploidy|haploid|hemizygous",
      ignore.case = TRUE
    )
  }
})

test_that("B23: gt_pca_*SVD reject polyploids and scale pseudohaploids", {
  td <- tempfile("b23_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  set.seed(11L)
  geno_poly <- matrix(sample(0:4, 12L * 10L, replace = TRUE), 12L, 10L)
  loci <- data.frame(
    name = paste0("s", 1:10),
    chromosome = rep("1", 10L),
    position = seq_len(10L) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(id = paste0("i", 1:12))
  gt_poly <- make_cr_gt(geno_poly, loci, indiv, ploidy = 4L, td = td)
  expect_error(suppressWarnings(gt_pca_randomSVD(gt_poly, k = 2L)))
  expect_error(suppressWarnings(gt_pca_partialSVD(gt_poly, k = 2L)))
  expect_error(suppressWarnings(gt_pca_autoSVD(gt_poly, k = 2L)))

  # Pseudohaploid scaling must be applied (not plain diploid scaling)
  geno_ph <- matrix(sample(c(0L, 2L), 12L * 10L, replace = TRUE), 12L, 10L)
  geno_ph[1:6, ] <- matrix(sample(0:2, 6L * 10L, replace = TRUE), 6L, 10L)
  gt_ph <- make_cr_gt(geno_ph, loci, indiv, ploidy = 2L, td = td)
  gt_ph <- suppressMessages(gt_pseudohaploid(gt_ph))
  p_r <- suppressWarnings(gt_pca_randomSVD(gt_ph, k = 2L))
  p_p <- suppressWarnings(gt_pca_partialSVD(gt_ph, k = 2L))
  gt_dip <- make_cr_gt(geno_ph, loci, indiv, ploidy = 2L, td = td)
  p_dip <- suppressWarnings(gt_pca_partialSVD(gt_dip, k = 2L))
  expect_false(isTRUE(all.equal(p_p$scale, p_dip$scale)))
  expect_equal(p_r$scale, p_p$scale, tolerance = 1e-6)
})

test_that("B24: ploidy validation, >254 guard, and 0-variant/0-sample VCFs", {
  td <- tempfile("b24_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  geno <- matrix(c(0L, 1L, 2L, 0L), 2L, 2L)
  loci <- data.frame(
    name = c("s1", "s2"),
    chromosome = c("1", "1"),
    position = c(10L, 20L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(id = c("i1", "i2"))
  expect_error(make_cr_gt(geno, loci, indiv, ploidy = 2.5, td = td))
  expect_error(make_cr_gt(geno, loci, indiv, ploidy = -1L, td = td))
  expect_error(make_cr_gt(geno, loci, indiv, ploidy = NA_integer_, td = td))
  expect_error(make_cr_gt(geno, loci, indiv, ploidy = Inf, td = td))
  expect_error(make_cr_gt(geno, loci, indiv, ploidy = 255L, td = td))

  # 0-variant VCF
  vcf0 <- file.path(td, "empty.vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1"
  ), vcf0)
  expect_identical(tidypopgen:::count_vcf_variants(vcf0), 0L)
  expect_error(
    gen_tibble(vcf0, backingfile = file.path(td, "v0"), quiet = TRUE)
  )

  # 0-sample (sites-only) VCF
  vcf_nosamp <- file.path(td, "sites.vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    "1\t10\tr1\tA\tG\t.\tPASS\t.\tGT"
  ), vcf_nosamp)
  expect_error(
    gen_tibble(vcf_nosamp, backingfile = file.path(td, "vs"), quiet = TRUE),
    "sample|individual",
    ignore.case = TRUE
  )
})

test_that("B26: pseudohaploid rbind, 0-row gt_pseudohaploid, identify_pseudo", {
  td <- tempfile("b26_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  geno_ph <- matrix(c(0L, 2L, 0L, 1L), nrow = 2L, ncol = 2L, byrow = TRUE)
  loci <- data.frame(
    name = c("s1", "s2"),
    chromosome = c("1", "1"),
    position = c(10L, 20L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  gt_ph <- make_cr_gt(
    geno_ph, loci, data.frame(id = c("p1", "d1")), ploidy = 2L, td = td
  )
  gt_ph <- suppressMessages(gt_pseudohaploid(gt_ph))
  gt_dip <- make_cr_gt(
    matrix(c(0L, 1L, 1L, 2L), nrow = 2L, ncol = 2L, byrow = TRUE),
    loci, data.frame(id = c("d2", "d3")),
    ploidy = 2L, td = td
  )

  # 1. rbind(empty_ph, dip) must produce diploid (ploidy = 2), NOT -2
  rb <- rbind(
    gt_ph[0L, ], gt_dip,
    backingfile = file.path(td, "rb_b26"), quiet = TRUE
  )
  expect_equal(show_ploidy(rb), 2)

  # 2. gt_pseudohaploid on 0-row diploid tibble must not warn or set -2
  expect_no_warning(
    gt0 <- suppressMessages(gt_pseudohaploid(gt_dip[0L, ]))
  )
  expect_equal(show_ploidy(gt0), 2)

  # 3. identify_pseudohaploids reads observed CODE_012 even when imputed active
  geno_obs <- matrix(c(0L, NA_integer_, 1L, 1L, 1L, 1L), 3L, 2L, byrow = TRUE)
  gt_obs <- make_cr_gt(
    geno_obs, loci, data.frame(id = c("a1", "a2", "a3")), td = td
  )
  gt_obs <- gt_impute_simple(gt_obs, method = "mode")
  gt_obs <- gt_set_imputed(gt_obs, TRUE)
  expect_equal(
    tidypopgen:::identify_pseudohaploids(gt_obs),
    c(1, 2, 2)
  )
})

test_that("B27: fractional CODE_DOSAGE rejected/handled across paths", {
  td <- tempfile("b27_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  geno <- matrix(
    c(
      0, 1, 2, 0,
      1, 2, 0, 1,
      2, 0, 1, 2,
      0, 1, 2, 1,
      2, 1, 0, 2,
      1, 0, 2, 0
    ),
    nrow = 6L,
    ncol = 4L,
    byrow = TRUE
  )
  loci <- data.frame(
    name = paste0("s", 1:4),
    chromosome = rep("1", 4L),
    position = c(100L, 200L, 300L, 400L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(
    id = paste0("i", 1:6),
    population = rep(c("p1", "p2"), each = 3L)
  )
  gt <- make_cr_gt(geno, loci, indiv, td = td)
  # PCA with missing value so gt_dapc invokes loci_lsq_loadings()
  geno_na <- geno
  geno_na[1L, 1L] <- NA_integer_
  gt_fit <- make_cr_gt(geno_na, loci, indiv, td = td)
  pca <- gt_pca(gt_fit, k = 2L, method = "partial")

  fbm <- tidypopgen:::.gt_get_fbm(gt)
  fbm$code256 <- bigsnpr::CODE_DOSAGE
  # Locus 1: 4 individuals at 0.45 (byte 49) + 2 heterozygotes (1, byte 1)
  # -> true midp HWE over integer calls (0, 2, 0) = 2/3; lib_dev truncates
  # 0.45->0 -> (4, 2, 0) = 0.545!
  fbm[1:4, 1L] <- as.raw(49L)
  fbm[5:6, 1L] <- as.raw(1L)
  # Indiv 1: all 4 loci set to 0.45 -> ROH emits 0 runs (lib_dev maps to HOM)
  fbm[1L, ] <- as.raw(49L)

  # Exporters reject fractional CODE_DOSAGE
  expect_error(gt_as_vcf(gt, file = file.path(td, "f.vcf")))
  expect_error(gt_as_plink(gt, file = file.path(td, "f_ped"), type = "ped"))
  expect_error(gt_as_geno_lea(gt, file = file.path(td, "f.geno")))
  if (requireNamespace("hierfstat", quietly = TRUE)) {
    expect_error(gt_as_hierfstat(gt))
  }
  if (requireNamespace("adegenet", quietly = TRUE)) {
    expect_error(gt_as_genind(gt))
  }
  # predict.gt_pca (non-"none") and gt_dapc (lsq path) reject fractional dosage
  expect_error(predict(pca, new_data = gt, project_method = "simple"))
  expect_error(
    gt_dapc(
      pca,
      pop = factor(gt$population),
      n_pca = 2L,
      n_da = 1L,
      data = gt,
      loadings_by_locus = TRUE
    )
  )
  # HWE ignores fractional dosages: (0, 2, 0) -> midp = 2/3
  expect_equal(loci_hwe(gt)[1L], 2 / 3, tolerance = 1e-6)
  # ROH treats fractional dosages as missing (0 runs on all-0.45 indiv 1!)
  roh <- windows_indiv_roh(
    gt,
    window_snp = 2L, min_snp = 2L, min_kb = 0.01,
    max_kb_per_snp = 1000, max_het = 0L, window_missing = 0L
  )
  expect_equal(nrow(roh[roh$id == "i1", ]), 0L)
})

test_that("B29: vcfR parser rejects allele >= 2 and invalid 'a/.'", {
  skip_if_not_installed("vcfR")
  td <- tempfile("b29_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  make_vcf <- function(gt_str, name) {
    f <- file.path(td, name)
    writeLines(c(
      "##fileformat=VCFv4.2",
      "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2",
      paste0("1\t10\tr1\tA\tG\t.\tPASS\t.\tGT\t0/1\t", gt_str)
    ), f)
    f
  }
  expect_error(
    gen_tibble(
      make_vcf("0/2", "a2.vcf"),
      parser = "vcfR",
      backingfile = file.path(td, "b29_1"),
      quiet = TRUE
    )
  )
  expect_error(
    gen_tibble(
      make_vcf("a/.", "adot.vcf"),
      parser = "vcfR",
      backingfile = file.path(td, "b29_2"),
      quiet = TRUE
    )
  )
})

test_that("B30: VCF ploidy discovery skips indels & handles missing GT", {
  td <- tempfile("b30_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  vcf_indel <- file.path(td, "indel_first.vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2",
    "1\t10\ti1\tAT\tA\t.\tPASS\t.\tDP:GT\t10:0/0/1\t12:0/1/1",
    "1\t20\ts1\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1"
  ), vcf_indel)
  gt_cpp <- gen_tibble(
    vcf_indel,
    parser = "cpp",
    backingfile = file.path(td, "b30_cpp"),
    quiet = TRUE
  )
  expect_identical(show_ploidy(gt_cpp), 2L)
  expect_identical(count_loci(gt_cpp), 1L)

  if (requireNamespace("vcfR", quietly = TRUE)) {
    vcf_nagt <- file.path(td, "nagt.vcf")
    writeLines(c(
      "##fileformat=VCFv4.2",
      "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
      "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2",
      "1\t10\ts1\tA\tG\t.\tPASS\t.\tDP\t10\t12",
      "1\t20\ts2\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1"
    ), vcf_nagt)
    gt_vcfr <- gen_tibble(
      vcf_nagt,
      parser = "vcfR",
      backingfile = file.path(td, "b30_vcfr"),
      quiet = TRUE
    )
    expect_identical(show_ploidy(gt_vcfr), 2L)
  }
})

test_that("B31: alt_valid_counts_by_class masks x > -key on fallback code256", {
  td <- tempfile("b31_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  geno <- matrix(c(0L, 2L, 0L, 2L), nrow = 4L, ncol = 1L)
  loci <- data.frame(
    name = "x1", chromosome = "X", position = 100L,
    genetic_dist = 0, allele_ref = "A", allele_alt = "G"
  )
  indiv <- data.frame(
    id = paste0("m", 1:4),
    sex = rep("male", 4L)
  )
  gt <- make_cr_gt(geno, loci, indiv, td = td)
  fbm <- tidypopgen:::.gt_get_fbm(gt)
  custom_code <- bigsnpr::CODE_012
  custom_code[5L] <- 3.5 # non-integer -> forces fallback path in fbm_byte_acc.h
  fbm$code256 <- custom_code
  fbm[1L, 1L] <- as.raw(4L) # decodes to 3.5 > 2 (invalid for hemizygous X)

  af <- loci_alt_freq(gt)
  expect_lte(af[1L], 1.0 + 1e-12)
  expect_equal(af[1L], 2 / 3, tolerance = 1e-12)
})

test_that("B55.1: gt_impute_xgboost rejects duplicate FBM rows or cols", {
  skip_if_not_installed("xgboost")
  td <- tempfile("b55_1_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_sex_gt(td) %>% select_loci(1:4)
  gt <- gt_update_backingfile(
    gt, backingfile = file.path(td, "b55_upd"), quiet = TRUE
  )
  # Now nrow(gt) == nrow(fbm) == 8 AND ncol(gt) == ncol(fbm) == 4; duplicating
  # row 1 bypasses the dimension check on lib_dev and tests duplicate-row guard
  gt_dup <- gt[c(1L, 1L, 2L, 3L, 4L, 5L, 6L, 7L), ]
  expect_error(
    suppressMessages(gt_impute_xgboost(gt_dup)),
    "does not match|gt_update_backingfile",
    ignore.case = TRUE
  )
})

test_that("Post-review: ZW symmetry, vcf partial missing, vcfR indel", {
  td <- tempfile("post_sex_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # 1. ZW symmetry: Z + W + Z-PAR matches XY with male/female swapped
  geno_xy <- matrix(
    c(
      0, 1, 2, 1, 0, NA,
      2, 1, 0, 2, 2, NA,
      0, 2, 1, 0, 0, NA,
      2, 0, 2, 1, 2, NA,
      0, 0, 2, 2, 0, 2,
      2, 2, 0, 0, 2, 0,
      0, 2, 2, 1, 2, 2,
      2, 0, 0, 2, 0, 0
    ),
    nrow = 8L, ncol = 6L, byrow = TRUE
  )
  loci_xy <- data.frame(
    name = paste0("s", 1:6),
    chromosome = c("1", "1", "X", "X", "X", "Y"),
    position = c(10L, 20L, 50L, 500L, 1500L, 100L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv_xy <- data.frame(
    id = paste0("i", 1:8),
    sex = c(rep("female", 4L), rep("male", 4L)),
    population = rep(c("p1", "p2"), 4L)
  )
  gt_xy <- make_cr_gt(geno_xy, loci_xy, indiv_xy, td = td)
  gt_xy <- gt_set_chromosome_types(
    gt_xy,
    par = data.frame(chromosome = "X", start = 1L, end = 100L)
  )

  loci_zw <- loci_xy
  loci_zw$chromosome <- c("1", "1", "Z", "Z", "Z", "W")
  indiv_zw <- indiv_xy
  indiv_zw$sex <- c(rep("male", 4L), rep("female", 4L))
  gt_zw <- make_cr_gt(geno_xy, loci_zw, indiv_zw, td = td)
  gt_zw <- gt_set_chromosome_types(
    gt_zw,
    par = data.frame(chromosome = "Z", start = 1L, end = 100L)
  )

  expect_equal(loci_alt_freq(gt_zw), loci_alt_freq(gt_xy), tolerance = 1e-12)
  expect_equal(loci_hwe(gt_zw), loci_hwe(gt_xy), tolerance = 1e-12)
  expect_equal(
    suppressMessages(
      pairwise_pop_fst(gt_zw %>% dplyr::group_by(population), method = "Hudson")
    ),
    suppressMessages(
      pairwise_pop_fst(gt_xy %>% dplyr::group_by(population), method = "Hudson")
    ),
    tolerance = 1e-12
  )
  # Pure non-PAR Z vs non-PAR X and pure W vs Y sex-aware Hudson Fst
  expect_equal(
    pairwise_pop_fst(
      gt_zw %>% select_loci(4:5) %>% dplyr::group_by(population),
      method = "Hudson"
    ),
    pairwise_pop_fst(
      gt_xy %>% select_loci(4:5) %>% dplyr::group_by(population),
      method = "Hudson"
    ),
    tolerance = 1e-12
  )
  expect_equal(
    pairwise_pop_fst(
      gt_zw %>% select_loci(6L) %>% dplyr::group_by(population),
      method = "Hudson"
    ),
    pairwise_pop_fst(
      gt_xy %>% select_loci(6L) %>% dplyr::group_by(population),
      method = "Hudson"
    ),
    tolerance = 1e-12
  )
  expect_equal(
    show_genotypes(gt_impute_simple(gt_zw, method = "mode")),
    show_genotypes(gt_impute_simple(gt_xy, method = "mode"))
  )

  # 2. vcf_gt_dosages_cpp: partial-missing multi-allelic '2/.' -> error 3,
  #    while '2/1' keeps error 1 (test_gen_tibble_vcf.R:1074 contract)
  res_pm <- tidypopgen:::vcf_gt_dosages_cpp(matrix("2/."), 2L, 2L)
  expect_identical(res_pm$error, 3L)
  res_21 <- tidypopgen:::vcf_gt_dosages_cpp(matrix("2/1"), 2L, 2L)
  expect_identical(res_21$error, 1L)

  # 3. vcf_to_fbm_vcfR skips leading indels during ploidy discovery
  if (requireNamespace("vcfR", quietly = TRUE)) {
    vcf_indel <- file.path(td, "vcfr_indel.vcf")
    writeLines(c(
      "##fileformat=VCFv4.2",
      "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2",
      "1\t10\ti1\tAT\tA\t.\tPASS\t.\tGT\t0/0/1\t0/1/1",
      "1\t20\ts1\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1"
    ), vcf_indel)
    gt_vcfr <- gen_tibble(
      vcf_indel,
      parser = "vcfR",
      backingfile = file.path(td, "vcfr_indel_bk"),
      quiet = TRUE
    )
    expect_identical(show_ploidy(gt_vcfr), 2L)
    expect_identical(count_loci(gt_vcfr), 1L)
  }
})

test_that("Post-review: large-n SNPHWE_X telescoping accuracy and bounds", {
  td <- tempfile("post_hwe_x_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # 10,000 females + 5,000 males on X (> 2048 telescoping slices in SNPHWE_X)
  # Locus 1: exact HWE (F: 2500/5000/2500, M: 2500/2500) -> p ~ 1
  # Locus 2 & 3: symmetric moderate deviations (F: 2700/4800/2500, M: 2600/2400
  #              vs swapped F: 2500/4800/2700, M: 2400/2600) -> identical p
  col1 <- c(
    rep(0L, 2500L), rep(1L, 5000L), rep(2L, 2500L),
    rep(0L, 2500L), rep(2L, 2500L)
  )
  col2 <- c(
    rep(0L, 2700L), rep(1L, 4800L), rep(2L, 2500L),
    rep(0L, 2600L), rep(2L, 2400L)
  )
  col3 <- c(
    rep(0L, 2500L), rep(1L, 4800L), rep(2L, 2700L),
    rep(0L, 2400L), rep(2L, 2600L)
  )
  geno <- cbind(col1, col2, col3)
  loci <- data.frame(
    name = paste0("x", 1:3),
    chromosome = "X",
    position = c(100L, 200L, 300L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(
    id = paste0("i", seq_len(15000L)),
    sex = c(rep("female", 10000L), rep("male", 5000L))
  )
  gt_big <- make_cr_gt(geno, loci, indiv, td = td)

  p_exact <- loci_hwe(gt_big, mid_p = FALSE)
  expect_true(all(is.finite(p_exact)))
  expect_true(p_exact[1L] > 0.99 && p_exact[1L] <= 1.0)
  expect_equal(p_exact[2L], 0.0001720329513586, tolerance = 1e-11)
  expect_equal(p_exact[2L], p_exact[3L], tolerance = 1e-12)

  p_mid <- loci_hwe(gt_big, mid_p = TRUE)
  expect_true(all(is.finite(p_mid)))
  expect_true(p_mid[1L] > 0.99 && p_mid[1L] <= 1.0)
  expect_equal(p_mid[2L], 0.0001720156254243, tolerance = 1e-11)
  expect_equal(p_mid[2L], p_mid[3L], tolerance = 1e-12)
})

test_that("B28: mixed-ploidy VCF readers enforce per-individual ploidy", {
  td <- tempfile("b28_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  parsers <- c("cpp", if (requireNamespace("vcfR", quietly = TRUE)) "vcfR")

  # 1. Mixed 2n/4n VCF where diploid sample has 3 alleles (called & partial NA)
  for (bad_gt in c("1/1/1", "0/0/1", "0/./.")) {
    vcf_mix <- file.path(td, paste0("mix_", gsub("[/.]", "_", bad_gt), ".vcf"))
    writeLines(c(
      "##fileformat=VCFv4.2",
      "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdip\ttet",
      "1\t10\ts1\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/1/1/0",
      paste0("1\t20\ts2\tA\tG\t.\tPASS\t.\tGT\t", bad_gt, "\t0/1/1/1")
    ), vcf_mix)
    for (p in parsers) {
      bk <- file.path(td, paste0("bk_", p, "_", gsub("[/.]", "_", bad_gt)))
      expect_error(
        gen_tibble(vcf_mix, parser = p, backingfile = bk, quiet = TRUE),
        "more alleles than the ploidy of its individual"
      )
      expect_length(list.files(td, pattern = paste0("^", basename(bk))), 0L)
    }
  }
  # All-dot '././.' on 2n in mixed 2n/4n: rejected by cpp and vcf_gt_dosages_cpp
  # (vcfR::read.vcfR converts all-dot strings to NA before extract.gt())
  vcf_dots <- file.path(td, "mix_dots.vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdip\ttet",
    "1\t10\ts1\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/1/1/0",
    "1\t20\ts2\tA\tG\t.\tPASS\t.\tGT\t././.\t0/1/1/1"
  ), vcf_dots)
  bk_dots <- file.path(td, "bk_dots")
  expect_error(
    gen_tibble(vcf_dots, parser = "cpp", backingfile = bk_dots, quiet = TRUE),
    "more alleles than the ploidy of its individual"
  )
  expect_length(list.files(td, pattern = paste0("^", basename(bk_dots))), 0L)
  expect_identical(
    tidypopgen:::vcf_gt_dosages_cpp(
      matrix(c("././.", "0/1/1/1"), nrow = 1L), 4L, c(2L, 4L)
    )$error,
    4L
  )

  # 2. Numeric/RefSeq unrecognised X-first VCF (diploid males inferred as 1n on
  #    locus 1, then 1/1 on autosome -> previously stored dosage 2 -> AF = 2.0)
  for (x_name in c("23", "NC_000023.11")) {
    vcf_xfirst <- file.path(td, paste0("xfirst_", x_name, ".vcf"))
    writeLines(c(
      "##fileformat=VCFv4.2",
      "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tf1\tm1",
      paste0(x_name, "\t10\tx1\tA\tG\t.\tPASS\t.\tGT\t0/1\t1"),
      "1\t20\ta1\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1"
    ), vcf_xfirst)
    for (p in parsers) {
      expect_error(
        gen_tibble(
          vcf_xfirst,
          parser = p,
          backingfile = file.path(td, paste0("xf_", p, "_", x_name)),
          quiet = TRUE
        ),
        "more alleles than the ploidy of its individual"
      )
    }
  }

  # 3. Direct vcf_gt_dosages_cpp: error = 4 on n_alleles > ploidy[i], while
  #    keeping error 1 (> max_ploidy), error 2 (invalid), error 3 (allele > 1)
  res4 <- tidypopgen:::vcf_gt_dosages_cpp(
    matrix(c("0/1/1", "0/1/1/1"), nrow = 1L), 4L, c(2L, 4L)
  )
  expect_identical(res4$error, 4L)
  res1 <- tidypopgen:::vcf_gt_dosages_cpp(
    matrix(c("0/1/1/1/1", "0/1/1/1"), nrow = 1L), 4L, c(2L, 4L)
  )
  expect_identical(res1$error, 1L)
  res3 <- tidypopgen:::vcf_gt_dosages_cpp(
    matrix(c("2/0/1", "0/1/1/1"), nrow = 1L), 4L, c(2L, 4L)
  )
  expect_identical(res3$error, 3L)

  # 4. Valid mixed 2n/4n VCF (incl. haploid call on X & 2-allele call on 4n)
  vcf_ok <- file.path(td, "mix_ok.vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdip\ttet",
    "1\t10\ts1\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/1/1/0",
    "1\t20\ts2\tA\tG\t.\tPASS\t.\tGT\t1/1\t0/1",
    "X\t30\ts3\tA\tG\t.\tPASS\t.\tGT\t1\t0/0/1/1"
  ), vcf_ok)
  for (p in parsers) {
    gt_ok <- gen_tibble(
      vcf_ok,
      parser = p,
      backingfile = file.path(td, paste0("ok_", p)),
      quiet = TRUE
    )
    expect_identical(as.integer(indiv_ploidy(gt_ok)), c(2L, 4L))
    expect_equal(
      show_genotypes(gt_ok),
      rbind(c(1, 2, 2), c(2, 1, 2)),
      ignore_attr = TRUE
    )
  }

  # 5. gt_merge_vcfs enforces per-individual ploidy with merge_cache TRUE/FALSE
  vcf_ref <- file.path(td, "merge_ref.vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tr1",
    "1\t10\ts1\tA\tG\t.\tPASS\t.\tGT\t0/1",
    "1\t20\ts2\tA\tG\t.\tPASS\t.\tGT\t0/1"
  ), vcf_ref)
  vcf_bad_m <- file.path(td, "merge_bad.vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdip\ttet",
    "1\t10\ts1\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/1/1/0",
    "1\t20\ts2\tA\tG\t.\tPASS\t.\tGT\t1/1/1\t0/1/1/1"
  ), vcf_bad_m)
  for (use_cache in c(TRUE, FALSE)) {
    withr::local_options(tidypopgen.merge_cache = use_cache)
    expect_error(
      gt_merge_vcfs(
        c(vcf_ref, vcf_bad_m),
        backingfile = file.path(td, paste0("mg_", use_cache)),
        quiet = TRUE
      ),
      "more alleles than the ploidy of its individual"
    )
  }

  # 6. Delayed multi-chunk ploidy discovery (> 8 MB forces LineReader to split
  #    across chunks while tet is missing; dip has 1/1/1 in chunk 1 before
  #    tet's ploidy is discovered in chunk 2)
  info_pad <- paste(rep("A", 4000L), collapse = "")
  n_pad <- 2500L
  pad_lines <- sprintf(
    "1\t%d\tp%d\tA\tG\t.\tPASS\t%s\tGT\t0/1\t.",
    seq_len(n_pad) * 10L + 100L,
    seq_len(n_pad),
    info_pad
  )
  vcf_delay <- file.path(td, "delay_bad.vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdip\ttet",
    "1\t10\ts1\tA\tG\t.\tPASS\t.\tGT\t0/1\t.",
    "1\t20\ts2\tA\tG\t.\tPASS\t.\tGT\t1/1/1\t.",
    pad_lines,
    "1\t99999\tslast\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/1/1/1"
  ), vcf_delay)
  expect_error(
    gen_tibble(
      vcf_delay,
      parser = "cpp",
      backingfile = file.path(td, "delay_cpp"),
      quiet = TRUE
    ),
    "more alleles than the ploidy of its individual"
  )
  if (requireNamespace("vcfR", quietly = TRUE)) {
    vcf_delay_sm <- file.path(td, "delay_bad_sm.vcf")
    writeLines(c(
      "##fileformat=VCFv4.2",
      "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdip\ttet",
      "1\t10\ts1\tA\tG\t.\tPASS\t.\tGT\t0/1\t.",
      "1\t20\ts2\tA\tG\t.\tPASS\t.\tGT\t1/1/1\t.",
      "1\t30\ts3\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/1/1/1"
    ), vcf_delay_sm)
    expect_error(
      gen_tibble(
        vcf_delay_sm,
        parser = "vcfR",
        backingfile = file.path(td, "delay_vcfr"),
        quiet = TRUE
      ),
      "more alleles than the ploidy of its individual"
    )
  }
})
