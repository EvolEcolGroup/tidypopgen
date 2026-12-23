# Tests for Phase 3c: sex-aware LD pruning/clumping (unadjusted & PCA-adjusted)
# and homogametic X/Z ROH (windows_indiv_roh, gt_roh_froh, gt_roh_loci,
# gt_roh_islands).

make_ld_sex_gt <- function(system = c("XY", "ZW")) {
  system <- match.arg(system)
  sex_hom <- if (system == "XY") "female" else "male"
  sex_het <- if (system == "XY") "male" else "female"
  # 6 homogametic, 6 heterogametic, 2 unknown sex
  sex_vec <- c(rep(sex_hom, 6), rep(sex_het, 6), NA_character_, NA_character_)
  n_ind <- length(sex_vec)
  x_chr <- if (system == "XY") "X" else "Z"
  y_chr <- if (system == "XY") "Y" else "W"

  # 4 autosome, 4 X/Z, 4 Y/W, 4 MT loci
  chrs <- c(rep("1", 4), rep(x_chr, 4), rep(y_chr, 4), rep("MT", 4))
  n_loci <- length(chrs)
  loci <- tibble::tibble(
    name = paste0("s", seq_len(n_loci)),
    chromosome = chrs,
    position = rep(c(1000L, 2000L, 3000L, 4000L), 4),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )

  set.seed(20260303L)
  mat <- matrix(NA_integer_, nrow = n_ind, ncol = n_loci)
  # Autosomes: correlated pair (1,2) and independent (3,4)
  g1 <- sample(c(0L, 1L, 2L), n_ind, replace = TRUE)
  mat[, 1] <- g1
  mat[, 2] <- g1
  mat[1, 2] <- 2L - mat[1, 2]
  mat[, 3] <- sample(c(0L, 1L, 2L), n_ind, replace = TRUE)
  mat[, 4] <- sample(c(0L, 1L, 2L), n_ind, replace = TRUE)

  # X/Z: females 0/1/2, males 0/2 (+ one deliberate het-haploid 1), unknown 0/2
  # Loci 5 & 6 strongly linked on valid individuals; loci 7 & 8 less linked
  hom_i <- 1:6
  het_i <- 7:12
  unk_i <- 13:14
  mat[hom_i, 5] <- c(0L, 1L, 2L, 0L, 1L, 2L)
  mat[het_i, 5] <- c(0L, 2L, 0L, 2L, 0L, 2L)
  mat[unk_i, 5] <- c(2L, 0L)
  mat[, 6] <- mat[, 5]
  mat[het_i[1], 6] <- 1L # het haploid -> treated as missing!
  mat[hom_i[2], 6] <- 2L
  mat[hom_i, 7] <- c(2L, 0L, 1L, 2L, 1L, 0L)
  mat[het_i, 7] <- c(2L, 0L, 2L, 0L, 0L, 2L)
  mat[unk_i, 7] <- c(0L, 2L)
  mat[hom_i, 8] <- c(0L, 2L, 1L, 0L, 2L, 1L)
  mat[het_i, 8] <- c(0L, 0L, 2L, 2L, 0L, 2L)
  mat[unk_i, 8] <- c(2L, 2L)

  # Y/W: heterogametic 0/2 (+ one het 1), homogametic deliberate calls (ignored)
  mat[het_i, 9] <- c(0L, 2L, 0L, 2L, 2L, 0L)
  mat[het_i, 10] <- c(0L, 2L, 0L, 2L, 2L, 0L)
  mat[het_i[3], 10] <- 1L # het haploid -> missing
  mat[het_i, 11] <- c(2L, 0L, 2L, 0L, 2L, 0L)
  mat[het_i, 12] <- c(0L, 0L, 2L, 2L, 0L, 2L)
  # Deliberately uncorrelated calls in homogametic & unknown (must be ignored!)
  mat[c(hom_i, unk_i), 9:12] <- sample(
    c(0L, 1L, 2L), 8L * 4L,
    replace = TRUE
  )

  # MT: all individuals 0/2 (+ deliberate het 1 treated as missing)
  mt_base <- rep(c(0L, 2L), length.out = n_ind)
  mat[, 13] <- mt_base
  mat[, 14] <- mt_base
  mat[2, 14] <- 1L # het on MT -> missing
  mat[, 15] <- sample(c(0L, 2L), n_ind, replace = TRUE)
  mat[, 16] <- sample(c(0L, 2L), n_ind, replace = TRUE)
  mat[5, 15] <- 1L

  gt <- suppressMessages(gen_tibble(
    mat,
    loci = loci,
    indiv_meta = tibble::tibble(
      id = paste0("id", seq_len(n_ind)),
      sex = sex_vec
    ),
    backingfile = tempfile("ld_sex_")
  ))
  if (system == "ZW") {
    gt <- suppressMessages(
      gt_set_chromosome_types(gt, types = c(Z = "Z", W = "W"))
    )
  }
  gt
}

# Build expected sex-encoded genotype matrix matching PLINK --ld-xchr 2
expected_sex_ld_matrix <- function(gt) {
  g <- show_genotypes(gt)
  types <- as.character(loci_chromosome_types(gt))
  sex <- .gt_sex(gt)
  sys <- gt_sex_system(loci_type_index(gt$genotypes))
  het_code <- if (sys == "ZW") 2L else 1L
  is_het <- sex %in% het_code
  is_unk <- is.na(sex)
  out <- g
  for (j in seq_len(ncol(g))) {
    tp <- types[j]
    if (tp %in% c("X", "Z")) {
      out[is_unk, j] <- NA_real_
      h <- out[is_het, j]
      h[h == 1] <- NA_real_
      out[is_het, j] <- h
    } else if (tp %in% c("Y", "W")) {
      out[!is_het, j] <- NA_real_
      h <- out[is_het, j]
      h[h == 1] <- NA_real_
      h[h == 2] <- 1
      out[is_het, j] <- h
    } else if (tp == "MT") {
      h <- out[, j]
      h[h == 1] <- NA_real_
      h[h == 2] <- 1
      out[, j] <- h
    }
  }
  out
}

test_that("sex-aware LD r^2 (unadjusted & PCA) matches R oracle on X/Y/MT/ZW", {
  gt_xy <- make_ld_sex_gt("XY")
  gt_zw <- make_ld_sex_gt("ZW")
  g_ora <- expected_sex_ld_matrix(gt_xy)
  plan_xy <- suppressMessages(
    .sex_class_plan(
      gt_xy$genotypes,
      non_autosomal_locus_types(gt_xy$genotypes),
      tbl = gt_xy
    )
  )

  # Test pairs within autosome, X, Y, MT
  pairs <- cbind(
    c(1L, 2L), c(1L, 3L),
    c(5L, 6L), c(5L, 7L), c(6L, 8L),
    c(9L, 10L), c(9L, 11L),
    c(13L, 14L), c(13L, 15L)
  )
  r2_cpp <- ld_r2_pairs_cpp(
    BM = .gt_get_fbm(gt_xy),
    rowInd = .gt_fbm_rows(gt_xy),
    colInd = .gt_fbm_cols(gt_xy),
    pairs = pairs,
    pseudohaploid = FALSE,
    locus_class = plan_xy$locus_class,
    indiv_mode = plan_xy$indiv_mode
  )
  for (p in seq_len(ncol(pairs))) {
    a <- g_ora[, pairs[1L, p]]
    b <- g_ora[, pairs[2L, p]]
    ok <- !is.na(a) & !is.na(b)
    expect_equal(r2_cpp$n_shared[p], sum(ok))
    expect_equal(r2_cpp$r2[p], stats::cor(a[ok], b[ok])^2, tolerance = 1e-12)
  }
  # Pair (9, 10) on Y must have r^2 = 1 over the 5 valid males (homogametic
  # noise and male het-haploid were excluded!)
  expect_equal(r2_cpp$n_shared[6L], 5L)
  expect_equal(r2_cpp$r2[6L], 1.0, tolerance = 1e-12)
  # Pair (13, 14) on MT must have exact r^2 = 1 over 13 non-het individuals
  expect_equal(r2_cpp$n_shared[8L], 13L)
  expect_equal(r2_cpp$r2[8L], 1.0, tolerance = 1e-12)

  # PCA-adjusted r^2 oracle check on X, Y, MT
  set.seed(99)
  pcs <- matrix(rnorm(nrow(gt_xy) * 2L), nrow = nrow(gt_xy), ncol = 2L)
  c_basis <- ld_pca_basis(gt_xy$genotypes, pca = pcs, n_pca = 2L)
  r2_pca <- ld_r2_pairs_pca_cpp(
    BM = .gt_get_fbm(gt_xy),
    rowInd = .gt_fbm_rows(gt_xy),
    colInd = .gt_fbm_cols(gt_xy),
    pairs = pairs,
    C = c_basis,
    locus_class = plan_xy$locus_class,
    indiv_mode = plan_xy$indiv_mode
  )
  for (p in seq_len(ncol(pairs))) {
    a <- g_ora[, pairs[1L, p]]
    b <- g_ora[, pairs[2L, p]]
    ok_a <- !is.na(a)
    ok_b <- !is.na(b)
    ok <- ok_a & ok_b
    res_a <- rep(NA_real_, length(a))
    res_b <- rep(NA_real_, length(b))
    res_a[ok_a] <- stats::resid(stats::lm(a[ok_a] ~ pcs[ok_a, ]))
    res_b[ok_b] <- stats::resid(stats::lm(b[ok_b] ~ pcs[ok_b, ]))
    r2_ora <- stats::cor(res_a[ok], res_b[ok])^2
    expect_equal(r2_pca$n_shared[p], sum(ok))
    expect_equal(r2_pca$r2[p], r2_ora, tolerance = 1e-5)
  }

  # loci_ld_prune() & loci_ld_clump(): XY == ZW symmetry, message once,
  # and select_loci_if() forwards sex automatically
  expect_message(
    pr_xy <- loci_ld_prune(gt_xy, window_size = 4, step_size = 1, thr_r2 = 0.8),
    "unknown sex"
  )
  pr_zw <- suppressMessages(
    loci_ld_prune(gt_zw, window_size = 4, step_size = 1, thr_r2 = 0.8)
  )
  expect_identical(pr_xy, pr_zw)
  # Linked Y pair (9, 10) and MT pair (13, 14) must each drop one locus
  expect_equal(sum(pr_xy[9:10]), 1L)
  expect_equal(sum(pr_xy[13:14]), 1L)

  # select_loci_if() forwards sex cleanly and matches direct call
  gt_pruned <- suppressMessages(
    gt_xy %>%
      select_loci_if(
        loci_ld_prune(genotypes, window_size = 4, step_size = 1, thr_r2 = 0.8)
      )
  )
  expect_identical(loci_names(gt_pruned), loci_names(gt_xy)[pr_xy])

  # Clumping (unadjusted & PCA) matches between XY and ZW
  cl_xy <- suppressMessages(
    loci_ld_clump(gt_xy, thr_r2 = 0.8, use_positions = FALSE, size = 4)
  )
  cl_zw <- suppressMessages(
    loci_ld_clump(gt_zw, thr_r2 = 0.8, use_positions = FALSE, size = 4)
  )
  expect_identical(cl_xy, cl_zw)
  expect_equal(sum(cl_xy[9:10]), 1L)
  expect_equal(sum(cl_xy[13:14]), 1L)

  cl_pca_xy <- suppressMessages(
    loci_ld_clump(
      gt_xy,
      thr_r2 = 0.8, use_positions = FALSE, size = 4, pca = pcs
    )
  )
  cl_pca_zw <- suppressMessages(
    loci_ld_clump(
      gt_zw,
      thr_r2 = 0.8, use_positions = FALSE, size = 4, pca = pcs
    )
  )
  expect_identical(cl_pca_xy, cl_pca_zw)

  # Multi-core invariance
  pr_c2 <- suppressMessages(
    loci_ld_prune(
      gt_xy,
      window_size = 4, step_size = 1, thr_r2 = 0.8, n_cores = 2
    )
  )
  expect_identical(pr_c2, pr_xy)
})

test_that("windows_indiv_roh, gt_roh_froh and gt_roh_loci support X/Z", {
  # Build dataset with chr1 (30 loci), chrX (30 loci), chrY (5 loci), MT (5)
  # 5 individuals: 2 females, 2 males, 1 unknown sex
  # Female 1: homozygous everywhere (ROH on chr1 AND chrX)
  # Female 2: heterozygous everywhere (0 ROH)
  # Male 1: homozygous everywhere (ROH on chr1 ONLY; skipped on chrX!)
  # Male 2: heterozygous on chr1, homozygous on chrX (0 ROH; skipped on chrX!)
  # Unknown 5: homozygous everywhere (ROH on chr1 ONLY; skipped on chrX!)
  n_a <- 30L
  n_x <- 30L
  n_y <- 5L
  n_mt <- 5L
  loci <- tibble::tibble(
    name = c(
      paste0("a", seq_len(n_a)), paste0("x", seq_len(n_x)),
      paste0("y", seq_len(n_y)), paste0("m", seq_len(n_mt))
    ),
    chromosome = factor(
      c(rep("1", n_a), rep("X", n_x), rep("Y", n_y), rep("MT", n_mt)),
      levels = c("1", "X", "Y", "MT")
    ),
    position = c(
      seq_len(n_a) * 100000L, seq_len(n_x) * 100000L,
      seq_len(n_y) * 100000L, seq_len(n_mt) * 100000L
    ),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  n_loci <- nrow(loci)
  mat <- matrix(0L, nrow = 5L, ncol = n_loci)
  # Female 2: alternating hets everywhere
  mat[2L, seq_len(n_a + n_x)] <- 1L
  # Male 2: het on chr1, hom on chrX
  mat[4L, seq_len(n_a)] <- 1L
  gt <- suppressMessages(gen_tibble(
    mat,
    loci = loci,
    indiv_meta = tibble::tibble(
      id = c("f1", "f2", "m1", "m2", "u1"),
      population = c("p1", "p1", "p1", "p1", "p1"),
      sex = c("female", "female", "male", "male", NA_character_)
    ),
    backingfile = tempfile("roh_sex_")
  ))

  # Default sex_chromosomes = FALSE keeps autosomes only
  expect_message(
    roh_auto <- windows_indiv_roh(
      gt,
      window_snp = 10, window_het = 0, min_snp = 10, min_kb = 500,
      max_kb_per_snp = 200, max_gap_kb = 500
    ),
    "Using autosomal loci only"
  )
  expect_identical(as.character(unique(roh_auto$chromosome)), "1")
  expect_null(attr(roh_auto, "xz_chromosomes"))

  # sex_chromosomes = TRUE includes X for females ONLY, drops Y & MT
  expect_message(
    roh_sex <- suppressWarnings(windows_indiv_roh(
      gt,
      window_snp = 10, window_het = 0, min_snp = 10, min_kb = 500,
      max_kb_per_snp = 200, max_gap_kb = 500,
      sex_chromosomes = TRUE
    )),
    "Leaving out 10 haploid loci on Y, MT"
  )
  # Runs: f1 on 1 & X; m1 on 1 only; u1 on 1 only; f2 & m2 none!
  expect_identical(roh_sex$id, c("f1", "f1", "m1", "u1"))
  expect_identical(as.character(roh_sex$chromosome), c("1", "X", "1", "1"))

  # gt_roh_froh(by = "genome"): females use len(1)+len(X) = 6e6;
  # males & unknown use len(1) = 3e6
  froh_g <- gt_roh_froh(roh_sex, by = "genome")
  len_1_run <- 30L * 100000L - 100000L + 1L
  expect_equal(
    froh_g$froh,
    c(2 * len_1_run / 6e6, 0, len_1_run / 3e6, 0, len_1_run / 3e6),
    tolerance = 1e-12
  )

  # gt_roh_froh(by = "chromosome"): males & unknown have NA on X
  froh_c <- gt_roh_froh(roh_sex, by = "chromosome")
  x_rows <- froh_c[froh_c$chromosome == "X", ]
  expect_equal(x_rows$froh[1:2], c(len_1_run / 3e6, 0), tolerance = 1e-12)
  expect_true(all(is.na(x_rows$froh[3:5])))
  expect_true(all(is.na(x_rows$length_bp[3:5])))

  # gt_roh_loci() & gt_roh_islands(): on chr1 n_indiv = 5 (3/5 = 0.6);
  # on chrX n_indiv = 2 females (1/2 = 0.5)!
  gt_no_ymt <- gt %>%
    select_loci_if(loci_chromosome_types(genotypes) %in% c("autosome", "X"))
  rl <- gt_roh_loci(roh_sex, show_loci(gt_no_ymt))
  expect_true(all(rl$n_indiv[rl$chromosome == "1"] == 5L))
  expect_equal(rl$prop_roh[rl$chromosome == "1"][1L], 3 / 5)
  expect_true(all(rl$n_indiv[rl$chromosome == "X"] == 2L))
  expect_equal(rl$prop_roh[rl$chromosome == "X"][1L], 1 / 2)
  isl <- gt_roh_islands(roh_sex, show_loci(gt_no_ymt), threshold = 0.5)
  expect_identical(as.character(isl$chromosome), c("1", "X"))

  # Pure X subset runs automatically even with sex_chromosomes = FALSE
  gt_x <- gt %>% select_loci_if(loci_chromosome_types(genotypes) == "X")
  roh_x <- suppressMessages(windows_indiv_roh(
    gt_x,
    window_snp = 10, window_het = 0, min_snp = 10, min_kb = 500,
    max_kb_per_snp = 200, max_gap_kb = 500
  ))
  expect_identical(roh_x$id, "f1")
  froh_x <- gt_roh_froh(roh_x, by = "genome")
  expect_equal(froh_x$froh[1:2], c(len_1_run / 3e6, 0), tolerance = 1e-12)
  expect_true(all(is.na(froh_x$froh[3:5])))

  # Pure Y/MT subset errors cleanly
  gt_ymt <- gt %>%
    select_loci_if(loci_chromosome_types(genotypes) %in% c("Y", "MT"))
  expect_error(
    windows_indiv_roh(gt_ymt, window_snp = 2, min_snp = 2, min_kb = 1),
    "no autosomal or X/Z loci"
  )

  # ZW symmetry: males (homogametic) get Z runs, females skipped
  loci_zw <- loci
  levels(loci_zw$chromosome) <- c("1", "Z", "W", "MT")
  gt_zw <- suppressMessages(gen_tibble(
    mat,
    loci = loci_zw,
    indiv_meta = tibble::tibble(
      id = c("m1", "m2", "f1", "f2", "u1"),
      sex = c("male", "male", "female", "female", NA_character_)
    ),
    backingfile = tempfile("roh_zw_")
  ))
  roh_zw <- suppressMessages(windows_indiv_roh(
    gt_zw,
    window_snp = 10, window_het = 0, min_snp = 10, min_kb = 500,
    max_kb_per_snp = 200, max_gap_kb = 500,
    sex_chromosomes = TRUE
  ))
  expect_identical(roh_zw$id, c("m1", "m1", "f1", "u1"))
  expect_identical(as.character(roh_zw$chromosome), c("1", "Z", "1", "1"))
})

test_that("LD between unlinked X loci does not depend on the counted allele", {
  # 40 independent X loci with a common ALT allele, in 100 females, 100 males
  set.seed(1)
  male <- rep(c(TRUE, FALSE), each = 100)
  mat <- matrix(stats::rbinom(200 * 40, 2, 0.9), 200)
  mat[male, ] <- 2L * stats::rbinom(100 * 40, 1, 0.9)
  make_gt <- function(mat) {
    suppressMessages(gen_tibble(
      mat,
      loci = tibble::tibble(
        name = paste0("x", 1:40), chromosome = "X", position = 1:40 * 1000L,
        genetic_dist = 0, allele_ref = "A", allele_alt = "G"
      ),
      indiv_meta = tibble::tibble(
        id = paste0("i", 1:200), sex = ifelse(male, "male", "female"),
        population = rep(c("a", "b"), 100)
      ),
      backingfile = tempfile("ld_x_"), quiet = TRUE
    ))
  }
  for (gt in list(make_gt(mat), make_gt(2L - mat))) {
    expect_true(all(
      loci_ld_prune(gt, window_size = 40, step_size = 5, thr_r2 = 0.2)
    ))
    # and grouped gen_tibbles give the same loci as ungrouped ones
    grouped <- gt %>% dplyr::group_by(population)
    expect_identical(
      loci_ld_prune(grouped, window_size = 40, step_size = 5, thr_r2 = 0.05),
      loci_ld_prune(gt, window_size = 40, step_size = 5, thr_r2 = 0.05)
    )
    expect_identical(
      loci_ld_clump(grouped, thr_r2 = 0.05), loci_ld_clump(gt, thr_r2 = 0.05)
    )
  }
})

test_that("runs of homozygosity in the PAR of X are found in both sexes", {
  # 100 autosomal loci (all het), then on X 100 PAR and 200 non-PAR loci (all
  # homozygous), every 50 kb
  n_loci <- c(100L, 300L)
  mat <- matrix(0L, 4, 400)
  mat[, 1:100] <- 1L
  gt <- suppressMessages(gen_tibble(
    mat,
    loci = tibble::tibble(
      name = paste0("l", 1:400), chromosome = rep(c("1", "X"), n_loci),
      position = c(1:100, 1:300) * 50000L, genetic_dist = 0,
      allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = tibble::tibble(
      id = c("f1", "f2", "m1", "m2"), population = "p",
      sex = rep(c("female", "male"), each = 2)
    ),
    backingfile = tempfile("roh_par_"), quiet = TRUE
  )) %>%
    gt_set_chromosome_types(
      par = data.frame(chromosome = "X", start = 1, end = 5e6)
    )
  roh <- windows_indiv_roh(gt, sex_chromosomes = TRUE)
  expect_identical(roh$id, c("f1", "f2", "m1", "m2"))
  expect_equal(roh$end, c(15e6, 15e6, 5e6, 5e6))
  # all of X in females, all of its PAR in males
  froh <- gt_roh_froh(roh, by = "chromosome")
  expect_equal(froh$froh[froh$chromosome == "X"], rep(1, 4), tolerance = 0.02)
  froh <- gt_roh_froh(roh)$froh
  expect_equal(froh, c(15, 15, 5, 5) / c(20, 20, 10, 10), tolerance = 0.02)
  # everyone counts on the PAR, only females on the rest of X
  roh_loci <- gt_roh_loci(roh, show_loci(gt))
  expect_equal(roh_loci$n_indiv, rep(c(4, 2), c(200, 200)))
  # chromosome X on its own is not reduced to its PAR
  roh_x <- windows_indiv_roh(
    gt %>% select_loci_if(loci_chromosomes(genotypes) == "X")
  )
  expect_equal(roh_x$end, roh$end)
})

test_that("plots of runs on X only count the individuals searched there", {
  # 100 autosomal loci (het in f2 and m2), then on X 100 loci in PAR1, 200
  # non-PAR and 100 in PAR2 (het in f2), every 50 kb
  mat <- matrix(0L, 5, 500)
  mat[c(2, 4), 1:100] <- 1L
  mat[2, 101:500] <- 1L
  gt <- suppressMessages(gen_tibble(
    mat,
    loci = tibble::tibble(
      name = paste0("l", 1:500), chromosome = rep(c("1", "X"), c(100, 400)),
      position = c(1:100, 1:400) * 50000L, genetic_dist = 0,
      allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = tibble::tibble(
      id = c("f1", "f2", "m1", "m2", "m3"),
      sex = c("female", "female", "male", "male", "male")
    ),
    backingfile = tempfile("roh_plot_"), quiet = TRUE
  )) %>%
    gt_set_chromosome_types(par = data.frame(
      chromosome = "X", start = c(1, 15.01e6), end = c(5e6, 20e6)
    ))
  # the percentage plotted at some positions of a chromosome
  plotted <- function(p, chromosome, position, group = "all") {
    x <- p$data[p$data$chromosome == chromosome & p$data$group == group, ]
    vapply(position, function(pos) {
      x$pct[max(which(x$position < pos | (x$position == pos & !x$after)))]
    }, numeric(1))
  }
  roh <- windows_indiv_roh(gt, sex_chromosomes = TRUE)
  p <- autoplot(roh, type = "coverage")
  # 4 of 5 individuals in the PAR, and 1 of 2 females on the rest of X
  position <- c(1, 100, 101, 300, 301, 400) * 50000
  expect_equal(plotted(p, "X", position), c(80, 80, 50, 50, 80, 80))
  expect_equal(plotted(p, "1", 1e6), 60)
  # the same as at each locus
  roh_loci <- gt_roh_loci(roh, show_loci(gt))
  on_x <- roh_loci$chromosome == "X"
  expect_equal(
    plotted(p, "X", roh_loci$position[on_x]), 100 * roh_loci$prop_roh[on_x]
  )
  # F_ROH is that of gt_roh_froh()
  froh <- autoplot(roh, type = "froh")$data
  expect_equal(froh$froh, gt_roh_froh(roh)$froh[match(froh$id, gt$id)])
  froh <- autoplot(roh, type = "froh", froh_by = "chromosome")$data
  expected <- gt_roh_froh(roh, by = "chromosome")
  expect_equal(
    froh$froh, as.vector(tapply(expected$froh, expected$chromosome, mean))
  )

  # by sex: no line for males between the PARs, where none was searched
  roh <- windows_indiv_roh(gt %>% group_by(sex), sex_chromosomes = TRUE)
  p <- autoplot(roh, type = "coverage")
  expect_equal(plotted(p, "X", position, "male"), c(100, 100, NA, NA, 100, 100))
  expect_equal(plotted(p, "X", position, "female"), rep(50, 6))
  expect_no_warning(ggplot2::ggplot_build(p))

  # X without PAR on its own: males have no F_ROH
  roh <- windows_indiv_roh(gt %>% select_loci(201:300))
  p <- autoplot(roh, type = "froh")
  expect_equal(p$data$froh, gt_roh_froh(roh)$froh)
  expect_identical(is.na(p$data$froh), c(FALSE, FALSE, TRUE, TRUE, TRUE))
  expect_no_warning(ggplot2::ggplot_build(p))
})
