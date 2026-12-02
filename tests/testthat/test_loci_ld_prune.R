# the PLINK fixture: 60 individuals, two chromosomes of 100 loci in LD, with
# missing genotypes (see data-raw/validate/create_plink_ld_test_data.R)
plink_dir <- test_path("testdata", "plink_ld")
ld_gt <- gen_tibble(file.path(plink_dir, "ld.bed"),
  backingfile = tempfile("ld_"), quiet = TRUE
)

test_that("r2 over the individuals genotyped at both loci matches PLINK", {
  plink_r2 <- utils::read.table(file.path(plink_dir, "ld.ld"), header = TRUE)
  pairs <- rbind(
    match(plink_r2$SNP_A, loci_names(ld_gt)),
    match(plink_r2$SNP_B, loci_names(ld_gt))
  )
  r2 <- ld_r2_pairs_cpp(
    .gt_get_fbm(ld_gt), .gt_fbm_rows(ld_gt), .gt_fbm_cols(ld_gt), pairs
  )
  # (PLINK writes 6 digits)
  expect_equal(r2$r2, plink_r2$R2, tolerance = 1e-5)
  # the same as cor() over the individuals genotyped at both loci
  geno <- show_genotypes(ld_gt)
  shared <- !is.na(geno[, pairs[1, 1]]) & !is.na(geno[, pairs[2, 1]])
  expect_equal(
    r2$r2[1],
    stats::cor(geno[shared, pairs[1, 1]], geno[shared, pairs[2, 1]])^2
  )
  expect_identical(r2$n_shared[1], sum(shared))
})

test_that("r2 of complete and incomplete loci matches cor()", {
  # example-missing (bigsnpr): 200 individuals and 500 loci, 133 of them
  # complete; the r2 of two complete loci takes a shortcut (only the sum of
  # the products is counted), which must not be taken when only one of the
  # two loci is complete
  bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  missing_gt <- gen_tibble(
    bed_file,
    backingfile = tempfile("missing_"),
    quiet = TRUE
  )
  geno <- show_genotypes(missing_gt)
  complete <- colSums(is.na(geno)) == 0
  # each locus with the next five
  pairs <- rbind(rep(1:495, each = 5), rep(1:495, each = 5) + 1:5)
  # pairs of two complete loci, of a complete and an incomplete locus (in
  # both orders), and of two incomplete loci are all tested
  expect_true(all(table(complete[pairs[1, ]], complete[pairs[2, ]]) > 0))
  r2 <- ld_r2_pairs_cpp(
    .gt_get_fbm(missing_gt), .gt_fbm_rows(missing_gt),
    .gt_fbm_cols(missing_gt), pairs
  )
  # the reference: cor() over the individuals genotyped at both loci
  ref <- apply(pairs, 2, function(p) {
    shared <- !is.na(geno[, p[1]]) & !is.na(geno[, p[2]])
    c(sum(shared), stats::cor(geno[shared, p[1]], geno[shared, p[2]])^2)
  })
  expect_identical(r2$n_shared, as.integer(ref[1, ]))
  expect_equal(r2$r2, ref[2, ])
})

test_that("loci_ld_prune matches plink --indep-pairwise", {
  # file name, then window_size, step_size, thr_r2 and window_in_kb
  settings <- list(
    list("w10_s1_r05", 10, 1, 0.5, FALSE),
    list("w20_s5_r02", 20, 5, 0.2, FALSE),
    list("w2_s1_r08", 2, 1, 0.8, FALSE),
    list("w50kb_s1_r02", 50, 1, 0.2, TRUE)
  )
  for (s in settings) {
    keep <- loci_ld_prune(ld_gt,
      window_size = s[[2]], step_size = s[[3]], thr_r2 = s[[4]],
      window_in_kb = s[[5]]
    )
    plink_in <- readLines(file.path(plink_dir, paste0(s[[1]], ".prune.in")))
    expect_identical(loci_names(ld_gt)[keep], plink_in)
  }
  # the indices of the loci kept
  expect_identical(
    loci_ld_prune(ld_gt,
      window_size = 10, step_size = 1, thr_r2 = 0.5, return_id = TRUE
    ),
    which(loci_ld_prune(ld_gt, window_size = 10, step_size = 1, thr_r2 = 0.5))
  )
})

test_that("loci_ld_prune keeps PLINK's loci whatever n_cores", {
  # the chromosomes are pruned in parallel, each packed as its window moves,
  # or, when one holds most of the loci (as here with chromosome 1 alone and
  # two cores), one after the other, each packed first; PLINK prunes each
  # chromosome on its own, so pruning chromosome 1 alone keeps its loci of
  # the .prune.in file
  chr1_gt <- ld_gt %>% select_loci_if(loci_chromosomes(genotypes) == "1")
  for (s in list(list("w20_s5_r02", 20, 5, 0.2, FALSE),
                 list("w50kb_s1_r02", 50, 1, 0.2, TRUE))) {
    plink_in <- readLines(file.path(plink_dir, paste0(s[[1]], ".prune.in")))
    for (n_cores in 1:2) {
      keep <- loci_ld_prune(ld_gt,
        window_size = s[[2]], step_size = s[[3]], thr_r2 = s[[4]],
        window_in_kb = s[[5]], n_cores = n_cores
      )
      expect_identical(loci_names(ld_gt)[keep], plink_in)
      keep <- loci_ld_prune(chr1_gt,
        window_size = s[[2]], step_size = s[[3]], thr_r2 = s[[4]],
        window_in_kb = s[[5]], n_cores = n_cores
      )
      expect_identical(
        loci_names(chr1_gt)[keep],
        intersect(plink_in, loci_names(chr1_gt))
      )
    }
  }
  # a window larger than the chromosome: one slot per locus in the ring
  # buffer (one core), or all the loci packed first (two cores)
  expect_identical(
    loci_ld_prune(chr1_gt,
      window_size = 150, step_size = 10, thr_r2 = 0.2, n_cores = 1
    ),
    loci_ld_prune(chr1_gt,
      window_size = 150, step_size = 10, thr_r2 = 0.2, n_cores = 2
    )
  )
})

test_that("r2 and pruning match PLINK with several words per locus", {
  # the individuals of the PLINK fixture stacked three times: each bit plane
  # of a locus then takes three 64-bit words (180 individuals, the last word
  # partly filled), while r2, the minor allele frequencies, and so the loci
  # kept, are those of the fixture
  geno <- show_genotypes(ld_gt)
  stacked_gt <- gen_tibble(
    x = rbind(geno, geno, geno),
    indiv_meta = data.frame(id = paste0("ind", 1:180), population = "pop"),
    loci = show_loci(ld_gt) %>% select(-big_index),
    backingfile = tempfile("ld_stacked_"),
    quiet = TRUE
  )
  # r2 of the pairs written by plink --r2
  plink_r2 <- utils::read.table(file.path(plink_dir, "ld.ld"), header = TRUE)
  pairs <- rbind(
    match(plink_r2$SNP_A, loci_names(stacked_gt)),
    match(plink_r2$SNP_B, loci_names(stacked_gt))
  )
  r2 <- ld_r2_pairs_cpp(
    .gt_get_fbm(stacked_gt), .gt_fbm_rows(stacked_gt),
    .gt_fbm_cols(stacked_gt), pairs
  )
  expect_equal(r2$r2, plink_r2$R2, tolerance = 1e-5)
  # the loci kept by plink --indep-pairwise, with windows in loci and in kb
  keep <- loci_ld_prune(stacked_gt,
    window_size = 20, step_size = 5, thr_r2 = 0.2
  )
  plink_in <- readLines(file.path(plink_dir, "w20_s5_r02.prune.in"))
  expect_identical(loci_names(stacked_gt)[keep], plink_in)
  keep <- loci_ld_prune(stacked_gt,
    window_size = 50, step_size = 1, thr_r2 = 0.2, window_in_kb = TRUE
  )
  plink_in <- readLines(file.path(plink_dir, "w50kb_s1_r02.prune.in"))
  expect_identical(loci_names(stacked_gt)[keep], plink_in)
})

test_that("loci_ld_prune checks its parameters as PLINK does", {
  expect_error(
    loci_ld_prune(ld_gt, window_size = 1, step_size = 1, thr_r2 = 0.5),
    "'window_size' should be an integer of at least 2"
  )
  expect_error(
    loci_ld_prune(ld_gt, window_size = 5, step_size = 10, thr_r2 = 0.5),
    "'step_size' should not be larger than 'window_size'"
  )
  expect_warning(
    loci_ld_prune(ld_gt,
      window_size = 50, step_size = 2, thr_r2 = 0.5, window_in_kb = TRUE
    ),
    "'step_size' should be 1 when the window is in kb"
  )
  expect_error(
    loci_ld_prune(ld_gt, window_size = 10, step_size = 1, thr_r2 = 1),
    "'thr_r2' should be at least 0, and less than 1"
  )
  expect_error(
    loci_ld_prune(ld_gt,
      window_size = 10, step_size = 1, thr_r2 = 0.5, min_shared = 1
    ),
    "'min_shared' should be an integer of at least 2"
  )
  expect_error(
    loci_ld_prune(ld_gt,
      window_size = 10, step_size = 1, thr_r2 = 0.5, min_shared = 1e10
    ),
    "and at most .Machine$integer.max",
    fixed = TRUE
  )
})

test_that("the C++ pruning checks its chromosomes and vectors", {
  # (the chromosomes must be ranges of loci that do not overlap: two
  # threads must never prune the same locus)
  n_loci <- count_loci(ld_gt)
  prune_cpp <- function(chrom_start = c(0L, 100L), chrom_size = c(100L, 100L),
                        pos = show_loci(ld_gt)$position, maf = rep(0.3, n_loci),
                        window_size = 10L) {
    ld_prune_cpp(.gt_get_fbm(ld_gt), .gt_fbm_rows(ld_gt), .gt_fbm_cols(ld_gt),
      chrom_start = chrom_start, chrom_size = chrom_size, pos = pos,
      window_size = window_size, window_kb = FALSE, step = 1L, thr = 0.5,
      maf = maf, min_shared = 2L, remove_insufficient = FALSE, ncores = 1L
    )
  }
  # positions as doubles give the same loci as integers
  expect_identical(
    prune_cpp(pos = as.double(show_loci(ld_gt)$position)),
    prune_cpp()
  )
  # loci in no chromosome are not kept
  expect_identical(prune_cpp(chrom_start = 0L, chrom_size = 100L)[101:200],
                   rep(0L, 100))
  expect_error(prune_cpp(pos = as.character(1:n_loci)), "numeric vector")
  expect_error(prune_cpp(maf = 0.3), "one value per locus")
  expect_error(prune_cpp(window_size = 0L), "should be positive")
  expect_error(prune_cpp(chrom_size = 100L), "same length")
  expect_error(prune_cpp(chrom_start = c(0L, 50L)), "do not overlap")
  expect_error(prune_cpp(chrom_size = c(100L, 101L)), "do not overlap")
  expect_error(prune_cpp(chrom_size = c(100L, NA)), "do not overlap")
  # a step larger than the window (refused by loci_ld_prune(), not by the
  # C++ code): the ring buffer holds the step's loci, as all the loci packed
  # first do
  step_cpp <- function(ncores) {
    ld_prune_cpp(.gt_get_fbm(ld_gt), .gt_fbm_rows(ld_gt), .gt_fbm_cols(ld_gt),
      chrom_start = 0L, chrom_size = 100L,
      pos = show_loci(ld_gt)$position, window_size = 2L, window_kb = FALSE,
      step = 5L, thr = 0.5, maf = rep(0.3, n_loci), min_shared = 2L,
      remove_insufficient = FALSE, ncores = ncores
    )
  }
  expect_identical(step_cpp(1L), step_cpp(2L))
})

test_that("loci_ld_prune treats pairs with few shared individuals as asked", {
  # with a minimum above the number of individuals, no pair has an r2: with
  # "keep", only the loci with no variance are pruned (as in PLINK: the
  # monomorphic locus, and the one genotyped in two individuals with the same
  # genotype); with "remove", every pair in a window is linked
  keep_all <- loci_ld_prune(ld_gt,
    window_size = 10, step_size = 1, thr_r2 = 0.5, min_shared = 61
  )
  no_variance <- apply(show_genotypes(ld_gt), 2, function(g) {
    length(unique(stats::na.omit(g))) < 2
  })
  expect_identical(which(!keep_all), which(no_variance))
  remove_all <- loci_ld_prune(ld_gt,
    window_size = 10, step_size = 1, thr_r2 = 0.5, min_shared = 61,
    insufficient = "remove"
  )
  expect_lt(sum(remove_all), sum(keep_all) / 5)
  # by hand: the first and third loci are genotyped in different individuals
  # (none at both), and the other pairs have r2 = 0 and 0.25; the first
  # locus has the lowest MAF (0.25, against 0.5 and 0.5)
  hand_gt <- gen_tibble(
    x = cbind(
      c(0, 0, 1, 1, NA, NA, NA, NA),
      c(0, 2, 1, 1, 0, 2, 1, 1),
      c(NA, NA, NA, NA, 0, 1, 2, 1)
    ),
    indiv_meta = data.frame(id = letters[1:8], population = "pop1"),
    loci = data.frame(
      name = c("rs1", "rs2", "rs3"),
      chromosome = 1,
      position = c(1000, 2000, 3000),
      genetic_dist = 0,
      allele_ref = "A",
      allele_alt = "T"
    ),
    backingfile = tempfile(),
    quiet = TRUE
  )
  # with "keep", no pair is linked, and every locus is kept (as plink
  # --indep-pairwise 3 1 0.5); with "remove", the first and third loci are
  # linked, and the first, with the lower MAF, is pruned
  expect_identical(
    loci_ld_prune(hand_gt, window_size = 3, step_size = 1, thr_r2 = 0.5),
    c(TRUE, TRUE, TRUE)
  )
  expect_identical(
    loci_ld_prune(hand_gt,
      window_size = 3, step_size = 1, thr_r2 = 0.5, insufficient = "remove"
    ),
    c(FALSE, TRUE, TRUE)
  )
})

test_that("loci_ld_prune uses pairs genotyped together in min_shared", {
  # two loci with the same genotypes in the 4 individuals genotyped at both
  # (r2 = 1); the first locus has the lower MAF (0.4, against 0.5)
  pair_gt <- gen_tibble(
    x = cbind(c(0, 1, 2, 0, NA, 1), c(0, 1, 2, 0, 2, NA)),
    indiv_meta = data.frame(id = letters[1:6], population = "pop1"),
    loci = data.frame(
      name = c("rs1", "rs2"),
      chromosome = 1,
      position = c(1000, 2000),
      genetic_dist = 0,
      allele_ref = "A",
      allele_alt = "T"
    ),
    backingfile = tempfile(),
    quiet = TRUE
  )
  # with min_shared equal to the number of individuals genotyped at both
  # loci, their r2 is used, and the locus with the lower MAF is pruned
  expect_identical(
    loci_ld_prune(pair_gt,
      window_size = 2, step_size = 1, thr_r2 = 0.5, min_shared = 4
    ),
    c(FALSE, TRUE)
  )
  # with one more, the pair has no reliable r2, and both loci are kept
  expect_identical(
    loci_ld_prune(pair_gt,
      window_size = 2, step_size = 1, thr_r2 = 0.5, min_shared = 5
    ),
    c(TRUE, TRUE)
  )
})

test_that("loci_ld_prune windows in kb include loci at their size", {
  # three loci with the same genotypes (r2 = 1, and the same MAF, so that the
  # later locus of a pair is pruned): the second is exactly 10 kb from the
  # first, the third 10 kb and 1 bp from the second
  window_gt <- gen_tibble(
    x = matrix(c(0, 1, 2, 0, 1, 2), nrow = 6, ncol = 3),
    indiv_meta = data.frame(id = letters[1:6], population = "pop1"),
    loci = data.frame(
      name = c("rs1", "rs2", "rs3"),
      chromosome = 1,
      position = c(1000, 11000, 21001),
      genetic_dist = 0,
      allele_ref = "A",
      allele_alt = "T"
    ),
    backingfile = tempfile(),
    quiet = TRUE
  )
  # the window of 10 kb from the first locus includes the second, which is
  # pruned; the third is alone in its window (as plink --indep-pairwise 10kb
  # 1 0.2)
  expect_identical(
    loci_ld_prune(window_gt,
      window_size = 10, step_size = 1, thr_r2 = 0.2, window_in_kb = TRUE
    ),
    c(TRUE, FALSE, TRUE)
  )
})

test_that("loci_ld_prune windows in kb can be shorter than the gaps", {
  # four loci with the same genotypes (r2 = 1, and the same MAF), 100 kb
  # apart
  far_gt <- gen_tibble(
    x = matrix(c(0, 1, 2, 0, 1, 2), nrow = 6, ncol = 4),
    indiv_meta = data.frame(id = letters[1:6], population = "pop1"),
    loci = data.frame(
      name = paste0("rs", 1:4),
      chromosome = 1,
      position = c(1, 2, 3, 4) * 100000,
      genetic_dist = 0,
      allele_ref = "A",
      allele_alt = "T"
    ),
    backingfile = tempfile(),
    quiet = TRUE
  )
  # with windows of 50 kb, each locus is alone in its window, and all are
  # kept; with windows of 100 kb, each pair of neighbours is compared, and
  # the later locus is pruned (as plink --indep-pairwise 50kb 1 0.2, and
  # 100kb 1 0.2)
  expect_identical(
    loci_ld_prune(far_gt,
      window_size = 50, step_size = 1, thr_r2 = 0.2, window_in_kb = TRUE
    ),
    c(TRUE, TRUE, TRUE, TRUE)
  )
  expect_identical(
    loci_ld_prune(far_gt,
      window_size = 100, step_size = 1, thr_r2 = 0.2, window_in_kb = TRUE
    ),
    c(TRUE, FALSE, TRUE, FALSE)
  )
})

test_that("loci_ld_prune keeps lone loci with no variance, as PLINK", {
  # the first, third and fifth loci are monomorphic: the first and third on
  # chromosome 1, far from the others; the fifth alone on chromosome 2
  monomorphic <- rep(0, 6)
  lone_gt <- gen_tibble(
    x = cbind(
      monomorphic, c(0, 1, 2, 0, 1, 2), monomorphic, c(1, 0, 2, 1, 0, 1),
      monomorphic
    ),
    indiv_meta = data.frame(id = letters[1:6], population = "pop1"),
    loci = data.frame(
      name = paste0("rs", 1:5),
      chromosome = c(1, 1, 1, 1, 2),
      position = c(1, 200, 300, 400, 1) * 1000,
      genetic_dist = 0,
      allele_ref = "A",
      allele_alt = "T"
    ),
    backingfile = tempfile(),
    quiet = TRUE
  )
  # with windows of 50 kb, the first locus is alone in the first window of
  # its chromosome, and is kept, while the third is removed when it enters
  # a later window (as plink --indep-pairwise 50kb 1 0.2)
  expect_identical(
    loci_ld_prune(lone_gt,
      window_size = 50, step_size = 1, thr_r2 = 0.2, window_in_kb = TRUE
    ),
    c(TRUE, TRUE, FALSE, TRUE, TRUE)
  )
  # with windows of 2 loci, the first window holds the first two loci, and
  # the first is removed; the locus alone on its chromosome is still kept
  # (as plink --indep-pairwise 2 1 0.2)
  expect_identical(
    loci_ld_prune(lone_gt, window_size = 2, step_size = 1, thr_r2 = 0.2),
    c(FALSE, TRUE, FALSE, TRUE, TRUE)
  )
})

test_that("loci_ld_prune works with several cores and grouped gen_tibbles", {
  one_core <- loci_ld_prune(ld_gt,
    window_size = 10, step_size = 1, thr_r2 = 0.5, n_cores = 1
  )
  expect_identical(
    loci_ld_prune(ld_gt,
      window_size = 10, step_size = 1, thr_r2 = 0.5, n_cores = 2
    ),
    one_core
  )
  grouped_gt <- ld_gt %>%
    mutate(group = rep(c("a", "b"), each = 30)) %>%
    group_by(group)
  expect_identical(
    loci_ld_prune(grouped_gt, window_size = 10, step_size = 1, thr_r2 = 0.5),
    one_core
  )
})

test_that("r2 of pseudohaploid data estimates the r2 of diploid genotypes", {
  # a pseudohaploid copy of the PLINK fixture: each heterozygote becomes a
  # random homozygote (one allele, counted as 0 or 2)
  geno <- show_genotypes(ld_gt)
  set.seed(1)
  het <- !is.na(geno) & geno == 1
  geno[het] <- sample(c(0, 2), sum(het), replace = TRUE)
  ph_gt <- gen_tibble(
    x = geno,
    indiv_meta = data.frame(id = ld_gt$id, population = "pop1"),
    loci = show_loci(ld_gt)[, c(
      "name", "chromosome", "position", "genetic_dist", "allele_ref",
      "allele_alt"
    )],
    backingfile = tempfile("ph_"), quiet = TRUE
  )
  # (the same genotypes, not marked as pseudohaploid)
  dip_gt <- ph_gt
  ph_gt <- gt_pseudohaploid(ph_gt, test_n_loci = NULL)
  expect_false(tidypopgen:::ld_pseudohaploid(dip_gt$genotypes))
  expect_true(tidypopgen:::ld_pseudohaploid(ph_gt$genotypes))
  pairs <- rbind(1:199, 2:200)
  r2_plink <- ld_r2_pairs_cpp(
    .gt_get_fbm(ph_gt), .gt_fbm_rows(ph_gt), .gt_fbm_cols(ph_gt), pairs
  )
  r2_ph <- ld_r2_pairs_cpp(
    .gt_get_fbm(ph_gt), .gt_fbm_rows(ph_gt), .gt_fbm_cols(ph_gt), pairs,
    pseudohaploid = TRUE
  )
  # the squared covariance over the expected variances 2 p (1 - p), over
  # the individuals genotyped at both loci (with missing genotypes)
  a <- geno[, 1]
  b <- geno[, 2]
  shared <- !is.na(a) & !is.na(b)
  p_a <- mean(a[shared]) / 2
  p_b <- mean(b[shared]) / 2
  covariance <- mean((a[shared] - 2 * p_a) * (b[shared] - 2 * p_b))
  expect_equal(
    r2_ph$r2[1],
    min(1, covariance^2 / (2 * p_a * (1 - p_a) * 2 * p_b * (1 - p_b)))
  )
  expect_identical(r2_ph$n_shared, r2_plink$n_shared)
  # with pseudohaploid genotypes only (0 or 2), the observed variances are
  # twice the expected ones: 4 times PLINK's r2, capped at 1
  expect_equal(r2_ph$r2, pmin(1, 4 * r2_plink$r2))
  # pruning and clumping: pseudohaploid gen_tibbles are accepted, and
  # their loci are found linked with this r2 (more often than with PLINK's
  # r2 on the same genotypes, not marked as pseudohaploid)
  expect_lt(
    sum(loci_ld_prune(ph_gt, window_size = 10, step_size = 1, thr_r2 = 0.4)),
    sum(loci_ld_prune(dip_gt, window_size = 10, step_size = 1, thr_r2 = 0.4))
  )
  expect_lt(
    sum(loci_ld_clump(ph_gt, thr_r2 = 0.4, size = 10, use_positions = FALSE)),
    sum(loci_ld_clump(dip_gt, thr_r2 = 0.4, size = 10, use_positions = FALSE))
  )
})
