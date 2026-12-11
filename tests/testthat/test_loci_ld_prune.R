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


test_that("ancestry-adjusted r2 matches lm() and cor() across ploidy", {
  bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  sub_gt <- gen_tibble(
    bed_file,
    backingfile = tempfile("adj_miss_"),
    quiet = TRUE
  ) %>%
    select_loci(1:80)
  geno <- show_genotypes(sub_gt)
  n_ind <- nrow(geno)
  complete <- colSums(is.na(geno)) == 0
  pairs <- rbind(rep(1:75, each = 5), rep(1:75, each = 5) + 1:5)
  expect_true(all(table(complete[pairs[1, ]], complete[pairs[2, ]]) > 0))

  # 1. Intercept-only basis (K = 0) matches unadjusted diploid and pseudohaploid
  c0 <- matrix(1 / sqrt(n_ind), nrow = n_ind, ncol = 1)
  r2_unadj <- ld_r2_pairs_cpp(
    .gt_get_fbm(sub_gt), .gt_fbm_rows(sub_gt), .gt_fbm_cols(sub_gt), pairs
  )
  r2_k0 <- ld_r2_pairs_pca_cpp(
    .gt_get_fbm(sub_gt), .gt_fbm_rows(sub_gt), .gt_fbm_cols(sub_gt), pairs, c0
  )
  both_comp <- complete[pairs[1, ]] & complete[pairs[2, ]]
  expect_identical(r2_k0$n_shared, r2_unadj$n_shared)
  expect_equal(r2_k0$r2[both_comp], r2_unadj$r2[both_comp], tolerance = 1e-12)
  expect_equal(r2_k0$r2[!both_comp], r2_unadj$r2[!both_comp], tolerance = 1e-5)

  # 2. Structure-adjusted r2 (K = 3 from missing-data GRM PCA)
  pca <- gt_pca(sub_gt, k = 4, n_cores = 1)
  c_basis <- tidypopgen:::ld_pca_basis(sub_gt$genotypes, pca = pca, n_pca = 3)
  expect_equal(crossprod(c_basis), diag(4), tolerance = 1e-14)
  u_mat <- unclass(pca$u)[, 1:3, drop = FALSE]

  # Reference OLS residuals per locus on observed individuals
  resid_mat <- function(g_mat, u_cov) {
    q <- ncol(u_cov) + 1L
    e_mat <- matrix(NA_real_, nrow = nrow(g_mat), ncol = ncol(g_mat))
    for (l in seq_len(ncol(g_mat))) {
      obs <- !is.na(g_mat[, l])
      if (sum(obs) > q) {
        x_obs <- cbind(1, u_cov[obs, , drop = FALSE])
        # (lm.fit() drops collinear columns, as the kernel does)
        e_mat[obs, l] <- stats::lm.fit(x_obs, g_mat[obs, l])$residuals
      }
    }
    e_mat
  }
  ref_r2 <- function(e_mat, d_wt, cap_one = FALSE) {
    vapply(seq_len(ncol(pairs)), function(idx) {
      a <- pairs[1, idx]
      b <- pairs[2, idx]
      sh <- !is.na(e_mat[, a]) & !is.na(e_mat[, b])
      if (sum(sh) < 2) return(NaN)
      ea <- e_mat[sh, a] - mean(e_mat[sh, a])
      eb <- e_mat[sh, b] - mean(e_mat[sh, b])
      va <- sum(d_wt[sh] * ea^2)
      vb <- sum(d_wt[sh] * eb^2)
      if (va <= 1e-11 * sum(sh) || vb <= 1e-11 * sum(sh)) return(NaN)
      val <- sum(ea * eb)^2 / (va * vb)
      if (cap_one) min(1, val) else val
    }, numeric(1))
  }

  e_dip <- resid_mat(geno, u_mat)
  r2_dip <- ld_r2_pairs_pca_cpp(
    .gt_get_fbm(sub_gt), .gt_fbm_rows(sub_gt), .gt_fbm_cols(sub_gt),
    pairs, c_basis
  )
  ref_dip <- ref_r2(e_dip, rep(1, n_ind), cap_one = FALSE)
  expect_equal(r2_dip$r2[both_comp], ref_dip[both_comp], tolerance = 1e-12)
  expect_equal(r2_dip$r2[!both_comp], ref_dip[!both_comp], tolerance = 1e-5)

  # 3. Collinear ADMIXTURE-like Q matrix whose rows sum to 1
  set.seed(42)
  raw_q <- matrix(stats::runif(n_ind * 4), nrow = n_ind, ncol = 4)
  q_mat <- raw_q / rowSums(raw_q)
  c_q4 <- tidypopgen:::ld_pca_basis(sub_gt$genotypes, pca = q_mat, n_pca = NULL)
  c_q3 <- tidypopgen:::ld_pca_basis(sub_gt$genotypes, pca = q_mat, n_pca = 3)
  expect_identical(ncol(c_q4), 4L)
  r2_q4 <- ld_r2_pairs_pca_cpp(
    .gt_get_fbm(sub_gt), .gt_fbm_rows(sub_gt), .gt_fbm_cols(sub_gt), pairs, c_q4
  )
  r2_q3 <- ld_r2_pairs_pca_cpp(
    .gt_get_fbm(sub_gt), .gt_fbm_rows(sub_gt), .gt_fbm_cols(sub_gt), pairs, c_q3
  )
  expect_equal(r2_q4$r2, r2_q3$r2, tolerance = 1e-6)

  # 4. All-pseudohaploid and mixed diploid + pseudohaploid (across 64-bit words)
  geno_mix <- geno
  ph_rows <- 1:90
  het_ph <- !is.na(geno_mix[ph_rows, ]) & geno_mix[ph_rows, ] == 1
  geno_mix[ph_rows, ][het_ph] <- sample(
    c(0, 2), sum(het_ph), replace = TRUE
  )
  mix_gt <- gen_tibble(
    x = geno_mix,
    indiv_meta = data.frame(id = sub_gt$id, population = "pop1"),
    loci = show_loci(sub_gt)[, c(
      "name", "chromosome", "position", "genetic_dist", "allele_ref",
      "allele_alt"
    )],
    backingfile = tempfile("adj_mix_"),
    quiet = TRUE
  )
  mix_gt <- gt_pseudohaploid(mix_gt, test_n_loci = NULL)
  ph_ind <- tidypopgen:::ld_pseudohaploid_ind(mix_gt$genotypes, TRUE)
  expect_true(any(ph_ind == 1L) && any(ph_ind == 0L))

  e_mix <- resid_mat(show_genotypes(mix_gt), u_mat)
  d_mix <- ifelse(ph_ind == 1L, 0.5, 1.0)
  r2_mix <- ld_r2_pairs_pca_cpp(
    .gt_get_fbm(mix_gt), .gt_fbm_rows(mix_gt), .gt_fbm_cols(mix_gt),
    pairs, c_basis, ph_ind
  )
  ref_mix <- ref_r2(e_mix, d_mix, cap_one = TRUE)
  expect_equal(r2_mix$r2[both_comp], ref_mix[both_comp], tolerance = 1e-12)
  expect_equal(r2_mix$r2[!both_comp], ref_mix[!both_comp], tolerance = 1e-5)

  # All-pseudohaploid mode equals min(1, 4 * diploid-formula residual r2)
  geno_all_ph <- geno
  het_all <- !is.na(geno_all_ph) & geno_all_ph == 1
  geno_all_ph[het_all] <- sample(c(0, 2), sum(het_all), replace = TRUE)
  all_ph_gt <- gen_tibble(
    x = geno_all_ph,
    indiv_meta = data.frame(id = sub_gt$id, population = "pop1"),
    loci = show_loci(sub_gt)[, c(
      "name", "chromosome", "position", "genetic_dist", "allele_ref",
      "allele_alt"
    )],
    backingfile = tempfile("adj_allph_"),
    quiet = TRUE
  )
  r2_ph_raw <- ld_r2_pairs_pca_cpp(
    .gt_get_fbm(all_ph_gt), .gt_fbm_rows(all_ph_gt), .gt_fbm_cols(all_ph_gt),
    pairs, c_basis
  )
  r2_ph_adj <- ld_r2_pairs_pca_cpp(
    .gt_get_fbm(all_ph_gt), .gt_fbm_rows(all_ph_gt), .gt_fbm_cols(all_ph_gt),
    pairs, c_basis, rep(1L, n_ind)
  )
  expect_equal(r2_ph_adj$r2, pmin(1, 4 * r2_ph_raw$r2), tolerance = 1e-12)

  # The cutoff of no residual variance applies to the weighted variance, for
  # complete and incomplete pseudohaploid loci alike: here the squared
  # residuals sum to 1.28e-10, above the cutoff (1e-11 per individual), and
  # their weighted sum, 6.4e-11, below it
  g_tiny <- c(0, 0, 0, 0, 2, 2, 2, 2, 0)
  tiny_gt <- gen_tibble(
    x = cbind(g_tiny, g_tiny, c(g_tiny[-9], NA)),
    indiv_meta = data.frame(id = paste0("i", 1:9), population = "pop1"),
    loci = data.frame(
      name = paste0("s", 1:3), chromosome = 1L, position = 1:3 * 100L,
      genetic_dist = 0, allele_ref = "A", allele_alt = "G"
    ),
    backingfile = tempfile("adj_tiny_"),
    quiet = TRUE
  )
  u_tiny <- cbind(g_tiny + 4e-6 * c(1, -1, 1, -1, 1, -1, 1, -1, 0))
  r2_tiny <- ld_r2_pairs_pca_cpp(
    .gt_get_fbm(tiny_gt), .gt_fbm_rows(tiny_gt), .gt_fbm_cols(tiny_gt),
    rbind(c(1, 1), c(2, 3)),
    tidypopgen:::ld_pca_basis(tiny_gt$genotypes, pca = u_tiny, n_pca = NULL),
    rep(1L, 9)
  )
  expect_identical(r2_tiny$n_shared, c(9L, 8L))
  expect_true(all(is.nan(r2_tiny$r2)))

  # End-to-end R-level loci_ld_prune() and loci_ld_clump() on gt_pseudohaploid()
  # data (both mixed diploid/pseudohaploid and all-pseudohaploid)
  all_ph_marked <- gt_pseudohaploid(all_ph_gt, test_n_loci = NULL)
  expect_identical(
    loci_ld_prune(mix_gt, window_size = 10, step_size = 1, thr_r2 = 0.2,
                  pca = u_mat, n_cores = 1),
    loci_ld_prune(mix_gt, window_size = 10, step_size = 1, thr_r2 = 0.2,
                  pca = u_mat, n_cores = 2)
  )
  expect_identical(
    loci_ld_clump(mix_gt, thr_r2 = 0.2, size = 50, pca = u_mat, n_cores = 1),
    loci_ld_clump(mix_gt, thr_r2 = 0.2, size = 50, pca = u_mat, n_cores = 2)
  )
  # Because all-pseudohaploid adjusted r^2 = min(1, 4 * diploid-formula r^2),
  # pruning/clumping all_ph_marked at thr_r2 = 0.4 matches pruning/clumping the
  # unmarked 0/2 genotypes at thr_r2 = 0.1
  expect_identical(
    loci_ld_prune(all_ph_marked, window_size = 10, step_size = 1, thr_r2 = 0.4,
                  pca = u_mat, n_cores = 2),
    loci_ld_prune(all_ph_gt, window_size = 10, step_size = 1, thr_r2 = 0.1,
                  pca = u_mat, n_cores = 1)
  )
  expect_identical(
    loci_ld_clump(all_ph_marked, thr_r2 = 0.4, size = 50, pca = u_mat,
                  n_cores = 2),
    loci_ld_clump(all_ph_gt, thr_r2 = 0.1, size = 50, pca = u_mat,
                  n_cores = 1)
  )
})

test_that("ancestry-adjusted pruning retains high-Fst SNPs and drops LD", {
  set.seed(7)
  n_per_pop <- 45
  n_ind <- 2 * n_per_pop
  pop <- rep(c("A", "B"), each = n_per_pop)
  # 10 independent high-Fst SNPs (p_A = 0.05, p_B = 0.95), 2 fixed diagnostic
  # SNPs (F_ST = 1: all 0 in A, all 2 in B), and 4 physical duplicates of the
  # first 4 SNPs
  high_fst <- sapply(1:10, function(j) {
    c(
      stats::rbinom(n_per_pop, 2, 0.05),
      stats::rbinom(n_per_pop, 2, 0.95)
    )
  })
  fixed_diag <- cbind(
    c(rep(0, n_per_pop), rep(2, n_per_pop)),
    c(rep(0, n_per_pop), rep(2, n_per_pop))
  )
  linked_dups_chr1 <- high_fst[, 1:2]
  linked_dups_chr2 <- high_fst[, 7:8]
  geno <- cbind(
    high_fst[, 1:6], fixed_diag, linked_dups_chr1,
    high_fst[, 7:10], linked_dups_chr2,
    c(rep(0, n_per_pop), rep(2, n_per_pop))
  )
  n_loci <- ncol(geno)
  loci_df <- data.frame(
    name = paste0("rs", seq_len(n_loci)),
    chromosome = c(rep("1", 10), rep("2", 6), "3"),
    position = c(1:10 * 1000L, 1:6 * 1000L, 1000L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "T"
  )
  struct_gt <- gen_tibble(
    x = geno,
    indiv_meta = data.frame(
      id = paste0("id", seq_len(n_ind)), population = pop
    ),
    loci = loci_df,
    backingfile = tempfile("struct_"),
    quiet = TRUE
  )
  # True 2-population ancestry Q matrix: fixed_diag SNPs have identically zero
  # residuals (0/0 -> NaN -> unlinked, NOT pruned as monomorphic!), while all
  # 4 physical duplicates (cols 9, 10 on chr1 and cols 15, 16 on chr2) are
  # pruned
  q_true <- cbind(
    c(rep(1, n_per_pop), rep(0, n_per_pop)),
    c(rep(0, n_per_pop), rep(1, n_per_pop))
  )
  keep_unadj <- loci_ld_prune(
    struct_gt, window_size = 20, step_size = 1, thr_r2 = 0.2, n_cores = 1
  )
  keep_q <- loci_ld_prune(
    struct_gt, window_size = 20, step_size = 1, thr_r2 = 0.2,
    pca = q_true, n_cores = 1
  )
  expect_lt(sum(keep_unadj[1:8]), 3)
  expect_identical(which(keep_q), c(1:8, 11:14, 17L))

  # Empirical PCA from the genotypes also retains all 10 independent high-Fst
  # SNPs and prunes all 4 physical duplicates
  pca <- gt_pca(struct_gt, k = 3, n_cores = 1)
  keep_adj <- loci_ld_prune(
    struct_gt, window_size = 20, step_size = 1, thr_r2 = 0.2,
    pca = pca, n_pca = 1, n_cores = 1
  )
  expect_true(all(keep_adj[c(1:6, 11:14, 17L)]))
  expect_false(any(keep_adj[c(9, 10, 15, 16)]))
  # Multi-core, single-chromosome full-pack path, and select_loci_if() agree
  expect_identical(
    loci_ld_prune(
      struct_gt, window_size = 20, step_size = 1, thr_r2 = 0.2,
      pca = pca, n_pca = 1, n_cores = 2
    ),
    keep_adj
  )
  chr1_gt <- struct_gt %>% select_loci_if(loci_chromosomes(genotypes) == "1")
  expect_identical(
    loci_ld_prune(
      chr1_gt, window_size = 20, step_size = 1, thr_r2 = 0.2,
      pca = pca, n_pca = 1, n_cores = 2
    ),
    keep_adj[1:10]
  )
  pruned_gt <- struct_gt %>%
    select_loci_if(loci_ld_prune(
      genotypes, window_size = 20, step_size = 1, thr_r2 = 0.2,
      pca = pca, n_pca = 1, n_cores = 1
    ))
  expect_identical(loci_names(pruned_gt), loci_names(struct_gt)[keep_adj])
})

test_that("loci_ld_prune validates pca, n_pca, and unestimable loci", {
  pca <- gt_pca(ld_gt, k = 3, n_cores = 1)
  expect_error(
    loci_ld_prune(ld_gt, window_size = 5, step_size = 1, thr_r2 = 0.2,
                  n_pca = 2),
    "'n_pca' can only be used when 'pca' is supplied"
  )
  expect_error(
    loci_ld_prune(ld_gt, window_size = 5, step_size = 1, thr_r2 = 0.2,
                  pca = "bad"),
    "'pca' should be a 'gt_pca' object or a numeric matrix"
  )
  expect_error(
    loci_ld_prune(ld_gt, window_size = 5, step_size = 1, thr_r2 = 0.2,
                  pca = pca$u[1:10, ]),
    "'pca' should have one row per individual"
  )
  reordered_gt <- ld_gt[rev(seq_len(nrow(ld_gt))), ]
  expect_error(
    loci_ld_prune(reordered_gt, window_size = 5, step_size = 1, thr_r2 = 0.2,
                  pca = pca),
    "do not correspond to those in 'pca'"
  )
  # Row-order mismatch is also caught inside select_loci_if() (vctrs_bigSNP)
  expect_error(
    reordered_gt %>% select_loci_if(loci_ld_prune(
      genotypes, window_size = 5, step_size = 1, thr_r2 = 0.2, pca = pca
    )),
    "do not correspond to those in 'pca'"
  )
  # gt_admix gives a targeted error, while get_q_matrix() checks attr(, "id")
  q_raw <- cbind(seq(0.1, 0.9, length.out = nrow(ld_gt)))
  q_raw <- cbind(q_raw, 1 - q_raw)
  adm_obj <- structure(
    list(k = 2L, Q = list(q_matrix(q_raw)), id = ld_gt$id),
    class = c("gt_admix", "list")
  )
  expect_error(
    loci_ld_prune(ld_gt, window_size = 5, step_size = 1, thr_r2 = 0.2,
                  pca = adm_obj),
    "get_q_matrix\\(\\)"
  )
  q_obj <- get_q_matrix(adm_obj, k = 2, run = 1)
  expect_identical(
    loci_ld_prune(ld_gt, window_size = 15, step_size = 1, thr_r2 = 0.2,
                  pca = q_obj, n_cores = 1),
    loci_ld_prune(ld_gt, window_size = 15, step_size = 1, thr_r2 = 0.2,
                  pca = q_raw, n_cores = 1)
  )
  expect_error(
    loci_ld_prune(reordered_gt, window_size = 5, step_size = 1, thr_r2 = 0.2,
                  pca = q_obj),
    "do not correspond to those in 'pca'"
  )
  expect_error(
    reordered_gt %>% select_loci_if(loci_ld_prune(
      genotypes, window_size = 5, step_size = 1, thr_r2 = 0.2, pca = q_obj
    )),
    "do not correspond to those in 'pca'"
  )
  # ids changed with mutate() (the names of the genotypes keep the old ids)
  # are those of a PCA run afterwards, also in a grouped gen_tibble
  new_id_gt <- load_example_gt("gen_tbl") %>% mutate(id = paste0("new_", id))
  new_id_pca <- gt_pca(new_id_gt, k = 2, n_cores = 1)
  keep_new_id <- loci_ld_prune(
    new_id_gt, window_size = 4, step_size = 1, thr_r2 = 0.2,
    pca = unname(new_id_pca$u), n_cores = 1
  )
  expect_identical(
    loci_ld_prune(new_id_gt, window_size = 4, step_size = 1, thr_r2 = 0.2,
                  pca = new_id_pca, n_cores = 1),
    keep_new_id
  )
  expect_identical(
    loci_ld_prune(dplyr::group_by(new_id_gt, population), window_size = 4,
                  step_size = 1, thr_r2 = 0.2, pca = new_id_pca, n_cores = 1),
    keep_new_id
  )
  expect_error(
    loci_ld_prune(ld_gt, window_size = 5, step_size = 1, thr_r2 = 0.2,
                  pca = pca, n_pca = 0),
    "'n_pca' should be a positive integer"
  )
  expect_error(
    loci_ld_prune(ld_gt, window_size = 5, step_size = 1, thr_r2 = 0.2,
                  pca = pca, n_pca = Inf),
    "'n_pca' should be a positive integer"
  )
  expect_error(
    loci_ld_prune(ld_gt, window_size = 5, step_size = 1, thr_r2 = 0.2,
                  pca = pca, n_pca = 4),
    "should not be larger than the number of components"
  )
  bad_u <- unclass(pca$u)
  bad_u[1, 1] <- NA_real_
  expect_error(
    loci_ld_prune(ld_gt, window_size = 5, step_size = 1, thr_r2 = 0.2,
                  pca = bad_u),
    "missing or non-finite"
  )

  # Scale invariance across tiny and huge score scales, and constant K = 1 Q
  u_ref <- unclass(pca$u)
  keep_ref <- loci_ld_prune(
    ld_gt, window_size = 15, step_size = 1, thr_r2 = 0.2,
    pca = u_ref, n_cores = 1
  )
  expect_equal(
    tidypopgen:::ld_pca_basis(ld_gt$genotypes, u_ref * 1e-12, NULL),
    tidypopgen:::ld_pca_basis(ld_gt$genotypes, u_ref, NULL),
    tolerance = 1e-12
  )
  expect_equal(
    tidypopgen:::ld_pca_basis(ld_gt$genotypes, u_ref * 1e160, NULL),
    tidypopgen:::ld_pca_basis(ld_gt$genotypes, u_ref, NULL),
    tolerance = 1e-12
  )
  expect_identical(
    loci_ld_prune(ld_gt, window_size = 15, step_size = 1, thr_r2 = 0.2,
                  pca = u_ref * 1e-12, n_cores = 1),
    keep_ref
  )
  expect_identical(
    loci_ld_prune(ld_gt, window_size = 15, step_size = 1, thr_r2 = 0.2,
                  pca = matrix(1, nrow(ld_gt), 1), n_cores = 1),
    loci_ld_prune(ld_gt, window_size = 15, step_size = 1, thr_r2 = 0.2,
                  n_cores = 1)
  )

  # Zero residual degrees of freedom (1 + rank >= n_ind) errors clearly
  small_gt <- ld_gt[1:5, ]
  small_pca <- gt_pca(small_gt, k = 4, n_cores = 1)
  expect_error(
    loci_ld_prune(small_gt, window_size = 5, step_size = 1, thr_r2 = 0.2,
                  pca = small_pca, n_cores = 1),
    "too few individuals"
  )

  # C++ entry points reject non-2-row pairs matrices and min_shared < 2
  c_basis <- tidypopgen:::ld_pca_basis(ld_gt$genotypes, pca, n_pca = 2)
  fbm <- .gt_get_fbm(ld_gt)
  rows <- .gt_fbm_rows(ld_gt)
  cols <- .gt_fbm_cols(ld_gt)[1:4]
  expect_error(
    ld_r2_pairs_cpp(fbm, rows, cols, matrix(1L, nrow = 1, ncol = 2)),
    "2-row matrix"
  )
  expect_error(
    ld_r2_pairs_pca_cpp(
      fbm, rows, cols, matrix(1L, nrow = 1, ncol = 2), c_basis
    ),
    "2-row matrix"
  )
  expect_error(
    ld_prune_pca_cpp(
      fbm, rows, cols, 0L, 4L, 1:4, 4L, FALSE, 1L, 0.2, rep(0.2, 4),
      1L, TRUE, c_basis, integer(0), 1L
    ),
    "min_shared should be at least 2"
  )
  expect_error(
    ld_clump_pca_cpp(
      fbm, rows, cols, 4L, 1:4, 1:4, 10, 0.2, 1L, TRUE,
      c_basis, integer(0), 1L
    ),
    "min_shared should be at least 2"
  )

  # A locus genotyped in <= 1 + n_pca individuals (non-zero raw variance) has
  # no estimable residuals: it is kept with insufficient = "keep", and
  # removed itself with "remove" (not its neighbour, which has the same MAF)
  sparse_gt <- gen_tibble(
    x = cbind(
      c(0, 1, 2, rep(NA, 7)),
      c(0, 1, 2, 0, 1, 2, 0, 1, 2, 1)
    ),
    indiv_meta = data.frame(id = paste0("i", 1:10), population = "p"),
    loci = data.frame(
      name = c("rs1", "rs2"),
      chromosome = "1",
      position = c(1000L, 2000L),
      genetic_dist = 0,
      allele_ref = "A",
      allele_alt = "T"
    ),
    backingfile = tempfile("sparse_adj_"),
    quiet = TRUE
  )
  u2 <- cbind(seq(-1, 1, length.out = 10), c(rep(1, 5), rep(-1, 5)))
  expect_identical(
    loci_ld_prune(sparse_gt, window_size = 2, step_size = 1, thr_r2 = 0.2,
                  pca = u2, insufficient = "keep", n_cores = 1),
    c(TRUE, TRUE)
  )
  expect_identical(
    loci_ld_prune(sparse_gt, window_size = 2, step_size = 1, thr_r2 = 0.2,
                  pca = u2, insufficient = "remove", n_cores = 1),
    c(FALSE, TRUE)
  )
  # also when it is alone in the first window of its chromosome (windows in
  # kb), where a locus is not loaded (so that it is kept even with no
  # variance, as in PLINK)
  sparse_kb_gt <- sparse_gt
  show_loci(sparse_kb_gt)$position <- c(1000L, 5000L)
  for (insuff in c("keep", "remove")) {
    expect_identical(
      loci_ld_prune(sparse_kb_gt, window_size = 1, step_size = 1,
                    thr_r2 = 0.2, window_in_kb = TRUE, pca = u2,
                    insufficient = insuff, n_cores = 1),
      c(insuff == "keep", TRUE)
    )
  }

  # Rank-deficient subset (q < n_valid < n): the 5 individuals genotyped at
  # rs1 (> q = 2) all belong to population 1, so that their scores are
  # collinear with the intercept and C_{O_l}^T C_{O_l} is singular. The
  # collinear direction is dropped, as lm() does: rs1 is estimable, and its
  # r2 with rs2 (0.41) is that of lm() + cor()
  sing_gt <- gen_tibble(
    x = cbind(
      c(0, 1, 2, 1, 0, rep(NA, 5)),
      c(0, 1, 2, 0, 1, 2, 0, 1, 2, 1)
    ),
    indiv_meta = data.frame(id = paste0("i", 1:10), population = "p"),
    loci = data.frame(
      name = c("rs1", "rs2"),
      chromosome = "1",
      position = c(1000L, 2000L),
      genetic_dist = 0,
      allele_ref = "A",
      allele_alt = "T"
    ),
    backingfile = tempfile("sing_adj_"),
    quiet = TRUE
  )
  u_pop <- cbind(c(rep(1, 5), rep(-1, 5)))
  lm_resid <- function(geno_mat, cov_mat) {
    apply(geno_mat, 2, function(g) {
      obs <- !is.na(g)
      e <- rep(NA_real_, length(g))
      x_obs <- cbind(1, cov_mat[obs, , drop = FALSE])
      e[obs] <- stats::lm.fit(x_obs, g[obs])$residuals
      e
    })
  }
  e_sing <- lm_resid(show_genotypes(sing_gt), u_pop)
  r2_sing <- ld_r2_pairs_pca_cpp(
    .gt_get_fbm(sing_gt), .gt_fbm_rows(sing_gt), .gt_fbm_cols(sing_gt),
    matrix(1:2, nrow = 2),
    tidypopgen:::ld_pca_basis(sing_gt$genotypes, pca = u_pop, n_pca = NULL)
  )
  expect_true(r2_sing$estimable)
  expect_equal(r2_sing$r2, stats::cor(e_sing[1:5, 1], e_sing[1:5, 2])^2,
               tolerance = 1e-6)
  # (linked: rs1, with the lower MAF, is pruned whatever `insufficient`)
  for (insuff in c("keep", "remove")) {
    expect_identical(
      loci_ld_prune(sing_gt, window_size = 2, step_size = 1, thr_r2 = 0.2,
                    pca = u_pop, insufficient = insuff, n_cores = 1),
      c(FALSE, TRUE)
    )
  }

  # Near-hard ancestry proportions (as ADMIXTURE writes them, with a floor of
  # 1e-5) and loci not genotyped in a whole population: the scores of their
  # genotyped individuals are collinear, and r2 still matches lm() + cor()
  set.seed(3)
  pop <- rep(1:3, each = 10)
  q_hard <- matrix(1e-5, nrow = 30, ncol = 3)
  q_hard[cbind(1:30, pop)] <- 1 - 2e-5
  g_hard <- matrix(sample(0:2, 90, replace = TRUE), nrow = 30)
  # rs2 is rs1 with a few genotypes changed; rs1 and rs3 are not genotyped
  # in population 3, nor rs2 in population 1
  g_hard[, 2] <- g_hard[, 1]
  g_hard[c(2, 15, 24), 2] <- c(0, 2, 1)
  g_hard[pop == 3, c(1, 3)] <- NA
  g_hard[pop == 1, 2] <- NA
  hard_gt <- gen_tibble(
    x = g_hard,
    indiv_meta = data.frame(id = paste0("i", 1:30), population = "p"),
    loci = data.frame(
      name = paste0("rs", 1:3),
      chromosome = "1",
      position = c(1000L, 2000L, 3000L),
      genetic_dist = 0,
      allele_ref = "A",
      allele_alt = "T"
    ),
    backingfile = tempfile("hard_q_"),
    quiet = TRUE
  )
  c_hard <- tidypopgen:::ld_pca_basis(hard_gt$genotypes, pca = q_hard,
                                      n_pca = NULL)
  e_hard <- lm_resid(g_hard, q_hard[, 1:2])
  pairs_hard <- rbind(c(1L, 1L, 2L), c(2L, 3L, 3L))
  r2_hard <- ld_r2_pairs_pca_cpp(
    .gt_get_fbm(hard_gt), .gt_fbm_rows(hard_gt), .gt_fbm_cols(hard_gt),
    pairs_hard, c_hard
  )
  expect_true(all(r2_hard$estimable))
  expect_equal(
    r2_hard$r2,
    apply(pairs_hard, 2, function(pr) {
      stats::cor(e_hard[, pr], use = "complete.obs")[1, 2]^2
    }),
    tolerance = 1e-6
  )

  # An ill-conditioned subset with a nearly collinear direction that is kept
  # (scores jittered by 1e-5 within population 1, which alone is genotyped at
  # rs1) and an exactly collinear one (population 2's indicator): solving the
  # normal equations alone was off by 3e-5 in r2; iterative refinement
  # matches lm() + cor()
  set.seed(9)
  pop_ill <- rep(1:3, each = 4)
  u_ill <- cbind(
    ifelse(pop_ill == 1, 1, 0) + stats::rnorm(12, sd = 1e-5),
    ifelse(pop_ill == 2, 1, 0)
  )
  g_ill <- matrix(sample(0:2, 24, replace = TRUE), nrow = 12)
  g_ill[pop_ill != 1, 1] <- NA
  ill_gt <- gen_tibble(
    x = g_ill,
    indiv_meta = data.frame(id = paste0("i", 1:12), population = "p"),
    loci = data.frame(
      name = c("rs1", "rs2"),
      chromosome = "1",
      position = c(1000L, 2000L),
      genetic_dist = 0,
      allele_ref = "A",
      allele_alt = "T"
    ),
    backingfile = tempfile("ill_"),
    quiet = TRUE
  )
  e_ill <- lm_resid(g_ill, u_ill)
  r2_ill <- ld_r2_pairs_pca_cpp(
    .gt_get_fbm(ill_gt), .gt_fbm_rows(ill_gt), .gt_fbm_cols(ill_gt),
    matrix(1:2, nrow = 2),
    tidypopgen:::ld_pca_basis(ill_gt$genotypes, pca = u_ill, n_pca = NULL)
  )
  expect_equal(
    r2_ill$r2,
    stats::cor(e_ill[1:4, 1], e_ill[1:4, 2])^2,
    tolerance = 1e-6
  )

  # grouped_gen_tbl, NA chromosomes, and gt_set_imputed() toggle with pca
  grp_gt <- ld_gt
  grp_gt$population <- rep(c("p1", "p2"), length.out = nrow(grp_gt))
  grp_gt <- dplyr::group_by(grp_gt, population)
  expect_identical(
    loci_ld_prune(grp_gt, window_size = 15, step_size = 1, thr_r2 = 0.2,
                  pca = pca, n_pca = 2, n_cores = 1),
    loci_ld_prune(ld_gt, window_size = 15, step_size = 1, thr_r2 = 0.2,
                  pca = pca, n_pca = 2, n_cores = 1)
  )

  # Loci with a missing chromosome are not in any chromosome run and are not
  # kept (matching unadjusted loci_ld_prune())
  na_chr_gt <- ld_gt %>% select_loci(1:10)
  show_loci(na_chr_gt)$chromosome[10] <- NA_character_
  keep_na <- loci_ld_prune(
    na_chr_gt, window_size = 5, step_size = 1, thr_r2 = 0.2,
    pca = pca, n_pca = 2, n_cores = 1
  )
  expect_false(keep_na[10])
  expect_identical(
    keep_na[10],
    loci_ld_prune(na_chr_gt, window_size = 5, step_size = 1, thr_r2 = 0.2,
                  n_cores = 1)[10]
  )

  imp_gt <- gt_impute_simple(
    gen_tibble(
      test_path("testdata", "plink_ld", "ld.bed"),
      backingfile = tempfile("ld_imp_adj_"),
      quiet = TRUE
    ),
    method = "mode"
  )
  gt_set_imputed(imp_gt, TRUE)
  keep_imp <- loci_ld_prune(
    imp_gt, window_size = 15, step_size = 1, thr_r2 = 0.2,
    pca = pca, n_pca = 2, n_cores = 1
  )
  imp_geno <- show_genotypes(imp_gt)
  gt_set_imputed(imp_gt, FALSE)
  keep_raw <- loci_ld_prune(
    imp_gt, window_size = 15, step_size = 1, thr_r2 = 0.2,
    pca = pca, n_pca = 2, n_cores = 1
  )
  expect_identical(
    keep_raw,
    loci_ld_prune(ld_gt, window_size = 15, step_size = 1, thr_r2 = 0.2,
                  pca = pca, n_pca = 2, n_cores = 1)
  )
  # the imputed genotypes are used: the loci kept are those of a gen_tibble
  # of the imputed genotypes (and not those of the raw genotypes)
  plain_imp_gt <- gen_tibble(
    x = imp_geno,
    indiv_meta = data.frame(id = imp_gt$id, population = "pop1"),
    loci = show_loci(imp_gt)[, c(
      "name", "chromosome", "position", "genetic_dist", "allele_ref",
      "allele_alt"
    )],
    backingfile = tempfile("ld_imp_plain_"),
    quiet = TRUE
  )
  expect_identical(
    keep_imp,
    loci_ld_prune(plain_imp_gt, window_size = 15, step_size = 1,
                  thr_r2 = 0.2, pca = pca, n_pca = 2, n_cores = 1)
  )
  expect_false(identical(keep_imp, keep_raw))

  # Large-n numerical stability via rowInd over a 3 x 4 FBM (12 bytes):
  # 1) F_ST = 1 diagnostic SNPs keep zero residual variance (r^2 = NaN) at
  #    n = 200,000 instead of producing spurious r^2 ~ 1 from 4n cancellation;
  # 2) Two unlinked REF-singleton SNPs in pop 1 match the exact analytical
  #    residual r^2 = 1 / (n1 - 1)^2 to < 1e-10 relative error.
  tiny_fbm <- bigstatsr::FBM.code256(
    3, 4, code = bigsnpr::CODE_012,
    init = matrix(c(
      2L, 0L, 0L,
      2L, 2L, 0L,
      1L, 2L, 2L,
      2L, 1L, 2L
    ), nrow = 3, ncol = 4),
    backingfile = tempfile("large_n_stability_")
  )
  n1 <- 140000L
  n2 <- 40000L
  n3 <- 20000L
  n_big <- n1 + n2 + n3
  row_fst <- c(rep(1L, n1), rep(2L, n2), rep(3L, n3))
  c_fst <- cbind(
    rep(1 / sqrt(n_big), n_big),
    qr.Q(qr(cbind(
      c(rep(1, n1), rep(0, n2 + n3)) - n1 / n_big,
      c(rep(0, n1), rep(1, n2), rep(0, n3)) - n2 / n_big
    )))
  )
  res_fst <- ld_r2_pairs_pca_cpp(
    tiny_fbm, row_fst, 1:2, matrix(c(1L, 2L), 2, 1), c_fst
  )
  expect_true(is.nan(res_fst$r2))

  nh <- 25000L
  n_sing <- 2L * nh
  row_sing <- c(1L, 2L, rep(3L, n_sing - 2L))
  c_sing <- cbind(
    rep(1 / sqrt(n_sing), n_sing),
    c(rep(1 / sqrt(n_sing), nh), rep(-1 / sqrt(n_sing), nh))
  )
  res_sing <- ld_r2_pairs_pca_cpp(
    tiny_fbm, row_sing, 3:4, matrix(c(1L, 2L), 2, 1), c_sing
  )
  r2_exact <- 1 / (nh - 1)^2
  expect_lt(abs(res_sing$r2 - r2_exact) / r2_exact, 1e-10)
})


test_that("ancestry-adjusted r2 and pruning match PCAone", {
  pcaone_dir <- test_path("testdata", "pcaone_ld")
  p_gt <- gen_tibble(
    file.path(pcaone_dir, "pcaone_ld.bed"),
    backingfile = tempfile("pcaone_pr_"),
    quiet = TRUE
  )
  eigvecs <- as.matrix(utils::read.table(file.path(pcaone_dir, "pcs.eigvecs")))
  tpg_pca <- gt_pca(p_gt, k = 5, n_cores = 1)

  # 1. Pairwise ancestry-adjusted r2 against PCAone --print-r2 (6 digits)
  pcaone_r2 <- utils::read.table(
    file.path(pcaone_dir, "r2_k3.ld"), header = TRUE
  )
  pairs <- rbind(
    match(pcaone_r2$SNP_A, loci_names(p_gt)),
    match(pcaone_r2$SNP_B, loci_names(p_gt))
  )
  c_pcaone <- tidypopgen:::ld_pca_basis(p_gt$genotypes, eigvecs, n_pca = 3)
  c_tpg <- tidypopgen:::ld_pca_basis(p_gt$genotypes, tpg_pca, n_pca = 3)
  r2_same <- ld_r2_pairs_pca_cpp(
    .gt_get_fbm(p_gt), .gt_fbm_rows(p_gt), .gt_fbm_cols(p_gt), pairs, c_pcaone
  )
  r2_own <- ld_r2_pairs_pca_cpp(
    .gt_get_fbm(p_gt), .gt_fbm_rows(p_gt), .gt_fbm_cols(p_gt), pairs, c_tpg
  )
  # PCAone writes 6 decimal digits (max rounding error 5e-7)
  expect_lt(max(abs(r2_same$r2 - pcaone_r2$R2)), 5.1e-7)
  expect_lt(max(abs(r2_own$r2 - pcaone_r2$R2)), 1e-6)

  # 2. Ancestry-adjusted LD pruning against PCAone --ld-r2 (incl. MAF ties)
  settings <- list(
    list("prune_w15kb_r02.in", 15, 0.2),
    list("prune_w40kb_r05.in", 40, 0.5)
  )
  for (s in settings) {
    expected_in <- readLines(file.path(pcaone_dir, s[[1]]))
    for (nc in 1:2) {
      keep_eig <- loci_ld_prune(
        p_gt, window_size = s[[2]], step_size = 1, thr_r2 = s[[3]],
        window_in_kb = TRUE, pca = eigvecs, n_pca = 3, n_cores = nc
      )
      keep_tpg <- loci_ld_prune(
        p_gt, window_size = s[[2]], step_size = 1, thr_r2 = s[[3]],
        window_in_kb = TRUE, pca = tpg_pca, n_pca = 3, n_cores = nc
      )
      expect_identical(loci_names(p_gt)[keep_eig], expected_in)
      expect_identical(loci_names(p_gt)[keep_tpg], expected_in)
    }
  }
})
