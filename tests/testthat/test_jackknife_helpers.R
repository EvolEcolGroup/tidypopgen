test_that(".jackknife_block_ids never spans chromosomes", {
  test_gt <- load_example_gt("gen_tbl_gen_dist")
  loci <- show_loci(test_gt)
  # snps
  block_snp <- .jackknife_block_ids(loci, block_size = 2, size_unit = "snp")
  expect_equal(block_snp, c(1, 1, 2, 3, 3, 4, 4, 5))
  # bp
  block_bp <- .jackknife_block_ids(loci, block_size = 100, size_unit = "bp")
  expect_equal(block_bp, c(1, 1, 2, 3, 3, 4, 5, 6))
  # cM
  block_cm <- .jackknife_block_ids(loci, block_size = 1, size_unit = "cM")
  expect_equal(block_cm, c(1, 1, 2, 3, 3, 4, 5, 6))
  # no block includes loci from more than one chromosome
  for (block_id in list(block_snp, block_bp, block_cm)) {
    expect_true(all(tapply(loci$chromosome, block_id, function(x) {
      length(unique(x))
    }) == 1))
  }
})

test_that(".jackknife_block_ids checks its inputs", {
  test_gt <- load_example_gt("gen_tbl_gen_dist")
  loci <- show_loci(test_gt)
  expect_error(
    .jackknife_block_ids(loci, block_size = -1, size_unit = "snp"),
    "block_size must be a single positive number"
  )
  loci$genetic_dist <- 0
  expect_error(
    .jackknife_block_ids(loci, block_size = 1, size_unit = "cM"),
    "all values of 'genetic_dist' are 0"
  )
  expect_error(
    .jackknife_block_ids(loci[, c("chromosome", "position")],
      block_size = 1, size_unit = "cM"
    ),
    "must contain columns 'chromosome' and 'genetic_dist'"
  )
})

test_that(".jackknife_weighted matches the classic jackknife for equal m", {
  theta_full <- 0.5
  theta_loo <- matrix(c(0.45, 0.52, 0.49, 0.55, 0.47), ncol = 1)
  m <- matrix(10, nrow = 5, ncol = 1)
  g <- 5
  jack <- .jackknife_weighted(theta_full, theta_loo, m)
  # classic delete-1-block jackknife
  classic_est <- g * theta_full - (g - 1) * mean(theta_loo)
  classic_se <- sqrt((g - 1) / g * sum((theta_loo - mean(theta_loo))^2))
  expect_equal(jack$estimate, theta_full)
  expect_equal(jack$jack_estimate, classic_est)
  expect_equal(jack$se, classic_se)
  expect_equal(jack$z, classic_est / classic_se)
  expect_equal(jack$n_blocks, 5L)
})

test_that(".jackknife_weighted follows Busing et al. for unequal m", {
  theta_full <- c(1.2, 3)
  theta_loo <- cbind(c(1.1, 1.3, 1.25), c(2.9, 3.2, 3.1))
  m <- cbind(c(2, 5, 3), c(4, 0, 6))
  jack <- .jackknife_weighted(theta_full, theta_loo, m)
  # first statistic, by hand
  n <- 10
  h <- n / c(2, 5, 3)
  est <- 3 * 1.2 - sum((1 - c(2, 5, 3) / n) * c(1.1, 1.3, 1.25))
  tau <- h * 1.2 - (h - 1) * c(1.1, 1.3, 1.25)
  se <- sqrt(sum((tau - est)^2 / (h - 1)) / 3)
  expect_equal(jack$jack_estimate[1], est)
  expect_equal(jack$se[1], se)
  # second statistic: the empty block is ignored
  n <- 10
  h <- n / c(4, 6)
  est <- 2 * 3 - sum((1 - c(4, 6) / n) * c(2.9, 3.1))
  tau <- h * 3 - (h - 1) * c(2.9, 3.1)
  se <- sqrt(sum((tau - est)^2 / (h - 1)) / 2)
  expect_equal(jack$jack_estimate[2], est)
  expect_equal(jack$se[2], se)
  expect_equal(jack$n_blocks, c(3L, 2L))
  # with a single block, we can not compute a standard error
  jack_one <- .jackknife_weighted(1, matrix(1), matrix(3))
  expect_true(is.na(jack_one$se))
})

test_that(".block_sums does not create row names", {
  test_gt <- load_example_gt("gen_tbl_gen_dist")
  block_id <- .jackknife_block_ids(show_loci(test_gt),
    block_size = 2, size_unit = "snp"
  )
  # a named vector of per locus values (e.g. with loci names)
  x <- stats::setNames(
    c(0.1, 0.4, NA, 0.3, 0.2, 0.6, 0.5, 0.1),
    loci_names(test_gt)
  )
  x_blocks <- .block_sums(x, block_id)
  expect_null(rownames(x_blocks$sums))
  expect_null(colnames(x_blocks$sums))
  expect_null(rownames(x_blocks$n))
  expect_equal(as.vector(x_blocks$sums), c(0.5, 0, 0.5, 1.1, 0.1))
  expect_equal(as.vector(x_blocks$n), c(2, 0, 2, 2, 1))
  # only the column names (one per statistic) are kept for matrices
  fst_blocks <- .jackknife_fst_blocks(test_gt, "Hudson", block_id)
  expect_null(rownames(fst_blocks$loo))
  expect_null(rownames(fst_blocks$m))
})

test_that("jackknife blocks work with chromosomes not contiguous in a table", {
  # a factor chromosome: "2" (first in the table) has loci 1, 3 and 6, and
  # "1" has loci 2, 4, 5 and 7
  loci <- data.frame(
    chromosome = factor(c("2", "1", "2", "1", "1", "2", "1"),
      levels = c("1", "2")
    ),
    position = c(10L, 5L, 20L, 15L, 25L, 30L, 35L)
  )
  # blocks of 2 snps within each chromosome, numbered in order of appearance
  block_id <- .jackknife_block_ids(loci, block_size = 2, size_unit = "snp")
  expect_equal(block_id, c(1, 2, 1, 2, 3, 4, 3))
  # the same with character chromosomes
  loci_chr <- loci
  loci_chr$chromosome <- as.character(loci_chr$chromosome)
  expect_equal(
    .jackknife_block_ids(loci_chr, block_size = 2, size_unit = "snp"),
    block_id
  )
  # sums and counts of the non-missing values in each block
  x <- cbind(stat_a = c(1, 2, NA, 4, 5, 6, 7), stat_b = 1)
  x_blocks <- .block_sums(x, block_id)
  expect_equal(colnames(x_blocks$sums), c("stat_a", "stat_b"))
  expect_equal(x_blocks$sums[, "stat_a"], c(1, 6, 12, 6))
  expect_equal(x_blocks$n[, "stat_a"], c(1, 2, 2, 1))
  expect_equal(x_blocks$sums[, "stat_b"], c(2, 2, 2, 1))
})

test_that("jackknife blocks in bp match windows of the same size", {
  loci <- data.frame(
    chromosome = "chr1",
    position = c(1L, 99L, 100L, 101L, 200L, 201L)
  )
  # positions 1 to 100 are in the first block, 101 to 200 in the second, and
  # so on
  block_id <- .jackknife_block_ids(loci, block_size = 100, size_unit = "bp")
  expect_equal(block_id, c(1, 1, 1, 2, 2, 3))
  # as windows with step_size equal to window_size
  win <- windows_stats_generic(rep(1, 6),
    loci_table = loci, operator = "sum",
    window_size = 100, step_size = 100, size_unit = "bp"
  )
  expect_equal(win$n_loci, tabulate(block_id))
})

test_that(".jackknife_block_ids handles integer, non-ASCII and unsorted data", {
  # unsorted positions within contiguous chromosomes
  loci_unsort <- data.frame(
    chromosome = factor(c("c1", "c1", "c1", "c1", "c2", "c2")),
    position = c(250L, 50L, 260L, 60L, 120L, 20L),
    genetic_dist = c(2.5, 0.5, 2.6, 0.6, 1.2, 0.2)
  )
  expect_identical(
    .jackknife_block_ids(loci_unsort, block_size = 100, size_unit = "bp"),
    c(1L, 2L, 1L, 2L, 3L, 4L)
  )
  expect_identical(
    .jackknife_block_ids(loci_unsort, block_size = 1, size_unit = "cM"),
    c(1L, 2L, 1L, 2L, 3L, 4L)
  )
  # integer chromosomes (contiguous and non-contiguous) and non-ASCII fallback
  for (ch in list(
    c(1L, 1L, 2L, 2L, 3L, 3L),
    c(2L, 1L, 2L, 1L, 3L, 1L),
    c("ch\u00e91", "ch\u00e91", "chr2", "ch\u00e91", "chr2", "chr3")
  )) {
    lt <- data.frame(
      chromosome = ch,
      position = c(10L, 150L, 20L, 160L, 5L, 9L)
    )
    chrom_idx <- match(ch, unique(ch))
    snp_idx <- integer(length(chrom_idx))
    snp_idx[order(chrom_idx)] <- sequence(tabulate(chrom_idx))
    for (unit in c("snp", "bp")) {
      bs <- if (unit == "snp") 2 else 100
      loc <- if (unit == "snp") {
        ceiling(snp_idx / bs)
      } else {
        ceiling(lt$position / bs)
      }
      loc <- loc - min(loc)
      key <- chrom_idx * (max(loc) + 1) + loc
      expected <- match(key, unique(key))
      expect_identical(.jackknife_block_ids(lt, bs, unit), expected)
    }
  }
})

test_that("an infinite block size gives a block per chromosome", {
  test_gt <- load_example_gt("grouped_gen_tbl")
  chromosome <- show_loci(test_gt)$chromosome
  expect_identical(
    length(unique(.jackknife_block_ids(show_loci(test_gt), Inf, "snp"))),
    length(unique(chromosome))
  )
  expect_equal(
    jackknife_pairwise_pop_fst(test_gt, block_size = Inf, type = "tidy"),
    jackknife_pairwise_pop_fst(test_gt, block_size = 1e6, type = "tidy"),
    ignore_attr = TRUE
  )
  expect_error(
    jackknife_pairwise_pop_fst(test_gt, block_size = NA), "block_size"
  )
})
