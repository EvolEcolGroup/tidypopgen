test_that("jackknife_nwise_pop_pbs matches pbs from genome-wide fst", {
  test_gt <- load_example_gt("gen_tbl_gen_dist")
  jack_pbs <- jackknife_nwise_pop_pbs(test_gt,
    type = "tidy", return_fst = TRUE, block_size = 2, size_unit = "snp"
  )
  # pbs from the genome-wide fst
  fst_all <- pairwise_pop_fst(test_gt, method = "Hudson")
  fst_all <- matrix(fst_all$value,
    nrow = 1,
    dimnames = list(NULL, paste0(
      "fst_", fst_all$population_1, ".", fst_all$population_2
    ))
  )
  pops <- c("pop1", "pop2", "pop3")
  pbs_all <- pbs_all_triplets(fst_all, pops = pops)[1, ]
  expect_equal(
    jack_pbs$estimate,
    unname(c(fst_all[1, ], pbs_all))
  )
  expect_equal(jack_pbs$stat_name, c(colnames(fst_all), names(pbs_all)))

  # leave-one-out pbs is the same as pbs computed on the loci outside the block
  block_id <- .jackknife_block_ids(show_loci(test_gt),
    block_size = 2, size_unit = "snp"
  )
  jack_matrix <- jackknife_nwise_pop_pbs(test_gt,
    block_size = 2, size_unit = "snp"
  )
  fst_sub <- test_gt %>%
    select_loci(which(block_id != 1)) %>%
    pairwise_pop_fst(method = "Hudson")
  fst_sub <- matrix(fst_sub$value, nrow = 1, dimnames = dimnames(fst_all))
  pbs_sub <- pbs_all_triplets(fst_sub, pops = pops)[1, ]
  fst_blocks <- .jackknife_fst_blocks(test_gt, "Hudson", block_id)
  pbs_loo <- pbs_all_triplets(
    fst_blocks$loo[1, , drop = FALSE],
    pops = pops
  )[1, ]
  expect_equal(pbs_loo, pbs_sub)

  # matrix format
  expect_equal(names(jack_matrix), c("quantity", names(pbs_all)))
  expect_equal(unlist(jack_matrix[1, -1]), pbs_all)
})

test_that("jackknife_nwise_pop_pbs checks its inputs", {
  test_gt <- load_example_gt("gen_tbl_gen_dist")
  expect_error(
    test_gt %>%
      dplyr::ungroup() %>%
      jackknife_nwise_pop_pbs(block_size = 2),
    ".x should be a grouped gen_tibble"
  )
  test_gt_2pop <- test_gt %>% dplyr::filter(population %in% c("pop1", "pop2"))
  expect_error(
    jackknife_nwise_pop_pbs(test_gt_2pop, block_size = 2),
    "At least 3 populations are required to compute PBS."
  )
})

test_that("PBS blocks are weighted by the mean number of loci of the pairs", {
  set.seed(7)
  genotypes <- matrix(sample(0:2, 12 * 24, replace = TRUE), nrow = 12)
  # pop3 has no genotypes in the second block of 6 loci (so there are no loci
  # for two of the three pairs), and only some in the third one
  genotypes[9:12, 7:12] <- NA
  genotypes[9:12, 13:15] <- NA
  gt <- gen_tibble(genotypes,
    loci = data.frame(
      name = paste0("rs", 1:24), chromosome = "1", position = 1:24 * 100,
      genetic_dist = 0, allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = data.frame(
      id = paste0("i", 1:12), population = rep(c("p1", "p2", "p3"), each = 4)
    ),
    backingfile = tempfile(), quiet = TRUE
  ) %>% dplyr::group_by(population)
  # the PBS of the three populations, from the genome-wide Fst
  pbs <- function(x) {
    t <- -log(1 - pairwise_pop_fst(x, type = "tidy")$value)
    c(t[1] + t[2] - t[3], t[1] + t[3] - t[2], t[2] + t[3] - t[1]) / 2
  }
  res <- jackknife_nwise_pop_pbs(gt, type = "tidy", block_size = 6)
  res <- res[match(
    c("pbs_p1.p2.p3", "pbs_p2.p1.p3", "pbs_p3.p1.p2"), res$stat_name
  ), ]
  full <- pbs(gt)
  expect_equal(res$estimate, full)
  # all the blocks are used (the second one has loci for one pair)
  expect_equal(unique(res$n_blocks), 4)
  # the delete-m jackknife of Busing et al. (1999), with m the mean number of
  # loci of the pairs p1.p2, p1.p3 and p2.p3
  m <- c((6 + 6 + 6) / 3, (6 + 0 + 0) / 3, (6 + 3 + 3) / 3, (6 + 6 + 6) / 3)
  n <- sum(m)
  h <- n / m
  loo <- vapply(1:4, function(b) {
    pbs(select_loci(gt, .sel_arg = setdiff(1:24, (b - 1) * 6 + 1:6)))
  }, numeric(3))
  theta_j <- 4 * full - as.vector(loo %*% (1 - m / n))
  pseudo <- outer(full, h) - sweep(loo, 2, h - 1, "*")
  se <- sqrt(as.vector(((pseudo - theta_j)^2) %*% (1 / (h - 1))) / 4)
  expect_equal(res$jack_estimate, theta_j)
  expect_equal(res$se, se)
})
