test_genotypes <- rbind(
  c(1, 0, 1, 1, 0, 2, 1, 0),
  c(1, 0, NA, 0, 0, 0, 1, 2),
  c(NA, 0, 0, 1, 1, 0, 1, 0),
  c(0, 0, 1, 0, 0, 0, 1, 0),
  c(2, 0, 1, 2, 1, 1, 2, 2),
  c(0, 0, 0, NA, 1, 0, 0, 1),
  c(1, 1, 0, 1, NA, 0, 1, 0),
  c(0, 0, 1, 0, 0, 0, 1, 2),
  c(1, 0, 1, 0, 0, 0, 1, 0),
  c(0, 0, 1, 0, 0, 0, 1, 2)
)
test_loci <- data.frame(
  name = paste0("rs", 1:8),
  chromosome = paste0("chr", c(1, 1, 1, 2, 2, 2, 2, 2)),
  position = as.integer(c(5, 65, 343, 23, 56, 138, 230, 456)),
  genetic_dist = as.double(rep(0, 8)),
  allele_ref = c("T", "C", "G", "C", "T", "A", "C", "G"),
  allele_alt = c("C", NA, "C", "G", "A", "T", "A", "C")
)
test_indiv_meta <- data.frame(
  id = c("a", "b", "c", "d", "e", "f", "g", "h", "i", "l"),
  population = c(
    "pop1", "pop1", "pop2", "pop2", "pop1", "pop3", "pop3",
    "pop2", "pop3", "pop3"
  )
)
test_gt <- gen_tibble(
  x = test_genotypes,
  loci = test_loci,
  indiv_meta = test_indiv_meta,
  quiet = TRUE
)
test_gt <- test_gt %>% dplyr::group_by(population)


# testing the infrastructure for windowing
test_that("windows_pop_tajimas_d works correctly", {
  window_taj <- windows_pop_tajimas_d(
    type = "list",
    test_gt,
    window_size = 3,
    step_size = 1,
    min_loci = 1
  )
  # subset the tibble to the first population and chr1
  test_gt_chr1 <- test_gt %>%
    select_loci_if(loci_chromosomes(genotypes) == "chr1") %>%
    dplyr::filter(population == "pop1")
  pop_tajimas_d(test_gt_chr1)

  expect_true(
    window_taj[[1]]$stat[1] ==
      pop_tajimas_d(test_gt_chr1)
  )

  # now test 2nd pop and chr2 from position 3 to 5
  test_gt_chr2 <- test_gt %>%
    select_loci_if(
      (loci_chromosomes(genotypes) == "chr2") &
        show_loci(genotypes)$position %in% c(138, 230, 456)
    ) %>%
    dplyr::filter(population == "pop2")
  expect_true(
    window_taj[[2]]$stat[4] ==
      pop_tajimas_d(test_gt_chr2)
  )

  # Additional test for bp-based windows
  test_that("windows_pop_tajimas_d works with bp units", {
    window_taj_bp <- windows_pop_tajimas_d(
      type = "list",
      test_gt,
      window_size = 100,
      step_size = 50,
      size_unit = "bp",
      min_loci = 1
    )

    # The first window should be non-NA
    expect_true(!is.na(window_taj_bp[[1]]$stat[1]))
  })

  # Test for min_loci parameter
  test_that("windows_pop_tajimas_d respects min_loci", {
    # Set min_loci to a value that should produce NA for some windows
    window_taj_high_min <- windows_pop_tajimas_d(
      type = "list",
      test_gt,
      window_size = 2,
      step_size = 1,
      min_loci = 2
    )

    # Check if windows with fewer than min_loci SNPs have NA values
    # TODO a better test would check for specific windows
    expect_true(any(is.na(window_taj_high_min[[1]]$stat)))
  })

  # now ungroupt the gen_tibble
  test_gt <- test_gt %>% ungroup()
  # test the function with no grouping
  window_taj_no_group <- windows_pop_tajimas_d(
    type = "list",
    test_gt,
    window_size = 3,
    step_size = 1,
    min_loci = 1
  )
  expect_true(inherits(window_taj_no_group, "data.frame"))
})

test_that("windows type", {
  window_taj_list <- windows_pop_tajimas_d(
    type = "list",
    test_gt,
    window_size = 3,
    step_size = 1,
    min_loci = 1
  )
  expect_true(is.list(window_taj_list))
  windows_taj_matrix <- windows_pop_tajimas_d(
    type = "matrix",
    test_gt,
    window_size = 3,
    step_size = 1,
    min_loci = 1
  )
  expect_true(inherits(windows_taj_matrix, "data.frame"))
  window_taj_tidy <- windows_pop_tajimas_d(
    type = "tidy",
    test_gt,
    window_size = 3,
    step_size = 1,
    min_loci = 1
  )
  expect_true(inherits(window_taj_tidy, "data.frame"))
  # Compare
  pop1_pop2_tidy <-
    subset(window_taj_tidy, window_taj_tidy$group == "pop3")
  expect_equal(pop1_pop2_tidy$stat, windows_taj_matrix$pop3)
  expect_equal(pop1_pop2_tidy$stat, window_taj_list$pop3$stat)
  expect_equal(windows_taj_matrix$pop3, window_taj_list$pop3$stat)
})

test_that("windows_pop_tajimas_d counts pseudohaploid allele copies", {
  pseudohaploid_genotypes <- rbind(
    c(0, 2, NA),
    c(1, 2, 0),
    c(0, NA, 2),
    c(1, 0, 0)
  )
  pseudohaploid_meta <- data.frame(
    id = letters[1:4],
    population = c("popA", "popA", "popB", "popB")
  )
  pseudohaploid_loci <- data.frame(
    name = paste0("rs", 1:3),
    chromosome = 1,
    position = 1:3,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "T"
  )
  pseudohaploid_gt <- gen_tibble(
    x = pseudohaploid_genotypes,
    loci = pseudohaploid_loci,
    indiv_meta = pseudohaploid_meta,
    quiet = TRUE
  ) %>%
    gt_pseudohaploid(test_n_loci = NULL) %>%
    dplyr::group_by(population)

  window_tajimas_d <- windows_pop_tajimas_d(
    pseudohaploid_gt,
    type = "list",
    window_size = 3,
    step_size = 3
  )
  pi_by_group <- loci_pi(pseudohaploid_gt, type = "list")
  # number of valid allele copies at each locus for each group (pseudohaploids
  # contribute one copy, diploids two)
  ploidy <- indiv_ploidy(pseudohaploid_gt)
  n_by_group <- lapply(
    split(seq_along(ploidy), pseudohaploid_meta$population),
    function(rows) {
      valid <- !is.na(pseudohaploid_genotypes[rows, , drop = FALSE])
      colSums(valid * ploidy[rows])
    }
  )

  expected <- Map(tajimas_d_from_pi_vec, pi_by_group, n_by_group)
  expect_equal(
    unname(vapply(window_tajimas_d, function(x) x$stat[1], numeric(1))),
    unname(unlist(expected))
  )
})

test_that("windows_pop_tajimas_d matches window sums of the locus terms", {
  # windows_pop_tajimas_d() sums the terms of each locus in all windows at
  # once; check it against summing each term with windows_stats_generic()
  test_ungrouped <- dplyr::ungroup(test_gt)
  # pi, and the number of valid allele copies, at each locus
  locus_terms <- tajimas_d_locus_terms(
    loci_pi(test_ungrouped),
    colSums(!is.na(test_genotypes)) * 2
  )
  for (unit in c("snp", "bp")) {
    ws <- if (unit == "snp") 3 else 100
    st <- if (unit == "snp") 2 else 70
    for (complete in c(FALSE, TRUE)) {
      window_sums <- lapply(colnames(locus_terms), function(i_term) {
        windows_stats_generic(locus_terms[, i_term],
          loci_table = show_loci(test_ungrouped), operator = "sum",
          window_size = ws, step_size = st, size_unit = unit,
          min_loci = 2, complete = complete
        )
      })
      names(window_sums) <- colnames(locus_terms)
      expected <- window_sums$k_hat
      expected$stat <- tajimas_d_from_sums(
        k_hat = window_sums$k_hat$stat,
        seg = window_sums$seg$stat,
        theta_w = window_sums$theta_w$stat,
        n_sum = window_sums$n$stat,
        n_loci = window_sums$n_loci$stat
      )
      expect_equal(
        windows_pop_tajimas_d(test_ungrouped,
          window_size = ws, step_size = st, size_unit = unit,
          min_loci = 2, complete = complete
        ),
        expected
      )
    }
  }
})

test_that("windows_pop_tajimas_d ignores loci with missing pi", {
  # make the 2nd locus missing for all individuals in pop1
  test_genotypes_miss <- test_genotypes
  test_genotypes_miss[test_indiv_meta$population == "pop1", 2] <- NA
  test_gt_miss <- gen_tibble(
    x = test_genotypes_miss,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  ) %>%
    dplyr::group_by(population)
  # a single window covering each chromosome
  window_taj <- windows_pop_tajimas_d(
    test_gt_miss,
    type = "list",
    window_size = 1000,
    step_size = 1000,
    size_unit = "bp"
  )
  expect_false(is.na(window_taj$pop1$stat[1]))
  # the window is the same as tajima's d for chr1 without the missing locus
  test_gt_chr1 <- test_gt_miss %>%
    select_loci_if(loci_chromosomes(genotypes) == "chr1") %>%
    select_loci(-2) %>%
    dplyr::filter(population == "pop1") %>%
    dplyr::ungroup()
  expect_equal(window_taj$pop1$stat[1], pop_tajimas_d(test_gt_chr1))
  # the number of loci only counts loci with data
  expect_equal(window_taj$pop1$n_loci[1], 2)
})

test_that("windows_pop_tajimas_d works with several grouping variables", {
  test_gt <- load_example_gt("gen_tbl_gen_dist")
  test_gt$sex <- rep(c("F", "M"), length.out = nrow(test_gt))
  test_gt$pop_sex <- paste(test_gt$population, test_gt$sex, sep = ".")
  # the same results as grouping by a single variable combining them
  expect_equal(
    windows_pop_tajimas_d(dplyr::group_by(test_gt, population, sex),
      window_size = 4, step_size = 4,
      size_unit = "snp"
    ),
    windows_pop_tajimas_d(dplyr::group_by(test_gt, pop_sex),
      window_size = 4, step_size = 4,
      size_unit = "snp"
    )
  )
})

test_that("windows_pop_tajimas_d matrix has one row per window", {
  windows_args <- list(window_size = 3, step_size = 2, size_unit = "snp")
  taj_list <- do.call(
    windows_pop_tajimas_d,
    c(list(test_gt, type = "list"), windows_args)
  )
  taj_mat <- do.call(windows_pop_tajimas_d, c(list(test_gt), windows_args))
  n_windows <- nrow(taj_list$pop1)
  expect_equal(nrow(taj_mat), n_windows)
  # n_loci is the number of loci in each window
  expect_equal(taj_mat$n_loci, c(3, 3, 3))
  # the same with a group that has no data in a window (pop1 at locus 1,
  # so that its first window has 2 loci with data), and with an empty group
  test_genotypes_miss <- test_genotypes
  test_genotypes_miss[test_indiv_meta$population == "pop1", 1] <- NA
  test_gt_miss <- gen_tibble(
    x = test_genotypes_miss,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  )
  test_gt_miss$population <- factor(
    test_gt_miss$population,
    levels = c("pop1", "pop2", "pop3", "pop_empty")
  )
  test_gt_miss <- test_gt_miss %>% dplyr::group_by(population, .drop = FALSE)
  miss_list <- do.call(
    windows_pop_tajimas_d,
    c(list(test_gt_miss, type = "list"), windows_args)
  )
  expect_equal(miss_list$pop1$n_loci[1], 2)
  expect_equal(miss_list$pop2$n_loci[1], 3)
  miss_mat <- do.call(
    windows_pop_tajimas_d,
    c(list(test_gt_miss), windows_args)
  )
  expect_equal(nrow(miss_mat), n_windows)
  expect_named(
    miss_mat,
    c("chromosome", "start", "end", "n_loci", "pop1", "pop2", "pop3",
      "pop_empty")
  )
  expect_equal(miss_mat$n_loci, taj_mat$n_loci)
  expect_true(all(is.na(miss_mat$pop_empty)))
  for (pop in c("pop1", "pop2", "pop3")) {
    expect_equal(miss_mat[[pop]], miss_list[[pop]]$stat)
  }
})

test_that("windows_pop_tajimas_d matches reference on many-contig data", {
  set.seed(11)
  n_contigs <- 400L
  lpc <- sample(1:3, n_contigs, replace = TRUE, prob = c(0.6, 0.3, 0.1))
  n_loci <- sum(lpc)
  mat <- matrix(
    sample(c(0L, 1L, 2L, NA_integer_), 12L * n_loci,
      replace = TRUE, prob = c(0.5, 0.3, 0.1, 0.1)
    ),
    nrow = 12L
  )
  pos <- as.integer(unlist(lapply(lpc, function(k) sort(sample.int(400L, k)))))
  loci_df <- data.frame(
    name = paste0("r", seq_len(n_loci)),
    chromosome = structure(
      rep(seq_len(n_contigs), lpc),
      levels = paste0("ctg_", seq_len(n_contigs)),
      class = "factor"
    ),
    position = pos,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "T"
  )
  indiv_df <- data.frame(
    id = paste0("i", 1:12),
    population = rep(c("p1", "p2", "p3"), each = 4L)
  )
  gt_rad <- gen_tibble(
    x = mat, loci = loci_df, indiv_meta = indiv_df, quiet = TRUE
  ) |>
    dplyr::group_by(population)

  res_1c <- windows_pop_tajimas_d(
    gt_rad, window_size = 100, step_size = 50, size_unit = "snp", n_cores = 1L
  )
  res_2c <- windows_pop_tajimas_d(
    gt_rad, window_size = 100, step_size = 50, size_unit = "snp", n_cores = 2L
  )
  expect_identical(res_1c, res_2c)
  expect_equal(nrow(res_1c), n_contigs)
  # compare against reference summing tajimas_d_locus_terms() per contig
  res_list <- windows_pop_tajimas_d(
    gt_rad, type = "list", window_size = 100, step_size = 50, size_unit = "snp"
  )
  res_tidy <- windows_pop_tajimas_d(
    gt_rad, type = "tidy", window_size = 100, step_size = 50, size_unit = "snp"
  )
  for (pop in c("p1", "p2", "p3")) {
    expect_identical(res_1c[[pop]], res_list[[pop]]$stat)
    expect_identical(res_tidy$stat[res_tidy$group == pop], res_list[[pop]]$stat)
  }
  # reference check on pop1 via windows_stats_generic()
  p1_gt <- gt_rad |>
    dplyr::filter(population == "p1") |>
    dplyr::ungroup()
  p1_terms <- tajimas_d_locus_terms(
    loci_pi(p1_gt),
    colSums(!is.na(mat[1:4, ])) * 2
  )
  w_sums <- lapply(colnames(p1_terms), function(col) {
    windows_stats_generic(
      p1_terms[, col], show_loci(p1_gt),
      operator = "sum", window_size = 100, step_size = 50, size_unit = "snp"
    )
  })
  names(w_sums) <- colnames(p1_terms)
  ref_p1 <- tajimas_d_from_sums(
    k_hat = w_sums$k_hat$stat, seg = w_sums$seg$stat,
    theta_w = w_sums$theta_w$stat, n_sum = w_sums$n$stat,
    n_loci = w_sums$n_loci$stat
  )
  expect_equal(res_1c$p1, ref_p1)

  # integer chromosomes (chromosomes_as_int style) give identical stats
  gt_int <- gt_rad
  attr(gt_int$genotypes, "loci")$chromosome <- as.integer(
    show_loci(gt_rad)$chromosome
  )
  res_int <- windows_pop_tajimas_d(
    gt_int, window_size = 200, step_size = 100, size_unit = "bp"
  )
  res_fac_bp <- windows_pop_tajimas_d(
    gt_rad, window_size = 200, step_size = 100, size_unit = "bp"
  )
  expect_type(res_int$chromosome, "integer")
  expect_identical(res_int[, -1], res_fac_bp[, -1])
})
