test_genotypes <- rbind(
  c(1, 1, 0, 1, 1, 0),
  c(2, 1, 0, NA, 0, 0),
  c(2, NA, 0, 0, 1, 1),
  c(1, 0, 0, 1, 0, 0),
  c(1, 2, 0, 1, 2, 1),
  c(0, 0, 0, 0, NA, 1),
  c(0, 1, 1, 0, 1, NA)
)
test_indiv_meta <- data.frame(
  id = c("a", "b", "c", "d", "e", "f", "g"),
  population = c("pop1", "pop1", "pop2", "pop2", "pop1", "pop3", "pop3")
)
test_loci <- data.frame(
  name = paste0("rs", 1:6),
  chromosome = paste0("chr", c(1, 1, 1, 1, 2, 2)),
  position = as.integer(c(3, 5, 65, 343, 23, 456)),
  genetic_dist = as.double(rep(0, 6)),
  allele_ref = c("A", "T", "C", "G", "C", "T"),
  allele_alt = c("T", "C", NA, "C", "G", "A")
)

test_gt <- gen_tibble(
  x = test_genotypes,
  loci = test_loci,
  indiv_meta = test_indiv_meta,
  quiet = TRUE
)

test_that("requires a grouped gen_tibble", {
  expect_error(
    test_gt %>% pairwise_pop_fst(method = "Nei87"),
    ".x should be a grouped df"
  )
})

if (rlang::is_installed("hierfstat")) {
  test_that("pairwise_pop_fst Nei87", {
    test_gt <- test_gt %>% dplyr::group_by(population)
    test_hier <- gt_as_hierfstat(test_gt)
    # compare results against hierfstat for Nei87
    nei_gt <- test_gt %>% pairwise_pop_fst(method = "Nei87")

    nei_hier <- hierfstat::pairwise.neifst(test_hier)
    # hiefstat values are rounded to 4 dp
    expect_true(all.equal(
      tidy_dist_matrix(nei_hier)$value,
      round(nei_gt$value, 4)
    ))

    # pair_fst_locus <- test_gt %>% pairwise_pop_fst(by_locus = TRUE) #nolint
  })
}

if (rlang::is_installed("hierfstat")) {
  test_that("pairwise_pop_fst WC84", {
    test_genotypes <- rbind(
      c(1, 1, 0, 1, 1, 0),
      c(2, 1, 0, NA, 0, 0),
      c(2, NA, 0, 0, 1, 1),
      c(1, 0, 0, 1, 0, 0),
      c(1, 2, 0, 1, 2, 1),
      c(0, 0, 0, 0, NA, 1),
      c(0, 1, 1, 0, 1, NA)
    )
    test_indiv_meta <- data.frame(
      id = c("a", "b", "c", "d", "e", "f", "g"),
      population = c("pop1", "pop1", "pop1", "pop2", "pop2", "pop2", "pop2")
    )
    test_loci <- data.frame(
      name = paste0("rs", 1:6),
      chromosome = paste0("chr", c(1, 1, 1, 1, 2, 2)),
      position = as.integer(c(3, 5, 65, 343, 23, 456)),
      genetic_dist = as.double(rep(0, 6)),
      allele_ref = c("A", "T", "C", "G", "C", "T"),
      allele_alt = c("T", "C", NA, "C", "G", "A")
    )
    test_gt <- gen_tibble(
      x = test_genotypes,
      loci = test_loci,
      indiv_meta = test_indiv_meta,
      quiet = TRUE
    )

    test_gt <- test_gt %>% dplyr::group_by(population)
    wc_tidypopgen <- test_gt %>% pairwise_pop_fst(method = "WC84")
    wc_tidypopgen_per_loc <- test_gt %>%
      pairwise_pop_fst(
        method = "WC84",
        by_locus = TRUE,
        by_locus_type = "matrix"
      )

    # compared to hierfstat
    test_heir <- gt_as_hierfstat(test_gt)
    wc_hierfstat <- hierfstat::pairwise.WCfst(test_heir)
    expect_equal(wc_tidypopgen$value, wc_hierfstat[1, 2])

    # compared to scikit-allel version 1.3.13
    # See create_scikit-allel_test_data for script

    wc_scikit <- as.numeric(readLines(test_path(
      "testdata/fst_scikit-allel",
      "fst_wc.txt"
    )))
    expect_equal(wc_tidypopgen$value, wc_scikit)

    # compare per locus Fst estimate
    wc_scikit_per_loc <- as.numeric(readLines(test_path(
      "testdata/fst_scikit-allel",
      "fst_wc_per_loc.txt"
    )))
    expect_equal(
      wc_scikit_per_loc,
      as.vector(wc_tidypopgen_per_loc$Fst_by_locus)
    )

    ########### test with a monomorphic loci
    test_genotypes <- rbind(
      c(2, 1, 0, 1, 1, 0),
      c(2, 1, 0, NA, 0, 0),
      c(2, NA, 0, 0, 1, 1),
      c(2, 0, 0, 1, 0, 0),
      c(2, 2, 0, 1, 2, 1),
      c(2, 0, 0, 0, NA, 1),
      c(2, 1, 1, 0, 1, NA)
    )
    test_gt <- gen_tibble(
      x = test_genotypes,
      loci = test_loci,
      indiv_meta = test_indiv_meta,
      quiet = TRUE
    )

    test_gt <- test_gt %>% dplyr::group_by(population)
    wc_tidypopgen_mono <- test_gt %>% pairwise_pop_fst(method = "WC84")

    # read in output
    wc_scikit_mono <- as.numeric(readLines(test_path(
      "testdata/fst_scikit-allel",
      "fst_wc_monomorphic.txt"
    )))
    expect_equal(wc_tidypopgen_mono$value, wc_scikit_mono)
    ######################
    # test with 1st loci missing for all individuals in 1st population
    ######################
    test_genotypes <- rbind(
      c(NA, 1, 0, 1, 1, 0),
      c(NA, 1, 0, NA, 0, 0),
      c(NA, NA, 0, 0, 1, 1),
      c(2, 0, 0, 1, 0, 0),
      c(1, 2, 0, 1, 2, 1),
      c(2, 0, 0, 0, NA, 1),
      c(2, 1, 1, 0, 1, NA)
    )
    test_gt <- gen_tibble(
      x = test_genotypes,
      loci = test_loci,
      indiv_meta = test_indiv_meta,
      quiet = TRUE
    )
    test_gt <- test_gt %>% dplyr::group_by(population)
    wc_tidypopgen_fixed_var1 <- test_gt %>% pairwise_pop_fst(method = "WC84")
    # the variant should be ignored
    # so fst should be equal to fst without this variant
    test_genotypes <- rbind(
      c(1, 0, 1, 1, 0),
      c(1, 0, NA, 0, 0),
      c(NA, 0, 0, 1, 1),
      c(0, 0, 1, 0, 0),
      c(2, 0, 1, 2, 1),
      c(0, 0, 0, NA, 1),
      c(1, 1, 0, 1, NA)
    )
    test_loci <- data.frame(
      name = paste0("rs", 1:5),
      chromosome = paste0("chr", c(1, 1, 1, 2, 2)),
      position = as.integer(c(5, 65, 343, 23, 456)),
      genetic_dist = as.double(rep(0, 5)),
      allele_ref = c("T", "C", "G", "C", "T"),
      allele_alt = c("C", NA, "C", "G", "A")
    )
    test_gt <- gen_tibble(
      x = test_genotypes,
      loci = test_loci,
      indiv_meta = test_indiv_meta,
      quiet = TRUE
    )
    test_gt <- test_gt %>% dplyr::group_by(population)
    wc_tidypopgen_missing_var1 <- test_gt %>% pairwise_pop_fst(method = "WC84")
    expect_equal(
      wc_tidypopgen_fixed_var1$value,
      wc_tidypopgen_missing_var1$value
    )
  })

  test_that("loci with no data in a population are dropped", {
    # (unlike hierfstat for WC84) a dataset with two populations, where pop2
    # has no genotypes at rs1 and rs5
    set.seed(123)
    n_loci <- 40
    pops <- rep(c("pop1", "pop2"), each = 10)
    geno <- matrix(
      rbinom(length(pops) * n_loci, 2, 0.4),
      nrow = length(pops)
    )
    geno[pops == "pop2", 1:10] <- rbinom(10 * 10, 2, 0.8)
    empty_loci <- c(1, 5)
    geno[pops == "pop2", empty_loci] <- NA
    empty_gt <- gen_tibble(
      x = geno,
      loci = data.frame(
        name = paste0("rs", seq_len(n_loci)),
        chromosome = "chr1",
        position = seq_len(n_loci),
        genetic_dist = 0,
        allele_ref = "A",
        allele_alt = "T"
      ),
      indiv_meta = data.frame(
        id = paste0("i", seq_along(pops)),
        population = pops
      ),
      quiet = TRUE
    ) %>%
      dplyr::group_by(population)
    kept_gt <- empty_gt %>% select_loci(-dplyr::all_of(empty_loci))
    for (method in c("Hudson", "Nei87", "WC84")) {
      # their Fst by locus is NaN
      by_locus <- empty_gt %>%
        pairwise_pop_fst(
          method = method,
          by_locus = TRUE,
          by_locus_type = "matrix"
        )
      expect_true(all(is.nan(by_locus$Fst_by_locus[empty_loci, 1])))
      expect_false(any(is.nan(by_locus$Fst_by_locus[-empty_loci, 1])))
      # and they do not contribute to the genome wide estimate
      expect_equal(
        pairwise_pop_fst(empty_gt, method = method)$value,
        pairwise_pop_fst(kept_gt, method = method)$value
      )
    }
    # hierfstat gives the same WC84 estimate only once these loci are removed
    # (it keeps them, with an among-population variance component of 0)
    wc_tidypopgen <- pairwise_pop_fst(empty_gt, method = "WC84")$value
    wc_hierfstat_kept <- hierfstat::pairwise.WCfst(gt_as_hierfstat(kept_gt))
    expect_equal(wc_tidypopgen, wc_hierfstat_kept[1, 2])
    wc_hierfstat <- hierfstat::pairwise.WCfst(gt_as_hierfstat(empty_gt))
    expect_lt(wc_hierfstat[1, 2], wc_tidypopgen)
    hier_per_loc <- hierfstat::wc(gt_as_hierfstat(empty_gt))$per.loc
    expect_equal(hier_per_loc$FST[empty_loci], c(0, 0))
  })
}

test_that("pairwise_pop_fst hudson", {
  test_genotypes <- rbind(
    c(1, 1, 0, 1, 1, 0),
    c(2, 1, 0, NA, 0, 0),
    c(2, NA, 0, 0, 1, 1),
    c(1, 0, 0, 1, 0, 0),
    c(1, 2, 0, 1, 2, 1),
    c(0, 0, 0, 0, NA, 1),
    c(0, 1, 1, 0, 1, NA)
  )
  test_indiv_meta <- data.frame(
    id = c("a", "b", "c", "d", "e", "f", "g"),
    population = c("pop1", "pop1", "pop1", "pop2", "pop2", "pop2", "pop2")
  )
  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = paste0("chr", c(1, 1, 1, 1, 2, 2)),
    position = as.integer(c(3, 5, 65, 343, 23, 456)),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  )

  test_gt <- test_gt %>% dplyr::group_by(population)
  hudson_tidypopgen <- test_gt %>% pairwise_pop_fst(method = "Hudson")
  hudson_tidypopgen_per_loc <- test_gt %>%
    pairwise_pop_fst(
      method = "Hudson", by_locus = TRUE,
      by_locus_type = "matrix"
    )

  # compared to scikit-allel version 1.3.13
  # See create_scikit-allel_test_data for script

  # read in output
  hudson_scikit <- as.numeric(readLines(test_path(
    "testdata/fst_scikit-allel",
    "fst_hudson.txt"
  )))

  # compare total Fst estimate
  hudson_scikit <- as.numeric(readLines(test_path(
    "testdata/fst_scikit-allel",
    "fst_hudson.txt"
  )))
  expect_equal(hudson_tidypopgen$value, hudson_scikit)
  # compare per locus Fst estimate

  hudson_scikit_per_loc <- as.numeric(readLines(test_path(
    "testdata/fst_scikit-allel",
    "fst_hudson_per_loc.txt"
  )))
  expect_equal(
    hudson_scikit_per_loc,
    as.vector(hudson_tidypopgen_per_loc$Fst_by_locus)
  )

  ######################
  # test with a monomorphic loci
  ######################
  test_genotypes <- rbind(
    c(2, 1, 0, 1, 1, 0),
    c(2, 1, 0, NA, 0, 0),
    c(2, NA, 0, 0, 1, 1),
    c(2, 0, 0, 1, 0, 0),
    c(2, 2, 0, 1, 2, 1),
    c(2, 0, 0, 0, NA, 1),
    c(2, 1, 1, 0, 1, NA)
  )
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  )

  test_gt <- test_gt %>% dplyr::group_by(population)
  hudson_tidypopgen_mono <- test_gt %>% pairwise_pop_fst(method = "Hudson")

  # read in output
  hudson_scikit_mono <- as.numeric(readLines(test_path(
    "testdata/fst_scikit-allel",
    "fst_hudson_monomorphic.txt"
  )))
  expect_equal(hudson_tidypopgen_mono$value, hudson_scikit_mono)

  ######################
  # test with 1st loci missing for all individuals in 1st population
  ######################
  test_genotypes <- rbind(
    c(NA, 1, 0, 1, 1, 0),
    c(NA, 1, 0, NA, 0, 0),
    c(NA, NA, 0, 0, 1, 1),
    c(2, 0, 0, 1, 0, 0),
    c(1, 2, 0, 1, 2, 1),
    c(2, 0, 0, 0, NA, 1),
    c(2, 1, 1, 0, 1, NA)
  )
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  )
  test_gt <- test_gt %>% dplyr::group_by(population)
  hudson_tidypopgen_fixed_var1 <- test_gt %>%
    pairwise_pop_fst(method = "Hudson")
  # the variant should be ignored
  # so fst should be equal to fst without that variant
  test_genotypes <- rbind(
    c(1, 0, 1, 1, 0),
    c(1, 0, NA, 0, 0),
    c(NA, 0, 0, 1, 1),
    c(0, 0, 1, 0, 0),
    c(2, 0, 1, 2, 1),
    c(0, 0, 0, NA, 1),
    c(1, 1, 0, 1, NA)
  )
  test_loci <- data.frame(
    name = paste0("rs", 1:5),
    chromosome = paste0("chr", c(1, 1, 1, 2, 2)),
    position = as.integer(c(5, 65, 343, 23, 456)),
    genetic_dist = as.double(rep(0, 5)),
    allele_ref = c("T", "C", "G", "C", "T"),
    allele_alt = c("C", NA, "C", "G", "A")
  )
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  )
  test_gt <- test_gt %>% dplyr::group_by(population)
  hudson_tidypopgen_missing_var1 <- test_gt %>%
    pairwise_pop_fst(method = "Hudson")
  expect_equal(
    hudson_tidypopgen_fixed_var1$value,
    hudson_tidypopgen_missing_var1$value
  )
})

test_that("n_cores can be set", {
  ############
  # Test hudson
  ############
  expect_true(getOption("bigstatsr.check.parallel.blas"))
  test_gt <- test_gt %>% dplyr::group_by(population)
  hudson_one <- test_gt %>% pairwise_pop_fst(method = "Hudson", n_cores = 1)
  hudson_two <- test_gt %>% pairwise_pop_fst(method = "Hudson", n_cores = 2)
  expect_equal(hudson_one$value, hudson_two$value)
  expect_true(getOption("bigstatsr.check.parallel.blas"))

  # test parallel blas is true on exit if function errors
  test_gt <- ungroup(test_gt)
  expect_error(test_gt %>% pairwise_pop_fst(method = "Hudson", n_cores = 2))
  expect_true(getOption("bigstatsr.check.parallel.blas"))

  ############
  # Test nei87
  ############
  expect_true(getOption("bigstatsr.check.parallel.blas"))
  test_gt <- test_gt %>% dplyr::group_by(population)
  nei87_one <- test_gt %>% pairwise_pop_fst(method = "Nei87", n_cores = 1)
  nei87_two <- test_gt %>% pairwise_pop_fst(method = "Nei87", n_cores = 2)
  expect_equal(nei87_one$value, nei87_two$value)
  expect_true(getOption("bigstatsr.check.parallel.blas"))

  # test parallel blas is true on exit if function errors
  test_gt <- ungroup(test_gt)
  expect_error(test_gt %>% pairwise_pop_fst(method = "Nei87", n_cores = 2))
  expect_true(getOption("bigstatsr.check.parallel.blas"))

  ############
  # Test WC84
  ############
  expect_true(getOption("bigstatsr.check.parallel.blas"))
  test_gt <- test_gt %>% dplyr::group_by(population)
  wc84_one <- test_gt %>% pairwise_pop_fst(method = "WC84", n_cores = 1)
  wc84_two <- test_gt %>% pairwise_pop_fst(method = "WC84", n_cores = 2)
  expect_equal(wc84_one$value, wc84_two$value)
  expect_true(getOption("bigstatsr.check.parallel.blas"))

  # test parallel blas is true on exit if function errors
  test_gt <- ungroup(test_gt)
  expect_error(test_gt %>% pairwise_pop_fst(method = "WC84", n_cores = 2))
  expect_true(getOption("bigstatsr.check.parallel.blas"))
})

test_that("pairwise_pop_fst does not depend on blocks, cores or ordering", {
  test_gt <- test_gt %>% dplyr::group_by(population)
  # call the cpp function directly, so that we can change the block size
  fst_cpp <- function(.x, method, block_size, ncores, return_num_dem) {
    pairwise_pop_fst_cpp(
      .gt_get_fbm(.x),
      rowInd = .gt_fbm_rows(.x),
      colInd = .gt_fbm_cols(.x),
      groupIds = dplyr::group_indices(.x) - 1,
      ngroups = 3,
      ploidy = indiv_ploidy(.x),
      pairwise_combn = utils::combn(3, 2),
      method = method,
      by_locus = TRUE,
      return_num_dem = return_num_dem,
      block_size = block_size,
      ncores = ncores
    )
  }
  # reorder the individuals and select a subset of loci in a different order
  sub_gt <- test_gt %>%
    dplyr::ungroup() %>%
    dplyr::slice(c(7, 2, 5, 1, 4, 6, 3)) %>%
    select_loci(c(6, 2, 4)) %>%
    dplyr::group_by(population)
  for (method in c("Hudson", "Nei87", "WC84")) {
    for (return_num_dem in c(FALSE, TRUE)) {
      # a single block of loci, on a single core
      one_block <- fst_cpp(test_gt, method, 1024, 1, return_num_dem)
      # blocks of different sizes (including blocks that do not divide the
      # number of loci), on multiple cores, give identical results
      expect_identical(
        fst_cpp(test_gt, method, 1, 1, return_num_dem),
        one_block
      )
      expect_identical(
        fst_cpp(test_gt, method, 4, 2, return_num_dem),
        one_block
      )
      # estimates by locus for a subset of reordered loci (from reordered
      # individuals) are the same as from the full data
      sub_res <- fst_cpp(sub_gt, method, 2, 2, return_num_dem)
      expect_equal(sub_res[[1]], one_block[[1]][c(6, 2, 4), ])
      if (return_num_dem) {
        expect_equal(sub_res[[2]], one_block[[2]][c(6, 2, 4), ])
      }
    }
  }
  # for Nei87 and WC84, the loci of a block share the terms computed from the
  # most common sample size of each population, and the loci with other
  # sample sizes are computed again (or all loci are computed on their own if
  # there are many of them): with a few missing genotypes, or many, results
  # are identical to those of blocks of one locus
  set.seed(42)
  n_loci <- 64
  pops <- rep(c("pop1", "pop2", "pop3"), times = c(6, 8, 5))
  geno <- matrix(rbinom(length(pops) * n_loci, 2, 0.3), nrow = length(pops))
  few_na <- geno
  few_na[cbind(c(1, 7, 15, 15), c(3, 10, 10, 40))] <- NA
  many_na <- geno
  many_na[sample(length(geno), length(geno) %/% 4)] <- NA
  for (na_geno in list(few_na, many_na)) {
    na_gt <- gen_tibble(
      x = na_geno,
      loci = data.frame(
        name = paste0("rs", seq_len(n_loci)),
        chromosome = "chr1",
        position = seq_len(n_loci),
        genetic_dist = 0,
        allele_ref = "A",
        allele_alt = "T"
      ),
      indiv_meta = data.frame(
        id = paste0("i", seq_along(pops)),
        population = pops
      ),
      quiet = TRUE
    ) %>%
      dplyr::group_by(population)
    for (method in c("Nei87", "WC84")) {
      expect_identical(
        fst_cpp(na_gt, method, 1024, 2, TRUE),
        fst_cpp(na_gt, method, 1, 1, TRUE)
      )
    }
  }
})

test_that("type = pairwise", {
  ############
  # Test hudson
  ############
  test_gt <- test_gt %>% dplyr::group_by(population)
  hudson_matrix <-
    test_gt %>% pairwise_pop_fst(method = "Hudson", type = "pairwise")
  hudson_tidy <- test_gt %>% pairwise_pop_fst(method = "Hudson", type = "tidy")
  # check the values are correct
  expect_equal(
    hudson_matrix["pop1", "pop2"],
    subset(
      hudson_tidy,
      hudson_tidy$population_1 == "pop1" &
        hudson_tidy$population_2 == "pop2"
    )$value
  )
  expect_equal(
    hudson_matrix["pop3", "pop1"],
    subset(
      hudson_tidy,
      hudson_tidy$population_1 == "pop1" &
        hudson_tidy$population_2 == "pop3"
    )$value
  )
  ############
  # Test nei87
  ############
  nei87_matrix <-
    test_gt %>% pairwise_pop_fst(method = "Nei87", type = "pairwise")
  nei87_tidy <- test_gt %>% pairwise_pop_fst(method = "Nei87", type = "tidy")
  expect_equal(
    nei87_matrix["pop1", "pop2"],
    subset(
      nei87_tidy,
      nei87_tidy$population_1 == "pop1" &
        nei87_tidy$population_2 == "pop2"
    )$value
  )
  expect_equal(
    nei87_matrix["pop3", "pop1"],
    subset(
      nei87_tidy,
      nei87_tidy$population_1 == "pop1" &
        nei87_tidy$population_2 == "pop3"
    )$value
  )
  ############
  # Test WC84
  ############
  wc84_matrix <-
    test_gt %>% pairwise_pop_fst(method = "WC84", type = "pairwise")
  wc84_tidy <- test_gt %>% pairwise_pop_fst(method = "WC84", type = "tidy")
  expect_equal(
    wc84_matrix["pop1", "pop2"],
    subset(
      wc84_tidy,
      wc84_tidy$population_1 == "pop1" &
        wc84_tidy$population_2 == "pop2"
    )$value
  )
  expect_equal(
    wc84_matrix["pop3", "pop1"],
    subset(
      wc84_tidy,
      wc84_tidy$population_1 == "pop1" &
        wc84_tidy$population_2 == "pop3"
    )$value
  )
})

test_that("by_locus_type", {
  test_gt <- test_gt %>% dplyr::group_by(population)
  ############
  # Test hudson
  ############

  # Matrix
  hudson_locus_matrix <-
    test_gt %>% pairwise_pop_fst(
      method = "Hudson",
      by_locus = TRUE, by_locus_type = "matrix"
    )
  expect_true(is.matrix(hudson_locus_matrix$Fst_by_locus))
  hudson_locus_matrix_pairwise <-
    test_gt %>% pairwise_pop_fst(
      method = "Hudson", by_locus = TRUE,
      type = "pairwise", by_locus_type = "matrix"
    )
  expect_true(is.matrix(hudson_locus_matrix_pairwise$Fst_by_locus))
  expect_equal(
    hudson_locus_matrix$Fst_by_locus,
    hudson_locus_matrix_pairwise$Fst_by_locus
  )
  expect_true(is.matrix(hudson_locus_matrix_pairwise$Fst))

  # List
  hudson_locus_list <-
    test_gt %>% pairwise_pop_fst(
      method = "Hudson",
      by_locus = TRUE, by_locus_type = "list"
    )
  expect_true(is.list(hudson_locus_list$Fst_by_locus))
  hudson_locus_list_pairwise <-
    test_gt %>% pairwise_pop_fst(
      method = "Hudson", by_locus = TRUE,
      type = "pairwise", by_locus_type = "list"
    )
  expect_true(is.list(hudson_locus_list_pairwise$Fst_by_locus))
  expect_equal(
    hudson_locus_list$Fst_by_locus,
    hudson_locus_list_pairwise$Fst_by_locus
  )
  expect_true(is.matrix(hudson_locus_list_pairwise$Fst))

  # Tidy
  hudson_locus_tidy <-
    test_gt %>% pairwise_pop_fst(
      method = "Hudson",
      by_locus = TRUE, by_locus_type = "tidy"
    )
  expect_true(is.data.frame(hudson_locus_tidy$Fst_by_locus))
  hudson_locus_tidy_pairwise <-
    test_gt %>% pairwise_pop_fst(
      method = "Hudson", by_locus = TRUE,
      type = "pairwise", by_locus_type = "tidy"
    )
  expect_true(is.data.frame(hudson_locus_tidy_pairwise$Fst_by_locus))
  expect_equal(
    hudson_locus_tidy$Fst_by_locus,
    hudson_locus_tidy_pairwise$Fst_by_locus
  )
  expect_true(is.matrix(hudson_locus_tidy_pairwise$Fst))

  ############
  # Test nei87
  ############
  # Matrix
  nei87_locus_matrix <-
    test_gt %>% pairwise_pop_fst(
      method = "Nei87",
      by_locus = TRUE, by_locus_type = "matrix"
    )
  expect_true(is.matrix(nei87_locus_matrix$Fst_by_locus))
  nei87_locus_matrix_pairwise <-
    test_gt %>%
    pairwise_pop_fst(
      method = "Nei87", by_locus = TRUE,
      type = "pairwise", by_locus_type = "matrix"
    )
  expect_true(is.matrix(nei87_locus_matrix_pairwise$Fst_by_locus))
  expect_equal(
    nei87_locus_matrix$Fst_by_locus,
    nei87_locus_matrix_pairwise$Fst_by_locus
  )
  expect_true(is.matrix(nei87_locus_matrix_pairwise$Fst))

  # List
  nei_locus_list <-
    test_gt %>% pairwise_pop_fst(
      method = "Nei87",
      by_locus = TRUE, by_locus_type = "list"
    )
  expect_true(is.list(nei_locus_list$Fst_by_locus))
  nei_locus_list_pairwise <-
    test_gt %>% pairwise_pop_fst(
      method = "Nei87", by_locus = TRUE,
      type = "pairwise", by_locus_type = "list"
    )
  expect_true(is.list(nei_locus_list_pairwise$Fst_by_locus))
  expect_equal(
    nei_locus_list$Fst_by_locus,
    nei_locus_list_pairwise$Fst_by_locus
  )
  expect_true(is.matrix(nei_locus_list_pairwise$Fst))

  # Tidy
  nei_locus_tidy <-
    test_gt %>% pairwise_pop_fst(
      method = "Nei87",
      by_locus = TRUE, by_locus_type = "tidy"
    )
  expect_true(is.data.frame(nei_locus_tidy$Fst_by_locus))
  nei_locus_tidy_pairwise <-
    test_gt %>% pairwise_pop_fst(
      method = "Nei87", by_locus = TRUE,
      type = "pairwise", by_locus_type = "tidy"
    )
  expect_true(is.data.frame(nei_locus_tidy_pairwise$Fst_by_locus))
  expect_equal(
    nei_locus_tidy$Fst_by_locus,
    nei_locus_tidy_pairwise$Fst_by_locus
  )
  expect_true(is.matrix(nei_locus_tidy_pairwise$Fst))

  ############
  # Test WC84
  ############
  # Matrix
  wc84_locus_matrix <-
    test_gt %>%
    pairwise_pop_fst(method = "WC84", by_locus = TRUE, by_locus_type = "matrix")
  expect_true(is.matrix(wc84_locus_matrix$Fst_by_locus))
  wc84_locus_matrix_pairwise <-
    test_gt %>%
    pairwise_pop_fst(
      method = "WC84", by_locus = TRUE,
      type = "pairwise", by_locus_type = "matrix"
    )
  expect_true(is.matrix(wc84_locus_matrix_pairwise$Fst_by_locus))
  expect_equal(
    wc84_locus_matrix$Fst_by_locus,
    wc84_locus_matrix_pairwise$Fst_by_locus
  )
  expect_true(is.matrix(wc84_locus_matrix_pairwise$Fst))

  # List
  wc84_locus_list <-
    test_gt %>% pairwise_pop_fst(
      method = "WC84",
      by_locus = TRUE, by_locus_type = "list"
    )
  expect_true(is.list(wc84_locus_list$Fst_by_locus))
  wc84_locus_list_pairwise <-
    test_gt %>% pairwise_pop_fst(
      method = "WC84", by_locus = TRUE,
      type = "pairwise", by_locus_type = "list"
    )
  expect_true(is.list(wc84_locus_list_pairwise$Fst_by_locus))
  expect_equal(
    wc84_locus_list$Fst_by_locus,
    wc84_locus_list_pairwise$Fst_by_locus
  )
  expect_true(is.matrix(wc84_locus_list_pairwise$Fst))

  # Tidy
  wc84_locus_tidy <-
    test_gt %>% pairwise_pop_fst(
      method = "WC84",
      by_locus = TRUE, by_locus_type = "tidy"
    )
  expect_true(is.data.frame(wc84_locus_tidy$Fst_by_locus))
  wc84_locus_tidy_pairwise <-
    test_gt %>% pairwise_pop_fst(
      method = "WC84", by_locus = TRUE,
      type = "pairwise", by_locus_type = "tidy"
    )
  expect_true(is.data.frame(wc84_locus_tidy_pairwise$Fst_by_locus))
  expect_equal(
    wc84_locus_tidy$Fst_by_locus,
    wc84_locus_tidy_pairwise$Fst_by_locus
  )
  expect_true(is.matrix(wc84_locus_tidy_pairwise$Fst))
})

# test with loci coded as integers
# test coding names as integers to reduce storage
test_that("pairwise_pop_fst when names stored as integers", {
  vcf_path <- system.file("extdata/pop_a.vcf", package = "tidypopgen")
  test_gt <- gen_tibble(
    vcf_path,
    quiet = TRUE,
    parser = "cpp",
    backingfile = tempfile("pop_a_"),
    names_as_int = TRUE
  )
  test_gt$pop <- c("pop1", "pop1", "pop1", "pop2", "pop2")
  test_gt <- test_gt %>% dplyr::group_by(pop)
  test_fst <- test_gt %>% pairwise_pop_fst(method = "Hudson", by_locus = TRUE)
  # check that the loci names of the Fst_by_locus tibble are integers
  expect_true(is.integer(test_fst$Fst_by_locus$loci))
  # now get a matrix
  test_fst <- test_gt %>% pairwise_pop_fst(
    method = "Hudson",
    by_locus = TRUE,
    by_locus_type = "matrix"
  )
  expect_true(is.integer(row_names(test_fst$Fst_by_locus)))
  # check that it is the correct length
  expect_equal(
    length(row_names(test_fst$Fst_by_locus)),
    nrow(show_loci(test_gt))
  )
  # and now return numerator and denominator
  test_fst <- test_gt %>% pairwise_pop_fst(
    method = "Hudson",
    by_locus = TRUE,
    by_locus_type = "matrix",
    return_num_dem = TRUE
  )
  expect_true(is.integer(row_names(test_fst$Fst_by_locus_num)))
  # check that simple rownames returns NULL
  expect_null(rownames(test_fst$Fst_by_locus_num))


  # and now repeat it if we don't use names_as_int
  vcf_path <- system.file("extdata/pop_a.vcf", package = "tidypopgen")
  test_gt <- gen_tibble(
    vcf_path,
    quiet = TRUE,
    parser = "cpp",
    backingfile = tempfile("pop_a_"),
    names_as_int = FALSE
  )
  test_gt$pop <- c("pop1", "pop1", "pop1", "pop2", "pop2")
  test_gt <- test_gt %>% dplyr::group_by(pop)
  test_fst <- test_gt %>% pairwise_pop_fst(method = "Hudson", by_locus = TRUE)
  # check that the loci names of the Fst_by_locus tibble are integers
  expect_false(is.integer(test_fst$Fst_by_locus$loci))
  # now get a matrix
  test_fst <- test_gt %>% pairwise_pop_fst(
    method = "Hudson",
    by_locus = TRUE,
    by_locus_type = "matrix"
  )
  expect_false(is.integer(row_names(test_fst$Fst_by_locus)))
  # check that it is the correct length
  expect_equal(
    length(row_names(test_fst$Fst_by_locus)),
    nrow(show_loci(test_gt))
  )
  # check that it is the correct length with simple rownames
  expect_equal(
    length(rownames(test_fst$Fst_by_locus)),
    nrow(show_loci(test_gt))
  )
  # and now return numerator and denominator
  test_fst <- test_gt %>% pairwise_pop_fst(
    method = "Hudson",
    by_locus = TRUE,
    by_locus_type = "matrix",
    return_num_dem = TRUE
  )
  expect_false(is.integer(row_names(test_fst$Fst_by_locus_num)))
  # check that it is the correct length with simple rownames
  expect_equal(
    length(rownames(test_fst$Fst_by_locus_num)),
    nrow(show_loci(test_gt))
  )
})
