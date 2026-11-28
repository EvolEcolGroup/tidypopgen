test_that("ploidy works correctly", {
  test_indiv_meta <- data.frame(
    id = c("a", "b", "c"),
    population = c("pop1", "pop1", "pop2")
  )
  test_genotypes <- rbind(
    c(1, 1, 0, 1, 1, 2),
    c(2, 1, 0, NA, 0, NA),
    c(2, 2, 0, 0, 1, NA)
  )
  test_loci <- data.frame(
    name = c(paste0("rs", 1:4), paste0("x", 1:2)),
    chromosome = as.integer(c(1, 1, 1, 1, 2, 2)),
    position = as.integer(c(3, 5, 65, 343, 23, 456)),
    genetic_dist = as.integer(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )
  test_gt <- gen_tibble(
    test_genotypes,
    indiv_meta = test_indiv_meta,
    loci = test_loci,
    backingfile = tempfile(),
    quiet = TRUE
  )
  # we expect a diploid by default
  expect_true(show_ploidy(test_gt) == 2)
  expect_true(show_ploidy(test_gt$genotypes) == 2)
  # get ploidy for each individual
  expect_true(all(indiv_ploidy(test_gt) == c(2, 2, 2)))
  expect_true(all(indiv_ploidy(test_gt$genotypes) == c(2, 2, 2)))
  # now let's create a tetraploid for individual 2
  test_genotypes <- rbind(
    c(1, 1, 0, 1, 1, 2),
    c(4, 1, 3, NA, 0, NA),
    c(2, 2, 0, 0, 1, NA)
  )
  # throw an error if we request mixed ploidy but don't have the ploidy info
  expect_error(
    gen_tibble(
      test_genotypes,
      indiv_meta = test_indiv_meta,
      loci = test_loci,
      backingfile = tempfile(),
      ploidy = 0,
      quiet = TRUE
    ),
    "require a vector of individual ploidies"
  )
  # add ploidy info for each individual
  test_gt <- gen_tibble(
    test_genotypes,
    indiv_meta = test_indiv_meta,
    loci = test_loci,
    backingfile = tempfile(),
    ploidy = c(2, 4, 2),
    quiet = TRUE
  )
  # check that we have the correct genotypes
  expect_true(all.equal(
    test_genotypes,
    show_genotypes(test_gt)
  ))
  expect_true(show_ploidy(test_gt) == 0)
  # get ploidy for each individual
  expect_true(all(indiv_ploidy(test_gt) == c(2, 4, 2)))
  expect_true(all(indiv_ploidy(test_gt$genotypes) == c(2, 4, 2)))
  # on grouped data (groups interleaved in the rows), the ploidy of all the
  # individuals, in the order of the rows, also for tibbles that lost their
  # class
  grouped_gt <- test_gt %>%
    mutate(grp = c("x", "y", "x")) %>%
    group_by(grp)
  expect_equal(indiv_ploidy(grouped_gt), c(2, 4, 2))
  expect_equal(
    indiv_ploidy(as_tibble(test_gt) %>% group_by(population)),
    c(2, 4, 2)
  )
  expect_equal(indiv_ploidy(as.data.frame(test_gt)), c(2, 4, 2))

  # minor allele frequencies of a mixed ploidy object: each individual
  # contributes as many alleles as its ploidy (without a warning)
  expect_no_warning(maf <- test_gt %>% loci_maf())
  expect_equal(maf, c(1 / 8, 1 / 2, 3 / 8, 1 / 4, 1 / 4, 0))

  # missingness
  count_na <- function(x) {
    sum(is.na(x))
  }
  freq_na <- apply(test_genotypes, 2, count_na) / nrow(test_genotypes)
  expect_true(all(loci_missingness(test_gt$genotypes) == freq_na))
})
