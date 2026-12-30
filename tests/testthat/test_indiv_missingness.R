# limit number of threads for tests
data.table::setDTthreads(2)
if (rlang::is_installed("RhpcBLASctl")) {
  RhpcBLASctl::blas_set_num_threads(2)
  RhpcBLASctl::omp_set_num_threads(2)
}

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
  name = paste0("rs", 1:6),
  chromosome = c(1, 1, 1, 1, 2, 2),
  position = c(3, 5, 65, 343, 23, 456),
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


test_that("indiv_missingness computes correctly", {
  sum_na <- function(x) {
    sum(is.na(x))
  }
  # feeding the genotypes directly
  expect_true(all(
    indiv_missingness(test_gt$genotypes) ==
      apply(test_genotypes, 1, sum_na) / ncol(test_genotypes)
  ))
  # passing tibble
  expect_true(all(
    indiv_missingness(test_gt) ==
      apply(test_genotypes, 1, sum_na) / ncol(test_genotypes)
  ))
  # now using block_size to chunk the operation
  expect_true(all(
    indiv_missingness(test_gt, block_size = 2) ==
      apply(test_genotypes, 1, sum_na) / ncol(test_genotypes)
  ))
})


test_that("as_counts switch", {
  qc_rates <- indiv_missingness(test_gt, as_counts = FALSE)
  qc_counts <- indiv_missingness(test_gt, as_counts = TRUE)

  # All rates should be less than 1 - a proportion
  expect_true(all(qc_rates < 1))

  # Counts should be 0,2,1
  expect_equal(qc_counts, c(0, 2, 1))

  # They should not be identical outputs
  expect_false(identical(qc_rates, qc_counts))
})

test_genotypes_more_na <- rbind(
  c(1, 1, 0, 1, 1, 2),
  c(2, NA, NA, NA, NA, NA),
  c(2, 2, 0, 0, 1, NA)
)

test_gt2 <- gen_tibble(
  x = test_genotypes_more_na,
  loci = test_loci,
  indiv_meta = test_indiv_meta,
  quiet = TRUE
)


test_that("indiv_missingness on a subset", {
  # create a subset gt
  test_gt2_subset <- test_gt2 %>% select_loci(c(2, 3, 4, 5, 6))
  test_genotypes_more_na_subset <- test_genotypes_more_na[, c(2:6)]

  sum_na <- function(x) {
    sum(is.na(x))
  }
  # feeding the genotypes directly
  expect_true(all(
    indiv_missingness(test_gt2_subset$genotypes) ==
      round(
        apply(test_genotypes_more_na_subset, MARGIN = 1, sum_na) /
          ncol(test_genotypes_more_na_subset),
        digits = 1
      )
  ))
  # the same counts on any number of cores and with blocks of any size
  na_counts <- rowSums(is.na(test_genotypes_more_na_subset))
  for (n_cores in 1:2) {
    expect_identical(
      indiv_missingness(test_gt2_subset[c(3, 1), ],
        as_counts = TRUE,
        n_cores = n_cores, block_size = 1
      ),
      as.integer(na_counts[c(3, 1)])
    )
  }
})

test_that("indiv_missingness works on grouped gen_tibbles", {
  missingness <- indiv_missingness(test_gt)
  # groups interleaved in the rows
  grouped_gt <- test_gt %>%
    mutate(grp = c("x", "y", "x")) %>%
    group_by(grp)
  # all individuals in a single pass, in the order of the rows
  expect_equal(indiv_missingness(grouped_gt), missingness)
  expect_identical(indiv_missingness(grouped_gt, n_cores = 2), missingness)
  # as_counts, block_size and n_cores can be given by position
  expect_identical(indiv_missingness(test_gt, FALSE, 1000, 1), missingness)
  expect_identical(indiv_missingness(grouped_gt, FALSE, 1000, 1), missingness)
  expect_identical(
    indiv_missingness(test_gt$genotypes, FALSE, 1000, 1), missingness
  )
  # without loci, a clear error (for every method)
  no_loci_gt <- select_loci(grouped_gt, integer(0))
  expect_error(indiv_missingness(no_loci_gt), "There are no loci")
  expect_error(indiv_missingness(ungroup(no_loci_gt)), "There are no loci")
  expect_error(indiv_missingness(no_loci_gt$genotypes), "There are no loci")
  expect_equal(
    indiv_missingness(grouped_gt, as_counts = TRUE),
    indiv_missingness(test_gt, as_counts = TRUE)
  )
  # the same values as within a grouped mutate(), which works group by group
  expect_equal(
    mutate(grouped_gt, m = indiv_missingness(genotypes))$m,
    missingness
  )
  # tibbles that lost their class are restored
  expect_equal(
    indiv_missingness(as_tibble(test_gt) %>% group_by(population)),
    missingness
  )
  expect_equal(indiv_missingness(as.data.frame(test_gt)), missingness)
})
