# limit number of threads for tests
data.table::setDTthreads(2)
if (rlang::is_installed("RhpcBLASctl")) {
  RhpcBLASctl::blas_set_num_threads(2)
  RhpcBLASctl::omp_set_num_threads(2)
}

test_that("indiv_het_obs computes correctly", {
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

  # feeding the list of SNPbin directly
  expect_true(all(
    indiv_het_obs(test_gt$genotypes) ==
      rowMeans(test_genotypes == 1, na.rm = TRUE)
  ))
  # passing tibble
  expect_true(all(
    indiv_het_obs(test_gt) == rowMeans(test_genotypes == 1, na.rm = TRUE)
  ))

  # get counts
  counts_mat <- as.matrix(
    data.frame(
      het_n = apply(test_genotypes == 1, 1, sum, na.rm = TRUE),
      na_n = apply(is.na(test_genotypes), 1, sum, na.rm = TRUE)
    )
  )
  expect_identical(
    indiv_het_obs(test_gt$genotypes, as_counts = TRUE),
    counts_mat
  )
})

test_that("indiv_het_obs returns 0's when all genotypes are homozygous", {
  test_indiv_meta <- data.frame(
    id = c("a", "b", "c"),
    population = c("pop1", "pop1", "pop2")
  )
  test_genotypes_homozyg <- rbind(
    c(2, 2, 0, 0, 2, 0),
    c(2, 2, 0, 0, 2, 0),
    c(2, 2, 0, 0, 2, 0)
  )
  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = c(1, 1, 1, 1, 2, 2),
    position = c(3, 5, 65, 343, 23, 456),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )

  test_gt_homozyg <- gen_tibble(
    x = test_genotypes_homozyg,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  )

  # feeding the list of SNPbin directly
  expect_true(all(
    indiv_het_obs(test_gt_homozyg$genotypes) ==
      rowMeans(test_genotypes_homozyg == 1, na.rm = TRUE)
  ))

  # passing tibble
  expect_true(all(
    indiv_het_obs(test_gt_homozyg) ==
      rowMeans(test_genotypes_homozyg == 1, na.rm = TRUE)
  ))
})

test_that("indiv_het_obs computes correctly for tetraploid data", {
  test_indiv_meta <- data.frame(
    id = c("a", "b", "c"),
    population = c("pop1", "pop1", "pop2")
  )
  # dosages of the alt allele, range 0-4 for a tetraploid
  test_genotypes_tetra <- rbind(
    c(1, 4, 0, 2, 3, 4),
    c(4, 4, 0, 0, 1, NA),
    c(0, 2, 0, 4, 4, NA)
  )
  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = c(1, 1, 1, 1, 2, 2),
    position = c(3, 5, 65, 343, 23, 456),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )

  test_gt_tetra <- gen_tibble(
    x = test_genotypes_tetra,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    ploidy = 4,
    quiet = TRUE
  )
  expect_true(all(indiv_ploidy(test_gt_tetra) == 4))

  # heterozygous whenever the dosage is neither 0 nor the ploidy (4)
  expected_het <- rowMeans(
    test_genotypes_tetra > 0 & test_genotypes_tetra < 4,
    na.rm = TRUE
  )
  expect_equal(indiv_het_obs(test_gt_tetra), expected_het)
  expect_equal(indiv_het_obs(test_gt_tetra$genotypes), expected_het)

  # counts
  counts_mat <- as.matrix(
    data.frame(
      het_n = apply(
        test_genotypes_tetra > 0 & test_genotypes_tetra < 4,
        1, sum,
        na.rm = TRUE
      ),
      na_n = apply(is.na(test_genotypes_tetra), 1, sum, na.rm = TRUE)
    )
  )
  expect_identical(
    indiv_het_obs(test_gt_tetra$genotypes, as_counts = TRUE),
    counts_mat
  )
})

test_that("indiv_het_obs computes correctly for mixed-ploidy data", {
  test_indiv_meta <- data.frame(
    id = c("a", "b", "c", "d"),
    population = c("pop1", "pop1", "pop2", "pop2")
  )
  # individuals a,b are diploid; c,d are tetraploid
  test_genotypes_mixed <- rbind(
    c(1, 2, 0, 1, NA, 2),
    c(0, 2, 1, 0, 2, 1),
    c(4, 4, 0, 2, 3, NA),
    c(0, 1, 4, 4, 4, 2)
  )
  test_ploidy <- c(2, 2, 4, 4)
  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = c(1, 1, 1, 1, 2, 2),
    position = c(3, 5, 65, 343, 23, 456),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )

  test_gt_mixed <- gen_tibble(
    x = test_genotypes_mixed,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    ploidy = test_ploidy,
    quiet = TRUE
  )
  expect_identical(indiv_ploidy(test_gt_mixed), test_ploidy)
  # mixed ploidy at the gen_tibble level
  expect_true(show_ploidy(test_gt_mixed) == 0)

  # each individual is evaluated against its own ploidy
  expected_het <- vapply(
    seq_len(nrow(test_genotypes_mixed)),
    function(i) {
      mean(
        test_genotypes_mixed[i, ] > 0 &
          test_genotypes_mixed[i, ] < test_ploidy[i],
        na.rm = TRUE
      )
    },
    numeric(1)
  )
  expect_equal(indiv_het_obs(test_gt_mixed), expected_het)

  # the same counts on any number of cores, also for a subset of the
  # individuals (in a new order) and of the loci of the same FBM
  test_gt_sub <- select_loci(test_gt_mixed[c(4, 1, 3), ], c(1, 2, 4, 5, 6))
  sub_genotypes <- test_genotypes_mixed[c(4, 1, 3), c(1, 2, 4, 5, 6)]
  sub_counts <- cbind(
    het_n = rowSums(sub_genotypes > 0 & sub_genotypes < test_ploidy[c(4, 1, 3)],
      na.rm = TRUE
    ),
    na_n = rowSums(is.na(sub_genotypes))
  )
  storage.mode(sub_counts) <- "integer"
  for (n_cores in 1:2) {
    expect_identical(
      indiv_het_obs(test_gt_sub, as_counts = TRUE, n_cores = n_cores),
      sub_counts
    )
  }
})

test_that("indiv_het_obs uses only the selected loci as denominator", {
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
  # subset the loci (the FBM still contains all 6 loci)
  test_gt_sub <- test_gt %>% select_loci(c(1, 2, 4))
  expect_equal(
    indiv_het_obs(test_gt_sub),
    rowMeans(test_genotypes[, c(1, 2, 4)] == 1, na.rm = TRUE)
  )

  # same for polyploid data
  test_genotypes_tetra <- rbind(
    c(1, 4, 0, 2, 3, 4),
    c(4, 4, 0, 0, 1, NA),
    c(0, 2, 0, 4, 4, NA)
  )
  test_gt_tetra <- gen_tibble(
    x = test_genotypes_tetra,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    ploidy = 4,
    quiet = TRUE
  )
  test_gt_tetra_sub <- test_gt_tetra %>% select_loci(c(1, 5, 6))
  expect_equal(
    indiv_het_obs(test_gt_tetra_sub),
    rowMeans(
      test_genotypes_tetra[, c(1, 5, 6)] > 0 &
        test_genotypes_tetra[, c(1, 5, 6)] < 4,
      na.rm = TRUE
    )
  )
})

test_that("indiv_het_obs works on grouped gen_tibbles", {
  test_genotypes <- rbind(
    c(1, 1, 0, 1, 1, 2),
    c(2, 1, 0, NA, 0, NA),
    c(2, 2, 0, 0, 1, NA),
    c(1, 0, 1, 1, NA, 0)
  )
  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = c(1, 1, 1, 1, 2, 2),
    position = c(3, 5, 65, 343, 23, 456),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )
  # the populations are interleaved in the rows
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = data.frame(
      id = c("a", "b", "c", "d"),
      population = c("pop1", "pop2", "pop1", "pop2")
    ),
    quiet = TRUE
  )
  het_obs <- indiv_het_obs(test_gt)
  grouped_gt <- test_gt %>% group_by(population)
  # all individuals in a single pass, in the order of the rows
  expect_equal(indiv_het_obs(grouped_gt), het_obs)
  expect_identical(indiv_het_obs(grouped_gt, n_cores = 2), het_obs)
  # without loci, a clear error (for every method)
  no_loci_gt <- select_loci(grouped_gt, integer(0))
  expect_error(indiv_het_obs(no_loci_gt), "There are no loci")
  expect_error(indiv_het_obs(ungroup(no_loci_gt)), "There are no loci")
  expect_error(indiv_het_obs(no_loci_gt$genotypes), "There are no loci")
  expect_equal(
    indiv_het_obs(grouped_gt, as_counts = TRUE),
    indiv_het_obs(test_gt, as_counts = TRUE)
  )
  # the same values as within a grouped mutate(), which works group by group
  expect_equal(mutate(grouped_gt, h = indiv_het_obs(genotypes))$h, het_obs)
  # tibbles that lost their class are restored
  expect_equal(
    indiv_het_obs(as_tibble(test_gt) %>% group_by(population)),
    het_obs
  )
  expect_equal(indiv_het_obs(as.data.frame(test_gt)), het_obs)
})

test_that("indiv_het_obs only counts integer dosages as heterozygous", {
  test_genotypes <- rbind(
    c(1, 2, 3, 0),
    c(4, 1, 2, NA)
  )
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = data.frame(
      name = paste0("rs", 1:4),
      chromosome = 1L,
      position = as.integer(1:4 * 10),
      genetic_dist = as.double(rep(0, 4)),
      allele_ref = "A",
      allele_alt = "T"
    ),
    indiv_meta = data.frame(id = c("a", "b"), population = "pop1"),
    ploidy = 4,
    quiet = TRUE,
    backingfile = tempfile()
  )
  # dosages 1 and 3 are decoded as 0.5 and 3.5 (e.g. imputed dosages)
  old_code <- attr(test_gt$genotypes, "fbm")$code256
  new_code <- old_code
  new_code[c(2, 4)] <- c(0.5, 3.5)
  attr(test_gt$genotypes, "fbm")$code256 <- new_code
  # only the integer dosage 2 is heterozygous, as for diploids (dosage 1)
  expect_equal(indiv_het_obs(test_gt), c(1 / 4, 1 / 3))
  expect_equal(
    unname(indiv_het_obs(test_gt, as_counts = TRUE)),
    cbind(c(1, 1), c(0, 1))
  )
  attr(test_gt$genotypes, "fbm")$code256 <- old_code
})
