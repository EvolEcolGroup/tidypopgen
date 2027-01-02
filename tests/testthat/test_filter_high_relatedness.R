# limit number of threads for tests
data.table::setDTthreads(2)
if (rlang::is_installed("RhpcBLASctl")) {
  RhpcBLASctl::blas_set_num_threads(2)
  RhpcBLASctl::omp_set_num_threads(2)
}

test_that("filter_high_relatedness removes necessary individuals", {
  # Create gentibble
  bed_path <- system.file(
    "extdata/related/families.bed",
    package = "tidypopgen"
  )
  families_bigsnp_path <- bigsnpr::snp_readBed(
    bed_path,
    backingfile = tempfile()
  )
  families <- gen_tibble(
    families_bigsnp_path,
    quiet = TRUE,
    valid_alleles = c("1", "2")
  )

  # Create an example relatedness matrix
  families_fbm <- tidypopgen:::.gt_get_fbm(families)
  king_matrix <- snp_king(families_fbm)

  # Find which individuals are over an arbitrary relateness threshold
  res <- filter_high_relatedness(
    king_matrix,
    kings_threshold = 0.2,
    verbose = FALSE
  )

  # individuals 11 and 12 at 0.2294
  # individuals 9 and 10 at 0.2742

  families$population <- c(rep("pop1", 12))
  families <- families %>% group_by(population)
  qc_report_fam <- qc_report_indiv(families, kings_threshold = 0.2)

  # Subset the matrix using res[[1]] - the individuals to keep
  sub_matrix <- king_matrix[
    c(as.numeric(res[[1]])),
    c(as.numeric(res[[1]]))
  ]

  # If we rerun, all individuals should be retained
  # (all TRUE in res2 output [[3]])
  res2 <- filter_high_relatedness(
    sub_matrix,
    kings_threshold = 0.2,
    verbose = FALSE
  )
  expect_true(all(res2[[3]]))
})

test_that("filter_high_relatedness ignores negative kinship", {
  ids <- c("a", "b", "c", "d")
  king_matrix <- matrix(
    c(
      0.5, -0.3, 0.01, 0.02,
      -0.3, 0.5, 0.02, 0.25,
      0.01, 0.02, 0.5, -0.4,
      0.02, 0.25, -0.4, 0.5
    ),
    nrow = 4,
    dimnames = list(ids, ids)
  )
  res <- filter_high_relatedness(king_matrix, kings_threshold = 0.177)
  # only b and d are related above the threshold; strongly negative kinship
  # (unrelated individuals) should not lead to removals
  expect_length(res[[2]], 1)
  expect_true(res[[2]] %in% c("b", "d"))
  # if we only have negative kinship, nobody is removed
  king_matrix["b", "d"] <- king_matrix["d", "b"] <- -0.25
  res <- filter_high_relatedness(king_matrix, kings_threshold = 0.177)
  expect_true(all(res[[3]]))
  expect_length(res[[2]], 0)
})

test_that("filter_high_relatedness handles missing kinship", {
  ids <- c("a", "b", "c", "d")
  # kinship can be NaN for pairs with no loci genotyped in both individuals
  king_matrix <- matrix(
    c(
      0.5, NaN, 0.3, NaN,
      NaN, 0.5, 0.02, 0.01,
      0.3, 0.02, 0.5, 0.01,
      NaN, 0.01, 0.01, 0.5
    ),
    nrow = 4,
    dimnames = list(ids, ids)
  )
  # the pairs with missing kinship could not be compared
  expect_warning(
    res <- filter_high_relatedness(king_matrix, kings_threshold = 0.177),
    "2 pairs of individuals have missing kinship"
  )
  # only a and c are related above the threshold; missing kinship is not
  # evidence of relatedness
  expect_length(res[[2]], 1)
  expect_true(res[[2]] %in% c("a", "c"))
  # with the lobster data, which have missing kinship values
  bed_file <-
    system.file("extdata", "lobster", "lobster.bed", package = "tidypopgen")
  lobsters <- gen_tibble(bed_file, backingfile = tempfile(), quiet = TRUE)
  lobster_king <- pairwise_king(lobsters, as_matrix = TRUE)
  expect_true(anyNA(lobster_king))
  expect_warning(
    res <- filter_high_relatedness(lobster_king, kings_threshold = 0.088),
    "pairs of individuals have missing kinship"
  )
  expect_length(res[[3]], nrow(lobsters))
})

test_that("filter_high_relatedness needs a threshold", {
  king <- matrix(c(0.5, 0.3, 0.3, 0.5), 2, dimnames = rep(list(c("a", "b")), 2))
  expect_error(filter_high_relatedness(king), "kings_threshold must be given")
  for (threshold in list(NULL, NA, Inf, c(0.1, 0.2), "a")) {
    expect_error(
      filter_high_relatedness(king, kings_threshold = threshold),
      "kings_threshold must be given"
    )
  }
})

test_that("filter_high_relatedness says which individuals it compares", {
  kinship <- matrix(0, 4, 4, dimnames = list(letters[1:4], letters[1:4]))
  kinship[cbind(c(1, 2, 1, 3), c(2, 1, 3, 1))] <- 0.25
  expect_message(
    res <- filter_high_relatedness(kinship,
      kings_threshold = 0.1, verbose = TRUE
    ),
    "so flagging column ?1"
  )
  expect_identical(res[[1]], c("b", "c", "d"))
})
