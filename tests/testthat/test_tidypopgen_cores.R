test_that("tidypopgen_cores() sets the default number of cores", {
  # unset: bigstatsr's default (1 in the tests, whose option mc.cores is 2,
  # see setup.R)
  withr::local_options(tidypopgen.n_cores = NULL)
  expect_identical(tidypopgen_cores(), bigstatsr::nb_cores())
  # set: the previous setting is returned
  expect_null(tidypopgen_cores(2))
  expect_identical(tidypopgen_cores(), 2L)
  # back to bigstatsr's default
  expect_identical(tidypopgen_cores(NULL), 2)
  expect_identical(tidypopgen_cores(), bigstatsr::nb_cores())
  # 0: all the available cores (counted when they are used)
  tidypopgen_cores(0)
  expect_identical(getOption("tidypopgen.n_cores"), 0)
  expect_identical(
    tidypopgen_cores(),
    as.integer(parallelly::availableCores())
  )
  # an invalid value is refused, and the setting is kept
  expect_error(tidypopgen_cores(-1), "'n_cores' should be a whole number")
  expect_identical(getOption("tidypopgen.n_cores"), 0)
})

test_that("functions use tidypopgen_cores() by default", {
  example_gt <- load_example_gt("gen_tbl")
  # an invalid option set directly reaches the functions' defaults
  withr::local_options(tidypopgen.n_cores = -1)
  expect_error(loci_alt_freq(example_gt), "'n_cores' should be a whole number")
  # a valid one gives the same results
  withr::local_options(tidypopgen.n_cores = 2)
  expect_identical(
    loci_alt_freq(example_gt),
    loci_alt_freq(example_gt, n_cores = 1)
  )
})

test_that("the functions that defaulted to 1 core use tidypopgen_cores()", {
  example_gt <- load_example_gt("gen_tbl")
  # an invalid option reaches their default (n_cores is checked first, before
  # the other arguments are used)
  withr::local_options(tidypopgen.n_cores = -1)
  msg <- "'n_cores' should be a whole number"
  expect_error(gen_tibble("file.bed"), msg)
  expect_error(gt_merge_vcfs(c("a.vcf", "b.vcf")), msg)
  expect_error(gt_concat_vcfs(c("a.vcf", "b.vcf")), msg)
  expect_error(loci_ld_clump(example_gt$genotypes), msg)
  expect_error(loci_ld_prune(example_gt$genotypes), msg)
  expect_error(gt_impute_simple(example_gt), msg)
  expect_error(gt_impute_xgboost(example_gt), msg)
  expect_error(gt_pca_autoSVD(example_gt), msg)
  expect_error(gt_pca_randomSVD(example_gt), msg)
  expect_error(gt_pcadapt(example_gt, pca = NULL, k = 2), msg)
  expect_error(predict(structure(list(), class = "gt_pca")), msg)
})
