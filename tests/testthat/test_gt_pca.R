options(mc_doScale_quiet = TRUE)

test_that("fit_gt_pca_and_predict", {
  # the deprecated gt_pca_partialSVD() errors on missing data
  withr::local_options(lifecycle_verbosity = "quiet")
  bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  missing_gt <- gen_tibble(
    bed_file,
    backingfile = tempfile("missing_"),
    quiet = TRUE
  )
  expect_error(
    missing_gt %>% gt_pca_partialSVD(),
    "needs complete or imputed genotypes"
  )
  missing_gt <- gt_impute_simple(missing_gt, method = "mode")
  # the pca of the imputed data, which predict() uses for new_data, in double
  # precision (the internal engine's single precision products differ from
  # the projection by about 1e-7)
  gt_set_imputed(missing_gt, set = TRUE)
  missing_pca <- missing_gt %>% gt_pca(n_cores = 2, engine = "blas")
  gt_set_imputed(missing_gt, set = FALSE)
  # check that predicting on the object is the same as predicting from the
  # full dataset without imputation to the center (the data are already imputed)
  # ("none" uses the imputed genotypes automatically; the default least
  # squares only if the gen_tibble is set to use them)
  expect_true(all.equal(
    predict(missing_pca),
    predict(missing_pca, new_data = missing_gt, project_method = "none"),
    check.attributes = FALSE
  ))
  # now mismatch the loci table
  missing_gt_edited <- missing_gt
  show_loci(missing_gt_edited)$name[3] <- "blah"
  expect_error(
    predict(missing_pca, new_data = missing_gt_edited),
    "loci used in object"
  )
  missing_gt_edited <- missing_gt
  show_loci(missing_gt_edited)$allele_ref[3] <- "blah"
  expect_error(
    predict(missing_pca, new_data = missing_gt_edited),
    "ref and alt alleles differ"
  )
  # predict when new dataset has extra positions
  missing_gt_sub <- missing_gt %>% select_loci(100:450)
  gt_set_imputed(missing_gt_sub, set = TRUE)
  missing_sub_pca <- missing_gt_sub %>% gt_pca(n_cores = 2, engine = "blas")
  gt_set_imputed(missing_gt_sub, set = FALSE)
  expect_true(all.equal(
    predict(missing_sub_pca),
    predict(missing_sub_pca, new_data = missing_gt, project_method = "none"),
    check.attributes = FALSE
  ))
})

test_that("predict() matches loci with missing alternate alleles", {
  # locus rs3 of the example has no alternate allele
  example_gt <- load_example_gt("gen_tbl")
  expect_true(is.na(show_loci(example_gt)$allele_alt[3]))
  pca <- gt_pca(example_gt, k = 2, n_cores = 1)
  example_proj <- predict(pca, new_data = example_gt)
  expect_equal(dim(example_proj), c(7, 2))
  # the alternate allele missing in the PCA (a locus monomorphic in the
  # reference) and known in new_data: compatible
  alt_gt <- example_gt
  show_loci(alt_gt)$allele_alt[3] <- "G"
  expect_identical(predict(pca, new_data = alt_gt), example_proj)
  # the alternate allele known in the PCA and missing in new_data (a locus
  # monomorphic, with genotype 0, in the new individuals): compatible
  loci <- as.data.frame(show_loci(example_gt))[, c(
    "name", "chromosome", "position", "genetic_dist", "allele_ref",
    "allele_alt"
  )]
  loci$chromosome <- as.character(loci$chromosome)
  geno <- rbind(c(0, 1, 0, 1, 2, 0), c(0, 2, 0, 0, 1, 1), c(0, 0, 0, 1, 1, 2))
  meta <- data.frame(id = paste0("n", 1:3), population = "new")
  known_gt <- gen_tibble(geno,
    indiv_meta = meta, loci = loci,
    backingfile = tempfile("known_alt_"), quiet = TRUE
  )
  loci$allele_alt[1] <- NA
  missing_gt <- gen_tibble(geno,
    indiv_meta = meta, loci = loci,
    backingfile = tempfile("missing_alt_"), quiet = TRUE
  )
  expect_identical(
    predict(pca, new_data = missing_gt), predict(pca, new_data = known_gt)
  )
  # different reference alleles, different known alternate alleles and
  # swapped alleles are errors that name the alleles
  ref_gt <- example_gt
  show_loci(ref_gt)$allele_ref[2] <- "G"
  expect_error(
    predict(pca, new_data = ref_gt),
    "ref and alt alleles differ.*1 locus: rs2 \\(T/C in object, G/C in new_data"
  )
  show_loci(alt_gt)$allele_alt[1] <- "G"
  expect_error(
    predict(pca, new_data = alt_gt),
    "rs1 \\(A/T in object, A/G in new_data"
  )
  swap_gt <- example_gt
  show_loci(swap_gt)$allele_ref[1] <- "T"
  show_loci(swap_gt)$allele_alt[1] <- "A"
  expect_error(
    predict(pca, new_data = swap_gt),
    "rs1 \\(A/T in object, T/A in new_data"
  )
})

test_that("adjusting roll_size fixes gt_pca_autoSVD problem ", {
  # the genotypes are random: without a seed, the first gt_pca_autoSVD()
  # call occasionally failed with the roll_size error
  set.seed(1)
  # Generate example_indiv_meta data frame
  individual_ids <- paste0("indiv", 1:200)
  populations <- sample(
    c("pop1", "pop2", "pop3", "pop4"),
    size = 200,
    replace = TRUE
  )
  example_indiv_meta <- data.frame(
    id = individual_ids,
    population = populations
  )

  # Generate example_genotypes matrix (no missingness)
  values <- c(0, 1, 2)
  genotype_matrix <- sample(values, size = 200 * 500, replace = TRUE)
  example_genotypes <- matrix(genotype_matrix, nrow = 200, ncol = 500)

  # Generate example_loci data frame
  loci_names <- paste0("locus", 1:500)
  chromosomes <- c(rep(1, 255), rep(2, 245))
  positions <- seq(from = 1000, by = 1000, length.out = 500)
  allele_refs <- sample(c("A", "T", "C", "G"), size = 500, replace = TRUE)
  allele_alts <- sample(c("A", "T", "C", "G", NA), size = 500, replace = TRUE)

  example_loci <- data.frame(
    name = loci_names,
    chromosome = chromosomes,
    position = positions,
    genetic_dist = rep(0, 500),
    allele_ref = allele_refs,
    allele_alt = allele_alts
  )

  # create gen_tibble
  test <- gen_tibble(
    x = example_genotypes,
    loci = example_loci,
    indiv_meta = example_indiv_meta,
    quiet = TRUE
  )

  # gen_tibble with no missingness runs
  test_pca <- test %>% gt_pca_autoSVD(verbose = FALSE)
  # and records complete genotypes, not imputed
  expect_false(attr(test_pca, "imputed"))
  expect_false(attr(test_pca, "missing"))

  # Now try with imputed data
  bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  missing_gt <- gen_tibble(
    bed_file,
    backingfile = tempfile("missing_"),
    quiet = TRUE
  )
  expect_error(
    missing_gt %>% gt_pca_autoSVD(),
    "needs complete or imputed genotypes"
  )
  missing_gt <- gt_impute_simple(missing_gt, method = "mode")

  # we encounter our roll_size error
  expect_error(
    missing_pca <- missing_gt %>% gt_pca_autoSVD(verbose = FALSE),
    "roll_size exceeds the number of variants"
  )

  # adjusting roll_size fixes the error
  test_pca_roll0 <- missing_gt %>%
    gt_pca_autoSVD(roll_size = 0, verbose = FALSE)
  expect_s3_class(test_pca_roll0, "gt_pca")
  test_pca_roll7 <- missing_gt %>%
    gt_pca_autoSVD(roll_size = 7, verbose = FALSE)
  expect_s3_class(test_pca_roll7, "gt_pca")
  # the imputed genotypes were used
  expect_true(attr(test_pca_roll7, "imputed"))
  expect_false(attr(test_pca_roll7, "missing"))

  # testing with the families dataset too
  bed_file <- system.file(
    "extdata/related",
    "families.bed",
    package = "tidypopgen"
  )
  families <- gen_tibble(
    bed_file,
    backingfile = tempfile("families"),
    quiet = TRUE,
    valid_alleles = c("2", "1")
  )
  expect_error(
    families %>% gt_pca_autoSVD(),
    "needs complete or imputed genotypes"
  )
  families <- gt_impute_simple(families, method = "mode")

  # the same error occurs
  expect_error(
    missing_pca <- families %>% gt_pca_autoSVD(verbose = FALSE),
    "Parameter 'size' is too large."
  )

  # adjusting roll_size fixes the error
  test_pca_families_roll7 <- families %>%
    gt_pca_autoSVD(roll_size = 7, verbose = FALSE)
  expect_s3_class(test_pca_families_roll7, "gt_pca")
})


test_that("fit_gt_pca_and_predict_splitted_data", {
  bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  missing_gt <- gen_tibble(
    bed_file,
    backingfile = tempfile("missing_"),
    quiet = TRUE
  )
  # create a fake ancient set by subsetting
  ancient_gt <- missing_gt[1:20, ]
  # now extract the modern data (to be imputed)
  modern_gt <- missing_gt[-c(1:20), ]

  # update the backingfiles
  ancient_gt <- gt_update_backingfile(ancient_gt, quiet = TRUE)
  modern_gt <- gt_update_backingfile(modern_gt, quiet = TRUE)

  # impute the modern data
  modern_gt <- gt_impute_simple(modern_gt, method = "mode")
  modern_pca <- modern_gt %>% gt_pca(n_cores = 2)
  # if we just try to predict, we find that the new data have missing data
  new_pred <- predict(
    modern_pca,
    new_data = ancient_gt,
    project_method = "simple",
    as_matrix = TRUE
  )
  expect_true(all(dim(new_pred) == c(20, 10)))
  # now raise an error if we don't impute to the mean
  expect_error(
    predict(modern_pca, new_data = ancient_gt, project_method = "none"),
    "needs complete or imputed genotypes"
  )
  # check the same with a tibble
  new_pred_tbl <- predict(
    modern_pca,
    new_data = ancient_gt,
    project_method = "simple",
    as_matrix = FALSE
  )
  expect_true(all(dim(new_pred_tbl) == c(20, 11)))
  expect_true(inherits(new_pred_tbl, "tbl_df"))
  # least squares prediction
  lsq_pred <- predict(
    modern_pca,
    new_data = ancient_gt,
    project_method = "least_squares",
    as_matrix = TRUE
  )
  # all the components by default
  expect_true(all(dim(lsq_pred) == c(20, ncol(modern_pca$u))))
  lsq_pred_tbl <- predict(
    modern_pca,
    new_data = ancient_gt,
    project_method = "least_squares",
    as_matrix = FALSE
  )
  expect_true(all(dim(lsq_pred_tbl) == c(20, ncol(modern_pca$u) + 1)))
  expect_true(inherits(lsq_pred_tbl, "tbl_df"))

  # test 3 components
  multi_comp_pred <- predict(
    modern_pca,
    new_data = ancient_gt,
    project_method = "least_squares",
    lsq_pcs = c(1, 2, 3),
    as_matrix = TRUE
  )
  expect_true(all(dim(multi_comp_pred) == c(20, 3)))

  # test errors from incorrect lsq_pcs
  expect_error(
    predict(
      modern_pca,
      new_data = ancient_gt,
      project_method = "least_squares",
      lsq_pcs = c(0, 2)
    ), "lsq_pcs should be a vector of valid"
  )
  expect_error(
    predict(
      modern_pca,
      new_data = ancient_gt,
      project_method = "least_squares",
      lsq_pcs = c(1, 20)
    ), "lsq_pcs should be a vector of valid"
  )

  # Test empty vector (NULL selects all the components)
  expect_error(
    predict(
      modern_pca,
      new_data = ancient_gt,
      project_method = "least_squares",
      lsq_pcs = integer(0)
    ), "lsq_pcs should be a vector of valid"
  )

  # Test duplicate components
  expect_error(multi_comp_dup <- predict(
    modern_pca,
    new_data = ancient_gt,
    project_method = "least_squares",
    lsq_pcs = c(1, 1, 2),
    as_matrix = TRUE
  ), "lsq_pcs should not contain duplicate values")

  # Test single component
  single_comp <- predict(
    modern_pca,
    new_data = ancient_gt,
    project_method = "least_squares",
    lsq_pcs = 1,
    as_matrix = TRUE
  )
  expect_true(all(dim(single_comp) == c(20, 1)))

  # Test all components
  all_comp <- predict(
    modern_pca,
    new_data = ancient_gt,
    project_method = "least_squares",
    lsq_pcs = 1:10,
    as_matrix = TRUE
  )
  expect_true(all(dim(all_comp) == c(20, 10)))
})

test_that("PCA functions work with loci out of order", {
  bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  missing_gt <- gen_tibble(
    bed_file,
    backingfile = tempfile("missing_"),
    quiet = TRUE
  )
  missing_gt <- gt_impute_simple(missing_gt, method = "mode")
  missing_part_pca1 <- missing_gt %>% gt_pca(n_cores = 2)
  missing_rand_pca1 <- missing_gt %>%
    gt_pca(method = "random", n_cores = 1, verbose = FALSE)

  # now shuffle the loci
  loci <- missing_gt %>% show_loci()
  loci <- loci[sample(nrow(loci)), ]
  show_loci(missing_gt) <- loci

  # Rerun PCA
  missing_part_pca2 <- missing_gt %>% gt_pca(n_cores = 2)
  missing_rand_pca2 <- missing_gt %>%
    gt_pca(method = "random", n_cores = 1, verbose = FALSE)

  expect_equal(missing_part_pca1$loadings, missing_part_pca2$loadings)
  expect_equal(missing_rand_pca1$loadings, missing_rand_pca2$loadings)
})

test_that("gt_pca_autoSVD works with loci out of order", {
  set.seed(123)
  n_ind <- 100
  n_loci <- 900
  pops <- rep(1:4, each = n_ind / 4)
  freqs <- matrix(stats::runif(4 * n_loci, 0.05, 0.95), nrow = 4)
  geno <- t(sapply(seq_len(n_ind), function(i) {
    stats::rbinom(n_loci, 2, freqs[pops[i], ])
  }))
  loci <- data.frame(
    name = paste0("rs", seq_len(n_loci)),
    chromosome = rep(1:3, each = n_loci / 3),
    position = rep(seq_len(n_loci / 3) * 1000, 3),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "T"
  )
  meta <- data.frame(id = paste0("ind", seq_len(n_ind)), population = pops)
  test_gt <- gen_tibble(
    geno,
    indiv_meta = meta,
    loci = loci,
    backingfile = tempfile(),
    quiet = TRUE
  )
  pca_ordered <- gt_pca_autoSVD(test_gt,
    k = 3, use_positions = FALSE,
    roll_size = 7, verbose = FALSE
  )
  # reverse the order of the loci in the loci table
  test_gt_rev <- test_gt %>% select_loci(rev(seq_len(n_loci)))
  pca_rev <- gt_pca_autoSVD(test_gt_rev,
    k = 3, use_positions = FALSE,
    roll_size = 7, verbose = FALSE
  )
  # the same loci should be retained, and the loci table should be in the
  # same order as the loadings
  expect_identical(pca_rev$loci$name, row_names(pca_rev$v))
  expect_identical(pca_ordered$loci$name, row_names(pca_ordered$v))
  expect_identical(sort(pca_rev$loci$name), sort(pca_ordered$loci$name))
  # loadings, centre and scale of each locus are the same
  match_loci <- match(row_names(pca_ordered$v), row_names(pca_rev$v))
  expect_equal(
    abs(unclass(pca_rev$v)[match_loci, ]),
    abs(unclass(pca_ordered$v)),
    ignore_attr = TRUE
  )
  expect_equal(pca_rev$center[match_loci], pca_ordered$center)
  expect_equal(pca_rev$scale[match_loci], pca_ordered$scale)
  # the total variance is the same
  expect_equal(pca_rev$square_frobenius, pca_ordered$square_frobenius)
  expect_equal(
    tidy(pca_rev, "eigenvalues")$percent,
    tidy(pca_ordered, "eigenvalues")$percent
  )
  # predicting the original data recovers the scores
  expect_equal(
    abs(predict(pca_rev, new_data = test_gt_rev, project_method = "none")),
    abs(predict(pca_rev)),
    ignore_attr = TRUE
  )
  expect_equal(
    abs(predict(pca_rev, new_data = test_gt, project_method = "none")),
    abs(predict(pca_ordered)),
    ignore_attr = TRUE
  )
})

test_that("PCA computes frobenius when needed", {
  bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  missing_gt <- gen_tibble(
    bed_file,
    backingfile = tempfile("missing_"),
    quiet = TRUE
  )
  missing_gt <- gt_impute_simple(missing_gt, method = "mode")
  missing_part_pca1 <- missing_gt %>% gt_pca(n_cores = 2)
  expect_true("square_frobenius" %in% names(missing_part_pca1))
  tidy_pca_out <- tidy(missing_part_pca1, matrix = "eigenvalues")
  expect_true("cumulative" %in% names(tidy_pca_out))
  # now repeat without estimating variance
  missing_part_pca2 <- missing_gt %>% gt_pca(total_var = FALSE, n_cores = 2)
  expect_false("square_frobenius" %in% names(missing_part_pca2))
  tidy_pca_out <- tidy(missing_part_pca2, matrix = "eigenvalues")
  expect_false("cumulative" %in% names(tidy_pca_out))
  # TODO we should repeat the PCA on a toy dataset to check that it is
  # equivalent to a full PCA done by hand
})

test_that("our stdevs are comparable to prcomp", {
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
  count_loci(families) # 941
  families <- families %>% select_loci_if(loci_maf(genotypes) > 0.01)
  # remove NA values for prcomp
  cols_with_na <- apply(show_genotypes(families), 2, function(x) any(is.na(x)))
  cols_without_na <- which(cols_with_na == FALSE)
  families <- families %>% select_loci(all_of(cols_without_na))
  count_loci(families) # 609

  #########################
  # Perform PCA using gt_pca
  #########################
  families <- gt_impute_simple(families, method = "mode")
  gt_pca_result <- families %>% gt_pca(n_cores = 2)
  tidy_pca <- tidy(gt_pca_result, matrix = "eigenvalues")

  # Perform PCA using prcomp
  pca_result <- prcomp(
    show_genotypes(families),
    center = gt_pca_result$center,
    scale. = gt_pca_result$scale
  )
  prcomp_summary <- summary(pca_result)
  TOL <- 1e-4 # nolint

  # Compare standard deviation
  expect_equal(tidy_pca$std.dev, pca_result$sdev[1:10], tolerance = TOL)
  # Compare percentage variance explained
  expect_equal(
    tidy_pca$percent,
    as.vector((prcomp_summary$importance[2, c(1:10)]) * 100),
    tolerance = TOL
  )
  # Compare cumulative variance explained
  expect_equal(
    tidy_pca$cumulative,
    as.vector((prcomp_summary$importance[3, c(1:10)]) * 100),
    tolerance = TOL
  )

  #########################
  # Perform PCA using gt_pca_autoSVD
  #########################
  gt_pca_auto_result <- families %>% gt_pca_autoSVD(
    roll_size = 7,
    verbose = FALSE
  )
  tidy_pca <- tidy(gt_pca_auto_result, matrix = "eigenvalues")

  loci <- gt_pca_auto_result$loci
  select <- which(show_loci(families)$name %in% loci$name)
  families_autoSVD_subset <- families %>% # nolint
    select_loci(all_of(select)) %>%
    show_genotypes()

  # Perform PCA using prcomp
  pca_result <- prcomp(
    families_autoSVD_subset,
    center = gt_pca_auto_result$center,
    scale. = gt_pca_auto_result$scale
  )
  prcomp_summary <- summary(pca_result)

  # Compare standard deviation
  expect_equal(tidy_pca$std.dev, pca_result$sdev[1:10], tolerance = TOL)
  # Compare percentage variance explained
  expect_equal(
    tidy_pca$percent,
    as.vector((prcomp_summary$importance[2, c(1:10)]) * 100),
    tolerance = TOL
  )
  # Compare cumulative variance explained
  expect_equal(
    tidy_pca$cumulative,
    as.vector((prcomp_summary$importance[3, c(1:10)]) * 100),
    tolerance = TOL
  )
})

test_that("the randomised SVDs use at most n_cores cores", {
  withr::local_options(lifecycle_verbosity = "quiet")
  bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  missing_gt <- gen_tibble(
    bed_file,
    backingfile = tempfile("missing_"),
    quiet = TRUE
  )
  complete_gt <- missing_gt %>%
    select_loci_if(loci_missingness(genotypes) == 0)
  # bigstatsr's parallel SVD runs 1 + ncores processes: it gets n_cores - 1
  # cores (1 below 3)
  expect_identical(vapply(1:4, svd_n_cores, numeric(1)), c(1, 1, 2, 3))
  # R CMD check allows 2 processes (which parallel::makeCluster() checks with
  # this variable): with n_cores = 2, bigstatsr's parallel SVD started 3
  withr::local_envvar(c("_R_CHECK_LIMIT_CORES_" = "TRUE"))
  set.seed(1)
  one_core <- gt_pca(complete_gt, k = 2, method = "random", n_cores = 1)
  # with bigstatsr's products, on n_cores threads, in one process
  set.seed(1)
  two_cores <- gt_pca(complete_gt, k = 2, method = "random", n_cores = 2)
  expect_equal(two_cores$d, one_core$d)
  expect_equal(abs(two_cores$u), abs(one_core$u), tolerance = 1e-6)
  # with products given by the user, the parallel SVD on n_cores - 1
  # workers, or the sequential SVD with fewer than 3 cores
  my_prod <- function(X, x, ind.row, ind.col, center, scale) { # nolint
    bigstatsr::big_prodVec(X, x, ind.row, ind.col,
      center = center, scale = scale
    )
  }
  environment(my_prod) <- baseenv()
  set.seed(1)
  my_prod_pca <- gt_pca(complete_gt,
    k = 2, method = "random", fun_prod = my_prod, n_cores = 2
  )
  expect_equal(my_prod_pca$d, one_core$d)
  expect_s3_class(
    gt_pca_autoSVD(complete_gt,
      k = 2, roll_size = 0, verbose = FALSE, n_cores = 2
    ),
    "gt_pca"
  )
})

test_that("the check of two levels of parallelism is kept for user products", {
  # (3 cores: not on CRAN, which allows 2)
  skip_on_cran()
  skip_if(getOption("bigstatsr.ncores.max") < 3, "fewer than 3 cores")
  set.seed(7)
  sim_gt <- gt_simulate_bn(n_indiv = c(10, 10), n_loci = 200, fst = 0.1)
  sim_gt <- select_loci_if(sim_gt, loci_maf(genotypes) > 0)
  my_prod <- function(X, x, ind.row, ind.col, center, scale) { # nolint
    bigstatsr::big_prodVec(X, x, ind.row, ind.col,
      center = center, scale = scale
    )
  }
  # a BLAS on 2 threads in new R processes (bigparallelr's cached value, so
  # that no process is started to find it)
  withr::local_options(default.nproc.blas = 2)
  # products given by the user run in n_cores - 1 workers, each with its BLAS
  expect_error(
    gt_pca(sim_gt, k = 2, method = "random", fun_prod = my_prod, n_cores = 3),
    "Two levels of parallelism"
  )
  # bigstatsr's own products use no BLAS
  expect_s3_class(
    gt_pca(sim_gt, k = 2, method = "random", n_cores = 3),
    "gt_pca"
  )
  # and with fewer than 3 cores, the products run in this process
  expect_s3_class(
    gt_pca(sim_gt, k = 2, method = "random", fun_prod = my_prod, n_cores = 2),
    "gt_pca"
  )
})

test_that("the loadings of gt_pca are the same whatever the number of cores", {
  set.seed(8)
  sim_gt <- gt_simulate_bn(
    n_indiv = c(15, 15), n_loci = 600, fst = 0.1, missing = 0.1
  )
  # (the loadings are computed in tasks of 256 loci: 3 tasks, the last of 88
  # loci, in 2 super-blocks with block_size = 300; the GRM with the BLAS, so
  # that u and d do not depend on n_cores either)
  pca_1 <- gt_pca(sim_gt, k = 3, n_cores = 1, block_size = 300, engine = "blas")
  pca_2 <- gt_pca(sim_gt, k = 3, n_cores = 2, block_size = 300, engine = "blas")
  expect_identical(pca_2$u, pca_1$u)
  expect_identical(pca_2$v, pca_1$v)
  # fewer tasks than cores (200 loci, one task: one thread)
  sub_gt <- select_loci(sim_gt, 1:200)
  expect_identical(
    gt_pca(sub_gt, k = 3, n_cores = 2, engine = "blas")$v,
    gt_pca(sub_gt, k = 3, n_cores = 1, engine = "blas")$v
  )
  # Z^T u / d, with missing genotypes (and monomorphic loci) as 0
  geno <- show_genotypes(sim_gt)
  z <- sweep(sweep(geno, 2, pca_1$center), 2, pca_1$scale, "/")
  z[!is.finite(z)] <- 0
  expect_equal(unclass(pca_1$v), sweep(crossprod(z, pca_1$u), 2, pca_1$d, "/"),
    tolerance = 1e-12, ignore_attr = TRUE
  )
})

test_that("the internal engine gives the same results whatever the cores", {
  # (with n_cores = 1, Eigen ran the products of the GRM and of the
  # projection on threads of its own, which summed them in another order:
  # the results differed from those of n_cores = 2)
  set.seed(9)
  sim_gt <- gt_simulate_bn(
    n_indiv = c(15, 15), n_loci = 600, fst = 0.1, missing = 0.1
  )
  pca_1 <- gt_pca(sim_gt, k = 8, n_cores = 1, engine = "internal")
  pca_2 <- gt_pca(sim_gt, k = 8, n_cores = 2, engine = "internal")
  expect_identical(pca_2$d, pca_1$d)
  expect_identical(pca_2$u, pca_1$u)
  expect_identical(pca_2$v, pca_1$v)
  # the projection kernel with Eigen (as predict() without an optimised
  # BLAS), with products large enough for Eigen to have split them (at least
  # 8 columns: the 8 components, and the 10 products of the loadings of 4
  # components for least squares; all the loci in one block)
  project <- function(n_cores) {
    pca_project_cpp(
      BM = .gt_get_fbm(sim_gt), rowInd = .gt_fbm_rows(sim_gt),
      colInd = show_loci(sim_gt)$big_index, center = pca_1$center,
      scale = pca_1$scale, V = unclass(pca_1$v), lsq_pcs = 1:4,
      block_size = 600L, use_blas = FALSE, ncores = n_cores
    )
  }
  expect_identical(project(2L), project(1L))
})

test_that("engine 'auto' chooses from the BLAS library, without timing", {
  # optimised BLAS libraries, as extSoftVersion() names them (symbolic links
  # resolved): OpenBLAS, MKL, vecLib and Accelerate (macOS), BLIS
  expect_true(blas_is_optimised(
    "/usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3"
  ))
  expect_true(blas_is_optimised("/opt/intel/oneapi/mkl/lib/libmkl_rt.so.2"))
  expect_true(blas_is_optimised(
    "/Library/Frameworks/R.framework/Resources/lib/libRblas.vecLib.dylib"
  ))
  expect_true(blas_is_optimised(paste0(
    "/System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/",
    "vecLib.framework/Versions/A/libBLAS.dylib"
  )))
  expect_true(blas_is_optimised("/usr/lib/x86_64-linux-gnu/libblis.so.4"))
  expect_true(blas_is_optimised("/usr/lib/x86_64-linux-gnu/atlas/libblas.so.3"))
  expect_true(blas_is_optimised(
    "/usr/lib/x86_64-linux-gnu/blis-openmp/libblas.so.3"
  ))
  # R's reference BLAS, Debian's reference BLAS, an empty path, and R's
  # reference BLAS under folders whose names contain one of the names
  expect_false(blas_is_optimised("/usr/lib/R/lib/libRblas.so"))
  expect_false(blas_is_optimised("/usr/lib/x86_64-linux-gnu/blas/libblas.so.3"))
  expect_false(blas_is_optimised(""))
  for (home in c(
    "/home/me/publish", "/home/mklein", "/home/blisset",
    "/cvmfs/atlas.cern.ch/sw", "/scratch/aoclab", "/home/me/accelerate",
    "/home/me/veclib_tests"
  )) {
    expect_false(blas_is_optimised(file.path(home, "R/lib/libRblas.so")))
  }
  # "auto" uses the BLAS when R's is optimised; "blas" and "internal" are
  # kept as they are
  expect_identical(
    grm_use_blas("auto"),
    blas_is_optimised(normalizePath(extSoftVersion()[["BLAS"]],
      mustWork = FALSE
    ))
  )
  expect_true(grm_use_blas("blas"))
  expect_false(grm_use_blas("internal"))
  # the engine of the GRM: "auto" is "blas_single" when R's BLAS is OpenBLAS,
  # and otherwise as above
  expect_identical(
    grm_engine("auto"),
    if (grm_blas_single_available()) {
      "blas_single"
    } else if (grm_use_blas("auto")) {
      "blas"
    } else {
      "internal"
    }
  )
  expect_identical(grm_engine("blas"), "blas")
  expect_identical(grm_engine("internal"), "internal")
  expect_error(grm_engine("fast"), "should be one of")
  # without the single-precision products of OpenBLAS, "auto" falls back, and
  # asking for them is an error
  local_mocked_bindings(grm_blas_single_available = function() FALSE)
  expect_identical(
    grm_engine("auto"), if (grm_use_blas("auto")) "blas" else "internal"
  )
  expect_error(grm_engine("blas_single"), "needs R to use OpenBLAS")
  local_mocked_bindings(grm_blas_single_available = function() TRUE)
  expect_identical(grm_engine("auto"), "blas_single")
})

test_that("the option tidypopgen.grm_engine sets the default engine", {
  set.seed(9)
  sim_gt <- gt_simulate_bn(n_indiv = c(10, 10), n_loci = 100, fst = 0.1)
  pca <- gt_pca(sim_gt, k = 2, n_cores = 1)
  expect_identical(pca$engine, grm_engine("auto"))
  withr::local_options(tidypopgen.grm_engine = "internal")
  expect_identical(gt_pca(sim_gt, k = 2, n_cores = 1)$engine, "internal")
  # pairwise_grm() follows it too (the engine it gives to the GRM)
  seen <- NULL
  grm_plink_orig <- grm_plink
  local_mocked_bindings(grm_plink = function(..., engine) {
    seen <<- engine
    grm_plink_orig(..., engine = engine)
  })
  pairwise_grm(sim_gt, method = "plink", n_cores = 1)
  expect_identical(seen, "internal")
  # an explicit engine wins, and an unknown one is an error
  expect_identical(
    gt_pca(sim_gt, k = 2, n_cores = 1, engine = "blas")$engine, "blas"
  )
  withr::local_options(tidypopgen.grm_engine = "fast")
  expect_error(gt_pca(sim_gt, k = 2), "should be one of")
})

test_that("engine 'blas_single' matches the others, whatever the cores", {
  skip_if_not(grm_blas_single_available(), "R's BLAS is not OpenBLAS")
  set.seed(9)
  sim_gt <- gt_simulate_bn(
    n_indiv = c(100, 100, 100), n_loci = 1500, fst = 0.1, missing = 0.1
  )
  freq <- loci_alt_freq(sim_gt)
  grm <- function(engine, n_cores) {
    # (two blocks of loci, and two sub-blocks of 1,024 loci in the first)
    grm_plink_cpp(
      BM = .gt_get_fbm(sim_gt), rowInd = .gt_fbm_rows(sim_gt),
      colInd = show_loci(sim_gt)$big_index, center = 2 * freq,
      scale = sqrt(2 * freq * (1 - freq)), block_size = 1200L,
      ncores = n_cores, engine = engine
    )
  }
  threads <- bigparallelr::get_blas_ncores()
  grm_1 <- grm("blas_single", 1L)
  grm_2 <- grm("blas_single", 2L)
  # OpenBLAS's threads are restored after the products
  expect_equal(bigparallelr::get_blas_ncores(), threads)
  # each panel is computed by the same single-threaded product
  expect_identical(grm_2, grm_1)
  # double precision, and Eigen's single precision
  expect_equal(grm_1, grm("blas", 2L), tolerance = 1e-6)
  expect_equal(grm_1, grm("internal", 2L), tolerance = 1e-6)
  # the engine is recorded in the PCA (of the two components of the three
  # populations: the others have about the same eigenvalue, so they rotate
  # with the smallest change of the GRM)
  pca <- gt_pca(sim_gt, k = 2, n_cores = 2, engine = "blas_single")
  expect_identical(pca$engine, "blas_single")
  pca_blas <- gt_pca(sim_gt, k = 2, n_cores = 2, engine = "blas")
  expect_identical(pca_blas$engine, "blas")
  expect_equal(pca$d, pca_blas$d, tolerance = 1e-6)
  expect_equal(abs(pca$u), abs(pca_blas$u), tolerance = 1e-6)
})

test_that("the BLAS uses at most n_cores threads, restored afterwards", {
  skip_if_not_installed("RhpcBLASctl")
  # a BLAS whose threads can be set (not R's reference BLAS)
  old_blas <- bigparallelr::set_blas_ncores(2)
  withr::defer(bigparallelr::set_blas_ncores(old_blas))
  skip_if(bigparallelr::get_blas_ncores() != 2, "BLAS threads cannot be set")
  set.seed(7)
  sim_gt <- gt_simulate_bn(n_indiv = c(10, 10), n_loci = 200, fst = 0.1)
  sim_gt <- select_loci_if(sim_gt, loci_maf(genotypes) > 0)
  # record the threads of the BLAS when the relationship matrix and the
  # projection are computed
  seen <- c()
  grm_plink_orig <- grm_plink
  pca_project_orig <- pca_project
  local_mocked_bindings(
    grm_plink = function(...) {
      seen <<- c(seen, bigparallelr::get_blas_ncores())
      grm_plink_orig(...)
    },
    pca_project = function(...) {
      seen <<- c(seen, bigparallelr::get_blas_ncores())
      pca_project_orig(...)
    }
  )
  pca <- gt_pca(sim_gt, k = 2, engine = "blas", n_cores = 1)
  projected <- predict(pca, new_data = sim_gt, n_cores = 1)
  grm <- pairwise_grm(sim_gt, method = "plink", n_cores = 1)
  expect_equal(seen, c(1, 1, 1))
  # the threads are restored after each call
  expect_equal(bigparallelr::get_blas_ncores(), 2)
  # a BLAS on fewer threads than n_cores is left as it is
  bigparallelr::set_blas_ncores(1)
  seen <- c()
  pca <- gt_pca(sim_gt, k = 2, engine = "blas", n_cores = 2)
  expect_equal(seen, 1)
  expect_equal(bigparallelr::get_blas_ncores(), 1)
})

test_that("the projection kernel counts values other than 0, 1, 2 as missing", {
  # bytes 0 to 2 decode to genotypes 0 to 2 and byte 3 to NA; bytes 4 and 5
  # decode to 3 and 0.5, which are not genotypes either: they are missing,
  # as in the GRM of gt_pca() and the pairwise kernels (fbm_geno_classes())
  code <- c(0, 1, 2, NA, 3, 0.5, rep(NA, 250))
  # 4 individuals x 3 loci: individual 4 has byte 4 at the first locus,
  # individual 2 byte 5 at the second and byte 3 at the third
  bytes <- c(0, 1, 2, 4, 2, 5, 1, 0, 1, 3, 0, 2)
  odd_fbm <- bigstatsr::FBM.code256(4, 3,
    code = code, init = bytes, backingfile = tempfile()
  )
  # the same genotypes, with bytes 4 and 5 replaced by the missing byte 3
  na_fbm <- bigstatsr::FBM.code256(4, 3,
    code = code, init = replace(bytes, bytes > 3, 3), backingfile = tempfile()
  )
  v <- matrix(c(0.5, -0.2, 0.1, 0.3, 0.4, -0.6), 3, 2)
  project <- function(fbm, use_blas) {
    pca_project_cpp(
      BM = fbm, rowInd = 1:4, colInd = 1:3, center = c(0.8, 1, 1.2),
      scale = c(0.7, 0.8, 0.9), V = v, lsq_pcs = 1:2, block_size = 2L,
      use_blas = use_blas, ncores = 1L
    )
  }
  for (use_blas in c(TRUE, FALSE)) {
    odd_proj <- project(odd_fbm, use_blas)
    expect_identical(odd_proj$n_missing, c(0, 2, 0, 1))
    expect_identical(odd_proj, project(na_fbm, use_blas))
  }
})

test_that("predict() projects only diploid or pseudohaploid new data", {
  set.seed(6)
  m <- 100
  loci <- data.frame(
    name = paste0("rs", 1:m), chromosome = 1L, position = 1:m,
    genetic_dist = 0, allele_ref = "A", allele_alt = "T"
  )
  freq <- runif(m, 0.1, 0.9)
  # a PCA of 20 diploids
  ref_gt <- gen_tibble(
    x = matrix(rbinom(20 * m, 2, rep(freq, each = 20)), 20, m),
    indiv_meta = data.frame(id = paste0("d", 1:20), population = "a"),
    loci = loci, backingfile = tempfile("dip_pred_"), quiet = TRUE
  )
  pca <- gt_pca(ref_gt, k = 2, n_cores = 1)
  # tetraploids (dosages 0 to 4) are refused by every method, as by gt_pca():
  # the centre and scale of the PCA are those of diploid genotypes
  tetra_gt <- gen_tibble(
    x = matrix(rbinom(4 * m, 4, rep(freq, each = 4)), 4, m),
    indiv_meta = data.frame(id = paste0("t", 1:4), population = "b"),
    loci = loci, ploidy = 4, backingfile = tempfile("tetra_pred_"),
    quiet = TRUE
  )
  for (method in c("least_squares", "simple", "plink", "OADP", "none")) {
    expect_error(
      predict(pca, new_data = tetra_gt, project_method = method),
      "only works on diploid or pseudohaploid data"
    )
  }
  # pseudohaploids (coded 0 or 2) are projected
  pseudo_gt <- gen_tibble(
    x = 2 * matrix(rbinom(5 * m, 1, rep(freq, each = 5)), 5, m),
    indiv_meta = data.frame(id = paste0("p", 1:5), population = "c"),
    loci = loci, backingfile = tempfile("pseudo_pred_"), quiet = TRUE
  )
  pseudo_gt <- gt_pseudohaploid(pseudo_gt, test_n_loci = m)
  expect_equal(show_ploidy(pseudo_gt), -2)
  expect_equal(dim(predict(pca, new_data = pseudo_gt)), c(5, 2))
})

# The tests below require more than 2 cores, so we skip on CRAN
skip_on_cran()

test_that("n_cores can be set for pca functions", {
  skip_if(
    Sys.getenv("_R_CHECK_LIMIT_CORES_", "") != "",
    "Skipping due to core limitation in R CMD check"
  )
  bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  missing_gt <- gen_tibble(
    bed_file,
    backingfile = tempfile("missing_"),
    quiet = TRUE
  )
  missing_gt <- gt_impute_simple(missing_gt, method = "mode")

  ############
  # Test gt_pca with method "random"
  ############
  expect_true(getOption("bigstatsr.check.parallel.blas"))
  one_core <- missing_gt %>%
    gt_pca(method = "random", n_cores = 1, verbose = FALSE)
  two_core <- missing_gt %>%
    gt_pca(method = "random", n_cores = 2, verbose = FALSE)
  # calls will differ, set to NULL
  one_core$call <- NULL
  two_core$call <- NULL
  expect_equal(one_core, two_core)
  expect_true(getOption("bigstatsr.check.parallel.blas"))

  # test parallel blas is true on exit if function errors (and bigstatsr's
  # checks are turned on again)
  expect_error(
    gt_pca_autoSVD(one_core, n_cores = 2),
    "not a gen_tibble"
  )
  expect_true(getOption("bigstatsr.check.parallel.blas"))
  expect_true(getOption("bigstatsr.check.args"))
})

test_that("n_cores can be set gt_pca_autoSVD", {
  skip_if(
    Sys.getenv("_R_CHECK_LIMIT_CORES_", "") != "",
    "Skipping due to core limitation in R CMD check"
  )
  bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  missing_gt <- gen_tibble(
    bed_file,
    backingfile = tempfile("missing_"),
    quiet = TRUE
  )
  missing_gt <- gt_impute_simple(missing_gt, method = "mode")
  ############
  # Test gt_pca_autoSVD
  ############
  expect_true(getOption("bigstatsr.check.parallel.blas"))
  one_core <- missing_gt %>%
    gt_pca_autoSVD(n_cores = 1, roll_size = 7, verbose = FALSE)
  two_core <- missing_gt %>%
    gt_pca_autoSVD(n_cores = 2, roll_size = 7, verbose = FALSE)
  # calls will differ, set to NULL
  one_core$call <- NULL
  two_core$call <- NULL
  expect_equal(one_core, two_core)
  expect_true(getOption("bigstatsr.check.parallel.blas"))

  # test parallel blas is true on exit if function errors (and bigstatsr's
  # checks are turned on again)
  expect_error(
    gt_pca_autoSVD(one_core, n_cores = 2),
    "not a gen_tibble"
  )
  expect_true(getOption("bigstatsr.check.parallel.blas"))
  expect_true(getOption("bigstatsr.check.args"))
})


test_that("n_cores can be set for predict_gt_pca", {
  bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  missing_gt <- gen_tibble(
    bed_file,
    backingfile = tempfile("missing_"),
    quiet = TRUE
  )
  # create a fake ancient set by subsetting
  ancient_gt <- missing_gt[1:20, ]
  # now extract the modern data (to be imputed)
  modern_gt <- missing_gt[-c(1:20), ]

  # update the backingfiles
  ancient_gt <- gt_update_backingfile(ancient_gt, quiet = TRUE)
  modern_gt <- gt_update_backingfile(modern_gt, quiet = TRUE)

  modern_gt <- gt_impute_simple(modern_gt, method = "mode")
  modern_pca <- modern_gt %>% gt_pca(n_cores = 2)
  expect_true(getOption("bigstatsr.check.parallel.blas"))
  one_core <- predict(
    modern_pca,
    new_data = ancient_gt,
    project_method = "simple",
    n_cores = 1
  )
  two_core <- predict(
    modern_pca,
    new_data = ancient_gt,
    project_method = "simple",
    n_cores = 2
  )
  expect_equal(one_core, two_core)
  expect_true(getOption("bigstatsr.check.parallel.blas"))

  # test parallel blas is true on exit if function errors
  expect_error(
    predict(modern_pca, new_data = ancient_gt, project_method = "none"),
    "needs complete or imputed genotypes"
  )
  expect_true(getOption("bigstatsr.check.parallel.blas"))
})

test_that("gt_pca matches PLINK 1.9 with very high missingness", {
  # 60 individuals with 0 to 90% missing genotypes, and the outputs of
  # plink --make-rel square and plink --pca 5
  # (made by data-raw/validate/create_plink_pca_test_data.R)
  fixture <- test_path("testdata", "plink_pca", "missing")
  missing_gt <- gen_tibble(paste0(fixture, ".bed"),
    backingfile = tempfile("grm_"), quiet = TRUE
  )
  # the relationship matrix, against PLINK and an R reference
  freq <- loci_alt_freq(missing_gt)
  geno <- show_genotypes(missing_gt)
  z <- sweep(sweep(geno, 2, 2 * freq), 2, sqrt(2 * freq * (1 - freq)), "/")
  z[!is.finite(z)] <- 0 # missing genotypes and the monomorphic locus
  valid <- (!is.na(geno)) * 1
  grm_ref <- tcrossprod(z) / tcrossprod(valid)
  # the engines of the matrix products: the BLAS (double precision), Eigen
  # and OpenBLAS's sgemm, if R uses OpenBLAS (single precision products of up
  # to 1,024 loci, summed in double)
  engines <- c("blas", "internal")
  if (grm_blas_single_available()) engines <- c(engines, "blas_single")
  for (engine in engines) {
    grm <- grm_plink_cpp(
      BM = .gt_get_fbm(missing_gt), rowInd = .gt_fbm_rows(missing_gt),
      colInd = show_loci(missing_gt)$big_index, center = 2 * freq,
      scale = sqrt(2 * freq * (1 - freq)), block_size = 64, ncores = 2,
      engine = engine
    )
    # the number of missing genotypes (for the attributes of gt_pca objects)
    expect_equal(attr(grm, "n_missing"), sum(is.na(geno)))
    # every pair shares some loci
    expect_equal(attr(grm, "n_empty"), 0)
    attr(grm, "n_missing") <- NULL
    attr(grm, "n_empty") <- NULL
    tol <- if (engine == "blas") 1e-12 else 1e-6
    expect_equal(grm, grm_ref, tolerance = tol)
  }
  plink_rel <- unname(as.matrix(read.table(paste0(fixture, ".rel"))))
  # PLINK writes 6 significant digits
  expect_lt(max(abs(grm - plink_rel)), 1e-5)
  # the principal components, against PLINK (up to their sign)
  missing_pca <- gt_pca(missing_gt, k = 5, n_cores = 2)
  plink_val <- scan(paste0(fixture, ".eigenval"), quiet = TRUE)
  plink_vec <- as.matrix(read.table(paste0(fixture, ".eigenvec"))[, -(1:2)])
  expect_equal(missing_pca$d^2 / count_loci(missing_gt), plink_val,
    tolerance = 1e-5
  )
  signs <- sign(colSums(missing_pca$u * plink_vec))
  expect_lt(max(abs(sweep(missing_pca$u, 2, signs, "*") - plink_vec)), 1e-5)
  expect_equal(rownames(missing_pca$u), missing_gt$id)
  # the result works with the gt_pca methods
  expect_s3_class(missing_pca, "gt_pca")
  expect_equal(nrow(tidy(missing_pca, "eigenvalues")), 5)
  expect_equal(dim(predict(missing_pca)), c(nrow(missing_gt), 5))
  # the same with reordered individuals and loci
  sub_gt <- missing_gt %>%
    dplyr::slice(60:1) %>%
    select_loci(1000:1)
  sub_pca <- gt_pca(sub_gt,
    k = 5, n_cores = 1, block_size = 7, engine = "internal"
  )
  # (the internal engine's single precision products differ by about 1e-8)
  expect_equal(sub_pca$d, missing_pca$d, tolerance = 1e-6)
  expect_equal(abs(sub_pca$u[60:1, ]), abs(missing_pca$u),
    tolerance = 1e-6, ignore_attr = TRUE
  )
})

test_that("predict(project_method = 'plink') matches PLINK 1.9", {
  # PLINK's PCA of the 24 individuals with 0 or 20% missing genotypes, and its
  # projection of the other 36 (50 to 90% missing), with --pca-cluster-names
  # (made by data-raw/validate/create_plink_pca_test_data.R)
  fixture <- test_path("testdata", "plink_pca", "missing")
  missing_gt <- gen_tibble(paste0(fixture, ".bed"),
    backingfile = tempfile("proj_"), quiet = TRUE
  )
  # PLINK drops the monomorphic loci with --pca-cluster-names
  missing_gt <- select_loci_if(missing_gt, loci_maf(genotypes) > 0)
  is_ref <- rep(rep(c(TRUE, FALSE), c(8, 12)), 3)
  # PLINK standardises with the frequencies of all the individuals
  freq <- loci_alt_freq(missing_gt)
  all_freq <- function(...) {
    data.frame(center = 2 * freq, scale = sqrt(2 * freq * (1 - freq)))
  }
  ref_pca <- gt_pca(missing_gt[is_ref, ],
    k = 3, fun_scaling = all_freq, n_cores = 1
  )
  plink_vec <- as.matrix(
    read.table(paste0(fixture, "_proj.eigenvec"))[, -(1:2)]
  )
  signs <- sign(colSums(ref_pca$u * plink_vec[is_ref, ]))
  expect_lt(
    max(abs(sweep(ref_pca$u, 2, signs, "*") - plink_vec[is_ref, ])), 1e-5
  )
  # PLINK's eigenvectors of projected individuals are scores / d
  plink_proj <- predict(ref_pca,
    new_data = missing_gt[!is_ref, ], project_method = "plink"
  )
  plink_scaled <- sweep(plink_proj, 2, signs * ref_pca$d, "/")
  expect_lt(max(abs(plink_scaled - plink_vec[!is_ref, ])), 1e-5)
})

test_that("gt_pca matches gt_pca_partialSVD on complete data", {
  # the deprecated function is the reference
  withr::local_options(lifecycle_verbosity = "quiet")
  bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  complete_gt <- gen_tibble(bed_file,
    backingfile = tempfile("grm_complete_"), quiet = TRUE
  )
  complete_gt <- gt_impute_simple(complete_gt, method = "mode")
  gt_set_imputed(complete_gt, set = TRUE)
  # drop monomorphic loci, which partialSVD can not scale
  freq <- loci_alt_freq(complete_gt)
  complete_gt <- select_loci(complete_gt, which(freq > 0 & freq < 1))
  svd_pca <- gt_pca_partialSVD(complete_gt, k = 4)
  # both engines explicitly: "auto" picks the internal engine with R's
  # reference BLAS (Windows, macOS) or an unknown BLAS, and its single
  # precision products differ by about 1e-7
  for (engine in c("blas", "internal")) {
    tol <- if (engine == "blas") 1e-8 else 1e-6
    grm_pca <- gt_pca(complete_gt, k = 4, engine = engine)
    expect_equal(grm_pca$d, svd_pca$d, tolerance = tol)
    expect_equal(abs(grm_pca$u), abs(svd_pca$u), tolerance = tol,
      ignore_attr = TRUE
    )
    expect_equal(abs(grm_pca$v), abs(svd_pca$v), tolerance = tol,
      ignore_attr = TRUE
    )
  }
  gt_set_imputed(complete_gt, set = FALSE)
})

test_that("gt_pca rejects pairs without shared loci and bad k", {
  geno <- rbind(c(0, 1, NA, NA), c(NA, NA, 2, 1), c(1, 2, 0, 1))
  test_gt <- gen_tibble(geno,
    indiv_meta = data.frame(id = c("a", "b", "c"), population = "p"),
    loci = data.frame(
      name = paste0("rs", 1:4), chromosome = 1, position = 1:4,
      genetic_dist = 0, allele_ref = "A", allele_alt = "T"
    ),
    backingfile = tempfile("grm_small_"), quiet = TRUE
  )
  expect_error(gt_pca(test_gt, k = 1), "no locus genotyped in both")
  expect_error(gt_pca(test_gt, k = 3), "'k' should be between")
  # the pairs are counted before the matrix products, which are then not
  # computed (an empty matrix with the counts); pairwise_grm() keeps NaN
  freq <- loci_alt_freq(test_gt)
  args <- list(
    BM = .gt_get_fbm(test_gt), rowInd = .gt_fbm_rows(test_gt),
    colInd = show_loci(test_gt)$big_index, center = 2 * freq,
    scale = sqrt(2 * freq * (1 - freq)), block_size = 2L, ncores = 1L,
    engine = "blas"
  )
  early <- do.call(grm_plink_cpp, c(args, stop_empty = TRUE))
  expect_equal(dim(early), c(0, 0))
  expect_equal(attr(early, "n_empty"), 1)
  expect_equal(attr(early, "n_missing"), 4)
  full <- do.call(grm_plink_cpp, args)
  expect_equal(attr(full, "n_empty"), 1)
  # (only the pair of a and b, elements [2, 1] and [1, 2])
  expect_identical(which(is.nan(full)), c(2L, 4L))
  # without loci, every pair is empty; an unknown engine is an error
  no_loci <- modifyList(args, list(
    colInd = integer(0), center = numeric(0), scale = numeric(0)
  ))
  expect_equal(attr(do.call(grm_plink_cpp, no_loci), "n_empty"), 3)
  expect_error(
    do.call(grm_plink_cpp, modifyList(args, list(engine = "fast"))),
    "engine should be"
  )
})

test_that("gt_pca method random needs complete or imputed genotypes", {
  withr::local_options(lifecycle_verbosity = "quiet")
  set.seed(1)
  sim_gt <- gt_simulate_bn(
    n_indiv = c(20, 20), n_loci = 500, fst = 0.1, missing = 0.1
  )
  expect_error(gt_pca(sim_gt, k = 2, method = "random"), "needs complete")
  # with imputed genotypes, used automatically, as gt_pca_randomSVD() does
  sim_gt <- gt_impute_simple(sim_gt, method = "mode")
  gt_set_imputed(sim_gt, set = TRUE)
  sim_gt <- select_loci_if(sim_gt, loci_maf(genotypes) > 0)
  gt_set_imputed(sim_gt, set = FALSE)
  random_pca <- gt_pca(sim_gt, k = 2, method = "random", n_cores = 1)
  old_pca <- gt_pca_randomSVD(sim_gt, k = 2)
  expect_equal(random_pca$d, old_pca$d)
  expect_equal(random_pca$method, "random")
  expect_false(gt_uses_imputed(sim_gt))
  # and the same as the partial method on the imputed genotypes
  gt_set_imputed(sim_gt, set = TRUE)
  partial_pca <- gt_pca(sim_gt, k = 2, n_cores = 1)
  gt_set_imputed(sim_gt, set = FALSE)
  expect_equal(random_pca$d, partial_pca$d, tolerance = 1e-4)
})

test_that("missing genotypes are looked for only where they are used", {
  withr::local_options(lifecycle_verbosity = "quiet")
  # example-missing has missing genotypes at 367 of its 500 loci: keep the
  # 133 complete loci, without resaving the backing matrix (where the other
  # loci keep their missing genotypes)
  bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  missing_gt <- gen_tibble(
    bed_file,
    backingfile = tempfile("missing_"),
    quiet = TRUE
  )
  complete_gt <- missing_gt %>%
    select_loci_if(loci_missingness(genotypes) == 0)
  expect_false(any(loci_missingness(complete_gt) > 0))
  # bigstatsr's check sampled the whole backing matrix, and stopped with
  # "You can't have missing values" (for the workers of the parallel
  # randomised SVD, see the next test)
  set.seed(1)
  expect_s3_class(gt_pca_partialSVD(complete_gt, k = 2), "gt_pca")
  expect_s3_class(
    gt_pca(complete_gt, k = 2, method = "random", n_cores = 1), "gt_pca"
  )
  expect_s3_class(
    gt_pca_autoSVD(complete_gt,
      k = 2, roll_size = 0, verbose = FALSE, n_cores = 1
    ),
    "gt_pca"
  )
  complete_pca <- gt_pca(complete_gt, k = 2, n_cores = 1)
  expect_identical(
    dim(predict(complete_pca, new_data = complete_gt, project_method = "none")),
    c(nrow(complete_gt), 2L)
  )
  # missing genotypes in the loci used are still found
  expect_error(
    gt_pca_partialSVD(missing_gt, k = 2),
    "gt_pca_partialSVD\\(\\) needs complete or imputed genotypes"
  )
  expect_error(
    gt_pca_randomSVD(missing_gt, k = 2),
    "gt_pca_randomSVD\\(\\) needs complete or imputed genotypes"
  )
})

test_that("missing genotypes not used are ignored by the parallel SVD", {
  # bigstatsr's parallel randomised SVD (used with products given by the
  # user, and by gt_pca_autoSVD()) runs on n_cores - 1 workers and one more
  # process: 3 processes, more than the 2 allowed by R CMD check
  skip_if(
    Sys.getenv("_R_CHECK_LIMIT_CORES_", "") != "",
    "Skipping due to core limitation in R CMD check"
  )
  withr::local_options(lifecycle_verbosity = "quiet")
  bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  missing_gt <- gen_tibble(
    bed_file,
    backingfile = tempfile("missing_"),
    quiet = TRUE
  )
  complete_gt <- missing_gt %>%
    select_loci_if(loci_missingness(genotypes) == 0)
  # bigstatsr's check in the workers sampled the whole backing matrix, and
  # left the SVD waiting forever
  my_prod <- function(X, x, ind.row, ind.col, center, scale) { # nolint
    bigstatsr::big_prodVec(X, x, ind.row, ind.col,
      center = center, scale = scale
    )
  }
  environment(my_prod) <- baseenv()
  # products given by the user on 3 cores keep bigstatsr's check of two
  # levels of parallelism: say that new R processes (the workers) start with
  # a BLAS on one thread, as bigparallelr::assert_cores() recommends
  withr::local_options(default.nproc.blas = 1)
  set.seed(1)
  expect_s3_class(
    gt_pca(complete_gt,
      k = 2, method = "random", fun_prod = my_prod, n_cores = 3
    ),
    "gt_pca"
  )
  expect_s3_class(
    gt_pca_autoSVD(complete_gt,
      k = 2, roll_size = 0, verbose = FALSE, n_cores = 3
    ),
    "gt_pca"
  )
})

test_that("the SVDs check all the genotypes they use, also in parallel", {
  withr::local_options(lifecycle_verbosity = "quiet")
  set.seed(6)
  sim_gt <- gt_simulate_bn(n_indiv = c(10, 10), n_loci = 300, fst = 0.1)
  sim_gt <- select_loci_if(sim_gt, loci_maf(genotypes) > 0)
  # a single missing genotype is found by the scaling (computed once, before
  # the SVD), which gave a cryptic error, or, with n_cores > 1, left the
  # workers of the randomised SVD waiting forever
  one_missing <- show_genotypes(sim_gt)
  one_missing[3, 150] <- NA
  one_missing_gt <- gen_tibble(one_missing,
    indiv_meta = sim_gt %>% select(id, population),
    loci = show_loci(sim_gt) %>% select(-big_index),
    backingfile = tempfile(), quiet = TRUE
  )
  expect_error(
    gt_pca(one_missing_gt, k = 2, method = "random", n_cores = 2),
    "gt_pca\\(method = \"random\"\\) needs complete or imputed genotypes"
  )
  expect_error(
    gt_pca_autoSVD(one_missing_gt,
      k = 2, roll_size = 0, verbose = FALSE, n_cores = 2
    ),
    "gt_pca_autoSVD\\(\\) needs complete or imputed genotypes"
  )
  # with a scaling that does not depend on the genotypes, the sampled check
  # finds it (the SVD failed with "TridiagEigen: eigen decomposition failed")
  constant_scaling <- bigstatsr::big_scale(center = FALSE, scale = FALSE)
  expect_error(
    gt_pca(one_missing_gt,
      k = 2, method = "random", fun_scaling = constant_scaling, n_cores = 1
    ),
    "gt_pca\\(method = \"random\"\\) needs complete or imputed genotypes"
  )
  expect_error(
    gt_pca_partialSVD(one_missing_gt, k = 2, fun_scaling = constant_scaling),
    "gt_pca_partialSVD\\(\\) needs complete or imputed genotypes"
  )
  # and monomorphic loci give bigstatsr's error before the SVD starts
  mono_gt <- gt_simulate_bn(n_indiv = c(10, 10), n_loci = 300, fst = 0.1)
  expect_true(any(loci_maf(mono_gt) == 0))
  expect_error(
    gt_pca(mono_gt, k = 2, method = "random", n_cores = 2),
    "zero scaling"
  )
})

test_that("a custom scaling gets all the genotypes checked", {
  withr::local_options(lifecycle_verbosity = "quiet")
  # with 10,000 individuals, the sampled check for missing genotypes looks at
  # 100 evenly spaced loci (see any_missing_genotypes()), and so misses some
  # of these 120 loci
  set.seed(6)
  sim_gt <- gt_simulate_bn(n_indiv = c(5000, 5000), n_loci = 120, fst = 0.1)
  sim_gt <- select_loci_if(sim_gt, loci_maf(genotypes) > 0)
  one_missing <- show_genotypes(sim_gt)
  one_missing[3, 4] <- NA
  one_missing_gt <- gen_tibble(one_missing,
    indiv_meta = sim_gt %>% select(id, population),
    loci = show_loci(sim_gt) %>% select(-big_index),
    backingfile = tempfile(), quiet = TRUE
  )
  # (the missing genotype is at a locus that the sample leaves out)
  expect_false(any_missing_genotypes(one_missing_gt, max_genotypes = 1e6))
  expect_true(any_missing_genotypes(one_missing_gt))
  # a scaling that does not depend on the genotypes does not reveal the
  # missing genotype either, which reached the SVD: it failed ("TridiagEigen:
  # eigen decomposition failed"), or, with n_cores > 1, left the workers of
  # the randomised SVD waiting forever
  constant_scaling <- bigstatsr::big_scale(center = FALSE, scale = FALSE)
  expect_error(
    gt_pca(one_missing_gt,
      k = 2, method = "random", fun_scaling = constant_scaling, n_cores = 1
    ),
    "gt_pca\\(method = \"random\"\\) needs complete or imputed genotypes"
  )
  expect_error(
    gt_pca_autoSVD(one_missing_gt,
      k = 2, fun_scaling = constant_scaling, roll_size = 0, verbose = FALSE,
      n_cores = 1
    ),
    "gt_pca_autoSVD\\(\\) needs complete or imputed genotypes"
  )
  expect_error(
    gt_pca_partialSVD(one_missing_gt, k = 2, fun_scaling = constant_scaling),
    "gt_pca_partialSVD\\(\\) needs complete or imputed genotypes"
  )
  expect_error(
    gt_pca_randomSVD(one_missing_gt, k = 2, fun_scaling = constant_scaling),
    "gt_pca_randomSVD\\(\\) needs complete or imputed genotypes"
  )
})

test_that("the number of cores is checked, as bigstatsr did", {
  set.seed(7)
  sim_gt <- gt_simulate_bn(n_indiv = c(10, 10), n_loci = 200, fst = 0.1)
  sim_gt <- select_loci_if(sim_gt, loci_maf(genotypes) > 0)
  # (bigstatsr's own checks are off, for the genotypes; n_cores is checked
  # by check_n_cores(), where 0 is all the available cores)
  expect_error(
    gt_pca(sim_gt, k = 2, method = "random", n_cores = -1),
    "'n_cores' should be a whole number"
  )
  expect_error(
    gt_pca_autoSVD(sim_gt, k = 2, roll_size = 0, verbose = FALSE, n_cores = -1),
    "'n_cores' should be a whole number"
  )
  expect_error(
    gt_pca(sim_gt,
      k = 2, method = "random",
      n_cores = getOption("bigstatsr.ncores.max") + 1
    ),
    "is more than the"
  )
  expect_true(getOption("bigstatsr.check.args"))
})

test_that("gt_pca objects record imputed and missing genotypes", {
  withr::local_options(lifecycle_verbosity = "quiet")
  set.seed(1)
  sim_gt <- gt_simulate_bn(
    n_indiv = c(20, 20), n_loci = 500, fst = 0.1, missing = 0.1
  )
  sim_gt <- select_loci_if(sim_gt, loci_maf(genotypes) > 0)
  # partial, with missing genotypes compared pairwise
  missing_pca <- gt_pca(sim_gt, k = 2, n_cores = 1)
  expect_false(attr(missing_pca, "imputed"))
  expect_true(attr(missing_pca, "missing"))
  expect_output(print(missing_pca), "with missing genotypes")
  # partial, on imputed genotypes (only if the gen_tibble uses them)
  sim_gt <- gt_impute_simple(sim_gt, method = "mode")
  expect_true(attr(gt_pca(sim_gt, k = 2, n_cores = 1), "missing"))
  gt_set_imputed(sim_gt, set = TRUE)
  imputed_pca <- gt_pca(sim_gt, k = 2, n_cores = 1)
  gt_set_imputed(sim_gt, set = FALSE)
  expect_true(attr(imputed_pca, "imputed"))
  expect_false(attr(imputed_pca, "missing"))
  expect_output(print(imputed_pca), "Genotypes: imputed")
  # random and the deprecated functions use the imputed genotypes
  for (pca in list(
    gt_pca(sim_gt, k = 2, method = "random", n_cores = 1),
    gt_pca_randomSVD(sim_gt, k = 2),
    gt_pca_partialSVD(sim_gt, k = 2)
  )) {
    expect_true(attr(pca, "imputed"))
    expect_false(attr(pca, "missing"))
  }
  # partial, on complete genotypes
  complete_gt <- gt_simulate_bn(n_indiv = c(10, 10), n_loci = 200, fst = 0.1)
  complete_pca <- gt_pca(complete_gt, k = 2, n_cores = 1)
  expect_false(attr(complete_pca, "imputed"))
  expect_false(attr(complete_pca, "missing"))
  expect_output(print(complete_pca), "Genotypes: complete")
})

test_that("gt_pca accepts a custom scaling, as gt_pca_partialSVD does", {
  withr::local_options(lifecycle_verbosity = "quiet")
  set.seed(2)
  sim_gt <- gt_simulate_bn(n_indiv = c(15, 15), n_loci = 400, fst = 0.1)
  sim_gt <- select_loci_if(sim_gt, loci_maf(genotypes) > 0)
  for (scaling in list(bigstatsr::big_scale(), bigsnpr::snp_scaleAlpha(-0.5))) {
    # (in double precision, as gt_pca_partialSVD(): the components after
    # the first have about the same eigenvalue, so they rotate with the
    # smallest change of the GRM)
    new_pca <- gt_pca(sim_gt,
      k = 3, fun_scaling = scaling, n_cores = 1, engine = "blas"
    )
    old_pca <- gt_pca_partialSVD(sim_gt, k = 3, fun_scaling = scaling)
    expect_equal(new_pca$d, old_pca$d, tolerance = 1e-6)
    expect_equal(new_pca$center, old_pca$center)
    expect_equal(abs(new_pca$u), abs(old_pca$u),
      tolerance = 1e-6, ignore_attr = TRUE
    )
  }
  # a custom scaling can not be computed with missing genotypes
  sim_missing <- gt_simulate_bn(n_indiv = 20, n_loci = 300, missing = 0.2)
  expect_error(
    gt_pca(sim_missing, k = 2, fun_scaling = bigstatsr::big_scale()),
    "complete"
  )
})

test_that("the old PCA functions are deprecated", {
  withr::local_options(lifecycle_verbosity = "warning")
  set.seed(3)
  sim_gt <- gt_simulate_bn(n_indiv = c(10, 10), n_loci = 200, fst = 0.1)
  sim_gt <- select_loci_if(sim_gt, loci_maf(genotypes) > 0)
  expect_warning(gt_pca_partialSVD(sim_gt, k = 2), "deprecated")
  expect_warning(gt_pca_randomSVD(sim_gt, k = 2), "deprecated")
})

test_that("gt_pca works on a grouped gen_tibble", {
  set.seed(4)
  sim_gt <- gt_simulate_bn(n_indiv = c(10, 10), n_loci = 200, fst = 0.1)
  sim_gt <- select_loci_if(sim_gt, loci_maf(genotypes) > 0)
  grouped_gt <- sim_gt %>% group_by(population)
  # the grouping is ignored, with both methods
  expect_equal(
    gt_pca(grouped_gt, k = 2, n_cores = 1)$d,
    gt_pca(sim_gt, k = 2, n_cores = 1)$d
  )
  expect_equal(
    gt_pca(grouped_gt, k = 2, method = "random", n_cores = 1)$d,
    gt_pca(sim_gt, k = 2, method = "random", n_cores = 1)$d
  )
})

test_that("projections with missing genotypes match an R reference", {
  set.seed(5)
  sim_gt <- gt_simulate_bn(
    n_indiv = c(15, 15), n_loci = 300, fst = 0.1,
    missing = rep(c(0, 0.3, 0.6), 10)
  )
  sim_gt <- select_loci_if(sim_gt, loci_maf(genotypes) > 0)
  pca <- gt_pca(sim_gt[1:20, ], k = 3, n_cores = 1)
  new_gt <- sim_gt[21:30, ]
  # standardised genotypes of the new individuals, missing as 0 (and loci
  # monomorphic in the reference, with a scale of 0, also 0)
  geno <- show_genotypes(new_gt)
  z <- sweep(sweep(geno, 2, pca$center), 2, pca$scale, "/")
  z[!is.finite(z)] <- 0
  v <- unclass(pca$v)
  simple <- predict(pca,
    new_data = new_gt, project_method = "simple", block_size = 7
  )
  expect_equal(simple, z %*% v, ignore_attr = TRUE)
  # "none" on the complete individuals gives the same scores, also with loci
  # monomorphic in the reference (a scale of 0)
  expect_true(any(pca$scale == 0))
  # ("none" needs imputed genotypes, which change nothing for these)
  complete <- which(rowSums(is.na(geno)) == 0)
  complete_gt <- gt_update_backingfile(new_gt[complete, ], quiet = TRUE)
  complete_gt <- gt_impute_simple(complete_gt, method = "mode")
  none_proj <- predict(pca, new_data = complete_gt, project_method = "none")
  expect_equal(none_proj, simple[complete, ], ignore_attr = TRUE)
  # "plink": the simple projection divided by the fraction of loci genotyped
  plink_proj <- predict(pca,
    new_data = new_gt, project_method = "plink", block_size = 7
  )
  expect_equal(plink_proj, z %*% v / rowMeans(!is.na(geno)),
    ignore_attr = TRUE
  )
  # least squares on the loci genotyped in each individual
  lsq_ref <- t(sapply(seq_len(nrow(geno)), function(i) {
    obs <- !is.na(geno[i, ])
    solve(crossprod(v[obs, , drop = FALSE]), crossprod(v[obs, ], z[i, obs]))
  }))
  lsq <- predict(pca,
    new_data = new_gt, project_method = "least_squares", lsq_pcs = 1:3,
    block_size = 7
  )
  expect_equal(lsq, lsq_ref, ignore_attr = TRUE)
  # individuals genotyped at fewer loci than components get NA, with a warning
  set.seed(2)
  sparse_gt <- gt_simulate_bn(n_indiv = 6, n_loci = 300, missing = 0.99)
  # genotyped loci among those of the pca (predict() matches them by name)
  sparse_geno <- show_genotypes(sparse_gt)
  sparse_geno <- sparse_geno[, match(pca$loci$name, loci_names(sparse_gt))]
  n_obs <- rowSums(!is.na(sparse_geno))
  expect_warning(
    sparse <- predict(pca, new_data = sparse_gt, as_matrix = TRUE),
    "too few genotyped loci"
  )
  expect_true(any(n_obs < 3) && any(n_obs >= 3))
  expect_identical(is.na(sparse[, 1]), n_obs < 3, ignore_attr = TRUE)
})

test_that("gt_pca works with pseudohaploids, coded as homozygous diploids", {
  set.seed(1)
  n <- 30
  m <- 200
  geno <- matrix(rbinom(n * m, 2, rep(runif(m, 0.1, 0.9), each = n)), n, m)
  # the first 10 individuals are pseudohaploids, coded 0 or 2
  geno[1:10, ] <- 2 * rbinom(10 * m, 1, 0.5)
  pseudo_gt <- gen_tibble(
    x = geno,
    indiv_meta = data.frame(id = paste0("i", 1:n), population = "a"),
    loci = data.frame(
      name = paste0("rs", 1:m), chromosome = 1L, position = 1:m,
      genetic_dist = 0, allele_ref = "A", allele_alt = "T"
    ),
    backingfile = tempfile("pseudo_pca_"), quiet = TRUE
  )
  pseudo_gt <- gt_pseudohaploid(pseudo_gt, test_n_loci = m)
  expect_equal(indiv_ploidy(pseudo_gt), rep(c(1, 2), c(10, 20)))
  # the reference: the SVD of the dosages centred by 2 f and scaled by
  # sqrt(2 f (1 - f)), with f counting one allele per pseudohaploid
  freq <- loci_alt_freq(pseudo_gt)
  expect_equal(
    freq,
    (colSums(geno[1:10, ]) / 2 + colSums(geno[11:n, ])) / (10 + 2 * 20)
  )
  z <- sweep(sweep(geno, 2, 2 * freq), 2, sqrt(2 * freq * (1 - freq)), "/")
  ref <- svd(z, nu = 3, nv = 3)
  for (method in c("partial", "random")) {
    pca <- gt_pca(pseudo_gt, k = 3, method = method, n_cores = 1)
    tol <- if (method == "partial") 1e-6 else 1e-3
    expect_equal(pca$d, ref$d[1:3], tolerance = tol)
    expect_equal(abs(pca$u), abs(ref$u), tolerance = tol, ignore_attr = TRUE)
  }
  # with imputed genotypes, "random" switches them on before computing the
  # frequencies of its scaling, as with explicit activation
  geno_missing <- geno
  geno_missing[cbind(c(3, 15, 22), c(5, 40, 77))] <- NA
  missing_gt <- gen_tibble(
    x = geno_missing,
    indiv_meta = data.frame(id = paste0("i", 1:n), population = "a"),
    loci = data.frame(
      name = paste0("rs", 1:m), chromosome = 1L, position = 1:m,
      genetic_dist = 0, allele_ref = "A", allele_alt = "T"
    ),
    backingfile = tempfile("pseudo_pca_missing_"), quiet = TRUE
  )
  missing_gt <- gt_pseudohaploid(missing_gt, test_n_loci = m)
  missing_gt <- gt_impute_simple(missing_gt, method = "mode")
  set.seed(2)
  pca_auto <- gt_pca(missing_gt, k = 3, method = "random", n_cores = 1)
  expect_false(gt_uses_imputed(missing_gt))
  gt_set_imputed(missing_gt, set = TRUE)
  set.seed(2)
  pca_explicit <- gt_pca(missing_gt, k = 3, method = "random", n_cores = 1)
  gt_set_imputed(missing_gt, set = FALSE)
  expect_equal(pca_auto$center, pca_explicit$center)
  expect_equal(pca_auto$d, pca_explicit$d)
})

test_that("gt_pca asks to update the code of diploids of mixed data", {
  set.seed(2)
  ploidy <- c(2, 2, 2, 2, 2, 4, 4)
  geno <- t(sapply(ploidy, function(p) stats::rbinom(6, p, 0.5)))
  mixed_gt <- gen_tibble(
    x = geno,
    indiv_meta = data.frame(id = paste0("m", 1:7), population = "a"),
    loci = data.frame(
      name = paste0("rs", 1:6), chromosome = 1L, position = (1:6) * 1000L,
      genetic_dist = 0, allele_ref = "A", allele_alt = "C"
    ),
    ploidy = ploidy, backingfile = tempfile(), quiet = TRUE
  )
  # the diploids keep the code256 of the mixed data (0 to 4)
  dip_gt <- mixed_gt %>% filter(indiv_ploidy(genotypes) == 2)
  expect_error(
    gt_pca(dip_gt, k = 2, n_cores = 1),
    "use gt_update_backingfile"
  )
  expect_error(
    pairwise_grm(dip_gt, method = "plink", n_cores = 1),
    "use gt_update_backingfile"
  )
  # stored as diploid data, they work
  dip_gt <- gt_update_backingfile(dip_gt,
    backingfile = tempfile(), quiet = TRUE
  )
  expect_equal(dim(gt_pca(dip_gt, k = 2, n_cores = 1)$u), c(5, 2))
})

test_that("gt_pca pseudohaploid_diag adjusts GRM diagonal as expected", {
  set.seed(42)
  n <- 30
  m <- 300
  freq_true <- stats::runif(m, 0.1, 0.9)
  # two populations so leading PC has clear structure
  geno <- matrix(
    stats::rbinom(n * m, 2, rep(freq_true, each = n)),
    nrow = n, ncol = m
  )
  # first 15 individuals are pseudohaploids (0 or 2) with 20% missingness
  is_ph <- c(rep(TRUE, 15), rep(FALSE, 15))
  for (i in which(is_ph)) {
    het <- which(geno[i, ] == 1)
    geno[i, het] <- 2L * stats::rbinom(length(het), 1, 0.5)
    geno[i, stats::runif(m) < 0.2] <- NA_integer_
  }
  mixed_gt <- gen_tibble(
    x = geno,
    indiv_meta = data.frame(id = paste0("i", seq_len(n)), population = "a"),
    loci = data.frame(
      name = paste0("rs", seq_len(m)), chromosome = 1L, position = seq_len(m),
      genetic_dist = 0, allele_ref = "A", allele_alt = "T"
    ),
    backingfile = tempfile("ph_diag_"), quiet = TRUE
  )
  mixed_gt <- gt_pseudohaploid(mixed_gt, test_n_loci = m)
  mixed_gt <- select_loci_if(mixed_gt, loci_maf(genotypes) > 0)
  geno_used <- show_genotypes(mixed_gt)
  m_used <- ncol(geno_used)
  # R reference GRM with diploid scaling and loci_alt_freq()
  freq <- loci_alt_freq(mixed_gt)
  z <- sweep(sweep(geno_used, 2, 2 * freq), 2, sqrt(2 * freq * (1 - freq)), "/")
  z[!is.finite(z)] <- 0
  valid <- (!is.na(geno_used)) * 1
  grm_raw <- tcrossprod(z) / tcrossprod(valid)
  # Verify algebraic identity: for 0/2 genotypes, GCTA's diagonal summand
  # (g^2 - (1 + 2 f) g + 2 f^2) / (2 f (1 - f)) equals z^2 / 2 exactly
  g_ph <- geno_used[is_ph, , drop = FALSE]
  h_gcta <- sweep(
    sweep(g_ph^2, 2, 1 + 2 * freq, function(a, b) a) -
      sweep(g_ph, 2, 1 + 2 * freq, "*"),
    2, 2 * freq^2, "+"
  )
  h_gcta <- sweep(h_gcta, 2, 2 * freq * (1 - freq), "/")
  h_gcta[!is.finite(h_gcta)] <- 0
  gcta_diag_ph <- rowSums(h_gcta) / rowSums(!is.na(g_ph))
  expect_equal(gcta_diag_ph, diag(grm_raw)[is_ph] / 2, tolerance = 1e-12)

  # Check each pseudohaploid_diag option against R reference (double precision)
  for (mode in c("none", "half", "minus_one", "one")) {
    grm_ref <- grm_raw
    if (mode == "half") diag(grm_ref)[is_ph] <- diag(grm_ref)[is_ph] / 2
    if (mode == "minus_one") diag(grm_ref)[is_ph] <- diag(grm_ref)[is_ph] - 1
    if (mode == "one") diag(grm_ref)[is_ph] <- 1
    eig_ref <- eigen(grm_ref, symmetric = TRUE)
    pca <- gt_pca(
      mixed_gt,
      k = 3, engine = "blas", n_cores = 1,
      pseudohaploid_diag = mode
    )
    expect_identical(pca$pseudohaploid_diag, mode)
    expect_equal(pca$d, sqrt(eig_ref$values[1:3] * m_used), tolerance = 1e-10)
    expect_equal(
      abs(pca$u), abs(eig_ref$vectors[, 1:3]),
      tolerance = 1e-9, ignore_attr = TRUE
    )
    expect_equal(
      pca$square_frobenius, m_used * sum(diag(grm_ref)),
      tolerance = 1e-10
    )
  }

  # All-pseudohaploid data: minus_one shifts eigenvalues by -1 and leaves
  # eigenvectors unchanged
  ph_only <- mixed_gt[is_ph, ]
  pca_ph_none <- gt_pca(
    ph_only,
    k = 2, engine = "blas", n_cores = 1, pseudohaploid_diag = "none"
  )
  pca_ph_m1 <- gt_pca(
    ph_only,
    k = 2, engine = "blas", n_cores = 1, pseudohaploid_diag = "minus_one"
  )
  expect_equal(
    pca_ph_none$d^2 / m_used - pca_ph_m1$d^2 / m_used,
    c(1, 1),
    tolerance = 1e-10
  )
  expect_equal(
    abs(pca_ph_none$u), abs(pca_ph_m1$u),
    tolerance = 1e-9, ignore_attr = TRUE
  )

  # Diploid-only data: all modes are a no-op
  dip_only <- mixed_gt[!is_ph, ]
  pca_dip_none <- gt_pca(
    dip_only,
    k = 2, engine = "blas", n_cores = 1, pseudohaploid_diag = "none"
  )
  for (mode in c("half", "minus_one", "one")) {
    pca_dip <- gt_pca(
      dip_only,
      k = 2, engine = "blas", n_cores = 1, pseudohaploid_diag = mode
    )
    expect_equal(pca_dip$d, pca_dip_none$d)
    expect_equal(pca_dip$u, pca_dip_none$u)
  }

  # Input validation: random method and custom scaling
  expect_error(
    gt_pca(
      mixed_gt,
      k = 2, method = "random", pseudohaploid_diag = "half"
    ),
    "only supported with method"
  )
  expect_error(
    gt_pca(
      dip_only,
      k = 2, fun_scaling = bigstatsr::big_scale(),
      pseudohaploid_diag = "minus_one"
    ),
    "requires the default binomial scaling"
  )
  expect_error(
    gt_pca(
      dip_only,
      k = 2, fun_scaling = bigstatsr::big_scale(),
      pseudohaploid_diag = "one"
    ),
    "requires the default binomial scaling"
  )
  # "half" works with custom scaling on complete pseudohaploid data
  geno_comp <- show_genotypes(mixed_gt)
  geno_comp[is.na(geno_comp)] <- 0L
  comp_gt <- gen_tibble(
    x = geno_comp,
    indiv_meta = data.frame(id = paste0("i", seq_len(n)), population = "a"),
    loci = show_loci(mixed_gt) |> dplyr::select(-"big_index"),
    backingfile = tempfile("ph_comp_"), quiet = TRUE
  )
  comp_gt <- gt_pseudohaploid(comp_gt, test_n_loci = ncol(geno_comp))
  expect_s3_class(
    gt_pca(
      comp_gt,
      k = 2, fun_scaling = bigstatsr::big_scale(),
      pseudohaploid_diag = "half", n_cores = 1
    ),
    "gt_pca"
  )
  expect_error(
    gt_pca(mixed_gt, k = 2, pseudohaploid_diag = "invalid"),
    "should be one of"
  )
})
