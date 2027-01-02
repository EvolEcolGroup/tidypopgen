skip_if_not_installed("vcfR")

test_that("import a vcf with multiple ploidy", {
  vcf_path <- system.file(
    "/extdata/ploidy/ploidy_test.vcf.gz",
    package = "tidypopgen"
  )
  test_gt <- gen_tibble(vcf_path,
    backingfile = tempfile(), quiet = TRUE,
    parser = "vcfR"
  )
  # it's mixed ploidy
  expect_true(show_ploidy(test_gt) == 0)
  # individuals are either 2 or 4
  expect_true(all(indiv_ploidy(test_gt) %in% c(2, 4)))
  # now try the cpp parser
  test_cpp_gt <- gen_tibble(
    vcf_path,
    backingfile = tempfile(),
    quiet = TRUE,
    parser = "cpp"
  )
  expect_true(all.equal(show_genotypes(test_gt), show_genotypes(test_cpp_gt)))
  expect_true(all.equal(indiv_ploidy(test_gt), indiv_ploidy(test_cpp_gt)))
  expect_true(all.equal(show_ploidy(test_gt), show_ploidy(test_cpp_gt)))
  expect_true(all.equal(show_loci(test_gt), show_loci(test_cpp_gt)))
})

test_that("indiv_het_obs and pop_het_obs run end-to-end on real mixed-ploidy data", { # nolint
  vcf_path <- system.file(
    "/extdata/ploidy/ploidy_test.vcf.gz",
    package = "tidypopgen"
  )
  test_gt <- gen_tibble(vcf_path,
    backingfile = tempfile(), quiet = TRUE,
    parser = "vcfR"
  )
  # sanity check on the fixture itself: a genuine mix of diploid/tetraploid
  expect_true(all(indiv_ploidy(test_gt) %in% c(2, 4)))
  expect_true(length(unique(indiv_ploidy(test_gt))) == 2)

  het_obs <- indiv_het_obs(test_gt)
  expect_true(all(het_obs >= 0 & het_obs <= 1, na.rm = TRUE))

  # group individuals by their id prefix (encodes both site and ploidy,
  # e.g. "ta" = tetraploid, "da" = diploid) to get within-ploidy population
  # groups, and one group ("BAL") that also works when ploidy is uniform
  test_gt$population <- sub("_[0-9]+.*$", "", test_gt$id)
  test_gt_grp <- test_gt %>% dplyr::group_by(population)

  pop_ho <- test_gt_grp %>% pop_het_obs(by_locus = TRUE)
  expect_true(all(pop_ho >= 0 & pop_ho <= 1, na.rm = TRUE))
  expect_identical(colnames(pop_ho), sort(unique(test_gt$population)))

  pop_ho_global <- test_gt_grp %>%
    pop_het_obs(by_locus = TRUE, include_global = TRUE)
  expect_equal(
    unname(pop_ho_global[, "global"]),
    rowMeans(pop_ho, na.rm = TRUE)
  )
})

test_that("the dosages of mixed-ploidy VCFs are checked against the ploidy", {
  parsers <- c("cpp", if (rlang::is_installed("vcfR")) "vcfR")
  write_mixed <- function(genotypes, samples = c("dip", "tet"), chrom = "1") {
    m <- nrow(genotypes)
    write_merge_vcf(samples, data.frame(
      chrom = chrom, pos = seq_len(m) * 10, id = paste0("s", seq_len(m)),
      ref = "A", alt = "G"
    ), genotypes)
  }
  read_all <- function(vcf, backingfile) {
    lapply(parsers, function(parser) {
      function() {
        gen_tibble(vcf,
          parser = parser, backingfile = paste0(backingfile, parser),
          quiet = TRUE
        )
      }
    })
  }
  # a diploid and a tetraploid; missing genotypes can be written with any
  # number of alleles
  good <- write_mixed(rbind(
    c("0/1", "0/1/1/0"), c("1/1", "1/1/1/1"), c("./.", "./././."),
    c("./.", "./."), c(".", "0/0/0/1")
  ))
  for (reader in read_all(good, tempfile())) {
    gt <- reader()
    expect_equal(indiv_ploidy(gt), c(2, 4))
    expect_equal(show_genotypes(gt),
      rbind(c(1, 2, NA, NA, NA), c(2, 4, NA, NA, 1)),
      ignore_attr = TRUE
    )
  }
  # a haploid with diploid missing genotypes, as some callers write them
  haploid <- write_mixed(
    rbind(c("1", "0/1"), c("./.", "1/1"), c("0", "./.")),
    samples = c("hap", "dip")
  )
  for (reader in read_all(haploid, tempfile())) {
    gt <- reader()
    expect_equal(indiv_ploidy(gt), c(1, 2))
    expect_equal(show_genotypes(gt), rbind(c(1, NA, 0), c(1, 2, NA)),
      ignore_attr = TRUE
    )
  }
  # more alternate alleles than the ploidy: the error names the individual and
  # the locus, and no files are left behind
  bad <- write_mixed(rbind(c("0/1", "0/1/1/0"), c("1/1/1", "0/1/1/1")))
  out_dir <- withr::local_tempdir()
  for (reader in read_all(bad, file.path(out_dir, "bad"))) {
    expect_error(reader(), "individual 'dip' at locus 's2' \\(1:20\\).*ploidy")
  }
  expect_length(list.files(out_dir), 0)
  # a male whose first genotype is on an X chromosome with an unusual name
  x_first <- write_mixed(rbind(c("0/1", "1"), c("0/1", "1/1")),
    samples = c("female", "male"), chrom = c("NC_000023.11", "1")
  )
  for (reader in read_all(x_first, file.path(out_dir, "x_first"))) {
    expect_error(reader(), "individual 'male' at locus 's2'")
  }
  # merging files, with and without the cache of genotypes
  other <- write_mixed(cbind(c("0/1", "0/1")), samples = "other")
  for (use_cache in c(TRUE, FALSE)) {
    withr::local_options(tidypopgen.merge_cache = use_cache)
    expect_error(
      gt_merge_vcfs(c(other, bad),
        backingfile = file.path(out_dir, "merged"), quiet = TRUE
      ),
      # (by default, the loci of merged files are numbered)
      "individual 'dip' at locus '2' \\(1:20\\)"
    )
  }
  expect_length(list.files(out_dir), 0)
})

test_that("first_dosage_above_ploidy_cpp finds the first locus", {
  dosages <- matrix(0L, 40, 1000)
  ploidy <- rep(c(2L, 4L), 20)
  dosages[ploidy == 4L, ] <- 4L
  dosages[, 7] <- 5L # missing in a matrix with ploidies up to 4
  fbm <- bigstatsr::FBM.code256(40, 1000,
    code = c(0:4, rep(NA, 251)), init = NULL
  )
  fbm[] <- as.raw(dosages)
  for (n_cores in 1:2) {
    expect_length(first_dosage_above_ploidy_cpp(fbm, ploidy, n_cores), 0)
  }
  fbm[11, 900] <- as.raw(3)
  fbm[5, 901] <- as.raw(3)
  for (n_cores in 1:2) {
    expect_equal(
      first_dosage_above_ploidy_cpp(fbm, ploidy, n_cores), c(11, 900)
    )
  }
})
