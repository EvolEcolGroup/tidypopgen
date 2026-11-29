skip_if_not_installed("admixtools")

# hack to make read_table2 available in this test file
read_table2 <- readr::read_table

test_genotypes <- rbind(
  c(1, 1, 0, 1, 1, 0),
  c(2, 1, 0, NA, 0, 0),
  c(2, NA, 0, 0, 1, 1),
  c(2, 0, 0, 2, 0, 0),
  c(1, 2, 0, 1, 2, 1),
  c(0, 0, 0, 0, NA, 2),
  c(0, 1, 2, 0, 1, NA)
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
test_gt <- test_gt %>% group_by(population)

test_that("extract f2 correctly", {
  # process the data with admixtools (note that we get some warnings)
  bed_file <- gt_as_plink(test_gt, file = tempfile("test_bed"))

  test_gt2 <- gen_tibble(bed_file, quiet = TRUE)

  # test af table
  # without adjusting pseudohaploids
  adm_aftable <- admixtools:::anygeno_to_aftable(
    bigsnpr::sub_bed(bed_file),
    adjust_pseudohaploid = FALSE,
    verbose = FALSE
  )
  gt_aftable <- gt_to_aftable(test_gt)

  expect_true(all.equal(
    adm_aftable$afs,
    gt_aftable$afs,
    check.attributes = FALSE
  ))
  expect_true(all.equal(
    adm_aftable$counts,
    gt_aftable$counts,
    check.attributes = FALSE
  ))
  expect_true(all.equal(
    adm_aftable$snpfile,
    gt_aftable$snpfile,
    check.attributes = FALSE
  ))

  # now adjusting the pseudohaploids
  adm_aftable <- admixtools:::anygeno_to_aftable(
    bigsnpr::sub_bed(bed_file),
    adjust_pseudohaploid = TRUE,
    verbose = FALSE
  )
  test_gt <- gt_pseudohaploid(test_gt)
  gt_aftable <- gt_to_aftable(test_gt)
  # expect_true(all.equal(adm_aftable, gt_aftable, check.attributes= FALSE)) #nolint

  expect_true(all.equal(
    adm_aftable$afs,
    gt_aftable$afs,
    check.attributes = FALSE
  ))
  expect_true(all.equal(
    adm_aftable$counts,
    gt_aftable$counts,
    check.attributes = FALSE
  ))
  expect_true(all.equal(
    adm_aftable$snpfile,
    gt_aftable$snpfile,
    check.attributes = FALSE
  ))

  adm_outdir <- file.path(tempdir(), "adm_f2")
  unlink(file.path(adm_outdir, "*"), recursive = TRUE)
  # we get a few warnings due to the small sample size
  suppressWarnings(admixtools::extract_f2(
    bigsnpr::sub_bed(bed_file),
    outdir = adm_outdir,
    verbose = FALSE
  ))
  expect_warning(
    adm_f2 <- admixtools::f2_from_precomp(adm_outdir, verbose = FALSE)
  ) # nolint
  # now try to do the same with gen_tibble
  gt_outdir <- file.path(tempdir(), "gt_f2")
  unlink(file.path(gt_outdir, "*"), recursive = TRUE)
  # we get same warning due to the small dataset
  # TODO can we capture the warnings above and then check that they are the same
  suppressWarnings(gt_extract_f2(test_gt, outdir = gt_outdir, quiet = TRUE))
  expect_warning(
    gt_f2 <- admixtools::f2_from_precomp(adm_outdir, verbose = FALSE)
  ) # nolint
  expect_true(all.equal(adm_f2, gt_f2))
})

test_that("n_cores can be set", {
  temp1 <- tempfile()
  temp2 <- tempfile()

  suppressWarnings(gt_extract_f2(test_gt,
    outdir = temp1,
    quiet = TRUE,
    n_cores = 1
  ))
  suppressWarnings(gt_extract_f2(test_gt,
    outdir = temp2,
    quiet = TRUE,
    n_cores = 2
  ))

  expect_equal(
    suppressWarnings(admixtools::f2_from_precomp(temp1, verbose = FALSE)),
    suppressWarnings(admixtools::f2_from_precomp(temp2, verbose = FALSE))
  )
})

test_that("gt_extract_f2 drops empty groups", {
  test_gt <- test_gt %>% dplyr::ungroup()
  drop_gt <- test_gt %>% group_by(population)
  # an empty level in the middle and at the end
  test_gt$population <- factor(
    test_gt$population,
    levels = c("pop1", "pop_empty1", "pop2", "pop3", "pop_empty2")
  )
  keep_gt <- test_gt %>% group_by(population, .drop = FALSE)
  expect_equal(dplyr::n_groups(keep_gt), 5)

  # the aftable has the same populations as when dropping empty groups
  drop_aftable <- gt_to_aftable(drop_gt)
  keep_aftable <- gt_to_aftable(keep_gt)
  expect_equal(colnames(keep_aftable$afs), c("pop1", "pop2", "pop3"))
  expect_equal(keep_aftable, drop_aftable)

  # and so do the f2 statistics
  drop_dir <- tempfile()
  keep_dir <- tempfile()
  suppressWarnings(gt_extract_f2(drop_gt, outdir = drop_dir, quiet = TRUE))
  suppressWarnings(gt_extract_f2(keep_gt, outdir = keep_dir, quiet = TRUE))
  expect_equal(
    suppressWarnings(admixtools::f2_from_precomp(keep_dir, verbose = FALSE)),
    suppressWarnings(admixtools::f2_from_precomp(drop_dir, verbose = FALSE))
  )
})

test_that("gt_extract_f2 refuses haploid and polyploid data", {
  for (this_ploidy in c(1, 4)) {
    poly_gt <- gen_tibble(
      x = pmin(test_genotypes, this_ploidy),
      loci = test_loci,
      indiv_meta = test_indiv_meta,
      ploidy = this_ploidy,
      quiet = TRUE,
      backingfile = tempfile()
    ) %>% group_by(population)
    expect_error(
      gt_to_aftable(poly_gt),
      "only works on diploid or pseudohaploid data"
    )
    expect_error(
      gt_extract_f2(poly_gt, outdir = tempfile(), quiet = TRUE),
      "only works on diploid or pseudohaploid data"
    )
  }
})

test_that("gt_to_aftable works with a single group", {
  one_gt <- test_gt %>%
    dplyr::ungroup() %>%
    dplyr::mutate(population = "pop_all") %>%
    group_by(population)
  one_aftable <- gt_to_aftable(one_gt)
  # one column of frequencies and counts, named after the group
  expect_equal(dim(one_aftable$afs), c(6, 1))
  expect_equal(colnames(one_aftable$afs), "pop_all")
  expect_equal(colnames(one_aftable$counts), "pop_all")
  expect_equal(
    unname(one_aftable$afs[, 1]),
    loci_alt_freq(dplyr::ungroup(one_gt))
  )
})
