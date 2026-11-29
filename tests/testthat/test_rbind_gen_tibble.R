raw_path_pop_b <- system.file("extdata/pop_b.bed", package = "tidypopgen")
bigsnp_path_b <- bigsnpr::snp_readBed(
  raw_path_pop_b,
  backingfile = tempfile("test_b_")
)
pop_b_gt <- gen_tibble(bigsnp_path_b, quiet = TRUE)
# target file
raw_path_pop_a <- system.file("extdata/pop_a.bed", package = "tidypopgen")
bigsnp_path_a <- bigsnpr::snp_readBed(
  raw_path_pop_a,
  backingfile = tempfile("test_a_")
)
pop_a_gt <- gen_tibble(bigsnp_path_a, quiet = TRUE)
# #create merge
merged_gen <- rbind.gen_tbl(
  pop_b_gt,
  pop_a_gt,
  flip_strand = TRUE,
  quiet = TRUE,
  backingfile = tempfile()
)

test_that("merge combines datasets correctly", {
  genotypes <- show_genotypes(merged_gen)

  # Genotypes before merging
  pop_b_geno <- show_genotypes(pop_b_gt)
  pop_a_geno <- show_genotypes(pop_a_gt)

  # Check pop_b
  pop_b_merged <- merged_gen %>%
    filter(population == "pop_b") %>%
    show_genotypes()

  # All pop_b genotypes should stay the same, as they are the reference
  expect_equal(
    pop_b_merged,
    pop_b_geno[, c(1, 2, 3, 4, 5, 6, 7, 13, 14, 15, 16, 17)]
  )

  # Check pop_b
  pop_a_merged <- merged_gen %>%
    filter(population == "pop_a") %>%
    show_genotypes()

  # Check genotypes of non-swapped alleles are the same before and after merge
  expect_equal(pop_a_merged[, c(1, 2, 3)], pop_a_geno[, c(2, 3, 4)])

  # Check swapped alleles have genotypes swapped correctly
  expect_true(all(pop_a_merged[, 4] == c(2, 2, 0, 2, 1))) # rs11240777
  expect_true(all(pop_a_merged[, 10] == c(1, 2, 1, 1, 1))) # rs10106770
  expect_true(all(pop_a_merged[, 11] == c(2, 1, 2, 1, 2))) # rs11942835

  # Check ambiguous SNPs are dropped (remove_ambiguous TRUE by default)
  expect_false("rs1240719" %in% loci_names(merged_gen))
  expect_false("rs307354" %in% loci_names(merged_gen))

  # the merged gen_tibble refers to the rds of its FBM (as other gen_tibbles)
  expect_equal(
    attr(merged_gen$genotypes, "fbm_file"),
    gt_get_file_names(merged_gen)[1]
  )
})

test_that("warning when no snps overlap", {
  # Create two datasets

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

  test_indiv_meta2 <- data.frame(
    id = c("A", "B", "C"),
    population = c("pop1", "pop1", "pop2")
  )
  test_genotypes2 <- rbind(
    c(1, 1, 0, 1, 1, 2),
    c(2, 1, 0, NA, 0, NA),
    c(2, 2, 0, 0, 1, NA)
  )
  test_loci2 <- data.frame(
    name = paste0("rs", 7:12),
    chromosome = c(1, 1, 1, 1, 2, 2),
    position = c(3, 5, 65, 343, 23, 456),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )
  test_gt2 <- gen_tibble(
    x = test_genotypes2,
    loci = test_loci2,
    indiv_meta = test_indiv_meta2,
    quiet = TRUE
  )

  report1 <- rbind_dry_run(test_gt, test_gt2, flip_strand = TRUE, quiet = TRUE)

  # merge
  expect_error(
    rbind(
      test_gt,
      test_gt2,
      flip_strand = TRUE,
      quiet = TRUE,
      backingfile = tempfile()
    ),
    "there are no loci in common between"
  )

  # Now try with the same snp ID but different CHR

  # These should merge, with CHR and POS in merged GT being equal to test_gt2

  test_indiv_meta2 <- data.frame(
    id = c("A", "B", "C"),
    population = c("pop1", "pop1", "pop2")
  )
  test_genotypes2 <- rbind(
    c(1, 1, 0, 1, 1, 2),
    c(2, 1, 0, NA, 0, NA),
    c(2, 2, 0, 0, 1, NA)
  )
  test_loci2 <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = c(3, 3, 3, 3, 4, 4),
    position = c(3, 5, 65, 343, 23, 456),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )
  test_gt2 <- gen_tibble(
    x = test_genotypes2,
    loci = test_loci2,
    indiv_meta = test_indiv_meta2,
    quiet = TRUE
  )

  report2 <- rbind_dry_run(test_gt, test_gt2, flip_strand = TRUE, quiet = TRUE)

  # merge
  merged_gt <- rbind(
    test_gt,
    test_gt2,
    flip_strand = TRUE,
    backingfile = tempfile(),
    quiet = TRUE
  )

  expect_true(all(show_loci(merged_gt)$"chromosome" == c(1, 1)))
  expect_true(all(show_loci(merged_gt)$"position" == c(5, 65)))
})


test_that("merge by position works correctly", {
  pop_a_renamed_gt <- pop_a_gt
  show_loci(pop_a_renamed_gt)$name <- paste(
    "new_name",
    1:count_loci(pop_a_renamed_gt),
    sep = "_"
  )
  # if we bind by name we should get zero (or an error)
  expect_error(
    rbind(pop_b_gt, pop_a_renamed_gt, quiet = TRUE),
    "there are no loci in common"
  )
  pos_merge <- rbind(
    pop_b_gt,
    pop_a_renamed_gt,
    flip_strand = TRUE,
    use_position = TRUE,
    quiet = TRUE
  )
  expect_true(all.equal(show_genotypes(merged_gen), show_genotypes(pos_merge)))
  # positions are only used for matching, the loci keep the reference names
  expect_equal(show_loci(pos_merge), show_loci(merged_gen))
  expect_false("name_old" %in% names(show_loci(pos_merge)))
  # the report keeps the names of each dataset, and chromosomes are matched
  # by their labels (not by the order of the levels of the factors)
  chr <- show_loci(pop_a_renamed_gt)$chromosome
  show_loci(pop_a_renamed_gt)$chromosome <- factor(as.character(chr),
    levels = rev(levels(chr))
  )
  report <- rbind_dry_run(pop_b_gt, pop_a_renamed_gt,
    flip_strand = TRUE, use_position = TRUE, quiet = TRUE
  )
  expect_identical(report$ref$name, show_loci(pop_b_gt)$name)
  expect_identical(report$target$name, show_loci(pop_a_renamed_gt)$name)
  report_names <- rbind_dry_run(pop_b_gt, pop_a_gt,
    flip_strand = TRUE, quiet = TRUE
  )
  expect_identical(report$ref$new_id, report_names$ref$new_id)
  expect_identical(report$target$new_id, report_names$target$new_id)
})

test_that("original gen_tibble objects remain the same after merge", {
  # reference

  raw_path_pop_b <- system.file("extdata/pop_b.bed", package = "tidypopgen")
  bigsnp_path_b <- bigsnpr::snp_readBed(
    raw_path_pop_b,
    backingfile = tempfile("test_b_")
  )
  pop_b_gt <- gen_tibble(bigsnp_path_b, quiet = TRUE)

  # hash before merge

  md5_before_b_rds <- tools::md5sum(bigsnp_path_b)
  bk_path_b <- sub("\\.rds$", ".bk", bigsnp_path_b)
  md5_before_b_bk <- tools::md5sum(bk_path_b)

  # copy object

  pop_b_gt_copy <- pop_b_gt

  # target

  raw_path_pop_a <- system.file("extdata/pop_a.bed", package = "tidypopgen")
  bigsnp_path_a <- bigsnpr::snp_readBed(
    raw_path_pop_a,
    backingfile = tempfile("test_a_")
  )
  pop_a_gt <- gen_tibble(bigsnp_path_a, quiet = TRUE)

  # hash before merge

  md5_before_a_rds <- tools::md5sum(bigsnp_path_a)
  bk_path_a <- sub("\\.rds$", ".bk", bigsnp_path_a)
  md5_before_a_bk <- tools::md5sum(bk_path_a)

  # copy object

  pop_a_gt_copy <- pop_a_gt

  # merge

  merged_gen <- rbind.gen_tbl(
    pop_b_gt,
    pop_a_gt,
    flip_strand = TRUE,
    quiet = TRUE,
    backingfile = tempfile()
  )

  # check objects

  expect_equal(pop_a_gt_copy, pop_a_gt)
  expect_equal(pop_b_gt_copy, pop_b_gt)

  # check attributes
  expect_equal(attributes(pop_a_gt_copy), attributes(pop_a_gt))
  expect_equal(attributes(pop_b_gt_copy), attributes(pop_b_gt))

  # hash after merge

  md5_after_b_rds <- tools::md5sum(bigsnp_path_b)
  md5_after_a_rds <- tools::md5sum(bigsnp_path_a)

  # hash after merge

  md5_after_b_bk <- tools::md5sum(bk_path_b)
  md5_after_a_bk <- tools::md5sum(bk_path_a)

  expect_equal(md5_before_a_rds, md5_after_a_rds)
  expect_equal(md5_before_b_rds, md5_after_b_rds)

  expect_equal(md5_before_a_bk, md5_after_a_bk)
  expect_equal(md5_before_b_bk, md5_after_b_bk)
})

test_that("rbind keeps ploidy of subset and reordered individuals", {
  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = paste0("chr", c(1, 1, 1, 1, 2, 2)),
    position = as.integer(c(3, 5, 65, 343, 23, 456)),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", "G", "C", "G", "A")
  )
  # two pseudohaploids (all homozygous) followed by two diploids
  ref_gt <- gen_tibble(
    x = rbind(
      c(0, 2, 0, 2, 0, 2),
      c(2, 0, 2, 0, 2, 0),
      c(1, 1, 0, 1, 1, 0),
      c(2, 1, 1, 0, 1, 1)
    ),
    loci = test_loci,
    indiv_meta = data.frame(id = c("p1", "p2", "d1", "d2"), population = "A"),
    backingfile = tempfile(),
    quiet = TRUE
  )
  ref_gt <- gt_pseudohaploid(ref_gt, test_n_loci = 6)
  target_gt <- gen_tibble(
    x = rbind(c(1, 1, 0, 1, 1, 0), c(2, 1, 0, 0, 0, 0)),
    loci = test_loci,
    indiv_meta = data.frame(id = c("x", "y"), population = "B"),
    backingfile = tempfile(),
    quiet = TRUE
  )
  # drop one pseudohaploid and reorder the remaining individuals
  ref_sub <- ref_gt %>%
    filter(id != "p1") %>%
    arrange(id)
  expect_equal(indiv_ploidy(ref_sub), c(2, 2, 1))
  merged_gt <- rbind(
    ref_sub,
    target_gt,
    quiet = TRUE,
    backingfile = tempfile()
  )
  expect_equal(merged_gt$id, c("d1", "d2", "p2", "x", "y"))
  expect_equal(indiv_ploidy(merged_gt), c(2, 2, 1, 2, 2))
  expect_length(
    attr(merged_gt$genotypes, "fbm_ploidy"),
    nrow(attr(merged_gt$genotypes, "fbm"))
  )
  expect_equal(show_ploidy(merged_gt), -2)
  # if no pseudohaploids are left, the merged ploidy is diploid
  merged_dip <- rbind(
    ref_sub %>% filter(id != "p2"),
    target_gt,
    quiet = TRUE,
    backingfile = tempfile()
  )
  expect_equal(indiv_ploidy(merged_dip), c(2, 2, 2, 2))
  expect_equal(show_ploidy(merged_dip), 2)
})

test_that("rbind translates genotypes between different code256", {
  test_loci <- data.frame(
    name = paste0("rs", 1:4),
    chromosome = c(1, 1, 2, 2),
    position = c(3, 5, 23, 456),
    genetic_dist = as.double(rep(0, 4)),
    allele_ref = c("A", "T", "C", "G"),
    allele_alt = c("T", "C", "G", "A")
  )
  # diploids (a, b) and tetraploids (c, d): missing genotypes are byte 5,
  # and byte 3 is a dosage of 3
  mixed_gt <- gen_tibble(
    x = rbind(c(1, 2, NA, 1), c(0, NA, 1, 0), c(4, 4, 0, 2), c(0, 1, 4, 4)),
    loci = test_loci,
    indiv_meta = data.frame(id = c("a", "b", "c", "d"), population = "A"),
    ploidy = c(2, 2, 4, 4),
    backingfile = tempfile(),
    quiet = TRUE
  )
  # diploid data: missing genotypes are byte 3
  dip_genotypes <- rbind(c(NA, 1, 2, 0), c(2, NA, 0, 1))
  dip_gt <- gen_tibble(
    x = dip_genotypes,
    loci = test_loci,
    indiv_meta = data.frame(id = c("x", "y"), population = "B"),
    backingfile = tempfile(),
    quiet = TRUE
  )
  # the missing genotypes of each dataset stay missing (they became dosages
  # of 3 when the diploid data were the target)
  merged_gt <- rbind(mixed_gt[1:2, ], dip_gt,
    quiet = TRUE, backingfile = tempfile()
  )
  expect_equal(
    show_genotypes(merged_gt),
    rbind(c(1, 2, NA, 1), c(0, NA, 1, 0), dip_genotypes),
    ignore_attr = TRUE
  )
  # and the merged data are stored as diploid data, with missing genotypes as
  # byte 3 (the raw bytes; byte 5 decodes as missing with CODE_012, but as an
  # imputed 1 once imputed)
  expect_identical(attr(merged_gt$genotypes, "fbm")$code256, bigsnpr::CODE_012)
  merged_na <- is.na(show_genotypes(merged_gt))
  raw_bytes <- .gt_get_fbm(merged_gt)$copy(code = as.numeric(0:255))[, ]
  expect_true(all(raw_bytes[merged_na] == 3))
  merged_gt <- rbind(dip_gt, mixed_gt[1:2, ],
    quiet = TRUE, backingfile = tempfile()
  )
  expect_equal(
    show_genotypes(merged_gt),
    rbind(dip_genotypes, c(1, 2, NA, 1), c(0, NA, 1, 0)),
    ignore_attr = TRUE
  )
  raw_bytes <- .gt_get_fbm(merged_gt)$copy(code = as.numeric(0:255))[, ]
  expect_true(all(raw_bytes[is.na(show_genotypes(merged_gt))] == 3))
  # also with phased data, which are unphased
  phased_gt <- gen_tibble(
    x = rbind(c(0, 1, 1, NA), c(1, 0, 1, NA), c(NA, 1, 0, 0), c(NA, 1, 0, 1)),
    phased = TRUE,
    loci = test_loci,
    indiv_meta = data.frame(id = c("p", "q"), population = "C"),
    backingfile = tempfile(),
    quiet = TRUE
  )
  utils::capture.output(suppressMessages(
    merged_gt <- rbind(mixed_gt[1:2, ], phased_gt, backingfile = tempfile())
  ))
  expect_equal(
    show_genotypes(merged_gt),
    rbind(c(1, 2, NA, 1), c(0, NA, 1, 0), c(1, 1, 2, NA), c(NA, 2, 0, 1)),
    ignore_attr = TRUE
  )
  raw_bytes <- .gt_get_fbm(merged_gt)$copy(code = as.numeric(0:255))[, ]
  expect_true(all(raw_bytes[is.na(show_genotypes(merged_gt))] == 3))
  # a dosage that the code256 of the merged data can not store is an error
  # (the tetraploids are made to look diploid)
  bad_gt <- mixed_gt
  attr(bad_gt$genotypes, "fbm_ploidy") <- c(2, 2, 2, 2)
  merged_file <- tempfile()
  expect_error(
    rbind(dip_gt, bad_gt[3:4, ], quiet = TRUE, backingfile = merged_file),
    "the target gen_tibble include a value \\(4"
  )
  # (and the incomplete backing file is removed)
  expect_false(file.exists(paste0(merged_file, ".bk")))
})

test_that("rbind keeps only observed genotypes of imputed data", {
  test_loci <- data.frame(
    name = paste0("rs", 1:4),
    chromosome = c(1, 1, 2, 2),
    position = c(3, 5, 23, 456),
    genetic_dist = as.double(rep(0, 4)),
    allele_ref = c("A", "T", "C", "G"),
    allele_alt = c("T", "C", "G", "A")
  )
  imp_genotypes <- rbind(c(NA, 1, 2, 0), c(2, 2, 0, 1), c(2, NA, 0, 1))
  imp_gt <- gen_tibble(
    x = imp_genotypes,
    loci = test_loci,
    indiv_meta = data.frame(id = c("i1", "i2", "i3"), population = "A"),
    backingfile = tempfile(),
    quiet = TRUE
  )
  imp_gt <- gt_impute_simple(imp_gt, method = "mode", n_cores = 1)
  gt_set_imputed(imp_gt, set = TRUE)
  plain_genotypes <- rbind(c(0, 1, NA, 2), c(1, 0, 2, NA))
  plain_gt <- gen_tibble(
    x = plain_genotypes,
    loci = test_loci,
    indiv_meta = data.frame(id = c("p1", "p2"), population = "B"),
    backingfile = tempfile(),
    quiet = TRUE
  )
  # the imputed genotypes of either dataset become missing, and the merged
  # data are stored as plain diploid data (raw bytes 0 to 3)
  for (merged_gt in list(
    rbind(imp_gt, plain_gt, quiet = TRUE, backingfile = tempfile()),
    rbind(plain_gt, imp_gt, quiet = TRUE, backingfile = tempfile())
  )) {
    expect_identical(.gt_get_fbm(merged_gt)$code256, bigsnpr::CODE_012)
    expect_false(gt_has_imputed(merged_gt))
    expected <- rbind(imp_genotypes, plain_genotypes)[
      match(merged_gt$id, c("i1", "i2", "i3", "p1", "p2")),
    ]
    expect_equal(show_genotypes(merged_gt), expected, ignore_attr = TRUE)
    raw_bytes <- .gt_get_fbm(merged_gt)$copy(code = as.numeric(0:255))[, ]
    expect_true(all(raw_bytes %in% 0:3))
    # and they can be imputed again
    expect_no_error(gt_impute_simple(merged_gt, n_cores = 1))
  }
  # also if the imputed values are not used
  gt_set_imputed(imp_gt, set = FALSE)
  merged_gt <- rbind(plain_gt, imp_gt, quiet = TRUE, backingfile = tempfile())
  raw_bytes <- .gt_get_fbm(merged_gt)$copy(code = as.numeric(0:255))[, ]
  expect_true(all(raw_bytes %in% 0:3))
})

test_that("rbind mirrors the dosages of CODE_DOSAGE at swapped loci", {
  ref_loci <- data.frame(
    name = paste0("rs", 1:3),
    chromosome = 1,
    position = c(3, 5, 23),
    genetic_dist = as.double(rep(0, 3)),
    allele_ref = c("A", "T", "C"),
    allele_alt = c("T", "C", "G")
  )
  ref_gt <- gen_tibble(
    x = rbind(c(0, 1, 2), c(1, 1, 0)),
    loci = ref_loci,
    indiv_meta = data.frame(id = c("r1", "r2"), population = "A"),
    backingfile = tempfile(),
    quiet = TRUE
  )
  # the alleles of rs2 are swapped in the target
  target_loci <- ref_loci
  target_loci$allele_ref[2] <- "C"
  target_loci$allele_alt[2] <- "T"
  target_genotypes <- rbind(c(0, 0, 2), c(2, 1, 1))
  target_gt <- gen_tibble(
    x = target_genotypes,
    loci = target_loci,
    indiv_meta = data.frame(id = c("t1", "t2"), population = "B"),
    backingfile = tempfile(),
    quiet = TRUE
  )
  # store the target's dosages with CODE_DOSAGE (dosage d is byte 7 + 100 d)
  target_fbm <- .gt_get_fbm(target_gt)
  target_fbm[] <- as.raw(7 + 100 * target_genotypes)
  target_fbm$code256 <- bigsnpr::CODE_DOSAGE
  expect_equal(show_genotypes(target_gt), target_genotypes, ignore_attr = TRUE)
  merged_gt <- rbind(ref_gt, target_gt, quiet = TRUE, backingfile = tempfile())
  # the dosages of the target at rs2 are mirrored (2 - d)
  expected <- target_genotypes
  expected[, 2] <- 2 - expected[, 2]
  expect_equal(show_genotypes(merged_gt)[3:4, ], expected, ignore_attr = TRUE)
})

test_that("as_is is deprecated and ignored by rbind", {
  expect_warning(
    merged_as_is <- rbind(
      pop_b_gt,
      pop_a_gt,
      as_is = TRUE,
      quiet = TRUE,
      backingfile = tempfile()
    ),
    "'as_is' is deprecated"
  )
  # the loci are harmonised as without as_is
  merged <- rbind(pop_b_gt, pop_a_gt, quiet = TRUE, backingfile = tempfile())
  expect_identical(show_loci(merged_as_is), show_loci(merged))
  expect_identical(show_genotypes(merged_as_is), show_genotypes(merged))
})

test_that("rbind keeps the grouping of the first gen_tibble", {
  # a grouped gen_tibble used to be sent to dplyr's rbind method, and fail
  merged_grouped <- rbind(
    pop_b_gt %>% group_by(population),
    pop_a_gt,
    flip_strand = TRUE,
    quiet = TRUE,
    backingfile = tempfile()
  )
  expect_s3_class(merged_grouped, "grouped_gen_tbl")
  expect_equal(dplyr::group_vars(merged_grouped), "population")
  # the same merge as without groups
  expect_identical(merged_grouped$id, merged_gen$id)
  expect_identical(loci_names(merged_grouped), loci_names(merged_gen))
  expect_identical(
    show_genotypes(merged_grouped),
    show_genotypes(merged_gen)
  )
  # the grouping of the second gen_tibble is ignored (as in bind_rows())
  merged_target_grouped <- rbind(
    pop_b_gt,
    pop_a_gt %>% group_by(population),
    flip_strand = TRUE,
    quiet = TRUE,
    backingfile = tempfile()
  )
  expect_false(inherits(merged_target_grouped, "grouped_df"))
  expect_identical(
    show_genotypes(merged_target_grouped),
    show_genotypes(merged_gen)
  )
})

test_that("rbind fails if gen_tibbles contain same ID", {
  pop_a_gt$id[1] <- "A"
  pop_b_gt$id[1] <- "A"

  expect_error(merged_gen <- rbind.gen_tbl(
    pop_b_gt,
    pop_a_gt,
    flip_strand = TRUE,
    quiet = TRUE,
    backingfile = tempfile()
  ), "at least one individual with the same ID")
})

test_that("Duplicated loci trigger clear errors (position and name)", {
  # Create two datasets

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
    position = c(3, 3, 65, 343, 23, 456),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("C", "T", "C", "T", "C", "G"),
    allele_alt = c("T", "C", NA, "C", "T", "A")
  )
  expect_warning(test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    allow_duplicates = TRUE,
    quiet = TRUE
  ), "You have allowed duplicated loci")

  test_indiv_meta2 <- data.frame(
    id = c("A", "B", "C"),
    population = c("pop1", "pop1", "pop2")
  )
  test_genotypes2 <- rbind(
    c(1, 1, 0, 1, 1, 2),
    c(2, 1, 0, NA, 0, NA),
    c(2, 2, 0, 0, 1, NA)
  )
  test_loci2 <- data.frame(
    name = paste0("rs", 7:12),
    chromosome = c(1, 1, 1, 1, 2, 2),
    position = c(3, 5, 65, 343, 23, 456),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("C", "T", "C", "T", "C", "G"),
    allele_alt = c("T", "C", NA, "C", "T", "A")
  )
  test_gt2 <- gen_tibble(
    x = test_genotypes2,
    loci = test_loci2,
    indiv_meta = test_indiv_meta2,
    quiet = TRUE
  )

  # When position is duplicated, we get an error
  expect_error(rbind_dry_run(test_gt, test_gt2,
    use_position = TRUE, # nolint
    flip_strand = TRUE, quiet = TRUE
  ), "The reference gen_tibble contains duplicated loci")
  expect_error(rbind(test_gt, test_gt2,
    use_position = TRUE, # nolint
    flip_strand = TRUE,
    quiet = TRUE,
    backingfile = tempfile()
  ), "The reference gen_tibble contains duplicated loci")

  # When target position is duplicated, we get an error
  expect_error(rbind_dry_run(test_gt2, test_gt,
    use_position = TRUE, # nolint
    flip_strand = TRUE, quiet = TRUE
  ), "The target gen_tibble contains duplicated loci")

  expect_error(rbind(test_gt2, test_gt,
    use_position = TRUE, # nolint
    flip_strand = TRUE,
    quiet = TRUE,
    backingfile = tempfile()
  ), "The target gen_tibble contains duplicated loci")

  # test duplicated name

  test_loci <- data.frame(
    name = paste0("rs", c(1, 1:5)),
    chromosome = c(1, 1, 1, 1, 2, 2),
    position = c(3, 5, 65, 343, 23, 456),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("C", "T", "C", "T", "C", "G"),
    allele_alt = c("T", "C", NA, "C", "T", "A")
  )
  expect_warning(test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    allow_duplicates = TRUE,
    quiet = TRUE
  ), "You have allowed duplicated loci")

  test_loci2 <- data.frame(
    name = paste0("rs", c(1:6)),
    chromosome = c(1, 1, 1, 1, 2, 2),
    position = c(3, 5, 65, 343, 23, 456),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("C", "T", "C", "T", "C", "G"),
    allele_alt = c("T", "C", NA, "C", "T", "A")
  )
  test_gt2 <- gen_tibble(
    x = test_genotypes2,
    loci = test_loci2,
    indiv_meta = test_indiv_meta2,
    quiet = TRUE
  )

  # When reference name is duplicated, we get an error
  expect_error(rbind_dry_run(test_gt, test_gt2,
    use_position = FALSE, # nolint
    flip_strand = TRUE, quiet = TRUE
  ), "The reference gen_tibble contains duplicated loci")
  expect_error(
    rbind(test_gt, test_gt2,
      use_position = FALSE,
      flip_strand = TRUE, quiet = TRUE, backingfile = tempfile()
    ),
    "The reference gen_tibble contains duplicated loci"
  )
  # When target name is duplicated, we get an error
  expect_error(rbind_dry_run(test_gt2, test_gt,
    use_position = FALSE, # nolint
    flip_strand = TRUE, quiet = TRUE
  ), "The target gen_tibble contains duplicated loci")
  expect_error(
    rbind(test_gt2, test_gt,
      use_position = FALSE,
      flip_strand = TRUE, quiet = TRUE, backingfile = tempfile()
    ),
    "The target gen_tibble contains duplicated loci"
  )
})

test_that("gt_copy_fbm() refuses NA in swap", {
  from_fbm <- attr(pop_a_gt$genotypes, "fbm")
  to_fbm <- bigstatsr::FBM.code256(
    nrow = 2, ncol = 2, code = from_fbm$code256,
    backingfile = tempfile(), init = NULL, create_bk = TRUE
  )
  copy_fbm <- function(swap) {
    gt_copy_fbm(from_fbm, to_fbm,
      rowInd = 1:2, colInd = 1:2, col_offset = 0L, row_offset = 0L,
      swap = swap, swap_lut = 0:255, copy_lut = 0:255
    )
  }
  expect_silent(copy_fbm(c(FALSE, TRUE)))
  # NA is neither a swap nor a copy (it used to be taken as FALSE)
  expect_error(copy_fbm(c(FALSE, NA)), "should not contain NA")
})
