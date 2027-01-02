# create file
test_indiv_meta <- data.frame(
  id = c("a", "b", "c"),
  population = c("pop1", "pop1", "pop2")
)
test_genotypes <- rbind(
  c(1, 1, 0, 1, 1, 0),
  c(2, 1, 0, 0, 0, 0),
  c(2, 2, 0, 0, 1, 1)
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

test_that("gt files are gzip compressed and load back identical", {
  gt_file <- paste0(tempfile(), ".gt")
  gt_save(test_gt, file_name = gt_file, quiet = TRUE)
  # gzip files start with the bytes 1f 8b
  expect_identical(
    readBin(gt_file, what = "raw", n = 2),
    as.raw(c(0x1f, 0x8b))
  )
  # (the FBM is a reference class object, so we compare its content)
  loaded_gt <- gt_load(gt_file)
  expect_identical(loaded_gt$id, test_gt$id)
  expect_identical(show_loci(loaded_gt), show_loci(test_gt))
  expect_identical(show_genotypes(loaded_gt), show_genotypes(test_gt))
  # gen_tibble() saves its .gt file in the same way
  vcf_gt <- gen_tibble(
    system.file("extdata/pop_a.vcf", package = "tidypopgen"),
    backingfile = tempfile(),
    quiet = TRUE
  )
  vcf_gt_file <- gt_get_file_names(vcf_gt)[2]
  vcf_gt_file <- bigstatsr::sub_bk(vcf_gt_file, ".gt")
  expect_identical(
    readBin(vcf_gt_file, what = "raw", n = 2),
    as.raw(c(0x1f, 0x8b))
  )
  expect_identical(show_loci(gt_load(vcf_gt_file)), show_loci(vcf_gt))
})

# this also tests show_genotypes and show_loci
test_that("save and load gt", {
  expect_true(inherits(test_gt, "gen_tbl"))
  # now save the tibble
  all_file_names <- gt_save(test_gt, quiet = TRUE)
  # check that the new file exists
  expect_true(file.exists(all_file_names[1]))
  new_test_gt <- gt_load(all_file_names[1])

  # check that we preserved the genotypes
  expect_true(all(show_genotypes(new_test_gt$genotypes) == test_genotypes))
  # check that we preserved the loci
  expect_identical(
    show_loci(new_test_gt$genotypes) %>%
      select(-big_index, -chromosome),
    loci_alleles_as_factors(as_tibble(test_loci[, c(
      "name",
      "position",
      "genetic_dist",
      "allele_ref",
      "allele_alt"
    )]))
  ) # nolint
  expect_identical(
    show_loci(test_gt$genotypes) %>%
      select(c(-big_index, -chromosome)),
    loci_alleles_as_factors(as_tibble(test_loci[, c(
      "name",
      "position",
      "genetic_dist",
      "allele_ref",
      "allele_alt"
    )]))
  ) # nolint

  # now remove the tibble
  rm(new_test_gt)
  # now move the backing files
  new_dir <- file.path(dirname(all_file_names[1]), "test")
  dir.create(new_dir)
  expect_true(file.copy(
    from = all_file_names[2],
    to = file.path(new_dir, basename(all_file_names[2]))
  ))
  expect_true(file.copy(
    from = all_file_names[3],
    to = file.path(new_dir, basename(all_file_names[3]))
  ))
  expect_true(file.remove(all_file_names[2]))

  # expect_true(file.remove(all_file_names[3])) #nolint
  # TODO the above test fails on Windows,
  # needs a fix after response to bigstatsr issue

  # loading should fail
  expect_error(
    new_test_gt2 <- gt_load(all_file_names[1]),
    ".rds does not exist"
  )

  # remove .rds extension from all_file_names[2]
  rds <- gsub(".rds$", "", all_file_names[2])

  # loading should fail
  expect_error(
    new_test_gt2 <- gt_load(all_file_names[1],
      reattach_to = rds
    ),
    ".rds does not exist"
  )

  # this should now work:
  new_test_gt2 <-
    gt_load(
      all_file_names[1],
      reattach_to = file.path(new_dir, basename(all_file_names[2]))
    )
  # verify that we have all the info
  # check that we preserved the genotypes
  expect_true(all(show_genotypes(new_test_gt2$genotypes) == test_genotypes))
  # check that we preserved the loci
  expect_identical(
    show_loci(new_test_gt2$genotypes) %>%
      select(-big_index, -chromosome),
    loci_alleles_as_factors(as_tibble(test_loci[, c(
      "name",
      "position",
      "genetic_dist",
      "allele_ref",
      "allele_alt"
    )]))
  ) # nolint
  expect_identical(
    show_loci(test_gt$genotypes) %>% select(-big_index, -chromosome),
    loci_alleles_as_factors(as_tibble(test_loci[, c(
      "name",
      "position",
      "genetic_dist",
      "allele_ref",
      "allele_alt"
    )]))
  ) # nolint
})

test_that("error if saving a non gen_tibble object", {
  expect_error(
    gt_save(
      indiv_meta,
      "x should be a gen_tibble"
    )
  )
})

test_that("old bigsnp gen_tibbles can be loaded", {
  # copy the old gen_tibble to a temp location  #nolint start
  temp_dir <- tempdir()
  file.copy(system.file("extdata/bigsnp_obj_gt/old_gen_tibble.gt",
    package = "tidypopgen"
  ), to = file.path(temp_dir, "old_gen_tibble.gt"))
  file.copy(system.file("extdata/bigsnp_obj_gt/old_gen_tibble.bk",
    package = "tidypopgen"
  ), to = file.path(temp_dir, "old_gen_tibble.bk"))
  file.copy(system.file("extdata/bigsnp_obj_gt/old_gen_tibble.rds",
    package = "tidypopgen"
  ), to = file.path(temp_dir, "old_gen_tibble.rds"))

  gt_path <- paste0(temp_dir, "/old_gen_tibble.gt")
  rds_path <- paste0(temp_dir, "/old_gen_tibble.rds")
  bk_path <- paste0(temp_dir, "/old_gen_tibble.bk")

  # The test works without editing attributes, but it updates the .rds in
  # extdata each time

  # To fix, we want to update attributes

  # load gt using readRDS
  gt <- readRDS(gt_path)

  # change paths in gt attributes
  attributes(gt$genotypes)$bigsnp_file <- rds_path
  attributes(gt$genotypes)$bigsnp <- bigsnpr::snp_attach(rds_path)


  # save
  new_rds <- saveRDS(gt, gt_path)

  # reload with gt_load
  expect_message(
    test_gt <-
      gt_load(gt_path), "your gen_tibble was in an old format"
  )
  example_gt <- load_example_gt("gen_tbl")
  expect_true(all.equal(test_gt, example_gt, check.attributes = FALSE))
  # the character alleles of the old gen_tibble are now factors
  expect_type(show_loci(readRDS(gt_path))$allele_ref, "character")
  expect_identical(
    show_loci(test_gt)[c("allele_ref", "allele_alt")],
    show_loci(example_gt)[c("allele_ref", "allele_alt")]
  )
  # check we have fbm_ploidy
  expect_equal(indiv_ploidy(example_gt), indiv_ploidy(test_gt))
  expect_true(length(indiv_ploidy(test_gt)) == nrow(test_gt))
  expect_true(length(attr(test_gt$genotypes, "fbm_ploidy")) == nrow(test_gt))
  # check it works for basic calculations
  global_stats <- test_gt %>% pop_global_stats()
  global_stats_example <- example_gt %>% pop_global_stats()
  expect_true(all.equal(global_stats,
    global_stats_example,
    check.attributes = FALSE
  )) # nolint end
})

test_that("old bigsnp gen_tibbles keep the ploidy of all FBM individuals", {
  # copy the old gen_tibble to a new temp directory, and point it to the copy
  copy_old_gt <- function() {
    temp_dir <- tempfile("old_gt_")
    dir.create(temp_dir)
    for (ext in c(".gt", ".bk", ".rds")) {
      file.copy(
        system.file(paste0("extdata/bigsnp_obj_gt/old_gen_tibble", ext),
          package = "tidypopgen"
        ),
        file.path(temp_dir, paste0("old_gen_tibble", ext))
      )
    }
    rds_path <- file.path(temp_dir, "old_gen_tibble.rds")
    gt <- readRDS(file.path(temp_dir, "old_gen_tibble.gt"))
    attr(gt$genotypes, "bigsnp_file") <- rds_path
    attr(gt$genotypes, "bigsnp") <- bigsnpr::snp_attach(rds_path)
    list(gt = gt, gt_path = file.path(temp_dir, "old_gen_tibble.gt"))
  }

  # a diploid gen_tibble with only some of the individuals of the FBM
  old <- copy_old_gt()
  saveRDS(old$gt[5:7, ], old$gt_path)
  expect_message(test_gt <- gt_load(old$gt_path), "old format")
  expect_equal(attr(test_gt$genotypes, "fbm_ploidy"), rep(2, 7))
  expect_equal(indiv_ploidy(test_gt), rep(2, 3))

  # a pseudohaploid gen_tibble
  old <- copy_old_gt()
  attr(old$gt$genotypes, "ploidy") <- -2
  attr(old$gt$genotypes, "bigsnp")$fam$ploidy <- c(2, 1, 2, 1, 2, 1, 2)
  saveRDS(old$gt[c(2, 3), ], old$gt_path)
  expect_message(test_gt <- gt_load(old$gt_path), "old format")
  expect_equal(
    attr(test_gt$genotypes, "fbm_ploidy"),
    c(2, 1, 2, 1, 2, 1, 2)
  )
  expect_equal(indiv_ploidy(test_gt), c(1, 2))
})

test_that("bigSNP and gt files with fractional dosages are refused", {
  # the genotypes of BGEN files, and imputation by mean dosages
  genotypes <- bigstatsr::FBM.code256(3, 2,
    code = bigsnpr::CODE_DOSAGE, init = as.raw(c(7, 52, 107, 207, 1, 3)),
    backingfile = tempfile()
  )
  big_snp <- structure(list(
    genotypes = genotypes,
    fam = data.frame(
      family.ID = "p1", sample.ID = paste0("i", 1:3), paternal.ID = 0,
      maternal.ID = 0, sex = 0, affection = 0
    ),
    map = data.frame(
      chromosome = 1, marker.ID = c("rs1", "rs2"), genetic.dist = 0,
      physical.pos = 1:2, allele1 = "A", allele2 = "G"
    )
  ), class = "bigSNP")
  rds <- bigstatsr::sub_bk(genotypes$backingfile, ".rds")
  saveRDS(big_snp, rds)
  new_file <- tempfile()
  expect_error(
    gen_tibble(rds, backingfile = new_file, quiet = TRUE),
    "fractional dosages.*genotype calls"
  )
  # before its backing file is copied
  expect_length(
    list.files(dirname(new_file), pattern = basename(new_file)), 0
  )
  # a gen_tibble saved with such a code
  test_gt <- load_example_gt("gen_tbl")
  attr(test_gt$genotypes, "fbm")$code256 <- bigsnpr::CODE_DOSAGE
  fbm_file <- gt_get_file_names(test_gt)[1]
  saveRDS(attr(test_gt$genotypes, "fbm"), fbm_file)
  attr(test_gt$genotypes, "fbm_md5sum") <- tools::md5sum(fbm_file)
  gt_file <- tempfile(fileext = ".gt")
  saveRDS(test_gt, gt_file)
  expect_error(gt_load(gt_file), "fractional dosages.*genotype calls")
})

test_that("gt_load works out again whether all loci are autosomal", {
  vcf <- write_merge_vcf(c("i1", "i2"), data.frame(
    chrom = c("1", "2", "X"), pos = 1:3 * 10, id = paste0("s", 1:3),
    ref = "A", alt = "G"
  ), rbind(c("0/1", "0/0"), c("1/1", "0/1"), c("0/1", "0/0")))
  gt <- gen_tibble(vcf,
    backingfile = tempfile(), chromosomes_as_int = TRUE, quiet = TRUE
  )
  autosomal <- suppressMessages(.gt_autosomes_only(gt))
  expect_true(attr(autosomal$genotypes, "autosomes_only"))
  gt_file <- gt_save(autosomal, tempfile(fileext = ".gt"), quiet = TRUE)[1]
  # it is not saved in the file
  expect_null(attr(readRDS(gt_file)$genotypes, "autosomes_only"))
  # a file with a wrong value (e.g. saved by another version, with the names
  # of the chromosomes edited since) does not matter
  attr(gt$genotypes, "autosomes_only") <- TRUE
  saveRDS(gt, gt_file)
  expect_identical(count_loci(suppressMessages(
    .gt_autosomes_only(gt_load(gt_file))
  )), 2L)
})

test_that("old gen_tibbles can be loaded from files that were moved", {
  new_dir <- withr::local_tempdir()
  for (ext in c(".gt", ".bk", ".rds")) {
    file.copy(
      system.file(paste0("extdata/bigsnp_obj_gt/old_gen_tibble", ext),
        package = "tidypopgen"
      ),
      file.path(new_dir, paste0("moved", ext))
    )
  }
  expect_message(
    gt <- gt_load(file.path(new_dir, "moved.gt"),
      reattach_to = file.path(new_dir, "moved.rds")
    ),
    "old RDS was overwritten"
  )
  expect_identical(
    normalizePath(gt_get_file_names(gt)),
    normalizePath(file.path(new_dir, c("moved.rds", "moved.bk")))
  )
  expect_equal(
    show_genotypes(gt), show_genotypes(load_example_gt("gen_tbl")),
    ignore_attr = TRUE
  )
  # and saved and loaded again, now in the new format
  gt_save(gt, file.path(new_dir, "again.gt"), quiet = TRUE)
  expect_no_message(again <- gt_load(file.path(new_dir, "again.gt")))
  expect_identical(show_genotypes(again), show_genotypes(gt))
})
