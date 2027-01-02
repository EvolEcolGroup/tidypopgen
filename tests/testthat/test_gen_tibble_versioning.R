# limit number of threads for tests
data.table::setDTthreads(2)
if (rlang::is_installed("RhpcBLASctl")) {
  RhpcBLASctl::blas_set_num_threads(2)
  RhpcBLASctl::omp_set_num_threads(2)
}

test_that("versioning updates correctly through gt_order_loci", {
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
    quiet = TRUE,
    backingfile = tempfile()
  )

  # get the gt filenames
  files <- gt_get_file_names(test_gt)

  # do the files exist?
  expect_true(file.exists(files[1]))
  expect_true(file.exists(files[2]))

  # remove extension
  file <- gsub(".bk", "", files[2], fixed = TRUE)

  # does the directory still exist?
  tempfile_dir <- dirname(file)
  expect_true(dir.exists(tempfile_dir))

  # create gt using the same backingfile name
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE,
    backingfile = file
  )

  # get new file names
  new_files <- gt_get_file_names(test_gt)

  # mess with the loci table
  test_gt <- test_gt %>% select_loci(c(2, 4, 5, 1, 6))
  test_gt <- gt_order_loci(test_gt, use_current_table = FALSE, quiet = TRUE)
  gt_save(test_gt, quiet = TRUE)

  # check file names
  expect_equal(gt_get_file_names(test_gt)[1], paste0(file, "_v3.rds"))
  expect_equal(gt_get_file_names(test_gt)[2], paste0(file, "_v3.bk"))
})


test_that("versioning if .bk already exists", {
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
    quiet = TRUE,
    backingfile = tempfile()
  )

  # get the gt filenames
  files <- gt_get_file_names(test_gt)

  # do the files exist?
  expect_true(file.exists(files[1]))
  expect_true(file.exists(files[2]))

  # remove the .rds
  expect_true(file.remove(files[1]))

  # remove extension
  file <- gsub(".bk", "", files[2], fixed = TRUE)

  # does the directory still exist?
  tempfile_dir <- dirname(file)
  expect_true(dir.exists(tempfile_dir))

  # create gt using the same backingfile name
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE,
    backingfile = file
  )

  # get new file names
  new_files <- gt_get_file_names(test_gt)

  # new_files has the same name as original file, plus a version extension
  expect_equal(new_files[2], paste0(file, "_v2.bk"))

  # repeating the process creates another version
  expect_true(file.remove(new_files[1]))
  expect_false(file.exists(new_files[1]))
  expect_true(file.exists(new_files[2]))

  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE,
    backingfile = file
  )

  new_version_files <- gt_get_file_names(test_gt)

  expect_equal(new_version_files[2], paste0(file, "_v3.bk"))
})

test_that("only file type extensions are removed from backing file names", {
  test_dir <- tempfile("bk_names_")
  dir.create(test_dir)
  bed_path <- system.file("extdata/pop_a.bed", package = "tidypopgen")
  # dots in a user supplied backingfile are kept
  gt_filtered <- gen_tibble(bed_path,
    backingfile = file.path(test_dir, "pop_a.filtered"), quiet = TRUE
  )
  gt_raw <- gen_tibble(bed_path,
    backingfile = file.path(test_dir, "pop_a.raw"), quiet = TRUE
  )
  expect_equal(
    basename(gt_get_file_names(gt_filtered)),
    c("pop_a.filtered.rds", "pop_a.filtered.bk")
  )
  expect_equal(
    basename(gt_get_file_names(gt_raw)),
    c("pop_a.raw.rds", "pop_a.raw.bk")
  )
  # but .bk and .rds extensions are removed
  gt_bk <- gen_tibble(bed_path,
    backingfile = file.path(test_dir, "pop_a_bk.bk"), quiet = TRUE
  )
  expect_equal(basename(gt_get_file_names(gt_bk))[2], "pop_a_bk.bk")
  # the backing files of x.vcf.gz are x.bk and x.rds
  vcf_gz_path <- file.path(test_dir, "pop_a_gz.vcf.gz")
  gz_con <- gzfile(vcf_gz_path, "w")
  writeLines(
    readLines(system.file("extdata/pop_a.vcf", package = "tidypopgen")),
    gz_con
  )
  close(gz_con)
  gt_vcf <- gen_tibble(vcf_gz_path, quiet = TRUE)
  expect_equal(
    basename(gt_get_file_names(gt_vcf)),
    c("pop_a_gz.rds", "pop_a_gz.bk")
  )
  expect_true(file.exists(file.path(test_dir, "pop_a_gz.gt")))
})

test_that("names with special characters are versioned", {
  for (name in c("pop(1)", "a+b", "x[1]", "a.b", "a{2}", "p$^")) {
    out_dir <- withr::local_tempdir()
    file <- file.path(out_dir, name)
    versions <- character(0)
    for (i in 1:4) {
      new_file <- suppressMessages(change_duplicated_file_name(file))
      file.create(paste0(new_file, c(".bk", ".rds")))
      versions <- c(versions, basename(new_file))
    }
    expect_identical(versions, paste0(name, c("", "_v2", "_v3", "_v4")))
  }
})
