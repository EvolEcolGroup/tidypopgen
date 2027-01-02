# delete the backing files of this file when it ends (see helper_cleanup.R)
local_tempdir_cleanup()

# create file
test_indiv_meta <- data.frame(
  id = c("a", "b", "c"),
  population = c("pop1", "pop1", "pop2")
)
test_genotypes <- rbind(
  c(1, 1, 0, 1, 1, 0),
  c(2, 1, 0, 0, 0, 0),
  c(2, 2, 0, 0, NA, 1)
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


# this also tests show_genotypes and show_loci
test_that("write a bed file", {
  # group
  test_gt <- test_gt %>% group_by(population)
  bed_path <- gt_as_plink(test_gt, file = paste0(tempfile(), ".bed"))
  # now read the file back in
  test_gt2 <- gen_tibble(bed_path, quiet = TRUE)
  ## continue here

  # because of the different backing file info
  # we cannot use identical on the whole object
  expect_true(identical(show_genotypes(test_gt), show_genotypes(test_gt2)))
  test_gt <- test_gt %>% ungroup()
  expect_true(identical(
    test_gt %>% select(-genotypes),
    test_gt2 %>% select(-genotypes)
  ))

  # check gt_as_plink converts the NA missing allele to 0
  expect_true(is.na(show_loci(test_gt2)$allele_alt[3]))

  # now write it as a ped
  ped_path <- gt_as_plink(
    test_gt,
    file = paste0(tempfile(), ".ped"),
    type = "ped"
  )
  test_gt3 <- gen_tibble(ped_path, quiet = TRUE)
  # the gen tibble from the bed and ped should contain the same information
  expect_true(all.equal(
    show_loci(test_gt3),
    show_loci(test_gt2),
    check.attributes = FALSE
  ))
  expect_true(all.equal(show_genotypes(test_gt3), show_genotypes(test_gt2)))

  # write it as raw
  raw_path <- gt_as_plink(test_gt, file = tempfile(), type = "raw")
  raw_file_test <- read.table(raw_path, header = TRUE)
  mat <- as.matrix(raw_file_test[, 7:ncol(raw_file_test)])
  mat <- unname(mat)
  expect_true(all.equal(mat, show_genotypes(test_gt)))
})

test_that("the text writers check their arguments", {
  fbm <- .gt_get_fbm(test_gt)
  out_file <- tempfile()
  # one line per individual: n_cat must be positive, lut a whole number of
  # sets of n_cat strings, and the rows and columns within the FBM
  write_by_indiv <- function(rows = 1:3, cols = 1:6, lut = c("0", "1", "2"),
                             n_cat = 3L) {
    gt_write_text_by_indiv(fbm,
      rowInd = rows, colInd = cols,
      byte_cat = c(0L, 1L, 2L, rep(2L, 253)), lut = lut, n_cat = n_cat,
      locus_lut = integer(0), prefix = rep("x", length(rows)), sep = " ",
      file = out_file
    )
  }
  write_by_indiv()
  expect_identical(readLines(out_file)[2], "x 2 1 0 0 0 0")
  expect_error(write_by_indiv(n_cat = 0L), "'n_cat' should be a positive")
  expect_error(write_by_indiv(lut = c("0", "1")), "n_cat elements for each")
  expect_error(write_by_indiv(rows = c(1L, 4L)), "'rowInd' is out of the")
  expect_error(write_by_indiv(rows = c(1L, NA)), "'rowInd' is out of the")
  expect_error(write_by_indiv(cols = c(1L, 7L)), "'colInd' is out of the")
  # one line per locus: the rows and columns within the FBM
  write_by_locus <- function(rows = 1:3, cols = 1:6) {
    gt_write_text_by_locus(fbm,
      rowInd = rows, colInd = cols, lut = as.character(0:255),
      prefix = character(0), sep = "", file = out_file
    )
  }
  expect_error(write_by_locus(rows = 0:2), "'rowInd' is out of the")
  expect_error(write_by_locus(cols = c(1L, 7L)), "'colInd' is out of the")
})

test_that("test for overwriting files", {
  temp <- tempfile()

  # write a bed
  bed_path <- gt_as_plink(test_gt, file = paste0(temp, ".bed"))

  # files exist
  expect_true(file.exists(paste0(temp, ".bed")))
  expect_true(file.exists(paste0(temp, ".bim")))
  expect_true(file.exists(paste0(temp, ".fam")))

  # now write it as a ped
  ped_path <- gt_as_plink(test_gt, file = paste0(temp, ".ped"), type = "ped")

  # files exist
  expect_true(file.exists(paste0(temp, ".bed")))
  expect_true(file.exists(paste0(temp, ".bim")))
  expect_true(file.exists(paste0(temp, ".fam")))
  expect_true(file.exists(paste0(temp, ".ped")))
  expect_true(file.exists(paste0(temp, ".map")))

  # if .ped is created first

  temp2 <- tempfile()

  # write a ped
  ped_path <- gt_as_plink(test_gt, file = paste0(temp2, ".ped"), type = "ped")
  # files exist
  expect_true(file.exists(paste0(temp, ".ped")))
  expect_true(file.exists(paste0(temp, ".map")))

  # then write is as a bed
  bed_path <- gt_as_plink(test_gt, file = paste0(temp2, ".bed"))
  # files exist
  expect_true(file.exists(paste0(temp2, ".ped")))
  expect_true(file.exists(paste0(temp2, ".map")))
  expect_true(file.exists(paste0(temp2, ".bed")))
  expect_true(file.exists(paste0(temp2, ".bim")))
  expect_true(file.exists(paste0(temp2, ".fam")))
})

test_that("gt_as_plink uses loci and indiv information from the gen_tibble", {
  test_gt$population <- c("population1", "population1", "population2")
  test_gt$id <- c("indiv1", "indiv2", "indiv3")

  loci <- show_loci(test_gt)
  loci$name <- paste0("rs_id", 1:6)
  show_loci(test_gt) <- loci

  # save using gt_as_plink
  bed_path <- gt_as_plink(test_gt, file = paste0(tempfile(), ".bed"))

  # read the bed file
  test_gt2 <- gen_tibble(bed_path, quiet = TRUE)

  expect_equal(show_loci(test_gt), show_loci(test_gt2))
  expect_equal(test_gt$id, test_gt2$id)

  # now check the same with a grouped gen_tibble
  test_gt_grouped <- test_gt %>% group_by(population)

  # write the bed
  bed_path2 <- gt_as_plink(test_gt_grouped, file = paste0(tempfile(), ".bed"))

  # read the bed
  test_gt3 <- gen_tibble(bed_path2, quiet = TRUE)

  expect_equal(show_loci(test_gt), show_loci(test_gt3))
  expect_equal(test_gt$id, test_gt3$id)
  expect_equal(test_gt$population, test_gt3$population)
})

if (rlang::is_installed("vcfR")) {
  test_that("family.ID equals sample.ID from vcf", {
    # If the gen_tibble has been read in from vcf format,
    # family.ID in the resulting plink files will be the same as sample.ID.

    ####  With vcfr parser
    vcf_path <- system.file("extdata/pop_b.vcf", package = "tidypopgen")
    pop_b_vcf_gt <- gen_tibble(
      vcf_path,
      quiet = TRUE,
      backingfile = tempfile(),
      parser = "vcfR"
    )
    # write vcf_path using gt_as_plink
    pop_b_bed <- gt_as_plink(pop_b_vcf_gt, tempfile())
    # substitute ".bed" for ".fam"
    fam_path <- gsub(".bed", ".fam", pop_b_bed, fixed = TRUE)
    # read in the .fam file
    fam <- read.table(fam_path, header = FALSE, stringsAsFactors = FALSE)
    # check that family.ID is the same as sample.ID
    expect_true(all(fam$V1 == pop_b_vcf_gt$id))
    expect_true(all(fam$V1 == fam$V2))

    ####  With cpp parser
    vcf_path <- system.file("extdata/pop_b.vcf", package = "tidypopgen")
    pop_b_vcf_gt <- gen_tibble(
      vcf_path,
      quiet = TRUE,
      backingfile = tempfile(),
      parser = "cpp"
    )
    # write vcf_path using gt_as_plink
    pop_b_bed <- gt_as_plink(pop_b_vcf_gt, tempfile())
    # substitute ".bed" for ".fam"
    fam_path <- gsub(".bed", ".fam", pop_b_bed, fixed = TRUE)
    # read in the .fam file
    fam <- read.table(fam_path, header = FALSE, stringsAsFactors = FALSE)
    # check that family.ID is the same as sample.ID
    expect_true(all(fam$V1 == pop_b_vcf_gt$id))
    expect_true(all(fam$V1 == fam$V2))
  })
}

test_that("ped and raw use the sample ID as family ID without population", {
  # e.g. a gen_tibble read from a vcf, which has no population column
  test_gt_no_pop <- test_gt %>% select(-population)
  ped_path <- gt_as_plink(
    test_gt_no_pop,
    file = paste0(tempfile(), ".ped"),
    type = "ped"
  )
  ped <- read.table(ped_path, header = FALSE, colClasses = "character")
  expect_equal(ped$V1, test_gt$id)
  expect_equal(ped$V2, test_gt$id)
  raw_path <- gt_as_plink(test_gt_no_pop, file = tempfile(), type = "raw")
  raw <- read.table(raw_path, header = TRUE)
  expect_equal(raw$FID, test_gt$id)
  expect_equal(raw$IID, test_gt$id)
  expect_equal(
    unname(as.matrix(raw[, -(1:6)])),
    show_genotypes(test_gt)
  )
})

test_that("ped and raw write numeric phenotypes", {
  test_gt_pheno <- test_gt %>% mutate(phenotype = c(1.5, 2.3, NA))
  ped_path <- gt_as_plink(
    test_gt_pheno,
    file = paste0(tempfile(), ".ped"),
    type = "ped"
  )
  ped <- read.table(ped_path, header = FALSE, colClasses = "character")
  expect_equal(ped$V6, c("1.5", "2.3", "-9"))
  test_gt_pheno <- test_gt %>% mutate(phenotype = c(1L, 2L, NA))
  raw_path <- gt_as_plink(test_gt_pheno, file = tempfile(), type = "raw")
  raw <- read.table(raw_path, header = TRUE)
  expect_equal(raw$PHENOTYPE, c(1, 2, -9))
})

test_that("ped map file includes the genetic distance", {
  test_gt_cm <- test_gt
  show_loci(test_gt_cm)$genetic_dist <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6)
  ped_path <- gt_as_plink(
    test_gt_cm,
    file = paste0(tempfile(), ".ped"),
    type = "ped"
  )
  map <- read.table(sub("\\.ped$", ".map", ped_path), header = FALSE)
  expect_equal(map$V3, c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6))
  ped_gt <- gen_tibble(ped_path, backingfile = tempfile(), quiet = TRUE)
  expect_equal(
    show_loci(ped_gt)$genetic_dist,
    show_loci(test_gt_cm)$genetic_dist
  )
})

test_that("ped and raw keep parents, sex and phenotype", {
  # write a fam file with parents, sex and phenotype, and read it back
  bed_path <- gt_as_plink(test_gt, file = paste0(tempfile(), ".bed"))
  fam_path <- sub("\\.bed$", ".fam", bed_path)
  fam <- read.table(fam_path, header = FALSE)
  fam$V3 <- c("0", "0", "a")
  fam$V4 <- c("0", "0", "b")
  fam$V5 <- c(1, 2, 1)
  fam$V6 <- c(1, 2, 2)
  write.table(
    fam,
    fam_path,
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  bed_gt <- gen_tibble(bed_path, backingfile = tempfile(), quiet = TRUE)
  expect_equal(bed_gt$paternal_ID, c(NA, NA, "a"))
  expect_equal(bed_gt$maternal_ID, c(NA, NA, "b"))
  ped_path <- gt_as_plink(
    bed_gt,
    file = paste0(tempfile(), ".ped"),
    type = "ped"
  )
  ped <- read.table(ped_path, header = FALSE, colClasses = "character")
  expect_equal(ped$V3, c("0", "0", "a"))
  expect_equal(ped$V4, c("0", "0", "b"))
  expect_equal(ped$V5, c("1", "2", "1"))
  expect_equal(ped$V6, c("1", "2", "2"))
  raw_path <- gt_as_plink(bed_gt, file = tempfile(), type = "raw")
  raw <- read.table(raw_path, header = TRUE, colClasses = "character")
  expect_equal(unname(as.list(raw[, 3:6])), unname(as.list(ped[, 3:6])))
  # the metadata read from a ped file is also written back
  ped_gt <- gen_tibble(ped_path, backingfile = tempfile(), quiet = TRUE)
  ped_path2 <- gt_as_plink(
    ped_gt,
    file = paste0(tempfile(), ".ped"),
    type = "ped"
  )
  ped2 <- read.table(ped_path2, header = FALSE, colClasses = "character")
  expect_equal(ped2[, 1:6], ped[, 1:6])
})

test_that("bed fam file has the same individual information as ped", {
  test_gt_meta <- test_gt %>%
    mutate(
      paternal_ID = c(NA, NA, "a"),
      maternal_ID = c(NA, NA, "b"),
      sex = factor(c("male", "female", "male")),
      phenotype = factor(
        c("control", "case", "case"),
        levels = c("control", "case")
      ),
      region = c("north", "south", "south")
    )
  bed_path <- gt_as_plink(test_gt_meta, file = paste0(tempfile(), ".bed"))
  fam <- read.table(
    sub("\\.bed$", ".fam", bed_path),
    header = FALSE,
    colClasses = "character"
  )
  ped_path <- gt_as_plink(
    test_gt_meta,
    file = paste0(tempfile(), ".ped"),
    type = "ped"
  )
  ped <- read.table(ped_path, header = FALSE, colClasses = "character")
  expect_equal(fam$V1, test_gt$population)
  expect_equal(fam, ped[, 1:6])
  # population and the other metadata survive the round trip
  bed_gt <- gen_tibble(bed_path, backingfile = tempfile(), quiet = TRUE)
  expect_equal(
    bed_gt %>% select(-genotypes),
    test_gt_meta %>% select(-genotypes, -region)
  )
  # a grouping variable is used as family ID by all formats
  test_gt_grouped <- test_gt_meta %>% group_by(region)
  bed_path <- gt_as_plink(test_gt_grouped, file = paste0(tempfile(), ".bed"))
  fam <- read.table(sub("\\.bed$", ".fam", bed_path), header = FALSE)
  expect_equal(fam$V1, test_gt_meta$region)
  ped_path <- gt_as_plink(
    test_gt_grouped,
    file = paste0(tempfile(), ".ped"),
    type = "ped"
  )
  ped <- read.table(ped_path, header = FALSE)
  expect_equal(ped$V1, test_gt_meta$region)
})

# the individual information of a gen_tibble (without the genotypes)
indiv_info <- function(x) {
  x %>%
    dplyr::ungroup() %>%
    select(-"genotypes")
}

# whether two gen_tibbles have the same genotypes, allowing for loci with
# swapped alleles (ped readers take as reference the first allele found)
same_genotypes <- function(x, y) {
  geno_y <- show_genotypes(y)
  swapped <- which(show_loci(x)$allele_ref != show_loci(y)$allele_ref)
  geno_y[, swapped] <- 2 - geno_y[, swapped]
  identical(show_genotypes(x), geno_y)
}

test_that("ped files are read into the same columns as bed files", {
  # write the same individuals as bed and ped files, replacing their fam
  # information (the first six columns of the ped file)
  plink_dir <- tempfile("plink_meta_")
  dir.create(plink_dir)
  bed_path <- gt_as_plink(test_gt, file = file.path(plink_dir, "x.bed"))
  ped_path <- gt_as_plink(
    test_gt,
    file = file.path(plink_dir, "x.ped"),
    type = "ped"
  )
  ped_genotypes <- sub("^(\\S+\\s+){6}", "", readLines(ped_path))
  read_bed_ped <- function(fam) {
    writeLines(fam, file.path(plink_dir, "x.fam"))
    writeLines(paste(fam, ped_genotypes), ped_path)
    list(
      bed = gen_tibble(bed_path, backingfile = tempfile(), quiet = TRUE),
      ped = gen_tibble(ped_path, backingfile = tempfile(), quiet = TRUE)
    )
  }
  # parents, sex and a case/control phenotype, with IDs that look like numbers
  gts <- read_bed_ped(c("f1 001 0 0 1 2", "f1 b 001 0 2 1", "2 c 001 b 0 -9"))
  expect_identical(
    indiv_info(gts$ped),
    tibble::tibble(
      id = c("001", "b", "c"),
      population = c("f1", "f1", "2"),
      paternal_ID = c(NA, "001", "001"),
      maternal_ID = c(NA, NA, "b"),
      sex = factor(c("male", "female", NA), levels = c("female", "male")),
      phenotype = factor(
        c("case", "control", NA),
        levels = c("control", "case")
      )
    )
  )
  expect_identical(indiv_info(gts$ped), indiv_info(gts$bed))
  expect_identical(show_genotypes(gts$ped), show_genotypes(gts$bed))
  # a quantitative phenotype
  gts <- read_bed_ped(c("f1 a 0 0 1 1.5", "f1 b 0 0 2 0", "f2 c 0 0 1 -9"))
  expect_identical(gts$ped$phenotype, c(1.5, 0, NA))
  expect_identical(indiv_info(gts$ped), indiv_info(gts$bed))
  # no information besides the IDs, with the family ID equal to the
  # individual ID (as written for a gen_tibble without population)
  gts <- read_bed_ped(c("a a 0 0 0 -9", "b b 0 0 0 -9", "c c 0 0 0 -9"))
  expect_identical(names(gts$ped), c("id", "genotypes"))
  expect_identical(indiv_info(gts$ped), indiv_info(gts$bed))
})

test_that("individual information survives round trips through PLINK files", {
  # many round trips (~4 s): skipped on CRAN to keep its check short
  skip_on_cran()
  test_gt_meta <- test_gt %>%
    mutate(
      paternal_ID = c(NA, NA, "a"),
      maternal_ID = c(NA, "a", "b"),
      sex = factor(c("male", NA, "female"), levels = c("female", "male")),
      phenotype = factor(
        c("control", "case", NA),
        levels = c("control", "case")
      )
    )
  # the files written for the gen_tibble with all the information are as
  # expected by PLINK (with 0 for missing parents and unknown sex, and -9 for
  # missing phenotypes)
  fam_info <- list(
    c("pop1", "pop1", "pop2"),
    c("a", "b", "c"),
    c("0", "0", "a"),
    c("0", "a", "b"),
    c("1", "0", "2"),
    c("1", "2", "-9")
  )
  bed_path <- gt_as_plink(test_gt_meta, file = paste0(tempfile(), ".bed"))
  fam <- read.table(sub("\\.bed$", ".fam", bed_path), colClasses = "character")
  expect_identical(unname(as.list(fam)), fam_info)
  ped_path <- gt_as_plink(
    test_gt_meta,
    file = paste0(tempfile(), ".ped"),
    type = "ped"
  )
  ped <- read.table(ped_path, colClasses = "character")
  expect_identical(unname(as.list(ped[, 1:6])), fam_info)
  raw_path <- gt_as_plink(test_gt_meta, file = tempfile(), type = "raw")
  raw <- read.table(raw_path, header = TRUE, colClasses = "character")
  expect_identical(
    names(raw)[1:6],
    c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE")
  )
  expect_identical(unname(as.list(raw[, 1:6])), fam_info)

  # write a gen_tibble to bed, ped and raw files, and read the bed and ped
  # files back
  round_trip <- function(x) {
    bed_path <- gt_as_plink(x, file = paste0(tempfile(), ".bed"))
    ped_path <- gt_as_plink(x, file = paste0(tempfile(), ".ped"), type = "ped")
    raw_path <- gt_as_plink(x, file = tempfile(), type = "raw")
    fam <- read.table(
      sub("\\.bed$", ".fam", bed_path),
      colClasses = "character"
    )
    ped <- read.table(ped_path, colClasses = "character")
    raw <- read.table(raw_path, header = TRUE, colClasses = "character")
    # the same individual information is written to all files
    expect_identical(unname(as.list(ped[, 1:6])), unname(as.list(fam)))
    expect_identical(unname(as.list(raw[, 1:6])), unname(as.list(fam)))
    # (missing genotypes are written as NA, and read as NA)
    expect_identical(
      unname(as.matrix(raw[, -(1:6)])),
      matrix(as.character(show_genotypes(x)), nrow = nrow(x))
    )
    list(
      bed = gen_tibble(bed_path, backingfile = tempfile(), quiet = TRUE),
      ped = gen_tibble(ped_path, backingfile = tempfile(), quiet = TRUE)
    )
  }
  inputs <- list(
    test_gt_meta,
    # a quantitative phenotype
    test_gt_meta %>% mutate(phenotype = c(1.5, NA, 0)),
    # no parents, sex or phenotype
    test_gt,
    # no population (written with the individual ID as family ID)
    test_gt_meta %>% select(-population),
    # grouped by population (the family ID)
    test_gt_meta %>% group_by(population)
  )
  for (x in inputs) {
    # from gen_tibbles read from bed and ped files, to bed and ped files
    for (in_gt in round_trip(x)) {
      expect_identical(indiv_info(in_gt), indiv_info(x))
      expect_true(same_genotypes(in_gt, x))
      for (out_gt in round_trip(in_gt)) {
        expect_identical(indiv_info(out_gt), indiv_info(x))
        expect_true(same_genotypes(out_gt, x))
      }
    }
  }
  # grouped by another variable, which becomes the family ID (and thus the
  # population when the files are read back)
  test_gt_region <- test_gt_meta %>%
    mutate(region = c("north", "north", "south")) %>%
    group_by(region)
  for (out_gt in round_trip(test_gt_region)) {
    expect_identical(
      indiv_info(out_gt),
      indiv_info(test_gt_meta) %>% mutate(population = test_gt_region$region)
    )
  }
})

test_that("information of example PLINK files survives round trips", {
  # many round trips (~2 s): skipped on CRAN to keep its check short
  skip_on_cran()
  ext_dir <- system.file("extdata", package = "tidypopgen")
  files <- c(
    file.path(ext_dir, c("pop_a.bed", "pop_b.bed", "pop_a.ped", "pop_b.ped")),
    file.path(ext_dir, "lobster", "lobster.bed"),
    file.path(ext_dir, "related", "families.bed")
  )
  for (file in files) {
    in_gt <- gen_tibble(
      file,
      backingfile = tempfile(),
      valid_alleles = c("A", "T", "C", "G", "1", "2"),
      quiet = TRUE
    )
    for (type in c("bed", "ped")) {
      out_path <- gt_as_plink(
        in_gt,
        file = paste0(tempfile(), ".", type),
        type = type
      )
      out_gt <- gen_tibble(
        out_path,
        backingfile = tempfile(),
        valid_alleles = c("A", "T", "C", "G", "1", "2"),
        quiet = TRUE
      )
      expect_identical(indiv_info(out_gt), indiv_info(in_gt))
      expect_true(same_genotypes(out_gt, in_gt))
    }
    # the raw file has the same individual information as the fam file
    raw_path <- gt_as_plink(in_gt, file = tempfile(), type = "raw")
    raw <- read.table(raw_path, header = TRUE, colClasses = "character")
    fam <- read.table(
      sub("\\.bed$", ".fam", gt_as_plink(in_gt, file = tempfile())),
      colClasses = "character"
    )
    expect_identical(unname(as.list(raw[, 1:6])), unname(as.list(fam)))
  }
})

test_that("handling of duplicated loci", {
  test_indiv_meta <- data.frame(
    id = c("a", "b", "c"),
    population = c("pop1", "pop1", "pop2")
  )
  test_genotypes <- rbind(
    c(1, 1, 0, 1, 1, 0),
    c(2, 1, 0, 0, 0, 0),
    c(2, 2, 0, 0, NA, 1)
  )
  # create a loci table with duplicated positions
  test_loci <- data.frame(
    name = paste0("rs", c(1, 2, 1, 3:5)),
    chromosome = paste0("chr", c(1, 1, 1, 1, 2, 2)),
    position = as.integer(c(5, 7, 65, 343, 23, 456)),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("C", "T", "C", "G", "C", "T"),
    allele_alt = c(NA, "C", NA, "C", "G", "A")
  )
  # an error if we try to load without allow_duplicates
  expect_error(gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  ), paste0(
    "Your data contain duplicated locus names. ",
    "Remove them or set allow_duplicates = TRUE."
  ))
  test_loci <- data.frame(
    name = paste0("rs", c(1, 2, 1, 3:5)),
    chromosome = paste0("chr", c(1, 1, 1, 1, 2, 2)),
    position = as.integer(c(65, 7, 65, 343, 23, 456)),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("C", "T", "C", "G", "C", "T"),
    allele_alt = c(NA, "C", NA, "C", "G", "A")
  )
  expect_error(gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  ), paste0(
    "Your data contain duplicated loci. ",
    "Remove them or set allow_duplicates = TRUE."
  ))

  # gen_tibble works when using allow_duplicates
  warnings <- capture_warnings(test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    allow_duplicates = TRUE,
    quiet = TRUE
  ))

  loci_names_warning <- paste0(
    "You have allowed duplicated loci in your data. ",
    "Your data contain duplicated locus names. ",
    "Use anyDuplicated(loci_names(my_tibble)) to select and remove them."
  )
  loci_position_warning <- paste0(
    "You have allowed duplicated loci in your data. ",
    "Your data contain duplicated loci. ",
    "Use find_duplicated_loci(my_tibble) to select and remove them."
  )

  expect_equal(warnings[1], loci_position_warning)
  expect_equal(warnings[2], loci_names_warning)

  # duplicated positions are registered by is_loci_table_ordered
  expect_false(is_loci_table_ordered(test_gt, ignore_genetic_dist = FALSE))
  expect_error(
    is_loci_table_ordered(
      test_gt,
      ignore_genetic_dist = FALSE,
      error_on_false = TRUE
    ),
    "Your loci are not sorted within chromosomes"
  )
  # we can still write the plink fileset
  file <- gt_as_plink(
    test_gt,
    file = paste0(tempfile(), ".bed"),
    chromosomes_as_int = TRUE
  )
  # and we have to allow_duplicates again when reading back in
  warnings <- capture_warnings(
    test_gt_reload <-
      gen_tibble(file,
        backingfile = tempfile(),
        allow_duplicates = TRUE,
        quiet = TRUE
      )
  )

  expect_equal(warnings[1], loci_position_warning)
  expect_equal(warnings[2], loci_names_warning)

  # create a gt with adjacent duplicated positions
  test_loci <- data.frame(
    name = paste0("rs", c(1, 2, 2, 3:5)),
    chromosome = paste0("chr", c(1, 1, 1, 1, 2, 2)),
    position = as.integer(c(3, 65, 65, 343, 23, 456)),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "C", "C", "G", "C", "T"),
    allele_alt = c("T", NA, NA, "C", "G", "A")
  )
  warnings <- capture_warnings(test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    allow_duplicates = TRUE,
    quiet = TRUE
  ))

  expect_equal(warnings[1], loci_position_warning)
  expect_equal(warnings[2], loci_names_warning)


  # duplicated positions are registered by is_loci_table_ordered
  expect_false(is_loci_table_ordered(test_gt, ignore_genetic_dist = FALSE))
  # we can still write the plink fileset
  file <- gt_as_plink(
    test_gt,
    file = paste0(tempfile(), ".bed"),
    chromosomes_as_int = TRUE
  )
  # and we have to allow_duplicates again when reading back in
  warnings <- capture_warnings(
    test_gt_reload <- gen_tibble(file,
      backingfile = tempfile(),
      allow_duplicates = TRUE, quiet = TRUE
    )
  )

  expect_equal(warnings[1], loci_position_warning)
  expect_equal(warnings[2], loci_names_warning)

  # otherwise error
  expect_error(
    gen_tibble(file,
      backingfile = tempfile(),
      quiet = TRUE
    ), paste0(
      "Your data contain duplicated loci. ",
      "Remove them or set allow_duplicates = TRUE."
    )
  )


  # create a gt with only duplicated names
  test_loci <- data.frame(
    name = paste0("rs", c(1, 2, 2, 3:5)),
    chromosome = paste0("chr", c(1, 1, 1, 1, 2, 2)),
    position = as.integer(c(3, 7, 65, 343, 23, 456)),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "C", "C", "G", "C", "T"),
    allele_alt = c("T", NA, NA, "C", "G", "A")
  )
  capture_warnings(test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    allow_duplicates = TRUE,
    quiet = TRUE
  ))
  file <- gt_as_plink(
    test_gt,
    file = paste0(tempfile(), ".bed"),
    chromosomes_as_int = TRUE
  )
  expect_error(
    gen_tibble(file,
      backingfile = tempfile(),
      quiet = TRUE
    ), paste0(
      "Your data contain duplicated locus names. ",
      "Remove them or set allow_duplicates = TRUE."
    )
  )
})

test_that("gt_as_plink errors on polyploid data", {
  test_indiv_meta <- data.frame(id = letters[1:4], population = rep("popA", 4))
  test_genotypes <- rbind(
    c(1, 4, 0, 2),
    c(4, 4, 0, 0),
    c(0, 2, 0, 4),
    c(2, 0, 4, NA)
  )
  test_loci <- data.frame(
    name = paste0("rs", 1:4),
    chromosome = c(1, 1, 2, 2),
    position = c(3, 5, 23, 456),
    genetic_dist = as.double(rep(0, 4)),
    allele_ref = c("A", "T", "C", "G"),
    allele_alt = c("T", "C", "G", "A")
  )
  tetra_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    ploidy = 4,
    quiet = TRUE
  )
  expect_error(
    gt_as_plink(tetra_gt, file = paste0(tempfile(), ".bed"), type = "bed"),
    "this function only works on diploid or pseudohaploid data"
  )
  expect_error(
    gt_as_plink(tetra_gt, file = paste0(tempfile(), ".ped"), type = "ped"),
    "this function only works on diploid or pseudohaploid data"
  )
  expect_error(
    gt_as_plink(tetra_gt, file = tempfile(), type = "raw"),
    "this function only works on diploid or pseudohaploid data"
  )
})

test_that("gt_as_plink asks to update the code of diploids of mixed data", {
  test_loci <- data.frame(
    name = paste0("rs", 1:4),
    chromosome = c(1, 1, 2, 2),
    position = c(3, 5, 23, 456),
    genetic_dist = as.double(rep(0, 4)),
    allele_ref = c("A", "T", "C", "G"),
    allele_alt = c("T", "C", "G", "A")
  )
  mixed_gt <- gen_tibble(
    x = rbind(c(1, 2, NA, 1), c(0, NA, 1, 0), c(4, 4, 0, 2), c(0, 1, 4, 4)),
    loci = test_loci,
    indiv_meta = data.frame(id = letters[1:4], population = "popA"),
    ploidy = c(2, 2, 4, 4),
    quiet = TRUE,
    backingfile = tempfile()
  )
  # the diploids keep the code256 of the mixed data (0 to 4)
  dip_gt <- mixed_gt[1:2, ]
  expect_error(
    gt_as_plink(dip_gt, file = paste0(tempfile(), ".bed"), type = "bed"),
    "use gt_update_backingfile"
  )
  # the ped and raw writers decode the genotypes through the code256
  ped_file <- gt_as_plink(dip_gt, file = paste0(tempfile(), ".ped"),
    type = "ped"
  )
  raw_file <- gt_as_plink(dip_gt, file = tempfile(), type = "raw")
  # stored as diploid data, they can be written as bed too (and give the same
  # ped and raw files)
  dip_gt <- gt_update_backingfile(dip_gt,
    backingfile = tempfile(), quiet = TRUE
  )
  bed_file <- gt_as_plink(dip_gt, file = paste0(tempfile(), ".bed"))
  bed_gt <- gen_tibble(bed_file, backingfile = tempfile(), quiet = TRUE)
  expect_equal(show_genotypes(bed_gt), show_genotypes(dip_gt))
  ped_file_dip <- gt_as_plink(dip_gt, file = paste0(tempfile(), ".ped"),
    type = "ped"
  )
  expect_identical(readLines(ped_file), readLines(ped_file_dip))
  raw_file_dip <- gt_as_plink(dip_gt, file = tempfile(), type = "raw")
  expect_identical(readLines(raw_file), readLines(raw_file_dip))
})

test_that("gt_as_plink works on pseudohaploid data", {
  test_indiv_meta <- data.frame(
    id = c("d1", "p1", "p2", "d2"),
    population = c("pop1", "pop1", "pop2", "pop2")
  )
  # p1 and p2 are pseudohaploids (only homozygous calls)
  test_genotypes <- rbind(
    c(1, 0, 1, 0, 1, 1),
    c(2, NA, 0, 2, 2, 0),
    c(0, 2, 2, NA, 0, 2),
    c(2, 1, 0, 1, 0, 0)
  )
  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = paste0("chr", c(1, 1, 1, 1, 2, 2)),
    position = as.integer(c(3, 5, 65, 343, 23, 456)),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", "G", "C", "G", "A")
  )
  pseudo_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    backingfile = tempfile(),
    quiet = TRUE
  )
  pseudo_gt <- gt_pseudohaploid(pseudo_gt, test_n_loci = 6)
  expect_true(is_pseudohaploid(pseudo_gt))
  # pseudohaploid dosages are written as regular diploid counts (0/2)
  bed_path <- gt_as_plink(pseudo_gt, file = paste0(tempfile(), ".bed"))
  bed_gt <- gen_tibble(bed_path, backingfile = tempfile(), quiet = TRUE)
  expect_equal(show_genotypes(bed_gt), test_genotypes)
  ped_path <- gt_as_plink(
    pseudo_gt,
    file = paste0(tempfile(), ".ped"),
    type = "ped"
  )
  ped_gt <- gen_tibble(ped_path, backingfile = tempfile(), quiet = TRUE)
  expect_equal(show_genotypes(ped_gt), test_genotypes)
  raw_path <- gt_as_plink(pseudo_gt, file = tempfile(), type = "raw")
  raw_table <- read.table(raw_path, header = TRUE)
  expect_equal(unname(as.matrix(raw_table[, -(1:6)])), test_genotypes)
})

test_that("plink files location when 'file' is NULL", {
  # create file
  test_indiv_meta <- data.frame(
    id = c("a", "b", "c"),
    population = c("pop1", "pop1", "pop2")
  )
  test_genotypes <- rbind(
    c(1, 1, 0, 1, 1, 0),
    c(2, 1, 0, 0, 0, 0),
    c(2, 2, 0, 0, NA, 1)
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

  bed_path <- gt_as_plink(test_gt, type = "bed")

  expected_bed_file <-
    tools::file_path_sans_ext(attr(test_gt$genotypes, "fbm")$backingfile)
  expected_bed_file <- paste0(expected_bed_file, ".bed")

  expect_equal(bed_path, expected_bed_file)
})

test_that("double positions are not written in scientific notation", {
  test_gt_dbl <- test_gt
  show_loci(test_gt_dbl)$position <- c(100000, 200000, 3e6, 999999, 1e5, 1e6)
  ped_path <- gt_as_plink(
    test_gt_dbl,
    file = paste0(tempfile(), ".ped"),
    type = "ped"
  )
  map <- read.table(
    sub("\\.ped$", ".map", ped_path),
    header = FALSE,
    colClasses = "character"
  )
  expect_equal(
    map$V4,
    c("100000", "200000", "3000000", "999999", "100000", "1000000")
  )
  bed_path <- gt_as_plink(test_gt_dbl, file = paste0(tempfile(), ".bed"))
  bim <- read.table(
    sub("\\.bed$", ".bim", bed_path),
    header = FALSE,
    colClasses = "character"
  )
  expect_equal(bim$V4, map$V4)
  # integer positions (written as they are) give the same map file
  test_gt_int <- test_gt
  show_loci(test_gt_int)$position <- as.integer(show_loci(test_gt_dbl)$position)
  int_path <- gt_as_plink(
    test_gt_int,
    file = paste0(tempfile(), ".ped"),
    type = "ped"
  )
  expect_identical(
    readLines(sub("\\.ped$", ".map", int_path)),
    readLines(sub("\\.ped$", ".map", ped_path))
  )
})

test_that("ped and raw write subsets of individuals and loci", {
  # reorder individuals and loci, and use integer loci names
  sub_gt <- test_gt[c(3, 1), ] %>% select_loci(c(6, 3, 5))
  sub_loci <- show_loci(sub_gt)
  sub_loci$name <- c(3L, 2L, 1L)
  show_loci(sub_gt) <- sub_loci
  ped_path <- gt_as_plink(sub_gt, file = paste0(tempfile(), ".ped"), "ped")
  # the second locus has a missing alternate allele (written as 0)
  expect_equal(
    readLines(ped_path),
    c("pop2 c 0 0 0 -9 T A C C 0 0", "pop1 a 0 0 0 -9 T T C C C G")
  )
  raw_path <- gt_as_plink(sub_gt, file = paste0(tempfile(), ".raw"), "raw")
  expect_equal(
    readLines(raw_path),
    c(
      "FID IID PAT MAT SEX PHENOTYPE 3_A(/T) 2_0(/C) 1_G(/C)",
      "pop2 c 0 0 0 -9 1 0 NA",
      "pop1 a 0 0 0 -9 0 0 1"
    )
  )
})

test_that("ped and raw write missing reference alleles as 0", {
  # the first locus has a missing reference allele (all genotypes are
  # homozygous for the alternate allele), the second has no alleles (and no
  # genotypes)
  na_ref_loci <- test_loci[1:2, ]
  na_ref_loci$allele_ref <- c(NA_character_, NA_character_)
  na_ref_loci$allele_alt <- c("T", NA)
  na_ref_gt <- suppressWarnings(gen_tibble(
    x = cbind(c(2, 2, NA), c(NA, NA, NA)),
    loci = na_ref_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  ))
  raw_path <- gt_as_plink(na_ref_gt, file = paste0(tempfile(), ".raw"), "raw")
  expect_equal(
    readLines(raw_path, n = 1),
    "FID IID PAT MAT SEX PHENOTYPE rs1_T(/0) rs2_0(/0)"
  )
  ped_path <- gt_as_plink(na_ref_gt, file = paste0(tempfile(), ".ped"), "ped")
  expect_equal(
    readLines(ped_path),
    c(
      "pop1 a 0 0 0 -9 T T 0 0",
      "pop1 b 0 0 0 -9 T T 0 0",
      "pop2 c 0 0 0 -9 0 0 0 0"
    )
  )
  # the bim file of a bed also uses 0 for both missing alleles
  bed_path <- gt_as_plink(na_ref_gt, file = paste0(tempfile(), ".bed"))
  bim <- utils::read.table(sub("\\.bed$", ".bim", bed_path),
    colClasses = "character"
  )
  expect_equal(bim$V5, c("T", "0"))
  expect_equal(bim$V6, c("0", "0"))
})

test_that("gt_as_plink gives PLINK's integer codes to X, Y, XY and MT", {
  # loci on 1, X, Y and MT (the fixture of indiv_sex_check()), and a few
  # loci of the first chromosome renamed as a scaffold and as XY
  sex_gt <- gen_tibble(
    test_path("testdata", "plink_sexcheck", "sexcheck.bed"),
    backingfile = tempfile(), quiet = TRUE
  )
  loci <- show_loci(sex_gt)
  loci$chromosome <- as.character(loci$chromosome)
  loci$chromosome[1:2] <- c("scaffold_1", "XY")
  show_loci(sex_gt) <- loci
  bim_codes <- function(x) {
    bed_path <- gt_as_plink(x,
      file = paste0(tempfile(), ".bed"),
      chromosomes_as_int = TRUE
    )
    utils::read.table(sub("\\.bed$", ".bim", bed_path))$V1
  }
  # 22 autosomes by default (X is 23, Y 24, XY 25, MT 26; MT used to be
  # coded before X, as names after the largest number)
  codes <- bim_codes(sex_gt)
  expect_identical(
    codes,
    as.integer(c(27, 25, rep(1, 18), rep(23, 200), rep(24, 10), rep(26, 5)))
  )
  # or the number of autosomes declared with chr_set
  codes <- bim_codes(gt_set_chromosome_types(sex_gt, chr_set = 38))
  expect_identical(
    codes[c(1, 2, 3, 21, 221, 231)],
    c(43L, 41L, 1L, 39L, 40L, 42L)
  )
})

test_that("gt_as_plink exports M/F, mixed-case and numeric sex encodings", {
  for (sex_vals in list(
    c("M", "F", NA),
    c("Male", "Female", "U"),
    c(1L, 2L, 0L)
  )) {
    gt_sex <- test_gt |> dplyr::mutate(sex = sex_vals)
    bed_path <- gt_as_plink(gt_sex, file = paste0(tempfile(), ".bed"))
    fam <- utils::read.table(
      sub("\\.bed$", ".fam", bed_path),
      header = FALSE,
      colClasses = "character"
    )
    expect_identical(fam$V5, c("1", "2", "0"))
  }
  # invalid sex raises an error before deleting an existing file
  existing_bed <- gt_as_plink(test_gt, file = paste0(tempfile(), ".bed"))
  gt_bad <- test_gt |> dplyr::mutate(sex = c("M", "X", "F"))
  expect_error(
    gt_as_plink(gt_bad, file = existing_bed, overwrite = TRUE),
    "the 'sex' column should give"
  )
  expect_true(file.exists(existing_bed))
})

test_that("ped files have the loci and chromosomes of bed files", {
  loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = c("2", "X", "1", "MT", "Y", "10"), position = 1:6 * 10,
    genetic_dist = 0, allele_ref = "A", allele_alt = "G"
  )
  genotypes <- rbind(c(0, 1, 2, 0, NA, 1), c(1, 2, 0, 2, 0, 2))
  gt <- gen_tibble(genotypes,
    loci = loci,
    indiv_meta = data.frame(
      id = c("i1", "i2"), population = "p1", sex = c("female", "male")
    ),
    backingfile = tempfile(), quiet = TRUE
  )
  for (as_int in c(TRUE, FALSE)) {
    out <- tempfile()
    gt_as_plink(gt, paste0(out, "_bed"),
      type = "bed", chromosomes_as_int = as_int
    )
    gt_as_plink(gt, paste0(out, "_ped"),
      type = "ped", chromosomes_as_int = as_int
    )
    bim <- read.table(paste0(out, "_bed.bim"), colClasses = "character")
    map <- read.table(paste0(out, "_ped.map"), colClasses = "character")
    expect_identical(map$V1, bim$V1)
    expect_identical(map$V2, bim$V2)
  }
})

test_that("raw files do not need numeric chromosome codes", {
  # X and Z in the same data, which have no codes in PLINK
  gt <- gen_tibble(rbind(c(0, 1, 2), c(1, 2, 0)),
    loci = data.frame(
      name = paste0("rs", 1:3), chromosome = c("1", "X", "Z"),
      position = 1:3, genetic_dist = 0, allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = data.frame(id = c("i1", "i2"), population = "p1"),
    backingfile = tempfile(), quiet = TRUE
  )
  out <- tempfile()
  gt_as_plink(gt, out, type = "raw", chromosomes_as_int = TRUE)
  raw_file <- read.table(paste0(out, ".raw"), header = TRUE)
  expect_equal(nrow(raw_file), 2)
})
