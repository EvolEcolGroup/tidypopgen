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

# this also tests show_genotypes and show_loci
test_that("create gen_tibble from dfs", {
  expect_true(inherits(test_gt, "gen_tbl"))
  # we can extract the genotypes correctly
  extracted_genotypes <- test_gt %>% show_genotypes()
  expect_true(all(extracted_genotypes == test_genotypes))
  # extract them from the list directly
  expect_true(all(show_genotypes(test_gt$genotypes) == test_genotypes))
  # we can extract the loci correctly
  extracted_loci <- test_gt %>% show_loci()
  # remove the index in the big file
  # expect_identical(show_loci(test_gt$genotypes) %>% select(-big_index),
  #                                                     as_tibble(test_loci))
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
  )
  # example of dropping the genotypes, leading to a change in class
  test_drop <- test_gt %>% select(-genotypes)
  expect_false(inherits(test_drop, "gen_tbl"))
})


# now create it directly from the dfs
test_that("create gen_tibble from dfs", {
  test_dfs_gt <- gen_tibble(
    test_genotypes,
    indiv_meta = test_indiv_meta,
    loci = test_loci,
    quiet = TRUE
  )
  # because of the different backing file info, we cannot use identical on
  # the whole object
  expect_true(identical(show_genotypes(test_gt), show_genotypes(test_dfs_gt)))
  expect_true(identical(show_loci(test_gt), show_loci(test_dfs_gt)))
  expect_true(identical(
    test_gt %>% select(-genotypes),
    test_dfs_gt %>% select(-genotypes)
  ))
})


test_that("gen_tibble catches invalid alleles", {
  test_loci_wrong <- test_loci
  test_loci_wrong$allele_alt[1] <- "N"
  expect_error(
    test_dfs_gt <- gen_tibble(
      test_genotypes,
      indiv_meta = test_indiv_meta,
      loci = test_loci_wrong,
      quiet = TRUE,
      "valid alleles are"
    )
  )
  # now add N to the valid alleles
  test_dfs_gt <- gen_tibble(
    test_genotypes,
    indiv_meta = test_indiv_meta,
    loci = test_loci_wrong,
    valid_alleles = c("A", "C", "T", "G", "N"),
    quiet = TRUE
  )
  expect_true("N" %in% show_loci(test_dfs_gt)$allele_alt)
  # but if we add to missing values it should be turned into a zero
  test_dfs_gt <- gen_tibble(
    test_genotypes,
    indiv_meta = test_indiv_meta,
    loci = test_loci_wrong,
    missing_alleles = c("0", ".", "N"),
    quiet = TRUE
  )
  expect_false("N" %in% show_loci(test_dfs_gt)$allele_alt)
  expect_true(is.na(show_loci(test_dfs_gt)$allele_alt[1]))
  # and finally throw an error if we try to use 0 as a missing value
  expect_error(
    test_dfs_gt <- gen_tibble(
      test_genotypes,
      indiv_meta = test_indiv_meta,
      loci = test_loci_wrong,
      valid_alleles = c("A", "C", "T", "G", "0"),
      quiet = TRUE
    ),
    "cannot be a valid allele"
  )
})

test_that("the allele checks in C++ match %in%", {
  # the same non-ASCII string in two encodings, NA and the string "NA", and
  # more distinct strings than the C++ code keeps in its hash table
  e_utf8 <- "é"
  e_latin1 <- iconv(e_utf8, "UTF-8", "latin1")
  x <- c(
    "A", e_latin1, NA, "NA", "0", ".", e_utf8,
    as.character(1:300), "A", NA
  )
  tables <- list(
    c("A", "T", "C", "G", "0", ".", NA),
    c("0", "."),
    c(e_utf8, "NA"),
    c(NA, "150", "299"),
    character(0)
  )
  for (table in tables) {
    expect_identical(which_in_cpp(x, table), which(x %in% table))
    expect_identical(all_in_cpp(x, table), all(x %in% table))
    expect_identical(
      all_in_cpp(x[1:7], table),
      all(x[1:7] %in% table)
    )
  }
  expect_true(all_in_cpp(c(e_latin1, NA), c(e_utf8, NA)))
  # missing alleles are set to NA in both columns
  loci <- data.frame(
    allele_ref = c("A", "0", ".", "N", NA),
    allele_alt = c(".", "T", "N", "C", "0")
  )
  expect_identical(
    harmonise_missing_values(loci, missing_alleles = c(".", "N")),
    data.frame(
      allele_ref = c("A", NA, NA, NA, NA),
      allele_alt = c(NA, "T", NA, "C", NA)
    )
  )
})

test_that("the check for duplicated loci names matches anyDuplicated()", {
  e_utf8 <- "\u00e9"
  e_latin1 <- iconv(e_utf8, "UTF-8", "latin1")
  names_list <- list(
    character(0),
    paste0("rs", 1:1000),
    c(paste0("rs", 1:1000), "rs500"),
    c("a", NA, "b", NA),
    c("NA", NA),
    # the same text in two encodings (left to anyDuplicated())
    c("a", e_utf8, e_latin1),
    c(1:5, 3L)
  )
  for (x in names_list) {
    expect_identical(
      as.double(any_duplicated_names(x)),
      as.double(anyDuplicated(x))
    )
  }
  expect_identical(any_duplicated_strings_cpp(c("a", e_utf8, e_latin1)), -1)
  # duplicated names are reported by gen_tibble()
  expect_error(
    gen_tibble(
      x = matrix(0, 1, 2),
      loci = data.frame(
        name = c("rs1", "rs1"), chromosome = 1L, position = 1:2,
        genetic_dist = 0, allele_ref = "A", allele_alt = "T"
      ),
      indiv_meta = data.frame(id = "a"),
      quiet = TRUE,
      backingfile = tempfile()
    ),
    "duplicated locus names"
  )
})

test_that("valid alleles check for .character method", {
  expect_error(
    pop_b <-
      gen_tibble(
        system.file("extdata/pop_b.bed", package = "tidypopgen"),
        backingfile = tempfile(),
        valid_alleles = c("A", "C", "T", "G", "0"),
        quiet = TRUE
      ),
    "cannot be a valid allele"
  )
})

test_that("loci_from_bim reads loci names and alleles as characters", {
  # an allele column with only "T" should not become TRUE, and names with
  # leading zeros should not become integers
  bim_file <- tempfile(fileext = ".bim")
  writeLines(c("1\t001\t0\t100\tT\tA", "2\t002\t0.5\t200\tT\tC"), bim_file)
  loci <- loci_from_bim(bim_file)
  expect_equal(loci$name, c("001", "002"))
  # (the alleles are factors, see R/loci_alleles.R)
  expect_equal(as.character(loci$allele_alt), c("T", "T"))
  expect_equal(as.character(loci$allele_ref), c("A", "C"))
  expect_true(.is_allele_factor(loci$allele_ref))
  expect_equal(loci$chromosome, factor(c(1, 2)))
  expect_equal(loci$position, c(100L, 200L))
  expect_equal(loci$genetic_dist, c(0, 0.5))
})

test_that("genetic distances are read as strtod() converts them", {
  # both distances lie almost halfway between two doubles: strtod() returns
  # the nearest (written here in hexadecimal, which R converts exactly),
  # where R's own conversion and fread() can return the other one
  exact <- as.numeric(c("0x1.5bafd3daa70ddp+4", "0x1.a72e5c270f91dp+4"))
  # bim file (with CRLF line endings)
  bim_file <- tempfile(fileext = ".bim")
  writeLines(c(
    "1\trs1\t21.7304266492\t100\tT\tA\r",
    "1\trs2\t26.4488183523\t200\tG\tC\r"
  ), bim_file)
  expect_identical(loci_from_bim(bim_file)$genetic_dist, exact)
  expect_identical(
    loci_from_bim(bim_file, names_as_int = TRUE)$genetic_dist, exact
  )
  # whole numbers are kept as they are
  writeLines(c("1\trs1\t0\t100\tT\tA", "1\trs2\t1\t200\tG\tC"), bim_file)
  expect_identical(loci_from_bim(bim_file)$genetic_dist, c(0, 1))
  # map file of a ped file (with a blank line, skipped by read.table())
  map_file <- tempfile(fileext = ".map")
  writeLines(
    c("1 rs1 21.7304266492 100", "", "1 rs2 26.4488183523 200"),
    map_file
  )
  expect_identical(read_ped_map(map_file)$V3, exact)
  # packedancestry snp file (fields aligned with leading spaces)
  snp_file <- tempfile(fileext = ".snp")
  writeLines(c(
    "     rs1   1   21.7304266492   100 T A",
    "     rs2   1   26.4488183523   200 G C"
  ), snp_file)
  expect_identical(
    read_loci_file(snp_file, character_cols = c(1, 5, 6))$V3, exact
  )
  # a column whose values do not match those read by R gives a warning, and
  # keeps the values read by R
  expect_warning(
    res <- read_exact_doubles(map_file, 3, c(21.7, 26.4)),
    "could not read the column 3"
  )
  expect_identical(res, c(21.7, 26.4))
  # missing values stay missing
  writeLines(c("1 rs1 NA 100", "1 rs2 26.4488183523 200"), map_file)
  expect_identical(read_ped_map(map_file)$V3, c(NA, exact[2]))
  # a line with fewer fields than the column gives NA, and the column must
  # be a positive integer
  writeLines(c("1 rs1 0.5 100", "1 rs2"), map_file)
  expect_identical(read_column_doubles_cpp(map_file, 3L), c(0.5, NA))
  expect_error(read_column_doubles_cpp(map_file, 0L), "positive integer")
  unlink(c(bim_file, map_file, snp_file))
})

test_that("gen_tibble reads bed and rds files with integer loci names", {
  bed_file <- system.file("extdata", "pop_a.bed", package = "tidypopgen")
  gt_names <- gen_tibble(bed_file, backingfile = tempfile(), quiet = TRUE)
  gt_int <- gen_tibble(bed_file,
    backingfile = tempfile(), names_as_int = TRUE, quiet = TRUE
  )
  # the names are the index of each locus in the bim file
  loci_int <- show_loci(gt_int)
  expect_identical(loci_int$name, seq_len(count_loci(gt_names)))
  # everything else is unchanged
  loci_names <- show_loci(gt_names)
  expect_identical(loci_int[names(loci_int) != "name"],
    loci_names[names(loci_names) != "name"]
  )
  expect_identical(show_genotypes(gt_int), show_genotypes(gt_names))
  # a bigSNP rds file
  rds_file <- bigsnpr::snp_readBed(bed_file, backingfile = tempfile())
  gt_rds <- gen_tibble(rds_file,
    backingfile = tempfile(), names_as_int = TRUE, quiet = TRUE
  )
  expect_identical(show_loci(gt_rds)$name, loci_int$name)
  expect_identical(show_genotypes(gt_rds), show_genotypes(gt_int))
  # other formats give an error
  ped_file <- system.file("extdata", "pop_a.ped", package = "tidypopgen")
  expect_error(
    gen_tibble(ped_file, names_as_int = TRUE, quiet = TRUE),
    "names_as_int = TRUE is only available"
  )
  vcf_file <- system.file("extdata", "pop_a.vcf", package = "tidypopgen")
  expect_error(
    gen_tibble(vcf_file, parser = "vcfR", names_as_int = TRUE, quiet = TRUE),
    "names_as_int = TRUE is only available"
  )
})

test_that("0 is always accepted as a missing allele", {
  # pop_a.bim uses 0 for missing alleles
  bed_path <- system.file("extdata/pop_a.bed", package = "tidypopgen")
  pop_a_gt <- gen_tibble(bed_path, backingfile = tempfile(), quiet = TRUE)
  pop_a_n_gt <- gen_tibble(bed_path,
    backingfile = tempfile(),
    missing_alleles = "N",
    quiet = TRUE
  )
  expect_identical(show_loci(pop_a_n_gt), show_loci(pop_a_gt))
  # same for the matrix method
  test_loci_zero <- test_loci
  test_loci_zero$allele_alt[3] <- "0"
  test_dfs_gt <- gen_tibble(
    test_genotypes,
    indiv_meta = test_indiv_meta,
    loci = test_loci_zero,
    missing_alleles = "N",
    quiet = TRUE
  )
  expect_true(is.na(show_loci(test_dfs_gt)$allele_alt[3]))
})

test_that("0 is always a missing genotype in ped files", {
  # with custom missing_alleles, a missing genotype "0 0" (the PLINK default)
  # must not be read as an allele "0", even if it is the first genotype of a
  # locus
  ped_file <- tempfile(fileext = ".ped")
  writeLines(c(
    "p1 i1 0 0 1 -9 0 0 A C",
    "p1 i2 0 0 2 -9 A A A C",
    "p1 i3 0 0 1 -9 A G C C"
  ), ped_file)
  writeLines(
    c("1\tsnpA\t0\t100", "1\tsnpB\t0\t200"),
    sub("\\.ped$", ".map", ped_file)
  )
  ped_gt <- gen_tibble(ped_file, backingfile = tempfile(), quiet = TRUE)
  ped_n_gt <- gen_tibble(ped_file,
    backingfile = tempfile(),
    missing_alleles = "N",
    quiet = TRUE
  )
  expect_equal(as.character(show_loci(ped_n_gt)$allele_ref), c("A", "A"))
  expect_equal(as.character(show_loci(ped_n_gt)$allele_alt), c("G", "C"))
  expect_equal(show_genotypes(ped_n_gt)[, 1], c(NA, 0, 1))
  expect_identical(show_genotypes(ped_n_gt), show_genotypes(ped_gt))
  expect_identical(show_loci(ped_n_gt), show_loci(ped_gt))
  # a ped file written by gt_as_plink() (where missing genotypes are "0 0")
  # is read back in the same way, including loci with only missing genotypes
  na_genotypes <- test_genotypes
  na_genotypes[1, 1] <- NA
  na_genotypes[, 6] <- NA
  na_loci <- test_loci
  na_loci$allele_ref[6] <- NA
  na_loci$allele_alt[6] <- NA
  na_gt <- suppressWarnings(gen_tibble(
    na_genotypes,
    indiv_meta = test_indiv_meta,
    loci = na_loci,
    backingfile = tempfile(),
    quiet = TRUE
  ))
  na_ped <- gt_as_plink(na_gt, file = paste0(tempfile(), ".ped"), type = "ped")
  na_ped_gt <- suppressWarnings(gen_tibble(na_ped,
    backingfile = tempfile(),
    quiet = TRUE
  ))
  na_ped_n_gt <- suppressWarnings(gen_tibble(na_ped,
    backingfile = tempfile(),
    missing_alleles = "N",
    quiet = TRUE
  ))
  expect_identical(show_genotypes(na_ped_n_gt), show_genotypes(na_ped_gt))
  expect_identical(show_loci(na_ped_n_gt), show_loci(na_ped_gt))
  expect_identical(
    is.na(show_genotypes(na_ped_n_gt)),
    is.na(show_genotypes(na_gt))
  )
})

test_that("ped files: allele coding, missing and multi-allelic loci", {
  # the first allele found in the file is the reference, the next one the
  # alternate; a genotype with one missing allele counts the other ("A 0" is
  # "A A"); a third allele makes a locus multi-allelic (all missing)
  ped_file <- tempfile(fileext = ".ped")
  writeLines(c(
    "f1 i1 0 0 1 1 A 0\tC C   0 0 G G A G",
    "",
    "f1 i2 0 0 2 2 0 G\tC A   0 0 G G C A",
    "  ",
    "f2 i3 1 2 0 -9 A G A C 0 0 G N A C",
    "f2 i4 0 0 1 1 G 0 A T 0 0 N G G G"
  ), ped_file)
  writeLines(
    paste("1", paste0("snp", 1:5), 0, (1:5) * 100, sep = "\t"),
    sub("\\.ped$", ".map", ped_file)
  )
  expect_warning(
    ped_gt <- gen_tibble(ped_file,
      backingfile = tempfile(), missing_alleles = c("0", "N"),
      quiet = TRUE
    ),
    "loci with no genotypes"
  )
  expect_equal(ped_gt$id, paste0("i", 1:4))
  loci <- show_loci(ped_gt)
  expect_equal(as.character(loci$allele_ref), c("A", "C", NA, "G", "A"))
  expect_equal(as.character(loci$allele_alt), c("G", "A", NA, NA, "G"))
  geno <- show_genotypes(ped_gt)
  expect_equal(geno[, 1], c(0, 2, 1, 2))
  # "A T" (after C and A) makes the locus multi-allelic
  expect_true(all(is.na(geno[, 2])))
  expect_true(all(is.na(geno[, 3])))
  expect_equal(geno[, 4], c(0, 0, 0, 0))
  # "C A" (after A and G) makes the locus multi-allelic
  expect_true(all(is.na(geno[, 5])))
  # the same on several cores, and from a gzipped file
  gz_file <- tempfile(fileext = ".ped")
  gz_con <- gzfile(gz_file, "w")
  writeLines(readLines(ped_file), gz_con)
  close(gz_con)
  file.copy(sub("\\.ped$", ".map", ped_file), sub("\\.ped$", ".map", gz_file))
  for (x in c(ped_file, gz_file)) {
    other_gt <- suppressWarnings(gen_tibble(x,
      backingfile = tempfile(), missing_alleles = c("0", "N"),
      n_cores = 2, quiet = TRUE
    ))
    expect_identical(show_genotypes(other_gt), geno)
    expect_identical(show_loci(other_gt), loci)
  }
})

test_that("ped files: a third allele in either position is multi-allelic", {
  # 600 loci (more than one block of loci coded in parallel): a third allele
  # in the first position ("C A", locus 2), in the second position ("A C",
  # locus 300), and only in the second position of a later individual (locus
  # 550, after a heterozygote "A G")
  n_loci <- 600
  geno <- matrix("A G", nrow = 3, ncol = n_loci)
  geno[2, 2] <- "C A"
  geno[2, 300] <- "A C"
  geno[3, 550] <- "G C"
  ped_file <- tempfile(fileext = ".ped")
  writeLines(
    paste(paste("f", paste0("i", 1:3), "0 0 1 1"), apply(geno, 1, paste,
      collapse = " "
    )),
    ped_file
  )
  writeLines(
    paste("1", paste0("snp", 1:n_loci), 0, seq_len(n_loci), sep = "\t"),
    sub("\\.ped$", ".map", ped_file)
  )
  multi <- c(2, 300, 550)
  for (n_cores in 1:2) {
    messages <- capture_messages(
      ped_gt <- gen_tibble(ped_file,
        backingfile = tempfile(), n_cores = n_cores, quiet = FALSE
      )
    )
    expect_true(any(grepl("^3 loci were multi-allelic", messages)))
    ped_geno <- show_genotypes(ped_gt)
    expect_true(all(is.na(ped_geno[, multi])))
    expect_true(all(ped_geno[, -multi] == 1))
    expect_equal(as.character(show_loci(ped_gt)$allele_ref), rep("A", n_loci))
    expect_equal(as.character(show_loci(ped_gt)$allele_alt), rep("G", n_loci))
  }
})

test_that("ped files: alleles and missing values longer than one character", {
  # alleles of several characters are looked up in a table (an allele of a
  # single character is its own id), and so are missing values ("NN")
  ped_file <- tempfile(fileext = ".ped")
  writeLines(c(
    "f1 i1 0 0 1 1 AT AT G G",
    "f1 i2 0 0 1 1 AT A NN NN",
    "f1 i3 0 0 1 1 A A G NN"
  ), ped_file)
  writeLines(
    paste("1", paste0("snp", 1:2), 0, (1:2) * 100, sep = "\t"),
    sub("\\.ped$", ".map", ped_file)
  )
  for (n_cores in 1:2) {
    ped_gt <- gen_tibble(ped_file,
      backingfile = tempfile(),
      valid_alleles = c("A", "T", "C", "G", "AT"),
      missing_alleles = c("0", "NN"),
      n_cores = n_cores,
      quiet = TRUE
    )
    expect_equal(as.character(show_loci(ped_gt)$allele_ref), c("AT", "G"))
    expect_equal(as.character(show_loci(ped_gt)$allele_alt), c("A", NA))
    # "G NN" counts as "G G"
    expect_equal(show_genotypes(ped_gt)[, 1], c(0, 1, 2))
    expect_equal(show_genotypes(ped_gt)[, 2], c(0, NA, 0))
  }
})

test_that("ped files with the wrong number of fields give an error", {
  ped_file <- tempfile(fileext = ".ped")
  writeLines(c(
    "f1 i1 0 0 1 1 A A G G",
    "f1 i2 0 0 1 1 A A G"
  ), ped_file)
  writeLines(
    paste("1", paste0("snp", 1:2), 0, (1:2) * 100, sep = "\t"),
    sub("\\.ped$", ".map", ped_file)
  )
  bk <- tempfile()
  expect_error(
    gen_tibble(ped_file, backingfile = bk, quiet = TRUE),
    "individual i2 \\(line 2 of the ped file\\) has 9 fields, but 10"
  )
  # no backing file is left behind
  expect_false(file.exists(paste0(bk, ".bk")))
  expect_false(file.exists(paste0(bk, ".rds")))
})

test_that("truncated or corrupted gzipped ped files give an error", {
  # a ped file compressed with gzip (not bgzip)
  gz_file <- tempfile(fileext = ".ped")
  gz_con <- gzfile(gz_file, "w")
  writeLines(c(
    "f1 i1 0 0 1 1 A A G G",
    "f1 i2 0 0 1 1 A G G T"
  ), gz_con)
  close(gz_con)
  writeLines(
    paste("1", paste0("snp", 1:2), 0, (1:2) * 100, sep = "\t"),
    sub("\\.ped$", ".map", gz_file)
  )
  gz_bytes <- readBin(gz_file, "raw", n = file.size(gz_file))
  n_bytes <- length(gz_bytes)
  # without the last 4 bytes of the gzip trailer (the length of the data),
  # all the lines can be decompressed, but the gzip stream is incomplete
  truncated_file <- tempfile(fileext = ".ped")
  writeBin(gz_bytes[seq_len(n_bytes - 4)], truncated_file)
  file.copy(
    sub("\\.ped$", ".map", gz_file),
    sub("\\.ped$", ".map", truncated_file)
  )
  expect_error(
    gen_tibble(truncated_file, backingfile = tempfile(), quiet = TRUE),
    "the gzipped file is truncated"
  )
  # with a wrong CRC (the 4 bytes before the length), the data is corrupted
  corrupted_file <- tempfile(fileext = ".ped")
  gz_bytes[n_bytes - 7] <- xor(gz_bytes[n_bytes - 7], as.raw(255))
  writeBin(gz_bytes, corrupted_file)
  file.copy(
    sub("\\.ped$", ".map", gz_file),
    sub("\\.ped$", ".map", corrupted_file)
  )
  expect_error(
    gen_tibble(corrupted_file, backingfile = tempfile(), quiet = TRUE),
    "error reading the gzipped file"
  )
})

test_that("ped files: input checks and messages", {
  ped_file <- tempfile(fileext = ".ped")
  map_file <- sub("\\.ped$", ".map", ped_file)
  writeLines(c(
    "f1 i1 0 0 1 1 A G 0 0 C C",
    "f1 i2 0 0 1 1 A A 0 0 C C"
  ), ped_file)
  # the map file is needed
  expect_error(
    gen_tibble(ped_file, backingfile = tempfile(), quiet = TRUE),
    "does not exist"
  )
  writeLines(
    paste("1", paste0("snp", 1:3), 0, (1:3) * 100, sep = "\t"),
    map_file
  )
  expect_error(
    gen_tibble(ped_file, backingfile = tempfile(), n_cores = -1, quiet = TRUE),
    "'n_cores' should be a whole number"
  )
  # loci with no data (snp2) and monomorphic loci (snp3) are reported
  messages <- capture_messages(suppressWarnings(
    gen_tibble(ped_file, backingfile = tempfile(), quiet = FALSE)
  ))
  expect_true(any(grepl("^no data for 1 loci", messages)))
  expect_true(any(grepl("^1 loci were monomorphic", messages)))
  # individuals with the same family and individual IDs
  dup_file <- tempfile(fileext = ".ped")
  writeLines(rep("f1 i1 0 0 1 1 A G 0 0 C C", 2), dup_file)
  file.copy(map_file, sub("\\.ped$", ".map", dup_file))
  expect_error(
    gen_tibble(dup_file, backingfile = tempfile(), quiet = TRUE),
    "could not create unique subject identifiers"
  )
  # a ped file with blank lines only (with a valid map file)
  blank_file <- tempfile(fileext = ".ped")
  writeLines(c("", "  "), blank_file)
  file.copy(map_file, sub("\\.ped$", ".map", blank_file))
  expect_error(
    gen_tibble(blank_file, backingfile = tempfile(), quiet = TRUE),
    "Nothing read"
  )
  # a map file without a column of unique names
  writeLines(rep("1\tsnp1\t0\t100", 3), map_file)
  expect_error(
    gen_tibble(ped_file, backingfile = tempfile(), quiet = TRUE),
    "No unambiguous snp names found on file"
  )
  # ped_to_fbm() checks that the file has as many individuals as when they
  # were counted (the number of rows of the FBM), in case it changed in
  # between, and count_ped_individuals() that the file can be opened
  writeLines(c("f1 i1 0 0 1 1 A G", "f1 i2 0 0 1 1 A A"), ped_file)
  code256 <- c(0, 1, 2, rep(NA, 253))
  fbm_1 <- bigstatsr::FBM.code256(1, 1, code = code256)
  expect_error(
    ped_to_fbm(ped_file, BM = fbm_1, locus_names = "snp1", na_strings = "0"),
    "more individuals than when they were counted"
  )
  fbm_3 <- bigstatsr::FBM.code256(3, 1, code = code256)
  expect_error(
    ped_to_fbm(ped_file, BM = fbm_3, locus_names = "snp1", na_strings = "0"),
    "fewer individuals than when they were counted"
  )
  expect_error(
    ped_to_fbm(ped_file,
      BM = fbm_3, locus_names = c("snp1", "snp2"),
      na_strings = "0"
    ),
    "one name per column of the FBM"
  )
  expect_error(count_ped_individuals(tempfile()), "Error opening file")
})

test_that("error if genotypes and loci tables differ in length", {
  test_loci_short <- test_loci[1:5, ]
  expect_error(
    test_dfs_gt <- gen_tibble(
      test_genotypes,
      indiv_meta = test_indiv_meta,
      loci = test_loci_short,
      quiet = TRUE
    ),
    paste(
      "there is a mismatch between the number of loci in the genotype",
      "table x and in the loci table"
    )
  )
})

test_that("stopifnot_gen_tibble catches invalid tibbles", {
  test_gt_wrong_genotypes <- test_gt %>%
    mutate(genotypes = c(1:3))
  expect_error(
    stopifnot_gen_tibble(test_gt_wrong_genotypes),
    "the genotypes column is not of class vctrs_bigSNP"
  )

  test_gt <- test_gt %>% select(-genotypes)
  expect_error(
    indiv_missingness(test_gt),
    "'genotypes' column is missing"
  )
})

test_that("sex is stored in gen_tibble if not missing", {
  # load a gt from .bed file containing sex info
  pop_b <-
    gen_tibble(
      system.file("extdata/pop_b.bed", package = "tidypopgen"),
      backingfile = tempfile(),
      quiet = TRUE
    )
  fam <- read.table(system.file("extdata/pop_b.fam", package = "tidypopgen"),
    stringsAsFactors = FALSE
  )
  fam$V5 <- ifelse(fam$V5 == 1, "male", ifelse(fam$V5 == 2, "female", NA))
  expect_equal(as.character(pop_b$sex), as.character(fam$V5))
})

test_that("IDs in fam files are read as characters", {
  # copy pop_b, with IDs that look like numbers
  bed_dir <- tempfile("fam_ids_")
  dir.create(bed_dir)
  ext_dir <- system.file("extdata", package = "tidypopgen")
  file.copy(file.path(ext_dir, "pop_b.bed"), bed_dir)
  file.copy(file.path(ext_dir, "pop_b.bim"), bed_dir)
  writeLines(
    c("01 001 0 0 1 -9", "01 002 001 0 2 -9", "02 1.10 001 002 1 -9"),
    file.path(bed_dir, "pop_b.fam")
  )
  pop_b <- gen_tibble(file.path(bed_dir, "pop_b.bed"),
    backingfile = tempfile(),
    quiet = TRUE
  )
  expect_identical(pop_b$id, c("001", "002", "1.10"))
  expect_identical(pop_b$population, c("01", "01", "02"))
  expect_identical(pop_b$paternal_ID, c(NA, "001", "001"))
  expect_identical(pop_b$maternal_ID, c(NA, NA, "002"))
})

test_that("phenotypes in fam files are read as case/control or quantitative", {
  bed_dir <- tempfile("fam_pheno_")
  dir.create(bed_dir)
  ext_dir <- system.file("extdata", package = "tidypopgen")
  file.copy(file.path(ext_dir, "pop_b.bed"), bed_dir)
  file.copy(file.path(ext_dir, "pop_b.bim"), bed_dir)
  read_pheno <- function(pheno) {
    writeLines(
      paste("pop_b", c("a", "b", "c"), "0 0 0", pheno),
      file.path(bed_dir, "pop_b.fam")
    )
    gen_tibble(file.path(bed_dir, "pop_b.bed"),
      backingfile = tempfile(),
      quiet = TRUE
    )
  }
  # case/control, with 0 and -9 as missing
  expect_identical(
    read_pheno(c(2, 0, 1))$phenotype,
    factor(c("case", NA, "control"), levels = c("control", "case"))
  )
  expect_identical(
    read_pheno(c(-9, 2, 2))$phenotype,
    factor(c(NA, "case", "case"), levels = c("control", "case"))
  )
  # quantitative, with -9 as missing (0 is a valid value)
  expect_identical(read_pheno(c(1.5, 0, -9))$phenotype, c(1.5, 0, NA))
  expect_identical(read_pheno(c(3, 1, -9))$phenotype, c(3, 1, NA))
  # no phenotype
  expect_false("phenotype" %in% names(read_pheno(c(-9, 0, -9))))
})

test_that("if order of loci is changed, order of genotypes also changes", {
  pop_b <-
    gen_tibble(
      system.file("extdata/pop_b.bed", package = "tidypopgen"),
      backingfile = tempfile(),
      quiet = TRUE
    )
  # original genotypes
  pop_b_gen <- show_genotypes(pop_b)

  # now scramble the loci
  set.seed(123)
  random_order <- sample(1:17)
  show_loci(pop_b) <- pop_b %>%
    select_loci(all_of(random_order)) %>%
    show_loci()

  # reorder the original genotypes according to 'random_order'
  pop_b_gen_reordered <- pop_b_gen[, random_order]

  # check that genotypes are now reordered according to random order
  expect_equal(pop_b_gen_reordered, show_genotypes(pop_b))
})

test_that("gen_tibble does not accept character matrix", {
  test_genotypes_c <- rbind(
    c("1", "1", "0", "1", "1", "0"),
    c("2", "1", "0", "0", "0", "0"),
    c("2", "2", "0", "0", "1", "1")
  )
  expect_error(
    test_dfs_gt <- gen_tibble(
      test_genotypes_c,
      indiv_meta = test_indiv_meta,
      loci = test_loci,
      quiet = TRUE
    ),
    "'x' is not a numeric matrix of integers"
  )
})

test_that("gen_tibble wrong filetype error", {
  expect_error(
    test_dfs_gt <-
      gen_tibble(system.file(
        "extdata/related/test_king.kin0",
        package = "tidypopgen"
      )),
    "x should be a valid file path pointing"
  )
})

test_that("gen_tibble loci is dataframe or tbl", {
  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = paste0("chr", c(1, 1, 1, 1, 2, 2)),
    position = as.integer(c(3, 5, 65, 343, 23, 456)),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )
  wrong_loci_matrix <- as.matrix(test_loci)

  expect_error(
    test_dfs_gt <- gen_tibble(
      test_genotypes,
      indiv_meta = test_indiv_meta,
      loci = wrong_loci_matrix,
      quiet = TRUE
    ),
    "loci must be a data.frame or a tibble"
  )
})

test_that("gen_tibble requires id column", {
  wrong_indiv_meta <- data.frame(
    x = c("a", "b", "c"),
    y = c("pop1", "pop1", "pop2")
  )
  expect_error(
    test_dfs_gt <- gen_tibble(
      test_genotypes,
      indiv_meta = wrong_indiv_meta,
      loci = test_loci,
      quiet = TRUE
    ),
    "indiv_meta must have the following columns: id"
  )
})

test_that("gen_tibble indiv_meta is list, dataframe, or tbl", {
  wrong_indiv_meta <- data.frame(
    id = c("a", "b", "c"),
    population = c("pop1", "pop1", "pop2")
  )
  wrong_indiv_meta_matrix <- as.matrix(wrong_indiv_meta)

  expect_error(
    test_dfs_gt <- gen_tibble(
      test_genotypes,
      indiv_meta = wrong_indiv_meta_matrix,
      loci = test_loci,
      quiet = TRUE
    ),
    "indiv_meta must be a data.frame or a tibble"
  )
})

test_that("gen_tibble identifies wrong dimensions in genotypes", {
  wrong_genotypes <- rbind(
    c(1, 1, 0, 1, 1, 0),
    c(2, 1, 0, 0, 0, 0)
  )
  expect_error(
    test_dfs_gt <- gen_tibble(
      wrong_genotypes,
      indiv_meta = test_indiv_meta,
      loci = test_loci,
      quiet = TRUE
    ),
    paste(
      "there is a mismatch between the number of individuals in the genotype",
      "table x and in the indiv_meta table"
    )
  )
})

test_that("gen_tibble.matrix validates ploidy and dosages", {
  # ploidy vector of the wrong length
  expect_error(
    gen_tibble(
      x = test_genotypes, loci = test_loci, indiv_meta = test_indiv_meta,
      ploidy = c(2, 2), quiet = TRUE, backingfile = tempfile()
    ),
    "one value per individual"
  )
  # non-integer dosages
  bad_genotypes <- test_genotypes
  bad_genotypes[1, 1] <- 1.6
  expect_error(
    gen_tibble(
      x = bad_genotypes, loci = test_loci, indiv_meta = test_indiv_meta,
      quiet = TRUE, backingfile = tempfile()
    ),
    "non-negative integer dosages"
  )
  # negative dosages
  bad_genotypes[1, 1] <- -1
  expect_error(
    gen_tibble(
      x = bad_genotypes, loci = test_loci, indiv_meta = test_indiv_meta,
      quiet = TRUE, backingfile = tempfile()
    ),
    "non-negative integer dosages"
  )
  # dosages greater than the ploidy of an individual
  expect_error(
    gen_tibble(
      x = test_genotypes, loci = test_loci, indiv_meta = test_indiv_meta,
      ploidy = c(4, 1, 2), quiet = TRUE, backingfile = tempfile()
    ),
    "greater than the ploidy"
  )
  # valid mixed ploidy data
  mixed_gt <- gen_tibble(
    x = test_genotypes, loci = test_loci, indiv_meta = test_indiv_meta,
    ploidy = c(4, 2, 2), quiet = TRUE, backingfile = tempfile()
  )
  expect_equal(indiv_ploidy(mixed_gt), c(4, 2, 2))
})

test_that("dosage matrices are checked and written in C++ as in R", {
  # the R checks of gen_tibble.matrix(), for reference
  ref_check <- function(x, ploidy) {
    if (any(x != round(x) | x < 0, na.rm = TRUE)) {
      return(1L)
    }
    if (any(x > ploidy, na.rm = TRUE)) {
      return(2L)
    }
    0L
  }
  x <- matrix(c(0, 1, 2, NA, NaN, 2), nrow = 2)
  ploidy <- c(2, 2)
  for (bad in list(1.5, -1, Inf, -Inf, 3, NA)) {
    x_bad <- x
    x_bad[2, 3] <- bad
    for (storage in c("double", "integer")) {
      if (storage == "integer" && !is.finite(bad) && !is.na(bad)) next
      storage.mode(x_bad) <- storage
      expect_identical(
        check_dosage_matrix_cpp(x_bad, ploidy, check_integer = TRUE),
        ref_check(x_bad, ploidy)
      )
    }
  }
  # a different ploidy for each individual (row)
  expect_identical(
    check_dosage_matrix_cpp(x, c(2, 1), check_integer = TRUE),
    ref_check(x, c(2, 1))
  )
  # without checking that dosages are integers
  expect_identical(
    check_dosage_matrix_cpp(matrix(c(1.5, 3)), 2, check_integer = FALSE),
    2L
  )
  # the bytes of the FBM are those of as.raw(), with missing values as
  # na_byte
  fbm <- bigstatsr::FBM.code256(2, 3,
    code = c(0, 1, 2, rep(NA, 253)),
    backingfile = tempfile()
  )
  write_dosage_matrix_cpp(x, fbm, na_byte = 3)
  expect_identical(fbm[], matrix(c(0, 1, 2, NA, NA, 2), 2, 3))
  expect_identical(
    readBin(fbm$backingfile, "raw", n = 6),
    as.raw(c(0, 1, 2, 3, 3, 2))
  )
})

test_that("gen_tibble identifies wrong loci table columns", {
  wrong_loci <- data.frame(
    a = paste0("rs", 1:6),
    b = paste0("chr", c(1, 1, 1, 1, 2, 2)),
    c = as.integer(c(3, 5, 65, 343, 23, 456)),
    d = as.double(rep(0, 6)),
    e = c("A", "T", "C", "G", "C", "T"),
    f = c("T", "C", NA, "C", "G", "A")
  )
  expect_error(
    test_dfs_gt <- gen_tibble(
      test_genotypes,
      indiv_meta = test_indiv_meta,
      loci = wrong_loci,
      quiet = TRUE
    ),
    "loci must have the following columns:"
  )
})


test_that("new infrastructure for double NA", {
  # First, the case where alleles are missing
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
    allele_ref = c("A", "T", NA, "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )
  expect_error(gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  ), paste(
    "Some loci are missing both reference and alternate alleles.",
    "Genotypes are not missing"
  ))

  # Test with a gt from file
  expect_error(gen_tibble(
    x = test_path("testdata/plink_doubleNA", "plink_doubleNA.bed"),
    quiet = TRUE,
    backingfile = tempfile()
  ), paste(
    "Some loci are missing both reference and alternate alleles.",
    "Genotypes are not missing"
  ))


  test_genotypes <- rbind(
    c(1, 1, NA, 1, 1, 2),
    c(2, 1, NA, NA, 0, NA),
    c(2, 2, NA, 0, 1, NA)
  )
  expect_warning(test_tibble <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  ), "Your data contain loci with no genotypes or allele information")

  # Test with gt from file
  file <- tempfile()
  plink_files <- gt_as_plink(test_tibble, file = file)

  expect_warning(
    gen_tibble(
      x = plink_files, quiet = TRUE,
      backingfile = tempfile()
    ),
    "Your data contain loci with no genotypes or allele information"
  )
})

test_that("gen_tibble allow_duplicates finds duplicates", {
  # First, the case where alleles are missing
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
    name = paste0("rs", rep(1, 6)),
    chromosome = c(1, 1, 1, 1, 2, 2),
    position = c(3, 5, 65, 343, 23, 456),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "G", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )
  expect_error(test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  ), "Your data contain duplicated locus names.")

  # But no error if allow_duplicates = TRUE
  expect_warning(test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE,
    allow_duplicates = TRUE
  ), "Your data contain duplicated locus names.")


  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = c(1, 1, 1, 1, 2, 2),
    position = c(3, 3, 65, 343, 23, 456),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "G", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )
  expect_error(test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  ), "Your data contain duplicated loci.")

  # But no error if allow_duplicates = TRUE
  expect_warning(test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE,
    allow_duplicates = TRUE
  ), "Your data contain duplicated loci.")
})


# Windows prevents the deletion of the backing file. #nolint start
# It's something to do with the memory mapping
# library used by bigsnpr
# test_that("on error, we remove the old files",{
#   # create file
#   test_indiv_meta <- data.frame (id=c("a","b","c"),
#                                  population = c("pop1","pop1","pop2"))
#   test_genotypes <- rbind(c(1,1,0,1,1,0),
#                           c(2,1,0,0,0,0),
#                           c(2,2,0,0,1,1))
#   test_loci <- data.frame(name=paste0("rs",1:6),
#                           chromosome=paste0("chr",c(1,1,1,1,2,2)),
#                           position=as.integer(c(3,5,65,343,23,456)),
#                           genetic_dist = as.double(rep(0,6)),
#                           allele_ref = c("A","T","C","G","C","T"),
#                           allele_alt = c("T","C", NA,"C","G","A"))
#   test_loci_wrong <- test_loci
#   test_loci_wrong$allele_alt[1] <- "N"
#   this_bkfile <- tempfile()
#   expect_error(test_dfs_gt <- gen_tibble(test_genotypes, indiv_meta = test_indiv_meta,
#                                          loci = test_loci_wrong,
#                                          backingfile = this_bkfile,
#                                          quiet = TRUE),"valid alleles are")
#   expect_false(file.exists(paste0(this_bkfile,".bk")))
#   test_dfs_gt <- gen_tibble(test_genotypes, indiv_meta = test_indiv_meta,
#                             loci = test_loci,
#                             backingfile = this_bkfile,
#                             quiet = TRUE)
#   expect_true(file.exists(paste0(this_bkfile,".bk")))
# }) #nolint end

test_that("gen_tibbles with no loci or no individuals can be formatted", {
  expect_equal(
    format(test_gt$genotypes),
    c("[1,1,...]", "[2,1,...]", "[2,2,...]")
  )
  # no loci
  no_loci_gt <- select_loci_if(test_gt, rep(FALSE, 6))
  expect_equal(format(no_loci_gt$genotypes), rep("[]", 3))
  expect_output(print(no_loci_gt), "0 loci")
  # no individuals
  no_indiv_gt <- test_gt %>% filter(id == "z")
  expect_identical(format(no_indiv_gt$genotypes), character(0))
})

test_that("gen_tibble from a bigSNP rds does not overwrite the rds", {
  bed_path <- system.file("extdata/pop_a.bed", package = "tidypopgen")
  bigsnp_path <- bigsnpr::snp_readBed(bed_path, backingfile = tempfile())
  bed_gt <- gen_tibble(bed_path, backingfile = tempfile(), quiet = TRUE)
  backingfile <- tempfile()
  rds_gt <- gen_tibble(bigsnp_path, backingfile = backingfile, quiet = TRUE)
  expect_identical(show_genotypes(rds_gt), show_genotypes(bed_gt))
  # the backingfile argument is used (normalise both sides, as on macOS the
  # temporary directory /var is a symlink to /private/var)
  expect_equal(
    normalizePath(gt_get_file_names(rds_gt)),
    normalizePath(paste0(backingfile, c(".rds", ".bk")))
  )
  # the original rds is still a bigSNP object
  expect_true(inherits(readRDS(bigsnp_path), "bigSNP"))
  expect_no_error(bigsnpr::snp_attach(bigsnp_path))
  # and we can create a gen_tibble from it a second time
  rds_gt2 <- gen_tibble(bigsnp_path, quiet = TRUE)
  expect_identical(show_genotypes(rds_gt2), show_genotypes(bed_gt))
  expect_true(inherits(readRDS(bigsnp_path), "bigSNP"))
})

test_that("functions writing to the FBM leave the bigSNP files untouched", {
  # slow (~4 s): skipped on CRAN to keep its check short
  skip_on_cran()
  # a dataset with missing genotypes, so that imputation writes into the FBM
  bed_path <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  bigsnp_path <- bigsnpr::snp_readBed(bed_path, backingfile = tempfile())
  bigsnp_files <- c(bigsnp_path, sub("\\.rds$", ".bk", bigsnp_path))
  md5 <- unname(tools::md5sum(bigsnp_files))
  expect_bigsnp_untouched <- function() {
    expect_identical(unname(tools::md5sum(bigsnp_files)), md5)
    expect_s3_class(bigsnpr::snp_attach(bigsnp_path), "bigSNP")
  }
  rds_gt <- gen_tibble(bigsnp_path, quiet = TRUE)
  expect_false(any(gt_get_file_names(rds_gt) %in% bigsnp_files))
  expect_bigsnp_untouched()
  gt_file <- gt_save(rds_gt, quiet = TRUE)[1]
  expect_bigsnp_untouched()
  rds_gt <- gt_load(gt_file)
  expect_bigsnp_untouched()
  # imputation writes into the backing file, and changes the code256
  imputed_gt <- gt_impute_simple(rds_gt)
  gt_set_imputed(imputed_gt, set = TRUE)
  gt_save(imputed_gt, quiet = TRUE)
  expect_bigsnp_untouched()
  gt_set_imputed(imputed_gt, set = FALSE)
  gt_save(imputed_gt, quiet = TRUE)
  expect_bigsnp_untouched()
  gt_order_loci(select_loci(rds_gt, c(3, 1, 2)), quiet = TRUE)
  expect_bigsnp_untouched()
  # gen_tibble() removes the files it created when it stops, but it must not
  # remove the files of the bigSNP
  double_na_path <- bigsnpr::snp_readBed(
    test_path("testdata/plink_doubleNA", "plink_doubleNA.bed"),
    backingfile = tempfile()
  )
  double_na_files <- c(double_na_path, sub("\\.rds$", ".bk", double_na_path))
  double_na_md5 <- unname(tools::md5sum(double_na_files))
  expect_error(
    gen_tibble(double_na_path, quiet = TRUE),
    "Some loci are missing both reference and alternate alleles"
  )
  expect_identical(unname(tools::md5sum(double_na_files)), double_na_md5)
  expect_s3_class(bigsnpr::snp_attach(double_na_path), "bigSNP")
  skip_if_not_installed("xgboost")
  xgboost_gt <- gt_impute_xgboost(gen_tibble(bigsnp_path, quiet = TRUE))
  gt_set_imputed(xgboost_gt, set = TRUE)
  gt_save(xgboost_gt, quiet = TRUE)
  expect_bigsnp_untouched()
})

test_that("gen_tibble from a read-only bigSNP rds can be imputed", {
  skip_on_os("windows")
  bed_path <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  bigsnp_path <- bigsnpr::snp_readBed(bed_path, backingfile = tempfile())
  bigsnp_files <- c(bigsnp_path, sub("\\.rds$", ".bk", bigsnp_path))
  Sys.chmod(bigsnp_files, "0444")
  on.exit(Sys.chmod(bigsnp_files, "0644"), add = TRUE)
  md5 <- unname(tools::md5sum(bigsnp_files))
  rds_gt <- gen_tibble(bigsnp_path, quiet = TRUE)
  # the copy of the backing file is writable
  expect_identical(unname(file.access(gt_get_file_names(rds_gt)[2], 2)), 0L)
  rds_gt <- gt_impute_simple(rds_gt)
  expect_true(gt_has_imputed(rds_gt))
  gt_set_imputed(rds_gt, set = TRUE)
  expect_no_error(gt_save(rds_gt, quiet = TRUE))
  expect_identical(unname(tools::md5sum(bigsnp_files)), md5)
})

test_that("validate_loci finds duplicated loci, sorted or not", {
  loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = c("1", "1", "chr1", "chr1", "2", "2"),
    position = as.integer(c(10, 20, 10, 20, 10, 30)),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "T"
  )
  # sorted within each chromosome, no duplicates ("1" and "chr1" are
  # different chromosomes in the loci table)
  expect_no_error(validate_loci(loci, check_duplicates = TRUE))
  # sorted, with a duplicate
  loci_dup <- loci
  loci_dup$position[2] <- 10L
  expect_error(
    validate_loci(loci_dup, check_duplicates = TRUE),
    "duplicated loci"
  )
  # not sorted, with and without a duplicate
  loci_unsorted <- loci[c(2, 1, 3:6), ]
  loci_unsorted$name <- loci$name
  expect_no_error(validate_loci(loci_unsorted, check_duplicates = TRUE))
  loci_unsorted$position[6] <- 10L
  loci_unsorted$position[5] <- 30L
  expect_no_error(validate_loci(loci_unsorted, check_duplicates = TRUE))
  loci_unsorted$position[6] <- 30L
  expect_error(
    validate_loci(loci_unsorted, check_duplicates = TRUE),
    "duplicated loci"
  )
})

test_that("is.finite() and friends work on the genotypes column", {
  example_gt <- load_example_gt("gen_tbl")
  # the method is registered with vctrs, so it does not need the package
  # to be attached
  expect_identical(
    unname(is.finite(example_gt$genotypes)),
    rep(TRUE, nrow(example_gt))
  )
  expect_identical(
    unname(is.nan(example_gt$genotypes)),
    rep(FALSE, nrow(example_gt))
  )
  expect_error(exp(example_gt$genotypes), "not implemented")
})
