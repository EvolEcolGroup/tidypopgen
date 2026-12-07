skip_if_not_installed("vcfR")

# unit test for gt_as_vcf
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

test_that("test we can write and read a vcf", {
  vcf_path <- gt_as_vcf(test_gt, file = paste0(tempfile(), ".vcf"))
  # now read the file back in
  test_gt2 <- gen_tibble(
    vcf_path,
    quiet = TRUE,
    parser = "vcfR",
    backingfile = tempfile()
  )
  # because of the different backing file info,
  # we cannot use identical on the whole object
  expect_true(identical(show_genotypes(test_gt), show_genotypes(test_gt2)))
  # check gt_as_plink converts the NA missing allele to 0
  expect_true(is.na(show_loci(test_gt2)$allele_alt[3]))
  # now use the cpp parser
  test_gt2 <- gen_tibble(
    vcf_path,
    quiet = TRUE,
    parser = "cpp",
    backingfile = tempfile()
  )

  expect_true(identical(show_genotypes(test_gt), show_genotypes(test_gt2)))
  # check gt_as_plink converts the NA missing allele to 0
  expect_true(is.na(show_loci(test_gt2)$allele_alt[3]))
})

test_that("test reading and writing is equivalent", {
  # read in .vcf
  vcf_path <- system.file("extdata/pop_a.vcf", package = "tidypopgen")
  pop_a_vcf <- gen_tibble(
    vcf_path,
    quiet = TRUE,
    backingfile = tempfile(),
    parser = "vcfR"
  )
  # write it out again
  file <- paste0(tempfile(), ".vcf")
  write_vcf_path <- gt_as_vcf(pop_a_vcf, file = file)
  # reread
  pop_a_vcf_rewrite <- gen_tibble(
    write_vcf_path,
    quiet = TRUE,
    backingfile = tempfile(),
    parser = "vcfR"
  )
  # because of the different backing file info,
  # we cannot use identical on the whole object
  expect_true(identical(
    show_genotypes(pop_a_vcf),
    show_genotypes(pop_a_vcf_rewrite)
  ))
  expect_true(identical(show_loci(pop_a_vcf), show_loci(pop_a_vcf_rewrite)))
})


test_that("test reading and writing with chunking is equivalent cpp", {
  # write out to vcf with chunk size - smaller chunk size = more duplicates
  vcf_path_chunked <- gt_as_vcf(
    test_gt,
    file = paste0(tempfile(), ".vcf"),
    chunk_size = 2
  )
  # read vcf back in with cpp
  test_gt_chunked <- gen_tibble(
    vcf_path_chunked,
    quiet = TRUE,
    parser = "cpp",
    backingfile = tempfile("anolis_chunk_")
  )
  # check they are the same
  expect_true(identical(
    show_genotypes(test_gt),
    show_genotypes(test_gt_chunked)
  ))
  expect_true(identical(show_loci(test_gt), show_loci(test_gt_chunked)))
  expect_equal(count_loci(test_gt_chunked), count_loci(test_gt))

  # now do the same with chunk size that is not an exact divisor of
  # the number of loci
  vcf_path_chunked <- gt_as_vcf(
    test_gt,
    file = paste0(tempfile(), ".vcf"),
    chunk_size = 4
  )
  # read vcf back in with cpp
  test_gt_chunked <- gen_tibble(
    vcf_path_chunked,
    quiet = TRUE,
    parser = "cpp",
    backingfile = tempfile("anolis_chunk_")
  )
  # check they are the same
  expect_true(identical(
    show_genotypes(test_gt),
    show_genotypes(test_gt_chunked)
  ))
  expect_true(identical(show_loci(test_gt), show_loci(test_gt_chunked)))
  expect_equal(count_loci(test_gt_chunked), count_loci(test_gt))
})


test_that("test reading and writing with chunking is equivalent rvcf", {
  # write out to vcf with chunk size
  vcf_path_chunked <- gt_as_vcf(
    test_gt,
    file = paste0(tempfile(), ".vcf"),
    chunk_size = 2
  )
  # read vcf back in with vcfR
  test_gt_chunked <- gen_tibble(
    vcf_path_chunked,
    quiet = TRUE,
    parser = "vcfR",
    backingfile = tempfile("anolis_chunk_")
  )
  # check they are the same
  expect_true(identical(
    show_genotypes(test_gt),
    show_genotypes(test_gt_chunked)
  ))
  expect_true(identical(show_loci(test_gt), show_loci(test_gt_chunked)))
  expect_equal(count_loci(test_gt_chunked), count_loci(test_gt))
})

test_that("integer chromosome becomes factor", {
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
    chromosome = as.integer(c(1, 1, 1, 1, 2, 2)),
    position = as.integer(c(3, 5, 65, 343, 23, 456)),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )
  file <- tempfile()
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE,
    backingfile = file
  )
  expect_equal(
    show_loci(test_gt)$chromosome,
    as.factor(test_loci$chromosome)
  )
  # therefore gt_as_vcf runs without error
  vcf_file <- gt_as_vcf(test_gt)
  # and we can read it in
  gt <- gen_tibble(vcf_file, quiet = TRUE, backingfile = tempfile())
  expect_equal(
    show_loci(gt)$chromosome,
    as.factor(test_loci$chromosome)
  )
})

test_that("vcf fileDate is a zero-padded YYYYMMDD date", {
  vcf_path <- gt_as_vcf(test_gt, file = paste0(tempfile(), ".vcf"))
  file_date <- grep("^##fileDate=", readLines(vcf_path), value = TRUE)
  expect_match(file_date, "^##fileDate=[0-9]{8}$")
  expect_equal(file_date, paste0("##fileDate=", format(Sys.Date(), "%Y%m%d")))
})

test_that("double positions are not written in scientific notation", {
  test_loci_dbl <- test_loci
  test_loci_dbl$position <- c(100000, 200000, 3e6, 999999, 1e5, 999999)
  test_gt_dbl <- gen_tibble(
    x = test_genotypes,
    loci = test_loci_dbl,
    indiv_meta = test_indiv_meta,
    backingfile = tempfile(),
    quiet = TRUE
  )
  vcf_path <- gt_as_vcf(test_gt_dbl, file = paste0(tempfile(), ".vcf"))
  vcf_lines <- readLines(vcf_path)
  vcf_body <- vcf_lines[!startsWith(vcf_lines, "#")]
  vcf_pos <- vapply(strsplit(vcf_body, "\t"), `[`, character(1), 2)
  expect_equal(
    vcf_pos,
    c("100000", "200000", "3000000", "999999", "100000", "999999")
  )
  expect_true("##contig=<ID=chr2,length=1000000>" %in% vcf_lines)
  test_gt2 <- gen_tibble(vcf_path, quiet = TRUE, backingfile = tempfile())
  expect_equal(show_loci(test_gt2)$position, test_loci_dbl$position)
})

test_that("gt_as_vcf writes subsets of individuals and loci", {
  # reorder individuals and loci, and use integer loci names
  sub_gt <- test_gt[c(3, 1), ] %>% select_loci(c(6, 2, 5, 3))
  sub_loci <- show_loci(sub_gt)
  sub_loci$name <- c(4L, 3L, 2L, 1L)
  show_loci(sub_gt) <- sub_loci
  vcf_path <- paste0(tempfile(), ".vcf")
  gt_as_vcf(sub_gt, file = vcf_path)
  # overwriting the file does not append to the old one
  gt_as_vcf(sub_gt, file = vcf_path, chunk_size = 3, overwrite = TRUE)
  vcf_lines <- readLines(vcf_path)
  vcf_body <- do.call(
    rbind,
    strsplit(vcf_lines[!startsWith(vcf_lines, "#")], "\t")
  )
  expect_equal(vcf_body[, 3], c("4", "3", "2", "1"))
  # the alternate allele of the last locus is missing
  expect_equal(vcf_body[, 5], c("A", "C", "G", "."))
  expected <- t(show_genotypes(sub_gt))
  expected[] <- c("0/0", "0/1", "1/1")[expected + 1]
  expected[is.na(expected)] <- "./."
  expect_equal(unname(vcf_body[, 10:11]), unname(expected))
})

test_that("contig lines follow the order in which chromosomes appear", {
  # chromosomes are not in alphabetical order, chrB comes back after chrC,
  # and the largest position of chrB and chrA is not their last
  test_loci_unsorted <- test_loci
  test_loci_unsorted$chromosome <-
    c("chrB", "chrB", "chrA", "chrA", "chrC", "chrB")
  test_loci_unsorted$position <- as.integer(c(343, 5, 65, 3, 23, 100))
  test_gt_unsorted <- gen_tibble(
    x = test_genotypes,
    loci = test_loci_unsorted,
    indiv_meta = test_indiv_meta,
    backingfile = tempfile(),
    quiet = TRUE
  )
  # chunks smaller than the number of chromosomes
  vcf_path <- gt_as_vcf(
    test_gt_unsorted,
    file = paste0(tempfile(), ".vcf"),
    chunk_size = 2
  )
  vcf_lines <- readLines(vcf_path)
  # one contig per chromosome, after the source line, with its largest
  # position + 1 as length
  expect_equal(which(startsWith(vcf_lines, "##contig")), 4:6)
  expect_equal(
    vcf_lines[4:6],
    c(
      "##contig=<ID=chrB,length=344>",
      "##contig=<ID=chrA,length=66>",
      "##contig=<ID=chrC,length=24>"
    )
  )
  # the rest of the header and the loci are unchanged
  expect_true(startsWith(vcf_lines[7], "##INFO=<ID=PR"))
  expect_true(startsWith(vcf_lines[9], "#CHROM"))
  vcf_body <- vcf_lines[!startsWith(vcf_lines, "#")]
  vcf_chrom <- vapply(strsplit(vcf_body, "\t"), `[`, character(1), 1)
  expect_equal(vcf_chrom, test_loci_unsorted$chromosome)
})

test_that("missing chromosomes are written as '.'", {
  test_loci_na <- test_loci
  test_loci_na$chromosome[c(2, 5)] <- NA
  test_gt_na <- gen_tibble(
    x = test_genotypes,
    loci = test_loci_na,
    indiv_meta = test_indiv_meta,
    backingfile = tempfile(),
    quiet = TRUE
  )
  vcf_path <- gt_as_vcf(test_gt_na, file = paste0(tempfile(), ".vcf"))
  vcf_lines <- readLines(vcf_path)
  # the missing chromosome has the last contig line, with "." as ID
  expect_equal(
    grep("^##contig", vcf_lines, value = TRUE),
    c(
      "##contig=<ID=chr1,length=344>",
      "##contig=<ID=chr2,length=457>",
      "##contig=<ID=.,length=24>"
    )
  )
  vcf_body <- vcf_lines[!startsWith(vcf_lines, "#")]
  vcf_chrom <- vapply(strsplit(vcf_body, "\t"), `[`, character(1), 1)
  expect_equal(vcf_chrom, c("chr1", ".", "chr1", "chr1", ".", "chr2"))
  # both parsers read "." back as a missing chromosome
  for (parser in c("cpp", "vcfR")) {
    test_gt2 <- gen_tibble(
      vcf_path,
      quiet = TRUE,
      parser = parser,
      backingfile = tempfile()
    )
    expect_equal(
      as.character(show_loci(test_gt2)$chromosome),
      test_loci_na$chromosome
    )
    expect_true(
      identical(show_genotypes(test_gt_na), show_genotypes(test_gt2))
    )
  }
})

test_that("gt_as_vcf writes haploid genotypes on sex chromosomes and MT", {
  # the fixture of indiv_sex_check(): males (and individual 3, a female
  # recorded as male) are hemizygous on X and Y, and everyone on MT
  sex_gt <- gen_tibble(
    test_path("testdata", "plink_sexcheck", "sexcheck.bed"),
    backingfile = tempfile(), quiet = TRUE
  )
  sex <- .gt_sex(sex_gt)
  types <- as.character(loci_chromosome_types(sex_gt))
  geno <- show_genotypes(sex_gt)
  # the heterozygous genotypes of recorded males on X are written as missing,
  # and incomplete sex emits an informative message while keeping genotypes
  n_het <- sum(geno[sex %in% 1, types == "X"] == 1, na.rm = TRUE)
  expect_message(
    expect_message(
      vcf_path <- gt_as_vcf(sex_gt, file = tempfile(fileext = ".vcf")),
      "Sex chromosomes \\(X, Y\\) detected, but sex is missing for 1 of 18"
    ),
    paste(n_het, "heterozygous genotypes of hemizygous individuals")
  )
  vcf_body <- readLines(vcf_path)
  vcf_body <- vcf_body[!startsWith(vcf_body, "#")]
  vcf_gt <- do.call(rbind, lapply(strsplit(vcf_body, "\t"), `[`, -(1:9)))
  # haploid genotypes: males on X and Y, everyone on MT; diploid otherwise
  haploid <- matrix(!grepl("/", vcf_gt), nrow = nrow(vcf_gt))
  expect_true(all(haploid[types == "X", sex %in% 1]))
  expect_false(any(haploid[types == "X", !sex %in% 1]))
  expect_true(all(haploid[types %in% c("Y", "MT"), ]))
  expect_false(any(haploid[types == "autosome", ]))
  # females are missing on Y
  expect_true(all(vcf_gt[types == "Y", sex %in% 2] == "."))
  # read back, the genotypes are the same, but for the heterozygous haploid
  # genotypes and those of females on Y (missing)
  back_gt <- gen_tibble(vcf_path, backingfile = tempfile(), quiet = TRUE)
  expected <- geno
  expected[sex %in% 1, types == "X"][
    geno[sex %in% 1, types == "X"] %in% 1
  ] <- NA
  expected[sex %in% 2, types == "Y"] <- NA
  expect_identical(show_genotypes(back_gt), expected)
})
