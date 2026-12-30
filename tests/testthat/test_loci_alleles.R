# the alleles of the loci table are factors with canonical levels (see
# R/loci_alleles.R)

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

# whether x is an allele factor with the expected labels and levels
expect_allele_factor <- function(x, labels, levels = c("A", "C", "G", "T")) {
  testthat::expect_s3_class(x, "factor", exact = TRUE)
  testthat::expect_identical(levels(x), levels)
  testthat::expect_identical(as.character(x), labels)
}

# a copy of a gen_tibble whose alleles are character vectors, as in the
# gen_tibbles of older versions (bypassing show_loci<-, which would turn them
# into factors)
with_character_alleles <- function(x) {
  loci <- attr(x$genotypes, "loci")
  loci$allele_ref <- as.character(loci$allele_ref)
  loci$allele_alt <- as.character(loci$allele_alt)
  attr(x$genotypes, "loci") <- loci
  x
}

test_that(".alleles_as_factors() gives canonical, shared levels", {
  res <- .alleles_as_factors(
    c("A", "TT", NA, "0", "G"),
    c("ATG", ".", "C", "A", NA),
    missing = c("0", ".")
  )
  expect_allele_factor(res$ref, c("A", "TT", NA, NA, "G"),
    levels = c("A", "C", "G", "T", "ATG", "TT")
  )
  expect_allele_factor(res$alt, c("ATG", NA, "C", "A", NA),
    levels = c("A", "C", "G", "T", "ATG", "TT")
  )
  # without missing, "0" and "." are alleles (in C-locale order)
  res <- .alleles_as_factors(c("a", "0", "Z"), c(".", "B", "A"))
  expect_identical(
    levels(res$ref),
    c("A", "C", "G", "T", ".", "0", "B", "Z", "a")
  )
  expect_identical(levels(res$alt), levels(res$ref))
  # factors with other levels (or with levels in another order), and mixed
  # types, are recoded
  res <- .alleles_as_factors(
    factor(c("T", "A", NA), levels = c("T", "A")),
    c("C", NA, "N")
  )
  expect_allele_factor(res$ref, c("T", "A", NA),
    levels = c("A", "C", "G", "T", "N")
  )
  expect_allele_factor(res$alt, c("C", NA, "N"),
    levels = c("A", "C", "G", "T", "N")
  )
  # canonical factors are returned as they are
  expect_identical(.alleles_as_factors(res$ref, res$alt), res)
  # a column of missing alleles, and empty columns
  res <- .alleles_as_factors(c("A", "C"), c(NA, NA))
  expect_allele_factor(res$alt, c(NA_character_, NA_character_))
  res <- .alleles_as_factors(character(0), character(0))
  expect_allele_factor(res$ref, character(0))
  # the same text in two encodings is the same allele
  latin1 <- iconv("\u00e9", "UTF-8", "latin1")
  res <- .alleles_as_factors(c("\u00e9", latin1), c("A", "A"))
  expect_identical(nlevels(res$ref), 5L)
  expect_identical(as.integer(res$ref), c(5L, 5L))
})

test_that("alleles are coded correctly when there are many of them", {
  # (more distinct alleles than the initial size of the hash table)
  indels <- sprintf("A%s", strrep("C", 1:200))
  ref <- c(indels, "T", NA, rev(indels))
  alt <- c(rev(indels), NA, "G", indels)
  res <- .alleles_as_factors(ref, alt)
  lvls <- c("A", "C", "G", "T", sort(indels, method = "radix"))
  expect_allele_factor(res$ref, ref, levels = lvls)
  expect_allele_factor(res$alt, alt, levels = lvls)
  # alleles of other types are refused
  expect_error(.alleles_as_factors(1:2, c("A", "C")), "character vector or a")
  bad_loci <- test_loci
  bad_loci$allele_ref <- seq_len(nrow(bad_loci))
  expect_error(validate_loci(bad_loci), "allele_ref must be a character or")
  bad_loci <- test_loci
  bad_loci$allele_alt <- seq_len(nrow(bad_loci))
  expect_error(validate_loci(bad_loci), "allele_alt must be a character or")
})

test_that("A, C, G and T can be given as missing alleles", {
  # they stay among the levels, but the alleles become NA
  res <- .alleles_as_factors(c("T", "A"), c("C", "T"), missing = "T")
  expect_allele_factor(res$ref, c(NA, "A"))
  expect_allele_factor(res$alt, c("C", NA))
  # also from factors that are already canonical
  res <- .alleles_as_factors(c("T", "A"), c("C", "T"))
  res <- .alleles_as_factors(res$ref, res$alt, missing = "T")
  expect_allele_factor(res$ref, c(NA, "A"))
  expect_allele_factor(res$alt, c("C", NA))
  test_gt <- gen_tibble(
    x = test_genotypes, loci = test_loci, indiv_meta = test_indiv_meta,
    missing_alleles = "T", quiet = TRUE
  )
  expected <- test_loci$allele_ref
  expected[expected == "T"] <- NA
  expect_allele_factor(show_loci(test_gt)$allele_ref, expected)
})

test_that("ped files are correct when factors have very many levels", {
  # the number of pairs of levels is above the largest integer
  lvls <- c("A", "C", "G", "T", sprintf("X%05d", 1:50000))
  loci <- test_loci[1:2, ]
  loci$allele_ref <- factor(c("A", "C"), levels = lvls)
  loci$allele_alt <- factor(c("X49999", "X50000"), levels = lvls)
  test_gt <- gen_tibble(
    x = matrix(c(0L, 1L, 1L, 2L), nrow = 2), loci = loci,
    indiv_meta = data.frame(id = c("a", "b"), population = "p"),
    valid_alleles = c("A", "C", "X49999", "X50000"), quiet = TRUE
  )
  ped_file <- tempfile(fileext = ".ped")
  gt_as_plink(test_gt, file = ped_file, type = "ped")
  expect_identical(
    sub(".* -9 ", "", readLines(ped_file)),
    c("A A C X50000", "A X49999 X50000 X50000")
  )
})

test_that("new gen_tibbles have factor alleles", {
  test_gt <- gen_tibble(
    x = test_genotypes, loci = test_loci, indiv_meta = test_indiv_meta,
    quiet = TRUE
  )
  loci <- show_loci(test_gt)
  expect_allele_factor(loci$allele_ref, test_loci$allele_ref)
  expect_allele_factor(loci$allele_alt, test_loci$allele_alt)
  # also from factors, with any levels
  factor_loci <- test_loci
  factor_loci$allele_ref <- factor(test_loci$allele_ref)
  factor_loci$allele_alt <- factor(test_loci$allele_alt, levels = c(
    "T", "C", "G", "A"
  ))
  factor_gt <- gen_tibble(
    x = test_genotypes, loci = factor_loci, indiv_meta = test_indiv_meta,
    quiet = TRUE
  )
  expect_identical(show_loci(factor_gt), loci)
  # from the readers
  bed_gt <- gen_tibble(
    system.file("extdata/pop_a.bed", package = "tidypopgen"),
    backingfile = tempfile(), quiet = TRUE
  )
  vcf_gt <- gen_tibble(
    system.file("extdata/pop_a.vcf", package = "tidypopgen"),
    backingfile = tempfile(), quiet = TRUE
  )
  reader_gts <- list(bed_gt, vcf_gt)
  if (requireNamespace("vcfR", quietly = TRUE)) {
    vcfr_gt <- gen_tibble(
      system.file("extdata/pop_a.vcf", package = "tidypopgen"),
      backingfile = tempfile(), quiet = TRUE, parser = "vcfR"
    )
    reader_gts <- c(reader_gts, list(vcfr_gt))
  }
  for (gt in reader_gts) {
    loci <- show_loci(gt)
    expect_true(.is_allele_factor(loci$allele_ref))
    expect_identical(levels(loci$allele_ref), c("A", "C", "G", "T"))
    expect_identical(levels(loci$allele_alt), c("A", "C", "G", "T"))
  }
  expect_identical(show_loci(vcf_gt)$allele_ref, show_loci(bed_gt)$allele_ref)
  # (the parser "vcfR" gives the same alleles as the default one)
  for (gt in reader_gts[-1]) {
    expect_identical(show_loci(gt)$allele_alt, show_loci(vcf_gt)$allele_alt)
  }
})

test_that("other alleles and missing alleles", {
  loci <- test_loci
  loci$allele_ref <- c("A", "T", "C", "0", "I", "T")
  loci$allele_alt <- c("T", "D", ".", "C", "G", "A")
  test_gt <- gen_tibble(
    x = test_genotypes, loci = loci, indiv_meta = test_indiv_meta,
    valid_alleles = c("A", "C", "G", "T", "I", "D"), quiet = TRUE
  )
  expect_allele_factor(show_loci(test_gt)$allele_ref,
    c("A", "T", "C", NA, "I", "T"),
    levels = c("A", "C", "G", "T", "D", "I")
  )
  expect_allele_factor(show_loci(test_gt)$allele_alt,
    c("T", "D", NA, "C", "G", "A"),
    levels = c("A", "C", "G", "T", "D", "I")
  )
  # alleles that are not valid are reported, as for character alleles
  loci$allele_ref[2] <- "X"
  expect_error(
    gen_tibble(
      x = test_genotypes, loci = loci, indiv_meta = test_indiv_meta,
      valid_alleles = c("A", "C", "G", "T", "I", "D"), quiet = TRUE
    ),
    "but A X C 0 I T D . G were found"
  )
})

test_that("show_loci<- gives factor alleles", {
  test_gt <- gen_tibble(
    x = test_genotypes, loci = test_loci, indiv_meta = test_indiv_meta,
    quiet = TRUE
  )
  loci <- show_loci(test_gt)
  # a character replacement
  new_loci <- loci
  new_loci$allele_ref <- tolower(as.character(loci$allele_ref))
  show_loci(test_gt) <- new_loci
  expect_allele_factor(show_loci(test_gt)$allele_ref,
    tolower(test_loci$allele_ref),
    levels = c("A", "C", "G", "T", "a", "c", "g", "t")
  )
  # the alt alleles share the new levels
  expect_allele_factor(show_loci(test_gt)$allele_alt, test_loci$allele_alt,
    levels = c("A", "C", "G", "T", "a", "c", "g", "t")
  )
  # an unchanged table keeps its columns (no copy)
  loci <- show_loci(test_gt)
  show_loci(test_gt) <- loci
  expect_identical(show_loci(test_gt), loci)
})

test_that("gt_load() upgrades character alleles", {
  test_gt <- gen_tibble(
    x = test_genotypes, loci = test_loci, indiv_meta = test_indiv_meta,
    quiet = TRUE
  )
  files <- gt_save(test_gt, quiet = TRUE)
  # the .gt file of an older version, with character alleles
  saveRDS(with_character_alleles(test_gt), files[1])
  expect_type(show_loci(readRDS(files[1]))$allele_ref, "character")
  loaded_gt <- gt_load(files[1])
  expect_identical(show_loci(loaded_gt), show_loci(test_gt))
  # the .gt files saved now have factor alleles
  expect_true(.is_allele_factor(show_loci(gt_load(files[1]))$allele_ref))
  gt_save(loaded_gt, quiet = TRUE)
  expect_true(.is_allele_factor(show_loci(readRDS(files[1]))$allele_alt))
})

test_that("functions give the same results with character alleles", {
  test_gt <- gen_tibble(
    x = test_genotypes, loci = test_loci, indiv_meta = test_indiv_meta,
    quiet = TRUE
  )
  chr_gt <- with_character_alleles(test_gt)
  expect_type(show_loci(chr_gt)$allele_ref, "character")
  expect_identical(loci_transversions(chr_gt), loci_transversions(test_gt))
  expect_identical(loci_transitions(chr_gt), loci_transitions(test_gt))
  expect_identical(
    loci_transversions(test_gt),
    c(TRUE, FALSE, NA, TRUE, TRUE, TRUE)
  )
  # PLINK files
  for (type in c("bed", "ped", "raw")) {
    f_fct <- tempfile(fileext = paste0(".", type))
    f_chr <- tempfile(fileext = paste0(".", type))
    gt_as_plink(test_gt, file = f_fct, type = type)
    gt_as_plink(chr_gt, file = f_chr, type = type)
    expect_identical(readLines(f_fct, warn = FALSE), readLines(f_chr,
      warn = FALSE
    ))
    if (type == "bed") {
      bim <- readLines(sub("bed$", "bim", f_fct))
      expect_identical(bim, readLines(sub("bed$", "bim", f_chr)))
      # missing alleles are written as 0
      expect_identical(bim[3], "chr1\trs3\t0\t65\t0\tC")
    }
  }
  # the ped file has the alleles of each genotype
  f_ped <- tempfile(fileext = ".ped")
  gt_as_plink(test_gt, file = f_ped, type = "ped")
  expect_identical(
    readLines(f_ped)[1],
    "pop1 a 0 0 0 -9 A T T C C C G C C G T T"
  )
  # VCF
  f_fct <- tempfile(fileext = ".vcf")
  f_chr <- tempfile(fileext = ".vcf")
  gt_as_vcf(test_gt, file = f_fct)
  gt_as_vcf(chr_gt, file = f_chr)
  expect_identical(readLines(f_fct), readLines(f_chr))
  # site frequency spectra polarised by an ancestral allele
  anc <- c("T", "t", "C", "G", "x", "A")
  expect_identical(
    pop_sfs(chr_gt, folded = FALSE, ancestral = anc, n_proj = 6),
    pop_sfs(test_gt, folded = FALSE, ancestral = anc, n_proj = 6)
  )
})

test_that("rbind() merges loci with different allele levels", {
  ref_loci <- test_loci
  ref_loci$allele_ref[6] <- "I"
  ref_gt <- gen_tibble(
    x = test_genotypes, loci = ref_loci, indiv_meta = test_indiv_meta,
    valid_alleles = c("A", "C", "G", "T", "I", "D"), quiet = TRUE
  )
  target_meta <- test_indiv_meta
  target_meta$id <- c("d", "e", "f")
  target_loci <- test_loci
  target_loci$allele_ref[6] <- "I"
  target_loci$allele_ref[5] <- "D"
  # locus 3: the ref allele missing in target is filled in from ref
  target_loci$allele_ref[3] <- NA
  target_loci$allele_alt[3] <- "C"
  target_gt <- gen_tibble(
    x = test_genotypes, loci = target_loci, indiv_meta = target_meta,
    valid_alleles = c("A", "C", "G", "T", "I", "D"), quiet = TRUE
  )
  expect_false(identical(
    levels(show_loci(ref_gt)$allele_ref),
    levels(show_loci(target_gt)$allele_ref)
  ))
  merged <- rbind(ref_gt, target_gt,
    backingfile = tempfile(), quiet = TRUE
  )
  merged_loci <- show_loci(merged)
  expect_true(.is_allele_factor(merged_loci$allele_ref))
  expect_identical(levels(merged_loci$allele_alt), c(
    "A", "C", "G", "T", "D", "I"
  ))
  # locus 5 does not match (C/G against D/G)
  expect_identical(merged_loci$name, paste0("rs", c(1:4, 6)))
  expect_identical(
    as.character(merged_loci$allele_ref),
    c("A", "T", "C", "G", "I")
  )
  # the same result with character alleles
  merged_chr <- rbind(
    with_character_alleles(ref_gt), with_character_alleles(target_gt),
    backingfile = tempfile(), quiet = TRUE
  )
  expect_identical(show_loci(merged_chr), merged_loci)
  expect_identical(show_genotypes(merged_chr), show_genotypes(merged))
  # strands are flipped (target on the opposite strand at locus 1, A/T is
  # ambiguous, so locus 2: T/C becomes A/G)
  flip_loci <- test_loci
  flip_loci$allele_ref[2] <- "A"
  flip_loci$allele_alt[2] <- "G"
  flip_gt <- gen_tibble(
    x = test_genotypes, loci = flip_loci, indiv_meta = target_meta,
    quiet = TRUE
  )
  merged <- rbind(gen_tibble(
    x = test_genotypes, loci = test_loci, indiv_meta = test_indiv_meta,
    quiet = TRUE
  ), flip_gt, flip_strand = TRUE, backingfile = tempfile(), quiet = TRUE)
  expect_true("rs2" %in% loci_names(merged))
  expect_identical(levels(show_loci(merged)$allele_ref), c("A", "C", "G", "T"))
})

test_that("predict() matches loci with factor or character alleles", {
  set.seed(1)
  n_indiv <- 12
  n_loci <- 20
  genotypes <- matrix(sample(0:2, n_indiv * n_loci, replace = TRUE),
    nrow = n_indiv
  )
  loci <- data.frame(
    name = paste0("rs", seq_len(n_loci)),
    chromosome = "chr1",
    position = seq_len(n_loci),
    genetic_dist = 0,
    allele_ref = rep(c("A", "C", "G", "T"), length.out = n_loci),
    allele_alt = rep(c("G", "T", "A", "C"), length.out = n_loci)
  )
  indiv <- data.frame(
    id = paste0("i", seq_len(n_indiv)),
    population = "p"
  )
  gt <- gen_tibble(genotypes,
    loci = loci, indiv_meta = indiv,
    quiet = TRUE, backingfile = tempfile()
  )
  pca <- gt_pca(gt, k = 2, method = "random")
  expected <- predict(pca, new_data = gt)
  # a gt_pca of an older version, with character alleles
  old_pca <- pca
  old_pca$loci$allele_ref <- as.character(old_pca$loci$allele_ref)
  old_pca$loci$allele_alt <- as.character(old_pca$loci$allele_alt)
  expect_identical(predict(old_pca, new_data = gt), expected)
  # new data whose alleles have other levels, and loci in another order
  new_loci <- loci
  new_loci$allele_alt[3] <- "N"
  new_gt <- gen_tibble(genotypes,
    loci = new_loci, indiv_meta = indiv,
    valid_alleles = c("A", "C", "G", "T", "N"),
    quiet = TRUE, backingfile = tempfile()
  )
  expect_error(
    predict(pca, new_data = new_gt),
    "rs3 \\(G/A in object, G/N in new_data\\)"
  )
  new_loci$allele_alt[3] <- loci$allele_alt[3]
  new_loci$allele_alt[20] <- NA
  new_gt <- gen_tibble(genotypes[, 20:1],
    loci = new_loci[20:1, ], indiv_meta = indiv,
    valid_alleles = c("A", "C", "G", "T", "N"),
    quiet = TRUE, backingfile = tempfile()
  )
  expect_equal(predict(pca, new_data = new_gt), expected)
})
