# Inputs that are valid but unusual (no loci, no individuals, missing values in
# the loci table, lost files), or wrong in ways that should give clear errors.

make_odd_gt <- function(geno, chromosome = "1", sex = NULL, population = NULL,
                        position = seq_len(ncol(geno)) * 1000L, ...) {
  indiv_meta <- data.frame(id = paste0("i", seq_len(nrow(geno))))
  indiv_meta$sex <- sex
  indiv_meta$population <- population
  suppressMessages(gen_tibble(
    geno,
    loci = data.frame(
      name = paste0("l", seq_len(ncol(geno))), chromosome = chromosome,
      position = position, genetic_dist = position / 1e4,
      allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = indiv_meta, backingfile = tempfile("odd_"), quiet = TRUE, ...
  ))
}

test_that("functions work without loci", {
  set.seed(21)
  n <- 6
  geno <- matrix(rbinom(n * 8, 2, 0.5), n)
  test_gt <- make_odd_gt(geno,
    chromosome = rep(c("1", "X"), each = 4),
    sex = rep(c("female", "male"), 3),
    population = rep(c("a", "b"), each = 3)
  )
  empty <- select_loci(test_gt, -dplyr::everything())
  expect_equal(count_loci(empty), 0)
  grouped <- dplyr::group_by(empty, population)
  expect_length(loci_alt_freq(empty), 0)
  expect_length(loci_missingness(empty), 0)
  expect_length(loci_hwe(empty), 0)
  expect_length(loci_chromosome_types(empty), 0)
  expect_equal(nrow(loci_alt_freq(grouped)), 0)
  expect_error(indiv_sex_check(empty), "no loci on the X")
  expect_error(indiv_missingness(empty), "no loci")
})

test_that("functions work without individuals", {
  test_gt <- make_odd_gt(matrix(c(0, 1, 2, 1), 2),
    sex = c("female", "male"), population = c("a", "b")
  )
  nobody <- test_gt[0, ]
  expect_equal(loci_alt_freq(nobody), c(NA_real_, NA_real_))
  expect_length(indiv_het_obs(nobody), 0)
  expect_length(indiv_missingness(nobody), 0)
  # runs of homozygosity
  roh <- windows_indiv_roh(test_gt,
    window_snp = 2, min_snp = 2, min_kb = 0, window_missing = 0
  )
  attr(roh, "individuals") <- attr(roh, "individuals")[0, ]
  for (by_group in c(TRUE, FALSE)) {
    per_locus <- gt_roh_loci(roh[0, ], show_loci(test_gt), by_group = by_group)
    expect_equal(nrow(per_locus), 0)
    expect_true(all(c("name", "n_roh", "prop_roh") %in% names(per_locus)))
  }
})

test_that("chromosomes can be a character vector", {
  set.seed(24)
  n <- 12
  geno <- matrix(rbinom(n * 20, 2, 0.5), n)
  sex <- rep(c("female", "male"), n / 2)
  geno[sex == "male", 11:20] <- 2 * (geno[sex == "male", 11:20] > 0)
  test_gt <- make_odd_gt(geno,
    chromosome = rep(c("1", "X"), each = 10), sex = sex,
    population = rep(c("a", "b"), each = n / 2)
  )
  as_character <- test_gt
  loci <- show_loci(test_gt)
  loci$chromosome <- as.character(loci$chromosome)
  attr(as_character$genotypes, "loci") <- loci
  attr(as_character$genotypes, "autosomes_only") <- NULL
  for (sex_chromosomes in c(FALSE, TRUE)) {
    results <- lapply(list(test_gt, as_character), function(x) {
      grouped <- dplyr::group_by(x, population)
      suppressMessages(list(
        as.data.frame(windows_pop_tajimas_d(grouped,
          window_size = 5, step_size = 5, size_unit = "snp", type = "tidy",
          sex_chromosomes = sex_chromosomes
        )),
        windows_pairwise_pop_fst(grouped,
          window_size = 5, step_size = 5, size_unit = "snp",
          sex_chromosomes = sex_chromosomes
        ),
        as.data.frame(windows_indiv_roh(x,
          window_snp = 3, min_snp = 2, min_kb = 0, window_missing = 0,
          sex_chromosomes = sex_chromosomes
        ))
      ))
    })
    results <- lapply(results, function(x) {
      # the values of the columns (the levels of the chromosomes can differ)
      lapply(x, function(tbl) {
        tbl$chromosome <- as.character(tbl$chromosome)
        lapply(as.list(tbl), as.vector)
      })
    })
    expect_equal(results[[2]], results[[1]])
    expect_gt(length(results[[1]][[3]]$id), 0)
  }
})

test_that("integer chromosomes can be typed without their file of names", {
  vcf <- write_merge_vcf(
    paste0("i", 1:4),
    data.frame(
      chrom = rep(c("1", "2", "3"), each = 2), pos = rep(c(100, 200), 3),
      id = ".", ref = "A", alt = "G"
    ),
    matrix(rep(c("0/0", "0/1", "1/1", "0/1"), each = 6), 6)
  )
  test_gt <- gen_tibble(vcf,
    backingfile = tempfile("lost_"), quiet = TRUE, chromosomes_as_int = TRUE
  )
  unlink(chromosomes_sidecar_path(test_gt$genotypes))
  typed <- suppressMessages(
    gt_set_chromosome_types(test_gt, types = c("3" = "X"))
  )
  expect_identical(
    as.character(loci_chromosome_types(typed)),
    rep(c("autosome", "autosome", "X"), each = 2)
  )
  # declaring an autosome changes nothing
  typed <- suppressMessages(
    gt_set_chromosome_types(test_gt, types = c("3" = "autosome"))
  )
  expect_true(all(loci_chromosome_types(typed) == "autosome"))
})

test_that("pseudo-autosomal regions are used whatever the size of blocks", {
  set.seed(22)
  n <- 20
  geno <- matrix(rbinom(n * 40, 2, 0.5), n)
  chromosome <- rep(c("1", "X"), each = 20)
  position <- rep(seq_len(20) * 1000L, 2)
  sex <- rep(c("female", "male"), n / 2)
  geno[sex == "male", chromosome == "X" & position > 10000] <-
    2 * (geno[sex == "male", chromosome == "X" & position > 10000] > 0)
  test_gt <- make_odd_gt(geno,
    chromosome = chromosome, sex = sex, position = position,
    population = rep(c("a", "b"), each = n / 2)
  )
  with_par <- suppressMessages(gt_set_chromosome_types(test_gt,
    par = data.frame(chromosome = "X", start = 1, end = 10000)
  ))
  grouped <- dplyr::group_by(with_par, population)
  # the autosomes and the PAR, as if all were autosomes
  kept <- with_par %>%
    select_loci_if(
      loci_chromosome_types(genotypes) %in% c("autosome", "PAR")
    ) %>%
    gt_set_chromosome_types(types = c(X = "autosome")) %>%
    dplyr::group_by(population)
  for (size_unit in c("snp", "bp", "cM")) {
    size <- c(snp = 5, bp = 5000, cM = 0.5)[[size_unit]]
    expect_equal(
      jackknife_pairwise_pop_fst(grouped,
        block_size = size, size_unit = size_unit
      ),
      jackknife_pairwise_pop_fst(kept, block_size = size, size_unit = size_unit)
    )
  }
})

test_that("two chromosomes can have PARs with the same names as others", {
  geno <- matrix(rep(0:2, 16), 6)
  chromosome <- c("X", "X", "PAR1", "PAR1", "X_PAR1", "X_PAR1", "1", "1")
  test_gt <- make_odd_gt(geno,
    chromosome = chromosome, position = rep(c(100L, 5000L), 4),
    sex = rep(c("female", "male"), 3),
    population = rep(c("a", "b"), each = 3)
  )
  test_gt <- suppressMessages(gt_set_chromosome_types(test_gt,
    par = data.frame(chromosome = "X", start = 1, end = 1000)
  ))
  windows <- suppressMessages(windows_pop_tajimas_d(test_gt,
    window_size = 2, step_size = 2, size_unit = "snp", sex_chromosomes = TRUE
  ))
  expect_setequal(
    unique(as.character(windows$chromosome)), c(unique(chromosome), "X_PAR1_1")
  )
})

test_that("missing values in the loci table are exported", {
  geno <- rbind(c(0, 1, 2), c(1, NA, 0))
  test_gt <- make_odd_gt(geno)
  loci <- show_loci(test_gt)
  loci$chromosome[2] <- NA
  loci$position[3] <- NA
  loci$genetic_dist[1] <- NA
  attr(test_gt$genotypes, "loci") <- loci
  ped <- gt_as_plink(test_gt, file = tempfile(fileext = ".ped"), type = "ped")
  map <- read.table(sub("ped$", "map", ped), colClasses = "character")
  expect_identical(map[[1]], c("1", "0", "1"))
  expect_identical(map[[4]], c("1000", "2000", "0"))
  expect_identical(map[[3]][1], "0")
  vcf <- gt_as_vcf(test_gt, file = tempfile(fileext = ".vcf"))
  body <- grep("^#", readLines(vcf), invert = TRUE, value = TRUE)
  body <- do.call(rbind, strsplit(body, "\t"))
  expect_identical(body[, 1], c("1", ".", "1"))
  expect_identical(body[, 2], c("1000", "2000", "."))
  expect_identical(body[, 11], c("0/1", "./.", "0/0"))
  # positions in Mb
  loci$position <- c(0.001, 0.002, NA)
  attr(test_gt$genotypes, "loci") <- loci
  vcf <- gt_as_vcf(test_gt, file = tempfile(fileext = ".vcf"))
  body <- grep("^#", readLines(vcf), invert = TRUE, value = TRUE)
  expect_identical(
    vapply(strsplit(body, "\t"), `[`, "", 2), c("0.001", "0.002", ".")
  )
})

test_that("loci columns with missing values only are exported to VCF", {
  test_gt <- make_odd_gt(rbind(c(0, 1), c(2, 1)))
  columns <- c("chromosome", "position", "name", "allele_ref", "allele_alt")
  complete <- c("1", "1000", "l1", "A", "G")
  for (i in seq_along(columns)) {
    loci <- show_loci(test_gt)
    loci[[columns[i]]] <- NA
    this_gt <- test_gt
    attr(this_gt$genotypes, "loci") <- loci
    vcf <- gt_as_vcf(this_gt, file = tempfile(fileext = ".vcf"))
    body <- grep("^#", readLines(vcf), invert = TRUE, value = TRUE)
    expected <- complete
    expected[i] <- "."
    expect_identical(strsplit(body[1], "\t")[[1]][1:5], expected)
    expect_identical(strsplit(body[1], "\t")[[1]][10:11], c("0/0", "1/1"))
  }
})

test_that("parents stored as factors are written to ped files", {
  test_gt <- make_odd_gt(rbind(c(0, 1), c(1, 2)))
  test_gt$paternal_ID <- factor(c("f1", "f2"))
  test_gt$maternal_ID <- factor(c("m1", "m2"))
  ped <- gt_as_plink(test_gt, file = tempfile(fileext = ".ped"), type = "ped")
  parents <- do.call(rbind, strsplit(readLines(ped), " "))[, 3:4]
  expect_identical(parents, cbind(c("f1", "f2"), c("m1", "m2")))
})

test_that("xgboost imputes pseudohaploids with homozygotes only", {
  skip_if_not_installed("xgboost")
  set.seed(23)
  n <- 40
  geno <- matrix(rbinom(n * 20, 2, 0.5), n)[, rep(1:20, each = 2)]
  pseudo <- seq_len(n) <= 15
  geno[pseudo, ] <- 2 * (geno[pseudo, ] > 0)
  geno[runif(length(geno)) < 0.05] <- NA
  # the last locus is alone on its chromosome
  test_gt <- make_odd_gt(geno, chromosome = c(rep("1", 39), "2"))
  geno[1, 40] <- NA
  test_gt <- suppressMessages(gt_pseudohaploid(test_gt))
  expect_true(is_pseudohaploid(test_gt))
  imputed <- suppressMessages(gt_impute_xgboost(test_gt, n_cores = 1))
  gt_set_imputed(imputed, TRUE)
  values <- show_genotypes(imputed)
  expect_false(anyNA(values))
  expect_true(all(values[pseudo, ] %in% c(0, 2)))
  typed <- !is.na(show_genotypes(test_gt))
  expect_equal(values[typed], show_genotypes(test_gt)[typed])
})

test_that("F_ROH uses the length of the genome given for all individuals", {
  set.seed(28)
  n <- 6
  geno <- matrix(2 * rbinom(n * 40, 1, 0.5), n)
  geno[2, c(8, 30)] <- 1
  test_gt <- make_odd_gt(geno,
    chromosome = rep(c("1", "X"), each = 20),
    sex = rep(c("female", "male"), n / 2)
  )
  roh <- suppressMessages(windows_indiv_roh(test_gt,
    window_snp = 3, min_snp = 2, min_kb = 0, window_missing = 0,
    window_het = 0, sex_chromosomes = TRUE
  ))
  froh <- gt_roh_froh(roh, genome_length = 1e5)
  total <- vapply(test_gt$id, function(i) {
    sum(roh$length_bp[roh$id == i])
  }, numeric(1))
  expect_equal(froh$froh, unname(total) / 1e5)
})

test_that("the last variant of a VCF is read without a final newline", {
  vcf <- write_merge_vcf(
    c("i1", "i2"),
    data.frame(chrom = "1", pos = c(10, 20), id = ".", ref = "A", alt = "G"),
    matrix(c("0/0", "0/1", "1/1", "0/1"), 2)
  )
  cut_vcf <- tempfile(fileext = ".vcf")
  cat(paste(readLines(vcf), collapse = "\n"), file = cut_vcf)
  test_gt <- gen_tibble(cut_vcf,
    backingfile = tempfile("cut_"), quiet = TRUE, parser = "cpp"
  )
  expect_equal(show_genotypes(test_gt), matrix(c(0, 2, 1, 1), 2),
    ignore_attr = TRUE
  )
  # (vcfR drops the last variant, so that parser refuses the file)
  skip_if_not_installed("vcfR")
  expect_error(
    gen_tibble(cut_vcf,
      backingfile = tempfile("cut_"), quiet = TRUE, parser = "vcfR"
    ),
    "does not end with a newline"
  )
})

test_that("sex chromosomes are handled with a single individual, or none", {
  set.seed(29)
  n <- 6
  chromosome <- rep(c("1", "X", "Y", "MT"), each = 4)
  sex <- rep(c("female", "male"), n / 2)
  geno <- matrix(2 * rbinom(n * 16, 1, 0.5), n)
  geno[sex == "female", 1:8] <- rbinom(3 * 8, 2, 0.5)
  geno[sex == "female", chromosome == "Y"] <- NA
  test_gt <- make_odd_gt(geno, chromosome = chromosome, sex = sex)
  for (rows in list(integer(0), 2L)) {
    few <- test_gt[rows, ]
    fixed <- suppressMessages(gt_fix_sex_genotypes(few))
    # (these genotypes have nothing to fix)
    expect_equal(show_genotypes(fixed), geno[rows, , drop = FALSE],
      ignore_attr = TRUE
    )
    expect_equal(nrow(suppressMessages(qc_report_indiv(few))), length(rows))
    expect_equal(nrow(suppressMessages(qc_report_loci(few))), 16)
    expect_length(suppressMessages(loci_hwe(few)), 16)
    expect_equal(nrow(suppressMessages(pairwise_king(few))), 0)
    vcf <- suppressMessages(gt_as_vcf(few, tempfile(fileext = ".vcf")))
    body <- grep("^#", readLines(vcf), invert = TRUE, value = TRUE)
    expect_length(body, 16)
    expect_true(all(lengths(strsplit(body, "\t")) == 9 + length(rows)))
  }
  expect_error(
    suppressMessages(indiv_sex_check(test_gt[0, ])),
    "at least one polymorphic locus on the X"
  )
})
