# Hand-verified tests for sex-aware loci_alt_freq(), loci_maf(), and
# loci_missingness() across XY, ZW, PAR, MT, grouped/ungrouped, non-diploid,
# phased, dosage, and PLINK fixture datasets.

test_that("XY, PAR, and MT frequencies and missingness match hand values", {
  # 4 individuals with known sex (2 males, 2 females) and 6 loci covering
  # autosome, PAR1, PAR-on-X (declared via par), X, Y, and MT, including
  # missing calls, male het haploid calls (1 on X/Y), female spurious Y call
  # (0), and MT het haploid call (1)
  geno <- rbind(
    # m1: auto=1, PAR1=1, X_par=1, X=0,  Y=2,  MT=0
    c(1, 1, 1, 0, 2, 0),
    # m2: auto=2, PAR1=2, X_par=2, X=1*, Y=1*, MT=2  (* = het haploid -> NA)
    c(2, 2, 2, 1, 1, 2),
    # f1: auto=0, PAR1=1, X_par=1, X=1,  Y=0#, MT=1* (# = female Y -> excluded)
    c(0, 1, 1, 1, 0, 1),
    # f2: auto=NA, PAR1=0, X_par=0, X=2, Y=NA, MT=NA
    c(NA, 0, 0, 2, NA, NA)
  )
  loci <- data.frame(
    name = c("a1", "p1", "xp1", "x1", "y1", "m1"),
    chromosome = c("1", "PAR1", "X", "X", "Y", "MT"),
    position = as.integer(c(100, 200, 1000, 5e6, 300, 400)),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  meta <- data.frame(
    id = c("m1", "m2", "f1", "f2"),
    sex = c("male", "male", "female", "female")
  )
  gt <- gen_tibble(
    geno,
    loci = loci, indiv_meta = meta,
    backingfile = tempfile(), quiet = TRUE
  ) |>
    gt_set_chromosome_types(par = "b37")

  # xp1 (pos 1000 on X) is in PAR1 of b37 -> diploid like PAR1
  expect_identical(
    as.character(loci_chromosome_types(gt)),
    c("autosome", "PAR", "PAR", "X", "Y", "MT")
  )

  # Hand-verified counts & rates:
  # a1  (auto): alt = 1+2+0 = 3, valid = 6, freq = 0.5, miss = 1/4
  # p1  (PAR):  alt = 1+2+1+0 = 4, valid = 8, freq = 0.5, miss = 0/4
  # xp1 (PAR):  alt = 1+2+1+0 = 4, valid = 8, freq = 0.5, miss = 0/4
  # x1  (X):    m1(0)->(0,1), m2(1)->NA, f1(1)->(1,2), f2(2)->(2,2)
  #             alt = 3, valid = 5, freq = 0.6, maf = 0.4, miss = 1/4
  # y1  (Y):    m1(2)->(1,1), m2(1)->NA, f1/f2 excluded
  #             alt = 1, valid = 1, freq = 1.0, maf = 0.0, miss = 1/2
  # m1  (MT):   m1(0)->(0,1), m2(2)->(1,1), f1(1)->NA, f2(NA)->NA
  #             alt = 1, valid = 2, freq = 0.5, maf = 0.5, miss = 2/4
  exp_alt <- c(3, 4, 4, 3, 1, 1)
  exp_valid <- c(6, 8, 8, 5, 1, 2)
  exp_freq <- exp_alt / exp_valid
  exp_maf <- pmin(exp_freq, 1 - exp_freq)
  exp_miss_n <- c(1L, 0L, 0L, 1L, 1L, 2L)
  exp_miss <- c(0.25, 0, 0, 0.25, 0.5, 0.5)

  # all sexes known -> no messages
  expect_no_message(counts <- loci_alt_freq(gt, as_counts = TRUE))
  expect_identical(counts, cbind(n_alt = exp_alt, n_valid = exp_valid))
  expect_no_message(freq <- loci_alt_freq(gt))
  expect_equal(freq, exp_freq)
  expect_no_message(maf <- loci_maf(gt))
  expect_equal(maf, exp_maf)
  expect_no_message(miss_n <- loci_missingness(gt, as_counts = TRUE))
  expect_identical(miss_n, exp_miss_n)
  expect_no_message(miss <- loci_missingness(gt))
  expect_equal(miss, exp_miss)

  # small block_size and 2 cores give identical results
  expect_identical(loci_alt_freq(gt, block_size = 2, n_cores = 1), freq)
  expect_identical(loci_alt_freq(gt, block_size = 2, n_cores = 2), freq)
  expect_identical(
    loci_alt_freq(gt, as_counts = TRUE, block_size = 2, n_cores = 2),
    counts
  )
  expect_identical(loci_maf(gt, block_size = 2, n_cores = 2), maf)
  expect_identical(
    loci_missingness(gt, as_counts = TRUE, block_size = 2, n_cores = 2),
    miss_n
  )
  expect_identical(loci_missingness(gt, block_size = 2, n_cores = 2), miss)

  # escape hatch: declaring X, Y, MT as autosomes restores diploid behaviour
  auto_gt <- gt_set_chromosome_types(
    gt,
    types = c(X = "autosome", Y = "autosome", MT = "autosome")
  )
  expect_no_message(auto_freq <- loci_alt_freq(auto_gt))
  expect_equal(
    auto_freq,
    colSums(geno, na.rm = TRUE) / (2 * colSums(!is.na(geno)))
  )
  expect_no_message(auto_miss <- loci_missingness(auto_gt))
  expect_equal(auto_miss, colMeans(is.na(geno)))
})

test_that("interleaved chromosome order preserves exact locus positions", {
  # 10 loci in interleaved order across Y, 1, MT, X, PAR1 to test loci4 and
  # remainder loops per class
  geno <- rbind(
    c(2, 1, 0, 2, 1, 0, 0, 2, 2, 0), # male
    c(0, 2, 2, 1, 1, 2, 2, 1, 0, 2)  # female (Y=0 and Y=1 excluded)
  )
  loci <- data.frame(
    name = paste0("s", 1:10),
    chromosome = c("Y", "1", "MT", "X", "PAR1", "1", "X", "Y", "MT", "1"),
    position = seq_len(10) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  meta <- data.frame(id = c("m1", "f1"), sex = c("male", "female"))
  gt <- gen_tibble(
    geno,
    loci = loci, indiv_meta = meta,
    backingfile = tempfile(), quiet = TRUE
  )
  # Hand-verified counts per locus across the interleaved chromosomes
  exp_alt <- c(1, 3, 1, 2, 2, 2, 2, 1, 1, 2)
  exp_valid <- c(1, 4, 2, 3, 4, 4, 3, 1, 2, 4)
  for (bs in c(1L, 2L, 3L, 5L, 100L)) {
    expect_identical(
      loci_alt_freq(gt, as_counts = TRUE, block_size = bs, n_cores = 2),
      cbind(n_alt = exp_alt, n_valid = exp_valid)
    )
    expect_equal(
      loci_alt_freq(gt, block_size = bs, n_cores = 2),
      exp_alt / exp_valid
    )
    expect_identical(
      loci_missingness(gt, as_counts = TRUE, block_size = bs, n_cores = 2),
      rep(0L, 10)
    )
  }
})

test_that("ZW system treats females as hemizygous and excludes unknown sex", {
  # 3 birds: female (ZW), male (ZZ), unknown sex
  # columns: auto, Z, W, Z2, MT
  geno <- rbind(
    c(1, 2, 0, 1, 2), # female: Z hemi, W hemi, Z2 het->NA, MT hemi
    c(2, 1, 2, 2, 0), # male:   Z dip,  W excl, Z2 dip,     MT hemi
    c(0, 1, 0, 1, 2)  # NA sex: Z excl, W excl, Z2 excl,    MT hemi
  )
  loci <- data.frame(
    name = c("a1", "z1", "w1", "z2", "mt1"),
    chromosome = c("1", "Z", "W", "Z", "MT"),
    position = seq_len(5) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  meta <- data.frame(id = c("f1", "m1", "u1"), sex = c("female", "male", NA))
  gt <- gen_tibble(
    geno,
    loci = loci, indiv_meta = meta,
    backingfile = tempfile(), quiet = TRUE
  )

  # a1:  (1+2+0)/6 = 3/6; miss 0/3
  # z1:  f1(1,1) + m1(1,2), u1 excluded = 2/3; miss 0/2
  # w1:  f1(0,1), m1/u1 excluded = 0/1; miss 0/1
  # z2:  f1(het->NA) + m1(2,2), u1 excluded = 2/2; miss 1/2
  # mt1: f1(1,1) + m1(0,1) + u1(1,1) = 2/3; miss 0/3
  msg_re <- paste0(
    "1 of 3 individuals has unknown sex and was ignored on Z/W ",
    "\\(see indiv_sex_check\\(\\) and gt_assign_sex\\(\\)\\)"
  )
  expect_message(
    counts <- loci_alt_freq(gt, as_counts = TRUE),
    msg_re
  )
  expect_identical(
    counts,
    cbind(n_alt = c(3, 2, 0, 2, 2), n_valid = c(6, 3, 1, 2, 3))
  )
  expect_message(
    miss <- loci_missingness(gt),
    msg_re
  )
  expect_equal(miss, c(0, 0, 0, 0.5, 0))
})

test_that("grouped stats handle mixed-sex, single-sex, and empty groups", {
  # pop1: 1 male + 1 female
  # pop2: 2 females only (Y has 0 eligible individuals!)
  # pop3: 2 males only
  # pop4: empty factor level (.drop = FALSE)
  geno <- rbind(
    c(1, 2, 2, 0),  # pop1 male:   a=1, X=2,  Y=2,  MT=0
    c(0, 1, 0, 2),  # pop1 female: a=0, X=1,  Y=0*, MT=2  (* excluded)
    c(2, 0, 2, 1),  # pop2 female: a=2, X=0,  Y=2*, MT=1# (# het -> NA)
    c(NA, 2, NA, 0), # pop2 female: a=NA, X=2, Y=NA*, MT=0
    c(2, 1, 0, 2),  # pop3 male:   a=2, X=1#, Y=0,  MT=2
    c(0, 0, NA, 2)  # pop3 male:   a=0, X=0,  Y=NA, MT=2
  )
  loci <- data.frame(
    name = c("a1", "x1", "y1", "mt1"),
    chromosome = c("1", "X", "Y", "MT"),
    position = seq_len(4) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  meta <- data.frame(
    id = paste0("i", 1:6),
    sex = c("male", "female", "female", "female", "male", "male"),
    population = factor(
      c("pop1", "pop1", "pop2", "pop2", "pop3", "pop3"),
      levels = c("pop1", "pop2", "pop3", "pop4")
    ),
    region = c("r1", "r1", "r2", "r2", "r1", "r1")
  )
  gt <- gen_tibble(
    geno,
    loci = loci, indiv_meta = meta,
    backingfile = tempfile(), quiet = TRUE
  )
  grp <- dplyr::group_by(gt, population, .drop = FALSE)

  # Expected per-group values:
  # pop1: a=1/4, X=(1+1)/3=2/3, Y=1/1=1, MT=1/2
  #       miss: a=0, X=0, Y=0/1=0, MT=0
  # pop2 (females only): a=2/2=1, X=(0+2)/4=0.5, Y=0/0->NA, MT=0/1=0
  #       miss: a=0.5, X=0, Y=NaN (count 0), MT=0.5
  # pop3 (males only): a=2/4=0.5, X=0/1=0, Y=0/1=0, MT=2/2=1
  #       miss: a=0, X=0.5, Y=0.5, MT=0
  # pop4 (empty): all freq NA (counts 0), all miss NaN (counts 0)
  exp_freq_mat <- cbind(
    pop1 = c(0.25, 2 / 3, 1, 0.5),
    pop2 = c(1, 0.5, NA_real_, 0),
    pop3 = c(0.5, 0, 0, 1),
    pop4 = rep(NA_real_, 4)
  )
  exp_maf_mat <- pmin(exp_freq_mat, 1 - exp_freq_mat)
  exp_miss_mat <- cbind(
    pop1 = c(0, 0, 0, 0),
    pop2 = c(0.5, 0, NaN, 0.5),
    pop3 = c(0, 0.5, 0.5, 0),
    pop4 = rep(NaN, 4)
  )
  exp_miss_cnt <- cbind(
    pop1 = c(0, 0, 0, 0),
    pop2 = c(1, 0, 0, 1),
    pop3 = c(0, 1, 1, 0),
    pop4 = c(0, 0, 0, 0)
  )

  # matrix output
  f_mat <- loci_alt_freq(grp, type = "matrix")
  expect_equal(unname(unclass(f_mat)), unname(exp_freq_mat))
  # confirm Y in pop2 is NA (not NaN)
  expect_true(is.na(f_mat["y1", "pop2"]) && !is.nan(f_mat["y1", "pop2"]))

  c_mat <- loci_alt_freq(grp, as_counts = TRUE, type = "matrix")
  expect_equal(
    unname(unclass(c_mat$n_valid)),
    unname(cbind(c(4, 3, 1, 2), c(2, 4, 0, 1), c(4, 1, 1, 2), rep(0, 4)))
  )

  m_mat <- loci_maf(grp, type = "matrix")
  expect_equal(unname(unclass(m_mat)), unname(exp_maf_mat))

  ms_mat <- loci_missingness(grp, type = "matrix")
  expect_equal(unname(unclass(ms_mat)), unname(exp_miss_mat))
  expect_true(is.nan(ms_mat["y1", "pop2"]))

  msc_mat <- loci_missingness(grp, as_counts = TRUE, type = "matrix")
  expect_equal(unname(unclass(msc_mat)), unname(exp_miss_cnt))

  # list output matches group_map() identically
  expect_equal(
    loci_alt_freq(grp, type = "list"),
    dplyr::group_map(grp, ~ loci_alt_freq(.x))
  )
  expect_equal(
    loci_alt_freq(grp, as_counts = TRUE, type = "list"),
    dplyr::group_map(grp, ~ loci_alt_freq(.x, as_counts = TRUE))
  )
  expect_equal(
    loci_maf(grp, type = "list"),
    dplyr::group_map(grp, ~ loci_maf(.x))
  )
  expect_equal(
    loci_missingness(grp, type = "list"),
    dplyr::group_map(grp, ~ loci_missingness(.x))
  )
  expect_equal(
    loci_missingness(grp, as_counts = TRUE, type = "list"),
    lapply(
      dplyr::group_map(grp, ~ loci_missingness(.x, as_counts = TRUE)),
      as.numeric
    )
  )

  # tidy output (by_locus = TRUE in C++) matches pivoted matrix
  f_tidy <- loci_alt_freq(grp, type = "tidy")
  expect_equal(f_tidy$value, as.vector(t(exp_freq_mat)))
  c_tidy <- loci_alt_freq(grp, as_counts = TRUE, type = "tidy")
  expect_equal(c_tidy$n_alt, as.vector(t(unclass(c_mat$n_alt))))
  expect_equal(c_tidy$n_valid, as.vector(t(unclass(c_mat$n_valid))))
  m_tidy <- loci_maf(grp, type = "tidy")
  expect_equal(m_tidy$value, as.vector(t(exp_maf_mat)))
  ms_tidy <- loci_missingness(grp, type = "tidy")
  expect_equal(ms_tidy$value, as.vector(t(exp_miss_mat)))
  msc_tidy <- loci_missingness(grp, as_counts = TRUE, type = "tidy")
  expect_equal(msc_tidy$value, as.vector(t(exp_miss_cnt)))

  # 1 vs 2 cores and small block_size
  expect_identical(
    loci_alt_freq(grp, n_cores = 1, block_size = 2),
    loci_alt_freq(grp, n_cores = 2, block_size = 2)
  )
  expect_identical(
    loci_missingness(grp, n_cores = 1, block_size = 2),
    loci_missingness(grp, n_cores = 2, block_size = 2)
  )

  # multiple grouping variables
  grp2 <- dplyr::group_by(gt, population, region)
  expect_equal(
    loci_alt_freq(grp2, type = "tidy")$value,
    as.vector(t(exp_freq_mat[, 1:3]))
  )
  expect_equal(
    loci_missingness(grp2, type = "tidy")$value,
    as.vector(t(exp_miss_mat[, 1:3]))
  )
})

test_that("missing sex column, vctrs_bigSNP, MT-only, and mixed XY/ZW work", {
  geno <- rbind(c(1, 0, 2, 2), c(2, 1, 0, 1))
  loci <- data.frame(
    name = c("a1", "x1", "y1", "mt1"),
    chromosome = c("1", "X", "Y", "MT"),
    position = seq_len(4) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  meta <- data.frame(id = c("i1", "i2"))
  gt <- gen_tibble(
    geno,
    loci = loci, indiv_meta = meta,
    backingfile = tempfile(), quiet = TRUE
  )

  # no sex column: message once per call, excluded on BOTH X and Y, hap MT
  expect_message(
    f_nosex <- loci_alt_freq(gt),
    "No 'sex' column found: all 2 individuals were ignored on X/Y"
  )
  expect_equal(f_nosex, c(3 / 4, NA_real_, NA_real_, 1))
  expect_message(
    c_nosex <- loci_alt_freq(gt, as_counts = TRUE),
    "No 'sex' column found: all 2 individuals were ignored on X/Y"
  )
  expect_identical(
    c_nosex,
    cbind(n_alt = c(3, 0, 0, 1), n_valid = c(4, 0, 0, 1))
  )
  expect_message(
    maf_nosex <- loci_maf(gt),
    "No 'sex' column found"
  )
  expect_equal(maf_nosex, c(0.25, NA_real_, NA_real_, 0))
  expect_message(
    miss_nosex <- loci_missingness(gt),
    "No 'sex' column found"
  )
  expect_equal(miss_nosex, c(0, NaN, NaN, 0.5))
  expect_message(
    miss_cnt_nosex <- loci_missingness(gt, as_counts = TRUE),
    "No 'sex' column found"
  )
  expect_identical(miss_cnt_nosex, c(0L, 0L, 0L, 1L))

  # all-unknown sex column on X-only: NA freq/MAF, 0 counts, NaN missingness
  x_only_gt <- gt |> select_loci(2)
  x_only_gt$sex <- c(NA_character_, NA_character_)
  expect_message(
    fx_na <- loci_alt_freq(x_only_gt),
    "All 2 individuals have unknown sex and were ignored on X"
  )
  expect_identical(fx_na, NA_real_)
  expect_message(
    cx_na <- loci_alt_freq(x_only_gt, as_counts = TRUE),
    "All 2 individuals have unknown sex and were ignored on X"
  )
  expect_identical(cx_na, cbind(n_alt = 0, n_valid = 0))
  expect_message(
    mafx_na <- loci_maf(x_only_gt),
    "All 2 individuals have unknown sex and were ignored on X"
  )
  expect_identical(mafx_na, NA_real_)
  expect_message(
    missx_na <- loci_missingness(x_only_gt),
    "All 2 individuals have unknown sex and were ignored on X"
  )
  expect_true(is.nan(missx_na))
  expect_message(
    missx_cnt <- loci_missingness(x_only_gt, as_counts = TRUE),
    "All 2 individuals have unknown sex and were ignored on X"
  )
  expect_identical(missx_cnt, 0L)

  # vctrs_bigSNP passed directly (e.g. gt$genotypes): mentions genotypes column
  expect_message(
    f_col <- loci_alt_freq(gt$genotypes),
    "Sex is not available on the genotypes column alone: all 2 individuals were ignored on X/Y" # nolint: line_length_linter.
  )
  expect_identical(f_col, f_nosex)
  expect_message(
    miss_col <- loci_missingness(gt$genotypes),
    "Sex is not available on the genotypes column alone"
  )
  expect_identical(miss_col, miss_nosex)

  # MT-only + autosome: NO message needed (even without sex column or on col)
  mt_gt <- gt |> select_loci(c(1, 4))
  expect_no_message(f_mt <- loci_alt_freq(mt_gt))
  expect_equal(f_mt, c(3 / 4, 1))
  expect_no_message(f_mt_col <- loci_alt_freq(mt_gt$genotypes))
  expect_identical(f_mt_col, f_mt)
  expect_no_message(miss_mt <- loci_missingness(mt_gt))
  expect_equal(miss_mt, c(0, 0.5))

  # both XY and ZW in the same gen_tibble is an error
  loci_mix <- loci
  loci_mix$chromosome <- c("1", "X", "W", "MT")
  mix_gt <- gen_tibble(
    geno,
    loci = loci_mix, indiv_meta = meta,
    backingfile = tempfile(), quiet = TRUE
  )
  expect_error(loci_alt_freq(mix_gt), "both X/Y and Z/W")
  expect_error(loci_missingness(mix_gt), "both X/Y and Z/W")
})

test_that("single individual on X, Y, MT gives exact counts and rates", {
  geno <- rbind(
    c(1, 1, 2, 1), # male: het haploid on X and MT, alt on Y
    c(0, 1, 2, 0)  # female: het on X, spurious 2 on Y (excluded), ref on MT
  )
  loci <- data.frame(
    name = c("a1", "x1", "y1", "mt1"),
    chromosome = c("1", "X", "Y", "MT"),
    position = seq_len(4) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  meta <- data.frame(id = c("m1", "f1"), sex = c("male", "female"))
  gt <- gen_tibble(
    geno,
    loci = loci, indiv_meta = meta,
    backingfile = tempfile(), quiet = TRUE
  )

  one_m <- gt |> dplyr::filter(id == "m1")
  expect_identical(
    loci_alt_freq(one_m, as_counts = TRUE),
    cbind(n_alt = c(1, 0, 1, 0), n_valid = c(2, 0, 1, 0))
  )
  expect_identical(loci_alt_freq(one_m), c(0.5, NA_real_, 1, NA_real_))
  expect_identical(loci_missingness(one_m, as_counts = TRUE), c(0L, 1L, 0L, 1L))
  expect_identical(loci_missingness(one_m), c(0, 1, 0, 1))

  one_f <- gt |> dplyr::filter(id == "f1")
  expect_identical(
    loci_alt_freq(one_f, as_counts = TRUE),
    cbind(n_alt = c(0, 1, 0, 0), n_valid = c(2, 2, 0, 1))
  )
  expect_identical(loci_alt_freq(one_f), c(0, 0.5, NA_real_, 0))
  expect_identical(loci_missingness(one_f, as_counts = TRUE), c(0L, 0L, 0L, 0L))
  expect_equal(loci_missingness(one_f), c(0, 0, NaN, 0))
})

test_that("pseudohaploid, true haploid, mixed, and polyploid sex stats work", {
  loci <- data.frame(
    name = c("a1", "x1", "y1", "mt1"),
    chromosome = c("1", "X", "Y", "MT"),
    position = seq_len(4) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  meta <- data.frame(id = c("m1", "f1"), sex = c("male", "female"))

  # 1. Pseudohaploid (0/2 coded everywhere, ploidy 1)
  ph_geno <- rbind(c(2, 2, 2, 0), c(0, 2, 0, 2))
  ph_gt <- suppressMessages(
    gen_tibble(
      ph_geno,
      loci = loci, indiv_meta = meta,
      backingfile = tempfile(), quiet = TRUE
    ) |>
      gt_pseudohaploid()
  )
  # a1: (1+0)/2; x1: male(1,1)+female(1,1)=2/2; y1: male(1,1), f excl; mt1: 1/2
  expect_identical(
    loci_alt_freq(ph_gt, as_counts = TRUE),
    cbind(n_alt = c(1, 2, 1, 1), n_valid = c(2, 2, 1, 2))
  )
  expect_equal(loci_missingness(ph_gt), c(0, 0, 0, 0))

  # 2. True haploid (ploidy = 1, 0/1 coded: 1 is ALT, NOT het haploid!)
  hap_geno <- rbind(c(1, 1, 1, 1), c(0, 1, 0, 0))
  hap_gt <- gen_tibble(
    hap_geno,
    loci = loci, indiv_meta = meta, ploidy = 1,
    backingfile = tempfile(), quiet = TRUE
  )
  expect_identical(
    loci_alt_freq(hap_gt, as_counts = TRUE),
    cbind(n_alt = c(1, 2, 1, 1), n_valid = c(2, 2, 1, 2))
  )
  expect_equal(loci_missingness(hap_gt), c(0, 0, 0, 0))

  # 3. Polyploid (tetraploid, haploid calls stored as 0/4; 1/2/3 het -> NA)
  poly_geno <- rbind(c(3, 4, 4, 2), c(1, 2, 0, 4))
  poly_gt <- gen_tibble(
    poly_geno,
    loci = loci, indiv_meta = meta, ploidy = 4,
    backingfile = tempfile(), quiet = TRUE
  )
  # a1: (3+1)/8; x1: male 4->(1,1), female 2->(2,4) => 3/5;
  # y1: male 4->(1,1), female excl => 1/1;
  # mt1: male 2(het->NA), female 4->(1,1) => 1/1, miss = 1/2
  expect_identical(
    loci_alt_freq(poly_gt, as_counts = TRUE),
    cbind(n_alt = c(4, 3, 1, 1), n_valid = c(8, 5, 1, 1))
  )
  expect_equal(loci_missingness(poly_gt), c(0, 0, 0, 0.5))

  # 4. Mixed diploid + pseudohaploid in the same gen_tibble
  mix_geno <- rbind(
    c(1, 2, 2, 0), # diploid male (ploidy 2)
    c(2, 2, 0, 2)  # pseudohaploid female (ploidy 1, 0/2)
  )
  mix_gt <- suppressMessages(
    gen_tibble(
      mix_geno,
      loci = loci, indiv_meta = meta,
      backingfile = tempfile(), quiet = TRUE
    ) |>
      gt_pseudohaploid()
  )
  # diploid male: a(1,2), X(1,1), Y(1,1), MT(0,1)
  # pseudo female: a(1,1), X(1,1), Y(excl), MT(1,1)
  expect_identical(
    loci_alt_freq(mix_gt, as_counts = TRUE),
    cbind(n_alt = c(2, 2, 1, 1), n_valid = c(3, 2, 1, 2))
  )
})

test_that("phased genotypes and continuous dosages work on sex chromosomes", {
  # Phased genotypes from VCF: male haploid on X, Y, MT; female diploid on X
  vcf_path <- write_merge_vcf(
    c("m1", "f1"),
    data.frame(
      chrom = c("1", "X", "Y", "MT"),
      pos = c(10, 20, 30, 40),
      id = c("a1", "x1", "y1", "mt1"),
      ref = "A",
      alt = "G"
    ),
    rbind(
      c("0|1", "1|1"),
      c("1", "0|1"),
      c("1", "."),
      c("0", "1")
    )
  )
  phased_gt <- gen_tibble(
    vcf_path,
    backingfile = tempfile(), phased = TRUE, quiet = TRUE
  )
  phased_gt$sex <- c("male", "female")
  expect_true(is_phased(phased_gt))
  # a1: (1+2)/4; x1: m1(1,1)+f1(1,2)=2/3; y1: m1(1,1), f1 excl; mt1: (0+1)/2
  expect_identical(
    loci_alt_freq(phased_gt, as_counts = TRUE),
    cbind(n_alt = c(3, 2, 1, 1), n_valid = c(4, 3, 1, 2))
  )
  expect_equal(loci_missingness(phased_gt), c(0, 0, 0, 0))

  # Continuous dosages fallback (!has_int_codes)
  dos_gt <- gen_tibble(
    rbind(c(0, 2, 2, 0), c(2, 1, 0, 2)),
    loci = data.frame(
      name = c("a1", "x1", "y1", "mt1"),
      chromosome = c("1", "X", "Y", "MT"),
      position = seq_len(4) * 100L,
      genetic_dist = 0,
      allele_ref = "A",
      allele_alt = "G"
    ),
    indiv_meta = data.frame(id = c("m1", "f1"), sex = c("male", "female")),
    backingfile = tempfile(), quiet = TRUE
  )
  # switch code256 to CODE_DOSAGE (non-integer codes) to exercise dosage_sums
  fbm <- .gt_get_fbm(dos_gt)
  fbm$code256 <- bigsnpr::CODE_DOSAGE
  # raw bytes 0, 1, 2 still decode to 0, 1, 2 in CODE_DOSAGE
  expect_equal(
    loci_alt_freq(dos_gt, as_counts = TRUE),
    cbind(n_alt = c(2, 2, 1, 1), n_valid = c(4, 3, 1, 2))
  )
  expect_equal(loci_missingness(dos_gt), c(0, 0, 0, 0))
})

test_that("sexcheck.bed excludes unknown sex on both X and Y", {
  sex_gt <- gen_tibble(
    test_path("testdata", "plink_sexcheck", "sexcheck.bed"),
    backingfile = tempfile(), quiet = TRUE
  )
  geno <- show_genotypes(sex_gt)
  types <- as.character(loci_chromosome_types(sex_gt))
  sex <- .gt_sex(sex_gt) # 1 = male, 2 = female, NA = unknown (ind18)

  # Direct R reference:
  # - auto: diploid for all (including unknown sex)
  # - X: males hemizygous (0/2 -> 0/1, het 1 -> NA), females diploid, NA excl
  # - Y: males hemizygous (het 1 -> NA), females & NA excluded
  # - MT: all hemizygous (0/2 -> 0/1, het 1 -> NA, including unknown sex)
  n_loci <- ncol(geno)
  ref_alt <- numeric(n_loci)
  ref_valid <- numeric(n_loci)
  ref_miss_n <- integer(n_loci)
  ref_miss <- numeric(n_loci)
  is_male <- sex %in% 1L
  is_female <- sex %in% 2L
  for (j in seq_len(n_loci)) {
    g <- geno[, j]
    tp <- types[j]
    if (tp == "autosome") {
      ref_alt[j] <- sum(g, na.rm = TRUE)
      ref_valid[j] <- 2 * sum(!is.na(g))
      ref_miss_n[j] <- sum(is.na(g))
      ref_miss[j] <- ref_miss_n[j] / length(g)
    } else if (tp == "X") {
      gm <- g[is_male]
      gm[gm == 1] <- NA
      gf <- g[is_female]
      ref_alt[j] <- sum(gm, na.rm = TRUE) / 2 + sum(gf, na.rm = TRUE)
      ref_valid[j] <- sum(!is.na(gm)) + 2 * sum(!is.na(gf))
      ref_miss_n[j] <- sum(is.na(gm)) + sum(is.na(gf))
      ref_miss[j] <- ref_miss_n[j] / (length(gm) + length(gf))
    } else if (tp == "Y") {
      gm <- g[is_male]
      gm[gm == 1] <- NA
      ref_alt[j] <- sum(gm, na.rm = TRUE) / 2
      ref_valid[j] <- sum(!is.na(gm))
      ref_miss_n[j] <- sum(is.na(gm))
      ref_miss[j] <- ref_miss_n[j] / length(gm)
    } else if (tp == "MT") {
      gh <- g
      gh[gh == 1] <- NA
      ref_alt[j] <- sum(gh, na.rm = TRUE) / 2
      ref_valid[j] <- sum(!is.na(gh))
      ref_miss_n[j] <- sum(is.na(gh))
      ref_miss[j] <- ref_miss_n[j] / length(gh)
    }
  }
  ref_freq <- ifelse(ref_valid > 0, ref_alt / ref_valid, NA_real_)
  ref_maf <- pmin(ref_freq, 1 - ref_freq)

  msg_re <- paste0(
    "1 of 18 individuals has unknown sex and was ignored on X/Y ",
    "\\(see indiv_sex_check\\(\\) and gt_assign_sex\\(\\)\\)"
  )
  expect_message(
    counts <- loci_alt_freq(sex_gt, as_counts = TRUE),
    msg_re
  )
  expect_equal(counts, cbind(n_alt = ref_alt, n_valid = ref_valid))
  expect_message(freq <- loci_alt_freq(sex_gt), msg_re)
  expect_equal(freq, ref_freq)
  expect_message(maf <- loci_maf(sex_gt), msg_re)
  expect_equal(maf, ref_maf)
  expect_message(
    miss_n <- loci_missingness(sex_gt, as_counts = TRUE),
    msg_re
  )
  expect_identical(miss_n, ref_miss_n)
  expect_message(miss <- loci_missingness(sex_gt), msg_re)
  expect_equal(miss, ref_miss)

  # Confirm unknown-sex ind18 did NOT contribute alleles on X or Y, and female
  # ind5's spurious Y calls did NOT inflate Y n_valid above the number of males
  expect_true(
    all(counts[types == "X", "n_valid"] <= sum(is_male) + 2 * sum(is_female))
  )
  expect_true(all(counts[types == "Y", "n_valid"] <= sum(is_male)))
  # Confirm purely autosomal subset runs silently on the fast path
  auto_only <- sex_gt |>
    select_loci_if(loci_chromosome_types(genotypes) == "autosome")
  expect_no_message(auto_f <- loci_alt_freq(auto_only))
  expect_equal(auto_f, ref_freq[types == "autosome"])
  expect_no_message(auto_m <- loci_missingness(auto_only))
  expect_equal(auto_m, ref_miss[types == "autosome"])
})

test_that("gen_tibble() and gt_set_chromosome_types() alert on missing sex", {
  geno <- rbind(c(1, 0, 2, 2), c(2, 1, 0, 2))
  loci_xy <- data.frame(
    name = c("a1", "x1", "y1", "mt1"),
    chromosome = c("1", "X", "Y", "MT"),
    position = seq_len(4) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  meta_nosex <- data.frame(id = c("i1", "i2"))
  meta_partial <- data.frame(id = c("i1", "i2"), sex = c("male", NA))
  meta_full <- data.frame(id = c("i1", "i2"), sex = c("male", "female"))

  # gen_tibble.matrix(): emits message when quiet = FALSE and sex incomplete
  expect_message(
    gen_tibble(
      geno,
      loci = loci_xy, indiv_meta = meta_nosex,
      backingfile = tempfile(), quiet = FALSE
    ),
    paste0(
      "Sex chromosomes \\(X, Y\\) detected, but sex is missing for 2 of 2 ",
      "individuals\\. Those individuals will be ignored on sex chromosomes; ",
      "see indiv_sex_check\\(\\) and gt_assign_sex\\(\\)\\."
    )
  )
  expect_message(
    gen_tibble(
      geno,
      loci = loci_xy, indiv_meta = meta_partial,
      backingfile = tempfile(), quiet = FALSE
    ),
    paste0(
      "Sex chromosomes \\(X, Y\\) detected, but sex is missing for 1 of 2 ",
      "individuals\\. That individual will be ignored on sex chromosomes"
    )
  )
  # quiet = TRUE suppresses the message
  expect_no_message(
    gen_tibble(
      geno,
      loci = loci_xy, indiv_meta = meta_nosex,
      backingfile = tempfile(), quiet = TRUE
    )
  )
  # complete sex: no incomplete-sex message (only gt_save() messages)
  msgs_full <- testthat::capture_messages(
    gen_tibble(
      geno,
      loci = loci_xy, indiv_meta = meta_full,
      backingfile = tempfile(), quiet = FALSE
    )
  )
  expect_false(any(grepl("sex is missing", msgs_full)))

  # MT + autosome + PAR (no X/Y/Z/W): no incomplete-sex message
  loci_mt <- loci_xy
  loci_mt$chromosome <- c("1", "PAR1", "1", "MT")
  msgs_mt <- testthat::capture_messages(
    gen_tibble(
      geno,
      loci = loci_mt, indiv_meta = meta_nosex,
      backingfile = tempfile(), quiet = FALSE
    )
  )
  expect_false(any(grepl("sex is missing", msgs_mt)))

  # gen_tibble.character() (.bed with 1 of 18 unknown sex): alerts unless quiet
  expect_message(
    gen_tibble(
      test_path("testdata", "plink_sexcheck", "sexcheck.bed"),
      backingfile = tempfile(), quiet = FALSE
    ),
    "Sex chromosomes \\(X, Y\\) detected, but sex is missing for 1 of 18"
  )
  expect_no_message(
    gen_tibble(
      test_path("testdata", "plink_sexcheck", "sexcheck.bed"),
      backingfile = tempfile(), quiet = TRUE
    )
  )

  # gen_tibble(phased = TRUE) from haplotype matrix: alerts unless quiet
  hap <- rbind(
    c(0, 0, 1, 1), c(1, 0, 1, 1),
    c(1, 0, 0, 1), c(1, 1, 0, 1)
  )
  expect_message(
    gen_tibble(
      hap,
      loci = loci_xy, indiv_meta = meta_nosex,
      phased = TRUE, backingfile = tempfile(), quiet = FALSE
    ),
    "Sex chromosomes \\(X, Y\\) detected, but sex is missing for 2 of 2"
  )
  expect_no_message(
    gen_tibble(
      hap,
      loci = loci_xy, indiv_meta = meta_nosex,
      phased = TRUE, backingfile = tempfile(), quiet = TRUE
    )
  )

  # gt_set_chromosome_types(): alerts when sex chroms declared & sex incomplete
  loci_num <- loci_xy
  loci_num$chromosome <- c("1", "23", "24", "26")
  num_gt <- gen_tibble(
    geno,
    loci = loci_num, indiv_meta = meta_nosex,
    backingfile = tempfile(), quiet = TRUE
  )
  expect_message(
    num_xy <- gt_set_chromosome_types(num_gt, chr_set = "human"),
    "Sex chromosomes \\(X, Y\\) detected, but sex is missing for 2 of 2"
  )
  # declaring them back as autosomes stays silent
  expect_no_message(
    gt_set_chromosome_types(
      num_xy,
      types = c("23" = "autosome", "24" = "autosome")
    )
  )
  # declaring only MT stays silent
  expect_no_message(
    gt_set_chromosome_types(num_gt, types = c("26" = "MT"))
  )
  # complete sex stays silent on gt_set_chromosome_types()
  num_gt$sex <- c("male", "female")
  expect_no_message(
    gt_set_chromosome_types(num_gt, chr_set = "human")
  )
  # all X loci covered by PAR (no non-PAR X or Y left): stays silent
  loci_x_par <- loci_xy[1:2, ]
  x_par_gt <- gen_tibble(
    geno[, 1:2],
    loci = loci_x_par, indiv_meta = meta_nosex,
    backingfile = tempfile(), quiet = TRUE
  )
  expect_no_message(
    gt_set_chromosome_types(x_par_gt, par = "b37")
  )

  # gt_as_vcf(): alerts on X/Y with incomplete sex, stays silent when sex is
  # complete or only autosomes/PAR/MT are present
  xy_nosex <- gen_tibble(
    geno,
    loci = loci_xy, indiv_meta = meta_nosex,
    backingfile = tempfile(), quiet = TRUE
  )
  expect_message(
    gt_as_vcf(xy_nosex, file = tempfile(fileext = ".vcf")),
    "Sex chromosomes \\(X, Y\\) detected, but sex is missing for 2 of 2"
  )
  mt_nosex <- gen_tibble(
    geno,
    loci = loci_mt, indiv_meta = meta_nosex,
    backingfile = tempfile(), quiet = TRUE
  )
  expect_no_message(
    gt_as_vcf(mt_nosex, file = tempfile(fileext = ".vcf"))
  )

  # non-standard sex values must not make gen_tibble(quiet = FALSE) throw
  meta_badsex <- data.frame(
    id = c("i1", "i2"),
    population = c("p1", "p1"),
    sex = c("not recorded", "female")
  )
  gt_badsex <- gen_tibble(
    geno,
    loci = loci_xy, indiv_meta = meta_badsex,
    backingfile = tempfile(), quiet = FALSE
  )
  expect_s3_class(gt_badsex, "gen_tbl")
})

test_that("CODE_DOSAGE masks hard het and keeps fractional dosage", {
  # Two males on X:
  # - locus 1: hard call 1 (byte 1) and hard call 2 (byte 2) -> byte 1 missing,
  #   freq = 1/1 = 1, missingness = 1/2 = 0.5
  # - locus 2: fractional dosage 1.00 (byte 107) and hard call 2 (byte 2) ->
  #   both non-missing, alt = 0.5 + 1.0 = 1.5, valid = 2, freq = 0.75, miss = 0
  loci <- data.frame(
    name = c("x1", "x2"),
    chromosome = c("X", "X"),
    position = c(10000000L, 10000010L),
    genetic_dist = c(0, 0),
    allele_ref = c("A", "A"),
    allele_alt = c("G", "G")
  )
  meta <- data.frame(
    id = c("m1", "m2"),
    population = c("p1", "p1"),
    sex = c("male", "male")
  )
  gt <- gen_tibble(
    matrix(c(1L, 2L, 0L, 2L), nrow = 2),
    loci = loci, indiv_meta = meta,
    backingfile = tempfile(), quiet = TRUE
  )
  fbm <- .gt_get_fbm(gt)
  fbm$code256 <- bigsnpr::CODE_DOSAGE
  # store fractional dosage 1.00 (byte 107 in CODE_DOSAGE) at row 1, col 2
  raw_fbm <- bigstatsr::FBM(
    nrow = nrow(fbm), ncol = ncol(fbm), type = "raw",
    backingfile = sub("\\.bk$", "", fbm$backingfile), create_bk = FALSE
  )
  raw_fbm[1, 2] <- as.raw(107L)

  expect_equal(loci_alt_freq(gt), c(1.0, 0.75))
  expect_equal(
    loci_alt_freq(gt, as_counts = TRUE),
    cbind(n_alt = c(1.0, 1.5), n_valid = c(1, 2))
  )
  expect_equal(loci_missingness(gt), c(0.5, 0.0))
  expect_equal(loci_missingness(gt, as_counts = TRUE), c(1, 0))
})

test_that("qc_report_loci() matches sex-aware MAF and missingness", {
  loci <- data.frame(
    name = c("a1", "x1", "y1", "m1"),
    chromosome = c("1", "X", "Y", "MT"),
    position = c(1000L, 10000000L, 1000L, 100L),
    genetic_dist = rep(0, 4),
    allele_ref = rep("A", 4),
    allele_alt = rep("G", 4)
  )
  meta <- data.frame(
    id = c("f1", "m1", "m2"),
    population = c("p1", "p1", "p2"),
    sex = c("female", "male", "male")
  )
  geno <- matrix(
    c(
      0L, 2L, 1L,
      2L, 1L, 0L,
      0L, 2L, 0L,
      2L, 1L, 0L
    ),
    nrow = 3
  )
  gt <- gen_tibble(
    geno,
    loci = loci, indiv_meta = meta,
    backingfile = tempfile(), quiet = TRUE
  )
  # multi-individual (previously took autosomal-only loci_qc_cpp)
  qc <- qc_report_loci(gt, hwe = FALSE)
  expect_equal(qc$maf, loci_maf(gt))
  expect_equal(qc$missingness, loci_missingness(gt))
  # grouped gen_tibble
  qc_g <- qc_report_loci(dplyr::group_by(gt, population), hwe = FALSE)
  expect_equal(qc_g$maf, loci_maf(gt))
  expect_equal(qc_g$missingness, loci_missingness(gt))
  # single known-sex male fallback
  gt1 <- gt[2, ]
  qc1 <- qc_report_loci(gt1, hwe = FALSE)
  expect_equal(qc1$maf, loci_maf(gt1))
  expect_equal(qc1$missingness, loci_missingness(gt1))
  # n_het_haploid: a1=0, x1=1 (m1 het), y1=0, m1=1 (m1 het)
  expect_identical(qc$n_het_haploid, c(0L, 1L, 0L, 1L))
  expect_identical(qc_g$n_het_haploid, c(0L, 1L, 0L, 1L))
})

test_that("loci_hwe uses Graffelman & Weir on X/Z and NA on Y/W/MT", {
  # independent brute-force exact oracle for Graffelman & Weir (2016)
  oracle_hwe_x <- function(f0, f1, f2, m0, m2, midp = TRUE) {
    nf <- f0 + f1 + f2
    nm <- m0 + m2
    n_a <- 2 * f0 + f1 + m0
    n_b <- 2 * f2 + f1 + m2
    n_t <- 2 * nf + nm
    if (nf == 0 || n_a == 0 || n_b == 0) {
      return(if (midp) 0.5 else 1.0)
    }
    log_c <- lfactorial(n_a) + lfactorial(n_b) + lfactorial(nf) +
      lfactorial(nm) - lfactorial(n_t)
    log_p <- function(ma, fab) {
      mb <- nm - ma
      faa <- (n_a - ma - fab) / 2
      fbb <- nf - faa - fab
      log_c + fab * log(2) - lfactorial(ma) - lfactorial(mb) -
        lfactorial(faa) - lfactorial(fab) - lfactorial(fbb)
    }
    lp_obs <- log_p(m0, f1)
    ma_min <- max(0L, n_a - 2L * nf)
    ma_max <- min(nm, n_a)
    probs <- numeric(0)
    for (ma in ma_min:ma_max) {
      nfa <- n_a - ma
      nfb <- 2L * nf - nfa
      f1_vals <- seq(nfa %% 2L, min(nfa, nfb), by = 2L)
      probs <- c(probs, log_p(ma, f1_vals))
    }
    p_all <- exp(probs - max(probs))
    p_obs <- exp(lp_obs - max(probs))
    tol <- 1e-11 * p_obs
    tail_p <- sum(p_all[p_all <= p_obs + tol])
    tie_p <- sum(p_all[abs(p_all - p_obs) <= tol])
    tot <- sum(p_all)
    if (midp) (tail_p - 0.5 * tie_p) / tot else tail_p / tot
  }

  # 6 females, 4 males, 1 unknown sex across autosome, PAR, X (3 loci), Y, MT
  geno <- rbind(
    c(0, 1, 0, 2, 1, NA, 0), # f1
    c(1, 0, 1, 2, 1, NA, 2), # f2
    c(2, 2, 1, 2, 0, NA, 0), # f3
    c(1, 1, 2, 2, 2, 2, 2),  # f4 (spurious Y call ignored)
    c(0, 1, 1, 2, 1, NA, 0), # f5
    c(2, 0, 0, 2, 2, NA, 2), # f6
    c(1, 2, 0, 0, 1, 0, 0),  # m1 (het haploid on x3 -> ignored)
    c(0, 1, 2, 0, 2, 2, 1),  # m2 (het haploid on MT)
    c(2, 0, 0, 0, 0, 0, 2),  # m3
    c(1, 1, 2, 0, 2, 2, 0),  # m4
    c(1, 1, 1, 1, 1, 2, 2)   # u1 (unknown sex: excluded on X/Y)
  )
  loci <- data.frame(
    name = c("a1", "par1", "x1", "x2", "x3", "y1", "mt1"),
    chromosome = c("1", "PAR1", "X", "X", "X", "Y", "MT"),
    position = seq_len(7) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  meta <- data.frame(
    id = paste0("i", 1:11),
    population = c(
      rep("p1", 3), rep("p2", 3), rep("p1", 2), rep("p2", 2), "p2"
    ),
    sex = c(rep("female", 6), rep("male", 4), NA)
  )
  gt <- gen_tibble(
    geno,
    loci = loci, indiv_meta = meta,
    backingfile = tempfile(), quiet = TRUE
  )

  for (mp in c(TRUE, FALSE)) {
    expect_message(
      h <- loci_hwe(gt, mid_p = mp, n_cores = 1),
      "1 of 11 individuals has unknown sex and was ignored on X/Y"
    )
    expect_identical(
      suppressMessages(loci_hwe(gt, mid_p = mp, n_cores = 2)),
      h
    )
    # autosome & PAR match diploid autosomal test across all 11 individuals
    auto_par <- gt |> select_loci(1:2)
    expect_equal(h[1:2], loci_hwe(auto_par, mid_p = mp))
    # X loci match Graffelman & Weir oracle (f1..f6 + m1..m4, m1 het on x3 excl)
    expect_equal(
      h[3], oracle_hwe_x(2, 3, 1, 2, 2, midp = mp),
      tolerance = 1e-12
    )
    expect_equal(
      h[4], oracle_hwe_x(0, 0, 6, 4, 0, midp = mp),
      tolerance = 1e-12
    )
    expect_equal(
      h[5], oracle_hwe_x(1, 3, 2, 1, 2, midp = mp),
      tolerance = 1e-12
    )
    # Y and MT are NA
    expect_true(is.na(h[6]))
    expect_true(is.na(h[7]))
  }

  # grouped loci_hwe matches per-group ungrouped calls (tidy, list, matrix)
  gt_g <- dplyr::group_by(gt, population)
  h_mat <- suppressMessages(loci_hwe(gt_g, type = "matrix"))
  h_tidy <- suppressMessages(loci_hwe(gt_g, type = "tidy"))
  h_list <- suppressMessages(loci_hwe(gt_g, type = "list"))
  p1_h <- suppressMessages(loci_hwe(gt |> dplyr::filter(population == "p1")))
  p2_h <- suppressMessages(loci_hwe(gt |> dplyr::filter(population == "p2")))
  expect_equal(unname(h_mat[, "p1"]), p1_h)
  expect_equal(unname(h_mat[, "p2"]), p2_h)
  expect_equal(h_list[[1]], p1_h)
  expect_equal(h_list[[2]], p2_h)
  expect_equal(h_tidy$value[h_tidy$group == "p1"], p1_h)
  expect_equal(h_tidy$value[h_tidy$group == "p2"], p2_h)

  # ZW symmetry: swapping X->Z, Y->W and female<->male gives identical p-values
  loci_zw <- loci
  loci_zw$chromosome <- c("1", "PAR1", "Z", "Z", "Z", "W", "MT")
  meta_zw <- meta
  meta_zw$sex <- ifelse(
    is.na(meta$sex), NA,
    ifelse(meta$sex == "female", "male", "female")
  )
  gt_zw <- gen_tibble(
    geno,
    loci = loci_zw, indiv_meta = meta_zw,
    backingfile = tempfile(), quiet = TRUE
  )
  expect_equal(
    suppressMessages(loci_hwe(gt_zw)),
    suppressMessages(loci_hwe(gt))
  )

  # all unknown sex on X -> NA
  gt_na <- gt |> dplyr::mutate(sex = NA_character_)
  h_na <- suppressMessages(loci_hwe(gt_na))
  expect_true(all(is.na(h_na[3:7])))
  expect_false(anyNA(h_na[1:2]))
})

test_that("qc_report_loci single-pass sex-aware HWE, het-haploid, autoplot", {
  geno <- rbind(
    c(0, 1, 0, 2, NA, 0), # f1
    c(1, 0, 1, 2, NA, 2), # f2
    c(2, 2, 1, 0, NA, 0), # f3
    c(1, 1, 2, 1, 2, 2),  # f4 (spurious Y call excluded, NOT het-haploid)
    c(1, 2, 0, 1, 0, 0),  # m1 (het haploid on x2)
    c(0, 1, 2, 0, 1, 1),  # m2 (het haploid on y1 and mt1)
    c(2, 0, 0, 2, 2, 2),  # m3
    c(1, 1, 1, 1, 0, 0)   # u1 (unknown sex: excluded on X/Y)
  )
  loci <- data.frame(
    name = c("a1", "par1", "x1", "x2", "y1", "mt1"),
    chromosome = c("1", "PAR1", "X", "X", "Y", "MT"),
    position = seq_len(6) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  meta <- data.frame(
    id = paste0("i", 1:8),
    population = c("p1", "p1", "p2", "p2", "p1", "p2", "p2", "p3"),
    sex = c(rep("female", 4), rep("male", 3), NA)
  )
  gt <- gen_tibble(
    geno,
    loci = loci, indiv_meta = meta,
    backingfile = tempfile(), quiet = TRUE
  )

  # ungrouped: emits unknown-sex message once (plus ungrouped HWE info message)
  msgs <- testthat::capture_messages(qc <- qc_report_loci(gt))
  expect_equal(sum(grepl("unknown sex", msgs)), 1L)
  expect_equal(qc$maf, suppressMessages(loci_maf(gt)))
  expect_equal(qc$missingness, suppressMessages(loci_missingness(gt)))
  expect_equal(qc$hwe_p, suppressMessages(loci_hwe(gt)))
  expect_identical(qc$n_het_haploid, c(0L, 0L, 0L, 1L, 1L, 1L))

  # grouped: p3 has only unknown sex -> 3 groups tested on autosomes/PAR,
  # 2 groups tested on X, 0 on Y/MT (NA)
  gt_g <- dplyr::group_by(gt, population)
  qc_g <- suppressMessages(qc_report_loci(gt_g))
  h_list <- suppressMessages(loci_hwe(gt_g, type = "list"))
  n_tested <- Reduce(`+`, lapply(h_list, function(v) !is.na(v)))
  min_p <- do.call(pmin, c(h_list, na.rm = TRUE))
  expected_hwe <- ifelse(n_tested > 0L, pmin(1, min_p * n_tested), NA_real_)
  expect_equal(qc_g$hwe_p, expected_hwe)
  expect_identical(qc_g$n_het_haploid, c(0L, 0L, 0L, 1L, 1L, 1L))

  # purely autosomal dataset does NOT add n_het_haploid column
  auto_qc <- suppressMessages(qc_report_loci(gt |> select_loci(1:2)))
  expect_false("n_het_haploid" %in% names(auto_qc))

  # autoplots succeed without error when Y/MT have hwe_p = NA
  expect_s3_class(autoplot(qc, type = "overview"), "patchwork")
  expect_s3_class(autoplot(qc, type = "hwe"), "ggplot")
  expect_s3_class(autoplot(qc, type = "all"), "ggplot")
})

test_that("loci_pi is sex-aware on X, Y, Z, W and MT", {
  geno <- rbind(
    c(0, 1, 2, NA, 0), # f1
    c(2, 0, 1, 2, 2),  # f2 (spurious Y call excluded)
    c(1, 2, 0, 2, 0),  # m1
    c(0, 0, 1, 0, 1),  # m2 (het haploid on X and MT -> excluded)
    c(2, 2, 2, 2, 2)   # u1 (unknown sex -> excluded on X/Y, included on MT)
  )
  loci <- data.frame(
    name = c("a1", "par1", "x1", "y1", "mt1"),
    chromosome = c("1", "PAR", "X", "Y", "MT"),
    position = seq_len(5) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  meta <- data.frame(
    id = paste0("i", 1:5),
    population = c("p1", "p1", "p1", "p2", "p2"),
    sex = c("female", "female", "male", "male", NA)
  )
  gt <- gen_tibble(
    geno,
    loci = loci, indiv_meta = meta,
    backingfile = tempfile(), quiet = TRUE
  )

  # exact match with Nei & Roychoudhury pi from sex-aware allele counts
  counts <- suppressMessages(loci_alt_freq(gt, as_counts = TRUE))
  p <- counts[, "n_alt"] / counts[, "n_valid"]
  n_v <- counts[, "n_valid"]
  expected_pi <- ifelse(n_v >= 2, 2 * p * (1 - p) * n_v / (n_v - 1), NA_real_)
  expect_message(
    got_pi <- loci_pi(gt, n_cores = 1),
    "1 of 5 individuals has unknown sex and was ignored on X/Y"
  )
  expect_equal(got_pi, expected_pi)
  expect_identical(suppressMessages(loci_pi(gt, n_cores = 2)), got_pi)

  # grouped (tidy, matrix, list) matches per-group ungrouped
  gt_g <- dplyr::group_by(gt, population)
  pi_mat <- suppressMessages(loci_pi(gt_g, type = "matrix"))
  pi_tidy <- suppressMessages(loci_pi(gt_g, type = "tidy"))
  pi_p1 <- suppressMessages(loci_pi(gt |> dplyr::filter(population == "p1")))
  pi_p2 <- suppressMessages(loci_pi(gt |> dplyr::filter(population == "p2")))
  expect_equal(unname(pi_mat[, "p1"]), pi_p1)
  expect_equal(unname(pi_mat[, "p2"]), pi_p2)
  expect_equal(pi_tidy$value[pi_tidy$group == "p1"], pi_p1)
  expect_equal(pi_tidy$value[pi_tidy$group == "p2"], pi_p2)
  # p2 has only 1 male on Y -> n_valid = 1 (< 2) -> NA
  expect_true(is.na(pi_p2[4]))
})

test_that("indiv_missingness excludes sex chrs by default and has opt-in", {
  geno <- rbind(
    c(0, NA, 1, NA, 0),  # f1: auto 1/2 NA; all elig (a1,a2,x1,mt1): 1/4 NA
    c(1, 2, 1, 2, 1),    # m1: auto 0/2; x1 het->NA, mt1 het->NA => 2/5 NA
    c(0, 0, NA, NA, NA), # m2: auto 0/2; x1,y1,mt1 NA => 3/5 NA
    c(NA, 0, 2, 2, 0)    # u1 (unknown): auto 1/2; elig (a1,a2,mt1): 1/3 NA
  )
  loci <- data.frame(
    name = c("a1", "a2", "x1", "y1", "mt1"),
    chromosome = c("1", "PAR1", "X", "Y", "MT"),
    position = seq_len(5) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  meta <- data.frame(
    id = c("f1", "m1", "m2", "u1"),
    population = c("p1", "p1", "p2", "p2"),
    sex = c("female", "male", "male", NA)
  )
  gt <- gen_tibble(
    geno,
    loci = loci, indiv_meta = meta,
    backingfile = tempfile(), quiet = TRUE
  )

  # default (sex_chromosomes = FALSE): autosomes + PAR only, matches qc_report
  expect_message(
    miss_def <- indiv_missingness(gt),
    "3 loci on X, Y, MT are left out"
  )
  expect_equal(miss_def, c(0.5, 0, 0, 0.5))
  expect_equal(
    miss_def,
    suppressMessages(qc_report_indiv(gt)$missingness)
  )
  expect_identical(
    suppressMessages(indiv_missingness(gt, as_counts = TRUE)),
    c(1L, 0L, 0L, 1L)
  )

  # sex_chromosomes = TRUE: sex-specific denominators + het-haploid as missing
  expect_message(
    miss_sex <- indiv_missingness(gt, sex_chromosomes = TRUE, n_cores = 1),
    "1 of 4 individuals has unknown sex and was ignored on X/Y"
  )
  expect_equal(miss_sex, c(1 / 4, 2 / 5, 3 / 5, 1 / 3))
  expect_identical(
    suppressMessages(
      indiv_missingness(gt, sex_chromosomes = TRUE, n_cores = 2)
    ),
    miss_sex
  )
  expect_identical(
    suppressMessages(
      indiv_missingness(gt, as_counts = TRUE, sex_chromosomes = TRUE)
    ),
    c(1L, 2L, 3L, 1L)
  )
  # grouped gen_tibble gives identical results
  expect_equal(
    suppressMessages(
      indiv_missingness(dplyr::group_by(gt, population), sex_chromosomes = TRUE)
    ),
    miss_sex
  )
  # Y-only dataset: female and unknown have 0 eligible loci -> NaN rate, 0 count
  y_only <- gt |> select_loci(4)
  miss_y <- suppressMessages(indiv_missingness(y_only, sex_chromosomes = TRUE))
  expect_true(is.nan(miss_y[1]))
  expect_equal(miss_y[2:3], c(0, 1))
  expect_true(is.nan(miss_y[4]))
  expect_identical(
    suppressMessages(
      indiv_missingness(y_only, as_counts = TRUE, sex_chromosomes = TRUE)
    ),
    c(0L, 0L, 1L, 0L)
  )
  # invalid argument check
  expect_error(
    indiv_missingness(gt, sex_chromosomes = "yes"),
    "'sex_chromosomes' should be TRUE or FALSE"
  )
})

test_that("gt_impute_simple and gt_impute_xgboost are sex-aware", {
  # 6 females, 6 males, 1 unknown sex across autosome, PAR, X, Y, MT
  geno <- rbind(
    c(0, 0, 0, NA, 0),
    c(0, 1, 1, NA, 0),
    c(1, 2, 1, NA, 2),
    c(2, 1, 2, NA, 2),
    c(2, 2, NA, NA, NA),
    c(NA, 0, 1, NA, 2),
    c(0, 0, 2, 2, 2),
    c(1, 1, 2, 2, 2),
    c(2, 2, 0, 0, 0),
    c(0, 1, 2, 2, 2),
    c(NA, 2, NA, NA, NA),
    c(2, NA, 2, 2, 2),
    c(NA, 1, NA, NA, NA) # unknown sex
  )
  loci <- data.frame(
    name = c("a1", "par1", "x1", "y1", "mt1"),
    chromosome = c("1", "PAR1", "X", "Y", "MT"),
    position = seq_len(5) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  meta <- data.frame(
    id = paste0("i", 1:13),
    sex = c(rep("female", 6), rep("male", 6), NA)
  )

  for (meth in c("mode", "mean0", "random")) {
    gt <- gen_tibble(
      geno,
      loci = loci, indiv_meta = meta,
      backingfile = tempfile(paste0("imp_", meth, "_")), quiet = TRUE
    )
    set.seed(42)
    gt_imp <- suppressMessages(gt_impute_simple(gt, method = meth))
    gt_set_imputed(gt_imp, set = TRUE)
    m <- show_genotypes(gt_imp)
    # autosome and PAR are imputed for everyone (including unknown sex)
    expect_false(anyNA(m[, 1:2]))
    # females on Y stay NA
    expect_true(all(is.na(m[1:6, 4])))
    # unknown sex stays NA on X and Y, but gets haploid 0/2 on MT
    expect_true(all(is.na(m[13, 3:4])))
    expect_true(m[13, 5] %in% c(0, 2))
    # males on X, Y, and MT are strictly homozygous (never 1)
    expect_true(all(m[7:12, 3:5] %in% c(0, 2)))
    # females on MT are strictly homozygous (never 1)
    expect_true(all(m[1:6, 5] %in% c(0, 2)))
    # females on X are imputed to valid 0/1/2
    expect_true(all(m[1:6, 3] %in% c(0, 1, 2)))
  }

  # gt_impute_xgboost: respects female Y NA, unknown sex NA, and no male hets
  if (rlang::is_installed("xgboost")) {
    set.seed(7)
    n_f <- 10L
    n_m <- 10L
    g_auto <- matrix(sample(c(0L, 1L, 2L), (n_f + n_m + 1L) * 10L, TRUE),
      nrow = n_f + n_m + 1L
    )
    g_x <- rbind(
      matrix(sample(c(0L, 1L, 2L), n_f * 10L, TRUE), nrow = n_f),
      matrix(sample(c(0L, 2L), n_m * 10L, TRUE), nrow = n_m),
      rep(NA_integer_, 10L)
    )
    g_y <- rbind(
      matrix(NA_integer_, nrow = n_f, ncol = 6L),
      matrix(sample(c(0L, 2L), n_m * 6L, TRUE), nrow = n_m),
      rep(NA_integer_, 6L)
    )
    g_mt <- matrix(sample(c(0L, 2L), (n_f + n_m + 1L) * 4L, TRUE),
      nrow = n_f + n_m + 1L
    )
    g_all <- cbind(g_auto, g_x, g_y, g_mt)
    # inject missing values across classes
    g_all[1, 1] <- NA
    g_all[n_f + 1L, c(11L, 12L, 21L, 27L)] <- NA
    g_all[2L, c(11L, 27L)] <- NA
    loci_x <- data.frame(
      name = paste0("s", seq_len(ncol(g_all))),
      chromosome = c(rep("1", 10L), rep("X", 10L), rep("Y", 6L), rep("MT", 4L)),
      position = c(
        seq_len(10L) * 100L, seq_len(10L) * 1e6,
        seq_len(6L) * 100L, seq_len(4L) * 100L
      ),
      genetic_dist = 0,
      allele_ref = "A",
      allele_alt = "G"
    )
    meta_x <- data.frame(
      id = paste0("ind", seq_len(n_f + n_m + 1L)),
      sex = c(rep("female", n_f), rep("male", n_m), NA)
    )
    gt_x <- gen_tibble(
      g_all,
      loci = loci_x, indiv_meta = meta_x,
      backingfile = tempfile("imp_xgb_"), quiet = TRUE
    ) |>
      gt_set_chromosome_types(par = "b37")
    gt_x_imp <- suppressMessages(
      gt_impute_xgboost(gt_x, seed = 42, n_cores = 1)
    )
    gt_set_imputed(gt_x_imp, set = TRUE)
    mx <- show_genotypes(gt_x_imp)
    # females on Y remain NA; unknown sex on non-PAR X (cols 13..20) & Y NA
    expect_true(all(is.na(mx[seq_len(n_f), 21:26])))
    expect_true(all(is.na(mx[n_f + n_m + 1L, 13:26])))
    # males on non-PAR X, Y, and everyone on MT never have imputed hets (1)
    expect_false(any(mx[(n_f + 1L):(n_f + n_m), 13:26] == 1, na.rm = TRUE))
    expect_false(any(mx[, 27:30] == 1, na.rm = TRUE))
  }
})

test_that("HWE on X is NA without homogametic genotypes", {
  # X loci in 20 females and 20 males
  set.seed(1)
  sex <- rep(c("female", "male"), each = 20)
  mat <- rbind(
    matrix(stats::rbinom(20 * 5, 2, 0.4), 20),
    matrix(2L * stats::rbinom(20 * 5, 1, 0.4), 20)
  )
  mat[21, 1:2] <- 1L # het haploid calls
  gt <- suppressMessages(gen_tibble(
    mat,
    loci = tibble::tibble(
      name = paste0("x", 1:5), chromosome = "X", position = 1:5 * 100L,
      genetic_dist = 0, allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = tibble::tibble(id = paste0("i", 1:40), sex = sex),
    backingfile = tempfile("hwe_x_"), quiet = TRUE
  ))
  males <- gt[21:40, ]
  females <- gt[1:20, ]
  expect_true(all(is.na(loci_hwe(males))))
  expect_true(all(is.na(suppressMessages(qc_report_loci(males))$hwe_p)))
  # males alone are not a tested group: no Bonferroni correction for them
  expect_equal(
    qc_report_loci(gt %>% dplyr::group_by(sex))$hwe_p, loci_hwe(females)
  )
  # het haploid calls are also counted for a single individual
  expect_identical(
    suppressMessages(qc_report_loci(gt[21, ], hwe = FALSE))$n_het_haploid,
    c(1L, 1L, 0L, 0L, 0L)
  )
  # a locus missing in all males (or females) has no test in that group
  mat[21:40, 3] <- NA
  mat[1:20, 4] <- NA
  gt_na <- suppressMessages(gen_tibble(
    mat,
    loci = tibble::tibble(
      name = paste0("x", 1:5), chromosome = "X", position = 1:5 * 100L,
      genetic_dist = 0, allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = tibble::tibble(id = paste0("i", 1:40), sex = sex),
    backingfile = tempfile("hwe_x_na_"), quiet = TRUE
  ))
  expect_true(all(is.na(loci_hwe(gt_na[21:40, ]))))
  expect_equal(is.na(loci_hwe(gt_na[1:20, ])), 1:5 == 4)
  expect_equal(
    qc_report_loci(gt_na %>% dplyr::group_by(sex))$hwe_p,
    loci_hwe(gt_na[1:20, ])
  )
})

test_that("n_het_haploid counts hard calls, not dosages of 1.00", {
  # X loci in 2 males: hard-called heterozygotes (byte 1) at the first locus,
  # dosages of 1.00 (byte 107 of CODE_DOSAGE) at the second one
  gt <- suppressMessages(gen_tibble(
    matrix(c(1L, 1L, 0L, 0L, 2L, 0L), 2),
    loci = tibble::tibble(
      name = paste0("x", 1:3), chromosome = "X", position = 1:3 * 100L,
      genetic_dist = 0, allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = tibble::tibble(id = c("i1", "i2"), sex = "male"),
    backingfile = tempfile("hh_dosage_"), quiet = TRUE
  ))
  fbm <- attr(gt$genotypes, "fbm")
  fbm[, 2] <- as.raw(107)
  attr(gt$genotypes, "fbm") <- fbm$copy(code = bigsnpr::CODE_DOSAGE)
  report <- qc_report_loci(gt, hwe = FALSE)
  expect_identical(report$n_het_haploid, c(2L, 0L, 0L))
  expect_equal(report$missingness, c(1, 0, 0))
})

test_that("HWE on X keeps the whole tail when the p-value is tiny", {
  # exact and mid p-values computed with integer arithmetic; the centre of the
  # distribution is up to 1e37 times more likely than the observed genotypes
  tables <- list(
    list(f = c(350, 300, 350), m = c(500, 500),
         p = 1.59902723971328e-36, mid_p = 1.59770485333668e-36),
    list(f = c(97, 50, 3), m = c(26, 94),
         p = 7.02014669987526e-30, mid_p = 6.92997321356842e-30)
  )
  for (tab in tables) {
    n_f <- sum(tab$f)
    n_m <- sum(tab$m)
    gt <- gen_tibble(
      matrix(c(rep(0:2, tab$f), rep(c(0, 2), tab$m)), ncol = 1),
      loci = data.frame(
        name = "x1", chromosome = "X", position = 100L, genetic_dist = 0,
        allele_ref = "A", allele_alt = "G"
      ),
      indiv_meta = data.frame(
        id = paste0("i", seq_len(n_f + n_m)),
        sex = rep(c("female", "male"), c(n_f, n_m))
      ),
      backingfile = tempfile("hwe_tail_"), quiet = TRUE
    )
    # as ratios: expect_equal() compares values this small as absolute numbers
    expect_equal(loci_hwe(gt, mid_p = FALSE) / tab$p, 1)
    expect_equal(loci_hwe(gt) / tab$mid_p, 1)
    expect_equal(qc_report_loci(gt)$hwe_p / tab$mid_p, 1)
  }
})

test_that("indiv_missingness counts hard het haploids, not dosages of 1.00", {
  # 2 males on X, Y and MT: hard-called heterozygotes (byte 1) in the first,
  # dosages of 1.00 (byte 107 of CODE_DOSAGE) in the second
  gt <- gen_tibble(
    matrix(1L, nrow = 2, ncol = 3),
    loci = data.frame(
      name = c("x1", "y1", "mt1"), chromosome = c("X", "Y", "MT"),
      position = 100L, genetic_dist = 0, allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = data.frame(id = c("i1", "i2"), sex = "male"),
    backingfile = tempfile("miss_dosage_"), quiet = TRUE
  )
  fbm <- attr(gt$genotypes, "fbm")
  fbm[2, ] <- as.raw(107)
  attr(gt$genotypes, "fbm") <- fbm$copy(code = bigsnpr::CODE_DOSAGE)
  expect_equal(
    indiv_missingness(gt, sex_chromosomes = TRUE, as_counts = TRUE), c(3, 0)
  )
  # as in loci_missingness()
  expect_equal(loci_missingness(gt, as_counts = TRUE), c(1, 1, 1))
})

test_that("gt_impute_xgboost keeps PARs apart, even without predictors", {
  skip_if_not_installed("xgboost")
  # 4 PAR1 loci, 6 X loci and 1 PAR2 locus in 30 females
  set.seed(3)
  geno <- matrix(sample(0:2, 30 * 11, TRUE), nrow = 30)
  geno[, 11] <- rep(c(2, 1), c(20, 10))
  geno[c(1, 25), 11] <- NA
  geno[3, c(2, 7)] <- NA
  impute_par <- function(chromosome, position, par = NULL) {
    gt <- gen_tibble(
      geno,
      loci = data.frame(
        name = paste0("l", 1:11), chromosome = chromosome,
        position = as.integer(position), genetic_dist = 0,
        allele_ref = "A", allele_alt = "G"
      ),
      indiv_meta = data.frame(id = paste0("i", 1:30), sex = "female"),
      backingfile = tempfile("imp_par_"), quiet = TRUE
    )
    if (!is.null(par)) {
      gt <- gt_set_chromosome_types(gt, par = par)
    }
    # the only PAR2 locus has no predictors, although PAR1 has loci: it is
    # given its most common genotype
    expect_message(
      gt <- gt_impute_xgboost(gt, seed = 1, n_cores = 1),
      "of 1 locus without neighbours"
    )
    errors <- attr(gt$genotypes, "imputed_errors")
    expect_equal(errors[1, 11], 2 / 30)
    expect_equal(is.na(errors[2, ]), !(1:11 %in% c(2, 7)))
    gt_set_imputed(gt, TRUE)
    imputed <- show_genotypes(gt)
    expect_false(anyNA(imputed))
    expect_equal(imputed[c(1, 25), 11], c(2, 2))
  }
  # PARs named as chromosomes
  impute_par(rep(c("PAR1", "X", "PAR2"), c(4, 6, 1)), 1:11 * 100)
  # a PAR declared by position on X, with a single locus
  impute_par(
    rep(c("1", "X", "X"), c(4, 6, 1)), c(1:4 * 100, 1:7 * 1e6),
    par = data.frame(chromosome = "X", start = 6.5e6, end = 8e6)
  )
})

test_that("gt_impute_xgboost fills lone loci as gt_impute_simple does", {
  skip_if_not_installed("xgboost")
  # one locus on each of a contig, X, Y and MT, after 6 loci on chromosome 1;
  # on X the most common genotype is 1 in females and 0 in males (and overall)
  sex <- rep(c("female", "male"), each = 20)
  set.seed(5)
  geno <- cbind(
    matrix(sample(0:2, 40 * 6, TRUE), nrow = 40),
    rep(c(2, 1), c(25, 15)),
    c(rep(0:2, c(6, 10, 4)), rep(c(0, 2), c(15, 5))),
    c(rep(NA, 20), rep(c(0, 2), c(5, 15))),
    rep(c(0, 2), c(25, 15))
  )
  geno[c(20, 40), 7:10] <- NA
  impute <- function(fun, ...) {
    gt <- gen_tibble(
      geno,
      loci = data.frame(
        name = paste0("l", 1:10),
        chromosome = c(rep("1", 6), "contig", "X", "Y", "MT"),
        position = 1:10 * 100L, genetic_dist = 0,
        allele_ref = "A", allele_alt = "G"
      ),
      indiv_meta = data.frame(id = paste0("i", 1:40), sex = sex),
      backingfile = tempfile("imp_lone_"), quiet = TRUE
    )
    gt <- suppressMessages(fun(gt, ...))
    gt_set_imputed(gt, TRUE)
    show_genotypes(gt)
  }
  imputed <- impute(gt_impute_xgboost, seed = 1, n_cores = 1)
  expect_equal(imputed[c(20, 40), 8], c(1, 0))
  expect_true(all(is.na(imputed[sex == "female", 9])))
  expect_equal(imputed, impute(gt_impute_simple, method = "mode"))
})

test_that("loci_without_predictors finds loci without close neighbours", {
  # chromosome 1 in columns 1, 2 and 7; chromosome 2 only in column 3
  codes <- c(1L, 1L, 2L, 3L, 3L, 3L, 1L)
  expect_identical(loci_without_predictors(codes, size = 2), c(3L, 7L))
  expect_identical(loci_without_predictors(codes, size = 5), 3L)
  expect_identical(loci_without_predictors(1L, size = 5), 1L)
  # columns without a chromosome are ignored
  expect_identical(loci_without_predictors(c(2L, NA, 1L, 1L), size = 5), 1L)
})
