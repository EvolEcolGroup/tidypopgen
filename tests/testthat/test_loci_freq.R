test_that("loci_alt_freq and loci_maf computes correctly", {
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
  # raw frequencies
  freq <- colSums(test_genotypes, na.rm = TRUE) / (c(3, 3, 3, 2, 3, 1) * 2)
  expect_true(all(loci_alt_freq(test_gt$genotypes) == freq))

  # get the counts
  counts <- loci_alt_freq(test_gt, as_counts = TRUE)
  expect_true(all(counts[, 1] / counts[, 2] == freq))

  # convert to minor frequencies
  freq[freq > 0.5] <- 1 - freq[freq > 0.5]
  expect_true(all(loci_maf(test_gt$genotypes) == freq))

  # repeat the tests for a subset of the data
  # remove the 2nd individual and the 3rd and 5th snp
  test_genotypes_subset1 <- test_genotypes[-2, c(-3, -5)]
  test_gt_subset1 <- test_gt %>%
    filter(id != "b") %>%
    select_loci(c(-3, -5))
  freq <- colSums(test_genotypes_subset1, na.rm = TRUE) / (c(2, 2, 2, 1) * 2)
  expect_true(all(loci_alt_freq(test_gt_subset1$genotypes) == freq))

  # convert to minor frequencies
  freq[freq > 0.5] <- 1 - freq[freq > 0.5]
  expect_true(all(loci_maf(test_gt_subset1$genotypes) == freq))

  # repeat the tests for a subset where for loci 6, all genotypes are missing
  # remove the 1st individual and the 3rd and 4th snp
  test_genotypes_subset2 <- test_genotypes[-1, c(-3, -4)]
  test_gt_subset2 <- test_gt %>%
    filter(id != "a") %>%
    select_loci(c(-3, -4))

  # we expect NaN for loci 6 - as both genotypes are NA
  freq <- colSums(test_genotypes_subset2, na.rm = TRUE) / (c(2, 2, 2, NA) * 2)
  expect_equal(loci_alt_freq(test_gt_subset2$genotypes), freq)

  # convert to minor frequencies
  freq[freq > 0.5 & !is.na(freq)] <- 1 - freq[freq > 0.5 & !is.na(freq)]
  expect_equal(loci_maf(test_gt_subset2$genotypes), freq)

  # Test NA in centre
  test_genotypes2 <- rbind(
    c(1, 1, 0, 1, 1, 2),
    c(2, 1, 0, NA, 0, NA),
    c(2, 2, 0, NA, 1, NA)
  )

  test_gt2 <- gen_tibble(
    x = test_genotypes2,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  )

  # repeat the tests for a subset where for loci 6, all genotypes are missing
  # remove the 1st individual
  test_genotypes_subset3 <- test_genotypes2[-1, ]
  test_gt_subset3 <- test_gt2 %>% filter(id != "a") # %>% select_loci(c(-3,-4))

  # we expect NaN for loci 4 and 6 - as both genotypes are NA
  freq2 <- colSums(test_genotypes_subset3, na.rm = TRUE) /
    (c(2, 2, 2, NA, 2, NA) * 2)
  expect_equal(loci_alt_freq(test_gt_subset3$genotypes), freq2)

  # convert to minor frequencies
  freq2[freq2 > 0.5 & !is.na(freq2)] <- 1 - freq2[freq2 > 0.5 & !is.na(freq2)]
  expect_equal(loci_maf(test_gt_subset3$genotypes), freq2)

  # now repeat with multiple blocks of snps
  loci_freq_chunked <- loci_alt_freq(test_gt$genotypes, block_size = 2)
  expect_true(all(loci_alt_freq(test_gt$genotypes) == loci_freq_chunked))
})

test_that("loci_alt_freq and loci_maf on grouped tibbles", {
  test_genotypes <- rbind(
    c(1, 1, 0, 1, 1, 0),
    c(2, 1, 0, NA, 0, 0),
    c(2, NA, 0, 0, 1, 1),
    c(1, 0, 0, 1, 0, 0),
    c(1, 2, 0, 1, 2, 1),
    c(0, 0, 0, 0, NA, 1),
    c(0, 1, 1, 0, 1, NA)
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

  # compute using .grouped_df method
  list <- loci_alt_freq(test_gt, type = "list")
  matrix <- loci_alt_freq(test_gt, type = "matrix")
  tidy <- loci_alt_freq(test_gt, type = "tidy")

  expect_equal(rownames(matrix), show_loci(test_gt)$name)
  expect_equal(colnames(matrix), group_keys(test_gt)$population)
  expect_equal(list[1][[1]], as.vector(matrix[, "pop1"]))
  tidy_pop1 <- tidy %>%
    filter(group == "pop1") %>%
    select(value)
  expect_equal(list[1][[1]], tidy_pop1$value)

  # compute by using group map
  loci_freq_map <- test_gt %>% group_map(.f = ~ loci_alt_freq(.x))
  # use fast cpp code (limit cores to 2)
  loci_freq_grp <- test_gt %>% loci_alt_freq(n_cores = 2)
  all.equal(loci_freq_map, loci_freq_grp)
  # now repeat with multiple blocks of snps
  loci_freq_grp_chunked <- test_gt %>%
    loci_alt_freq(n_cores = 2, block_size = 2)
  expect_true(all.equal(loci_freq_grp, loci_freq_grp_chunked))

  # and now with reframe
  loci_freq_reframe <- test_gt %>% reframe(alt_freq = loci_alt_freq(genotypes))
  loci_freq_direct <- test_gt %>%
    loci_alt_freq() %>%
    arrange(group)
  expect_equal(loci_freq_reframe$alt_freq, loci_freq_direct$value)
  # check that the direct method can take a column genotypes
  loci_freq_direct2 <- test_gt %>%
    loci_alt_freq(genotypes) %>%
    arrange(group)
  expect_equal(loci_freq_reframe$alt_freq, loci_freq_direct2$value)
  # the less intuitive way of reframing
  loci_freq_reframe2 <-
    test_gt %>% reframe(alt_freq = loci_alt_freq(pick(everything())))
  expect_equal(loci_freq_reframe2$alt_freq, loci_freq_reframe$alt_freq)

  # subset
  test_gt_subset <- test_gt %>% select_loci(c(1, 2, 3, 4))
  list <- loci_alt_freq(test_gt_subset, type = "list")
  matrix <- loci_alt_freq(test_gt_subset, type = "matrix")
  tidy <- loci_alt_freq(test_gt_subset, type = "tidy")

  expect_equal(rownames(matrix), show_loci(test_gt_subset)$name)
  expect_equal(colnames(matrix), group_keys(test_gt_subset)$population)
  expect_equal(list[1][[1]], as.vector(matrix[, 1]))
  tidy_pop1 <- tidy %>%
    filter(group == "pop1") %>%
    select(value)
  expect_equal(list[1][[1]], tidy_pop1$value)

  # test a second grouping variable
  test_gt$region <- c("a", "a", "b", "b", "a", "b", "b")
  test_gt <- test_gt %>% group_by(population, region)
  # several grouping variables give the same results as a single variable
  # combining them
  test_gt_combined <- test_gt %>%
    ungroup() %>%
    mutate(pop_region = paste(population, region, sep = ".")) %>%
    group_by(pop_region)
  expect_equal(
    test_gt %>% loci_alt_freq(type = "matrix"),
    test_gt_combined %>% loci_alt_freq(type = "matrix")
  )

  # and now for maf
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE
  )
  test_gt <- test_gt %>% group_by(population)

  # compute using .grouped_df method
  list <- loci_maf(test_gt, type = "list")
  matrix <- loci_maf(test_gt, type = "matrix")
  tidy <- loci_maf(test_gt, type = "tidy")

  expect_equal(list[1][[1]], as.vector(matrix[, 1]))
  expect_equal(rownames(matrix), show_loci(test_gt)$name)
  expect_equal(colnames(matrix), group_keys(test_gt)$population)
  tidy_pop1 <- tidy %>%
    filter(group == "pop1") %>%
    select(value)
  expect_equal(list[1][[1]], tidy_pop1$value)

  # compute by using group map
  loci_maf_map <- test_gt %>% group_map(.f = ~ loci_maf(.x))
  # use fast cpp code (limit cores to 2)
  loci_maf_grp <- test_gt %>% loci_maf(n_cores = 2)
  loci_maf_grp_pop1 <- loci_maf_grp %>%
    filter(group == "pop1") %>%
    select(value)
  expect_true(all.equal(loci_maf_map[1][[1]], loci_maf_grp_pop1$value))

  # and now with reframe
  loci_maf_reframe <- test_gt %>% reframe(maf = loci_maf(genotypes))
  loci_maf_direct <- test_gt %>%
    loci_maf() %>%
    arrange(group)
  expect_equal(loci_maf_reframe$maf, loci_maf_direct$value)
  # check that the direct method can take a column genotypes
  loci_maf_direct2 <- test_gt %>%
    loci_maf(genotypes) %>%
    arrange(group)
  expect_equal(loci_maf_reframe$maf, loci_maf_direct2$value)

  # subset
  list <- loci_maf(test_gt_subset, type = "list")
  matrix <- loci_maf(test_gt_subset, type = "matrix")
  tidy <- loci_maf(test_gt_subset, type = "tidy")

  expect_equal(list[1][[1]], as.vector(matrix[, 1]))
  expect_equal(rownames(matrix), show_loci(test_gt_subset)$name)
  expect_equal(colnames(matrix), group_keys(test_gt_subset)$population)
  tidy_pop1 <- tidy %>%
    filter(group == "pop1") %>%
    select(value)
  expect_equal(list[1][[1]], tidy_pop1$value)

  # now repeat with multiple blocks of snps
  loci_freq_grp_chunked <- test_gt %>% loci_maf(n_cores = 2, block_size = 2)
  expect_true(all.equal(loci_maf_grp, loci_freq_grp_chunked))

  # test a second grouping variable
  test_gt$region <- c("a", "a", "b", "b", "a", "b", "b")
  test_gt <- test_gt %>% group_by(population, region)
  # several grouping variables give the same results as a single variable
  # combining them
  test_gt_combined <- test_gt %>%
    ungroup() %>%
    mutate(pop_region = paste(population, region, sep = ".")) %>%
    group_by(pop_region)
  expect_equal(
    test_gt %>% loci_maf(type = "matrix"),
    test_gt_combined %>% loci_maf(type = "matrix")
  )
})

test_that("test loci_ with only one individual", {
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

  one_indiv <- test_gt %>% filter(id == "a")
  expect_equal(loci_alt_freq(one_indiv), c(0.5, 0.5, 0, 0.5, 0.5, 1))
  expect_equal(loci_maf(one_indiv), c(0.5, 0.5, 0, 0.5, 0.5, 0))

  # counts for an individual with missing genotypes are consistent with the
  # counts for multiple individuals (missing loci have no valid alleles)
  one_indiv <- test_gt %>% filter(id == "b")
  expect_equal(
    loci_alt_freq(one_indiv, as_counts = TRUE),
    cbind(n_alt = c(2, 1, 0, 0, 0, 0), n_valid = c(2, 2, 2, 0, 2, 0))
  )
  # loci without valid alleles are NA (not NaN), as for several individuals
  expect_identical(loci_alt_freq(one_indiv), c(1, 0.5, 0, NA, 0, NA))
  expect_identical(loci_maf(one_indiv), c(0, 0.5, 0, NA, 0, NA))
  two_indiv <- test_gt %>% filter(id %in% c("b", "c"))
  expect_equal(
    colnames(loci_alt_freq(two_indiv, as_counts = TRUE)),
    c("n_alt", "n_valid")
  )
  # a group without valid alleles at a locus is NA (not NaN)
  grouped_freq <- test_gt %>%
    group_by(population) %>%
    loci_alt_freq(type = "matrix")
  expect_identical(unname(grouped_freq[, "pop2"]), c(1, 1, 0, 0, 0.5, NA))
  grouped_maf <- test_gt %>%
    group_by(population) %>%
    loci_maf(type = "matrix")
  expect_identical(unname(grouped_maf[, "pop2"]), c(0, 0, 0, 0, 0.5, NA))
})


test_that("loci_alt_freq on polyploids", {
  test_genotypes <- rbind(
    c(0, 1, 2, 3, 4),
    c(4, 3, 2, 1, 0),
    c(2, 2, NA, 4, 1)
  )
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = data.frame(
      name = paste0("rs", 1:5),
      chromosome = 1L,
      position = as.integer(1:5 * 10),
      genetic_dist = as.double(rep(0, 5)),
      allele_ref = "A",
      allele_alt = "T"
    ),
    indiv_meta = data.frame(
      id = c("a", "b", "c"),
      population = c("pop1", "pop2", "pop2")
    ),
    ploidy = 4,
    quiet = TRUE,
    backingfile = tempfile()
  )
  # frequencies
  freq <- colSums(test_genotypes, na.rm = TRUE) / (c(3, 3, 2, 3, 3) * 4)
  expect_equal(loci_alt_freq(test_gt), freq)
  # a single individual that is not the first in the FBM (NA, not NaN, for
  # its missing genotype)
  one_indiv <- test_gt %>% filter(id == "c")
  expect_identical(
    loci_alt_freq(one_indiv),
    c(0.5, 0.5, NA, 1, 0.25)
  )
  # a locus where all genotypes are missing is NA (not NaN)
  missing_gt <- gen_tibble(
    x = rbind(c(0, NA, 4), c(3, NA, 2)),
    loci = data.frame(
      name = paste0("rs", 1:3),
      chromosome = 1L,
      position = as.integer(1:3 * 10),
      genetic_dist = as.double(rep(0, 3)),
      allele_ref = "A",
      allele_alt = "T"
    ),
    indiv_meta = data.frame(id = c("a", "b"), population = "pop1"),
    ploidy = 4,
    quiet = TRUE,
    backingfile = tempfile()
  )
  expect_identical(
    loci_alt_freq(missing_gt),
    c(0.375, NA, 0.75)
  )
  # counts
  expect_equal(
    loci_alt_freq(test_gt, as_counts = TRUE),
    cbind(
      n_alt = colSums(test_genotypes, na.rm = TRUE),
      n_valid = c(3, 3, 2, 3, 3) * 4
    )
  )
  expect_equal(
    loci_alt_freq(one_indiv, as_counts = TRUE),
    cbind(n_alt = c(2, 2, 0, 4, 1), n_valid = c(4, 4, 0, 4, 4))
  )
  # a single locus
  one_locus <- test_gt %>% select_loci(3)
  expect_equal(loci_alt_freq(one_locus), 0.5)
  expect_equal(
    loci_alt_freq(one_locus, as_counts = TRUE),
    cbind(n_alt = 4, n_valid = 8)
  )
  # and with multiple blocks of loci
  expect_equal(
    loci_alt_freq(test_gt, block_size = 1),
    freq
  )
  # grouped frequencies are those of each group on its own, for every type
  # (pop2 is only c, so its locus without valid alleles is NA)
  test_gt$population <- c("pop1", "pop1", "pop2")
  grouped_gt <- group_by(test_gt, population)
  freq_map <- group_map(grouped_gt, ~ loci_alt_freq(.x))
  counts_map <- group_map(grouped_gt, ~ loci_alt_freq(.x, as_counts = TRUE))
  maf_map <- group_map(grouped_gt, ~ loci_maf(.x))
  expect_identical(freq_map[[2]], c(0.5, 0.5, NA, 1, 0.25))
  expect_equal(loci_alt_freq(grouped_gt, type = "list"), freq_map)
  expect_equal(
    loci_alt_freq(grouped_gt, as_counts = TRUE, type = "list"),
    counts_map
  )
  expect_equal(loci_maf(grouped_gt, type = "list"), maf_map)
  expect_equal(
    unname(unclass(loci_alt_freq(grouped_gt, type = "matrix"))),
    do.call(cbind, freq_map)
  )
  expect_equal(
    unname(unclass(loci_maf(grouped_gt, type = "matrix"))),
    do.call(cbind, maf_map)
  )
  expect_equal(
    unname(unclass(
      loci_alt_freq(grouped_gt, as_counts = TRUE, type = "matrix")$n_valid
    )),
    sapply(counts_map, function(x) x[, "n_valid"])
  )
  # (tidy has the loci in the outer loop, and the groups in the inner one)
  expect_equal(
    loci_alt_freq(grouped_gt)$value,
    c(t(do.call(cbind, freq_map)))
  )
  expect_equal(loci_maf(grouped_gt)$value, c(t(do.call(cbind, maf_map))))
  expect_equal(
    loci_alt_freq(grouped_gt, as_counts = TRUE)$n_alt,
    c(t(sapply(counts_map, function(x) x[, "n_alt"])))
  )
})

test_that("loci_alt_freq on mixed ploidy (with haploids), without warnings", {
  # a diploid, two tetraploids and a haploid
  test_genotypes <- rbind(
    c(1, 2, NA, 0),
    c(3, 4, 2, 1),
    c(1, 0, 1, NA),
    c(0, 2, 4, 4)
  )
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = data.frame(
      name = paste0("rs", 1:4),
      chromosome = 1L,
      position = as.integer(1:4 * 10),
      genetic_dist = as.double(rep(0, 4)),
      allele_ref = "A",
      allele_alt = "T"
    ),
    indiv_meta = data.frame(id = letters[1:4], population = "pop1"),
    ploidy = c(2, 4, 1, 4),
    quiet = TRUE,
    backingfile = tempfile()
  )
  # counted by hand: each individual contributes its dosage and as many
  # valid alleles as its ploidy (the haploid 1, not halved)
  n_alt <- c(1 + 3 + 1 + 0, 2 + 4 + 0 + 2, 2 + 1 + 4, 0 + 1 + 4)
  n_valid <- c(2 + 4 + 1 + 4, 2 + 4 + 1 + 4, 4 + 1 + 4, 2 + 4 + 4)
  expect_no_warning(freq <- loci_alt_freq(test_gt))
  expect_equal(freq, c(5 / 11, 8 / 11, 7 / 9, 1 / 2))
  expect_equal(n_alt / n_valid, freq)
  expect_equal(
    loci_alt_freq(test_gt, as_counts = TRUE),
    cbind(n_alt = n_alt, n_valid = n_valid)
  )
  expect_equal(loci_maf(test_gt), c(5 / 11, 3 / 11, 2 / 9, 1 / 2))
  # group_map() gives the frequencies of each group
  test_gt$population <- c("pop1", "pop1", "pop2", "pop2")
  expect_equal(
    group_map(group_by(test_gt, population), ~ loci_alt_freq(.x)),
    list(c(4 / 6, 6 / 6, 2 / 4, 1 / 6), c(1 / 5, 2 / 5, 5 / 5, 4 / 4))
  )
  # and so do the grouped functions, for every type, also with groups that
  # mix ploidies (pop2), or of a single individual with a locus without valid
  # alleles (the diploid a, pop1)
  test_gt$population <- c("pop1", "pop2", "pop2", "pop3")
  grouped_gt <- group_by(test_gt, population)
  freq_map <- group_map(grouped_gt, ~ loci_alt_freq(.x))
  counts_map <- group_map(grouped_gt, ~ loci_alt_freq(.x, as_counts = TRUE))
  maf_map <- group_map(grouped_gt, ~ loci_maf(.x))
  expect_identical(freq_map[[1]], c(0.5, 1, NA, 0))
  expect_equal(loci_alt_freq(grouped_gt, type = "list"), freq_map)
  expect_equal(
    loci_alt_freq(grouped_gt, as_counts = TRUE, type = "list"),
    counts_map
  )
  expect_equal(loci_maf(grouped_gt, type = "list"), maf_map)
  expect_equal(
    unname(unclass(loci_alt_freq(grouped_gt, type = "matrix"))),
    do.call(cbind, freq_map)
  )
  expect_equal(
    unname(unclass(loci_maf(grouped_gt, type = "matrix"))),
    do.call(cbind, maf_map)
  )
  expect_equal(
    unname(unclass(
      loci_alt_freq(grouped_gt, as_counts = TRUE, type = "matrix")$n_valid
    )),
    sapply(counts_map, function(x) x[, "n_valid"])
  )
  expect_equal(
    loci_alt_freq(grouped_gt)$value,
    c(t(do.call(cbind, freq_map)))
  )
  expect_equal(loci_maf(grouped_gt)$value, c(t(do.call(cbind, maf_map))))
  expect_equal(
    loci_alt_freq(grouped_gt, as_counts = TRUE)$n_alt,
    c(t(sapply(counts_map, function(x) x[, "n_alt"])))
  )
})

test_that("loci_alt_freq grouped with one allele", {
  test_gt <- load_example_gt("grouped_gen_tbl")
  test_gt <- test_gt %>% select_loci(1)
  out_tbl <- loci_alt_freq(test_gt)
  expect_true(all(out_tbl$group == unique(test_gt$population)))

  out_list <- loci_alt_freq(test_gt, type = "list")
  expect_equal(length(out_list), length(unique(test_gt$population)))

  out_mat <- loci_alt_freq(test_gt, type = "matrix")
  expect_true(all(colnames(out_mat) == unique(test_gt$population)))
})

test_that("loci_alt_freq grouped with one group", {
  test_gt <- load_example_gt("grouped_gen_tbl") %>%
    dplyr::filter(population == "pop1") %>%
    dplyr::group_by(population)

  out_mat <- loci_alt_freq(test_gt, type = "matrix")
  expect_equal(colnames(out_mat), dplyr::group_keys(test_gt)$population)
  expect_equal(rownames(out_mat), show_loci(test_gt)$name)

  out_list <- loci_alt_freq(test_gt, type = "list")
  expect_equal(length(out_list), length(unique(test_gt$population)))

  out_tbl <- loci_alt_freq(test_gt, type = "tidy")
  expect_equal(
    out_tbl$group,
    rep(unique(test_gt$population), count_loci(test_gt))
  )
})

test_that("grouped loci_alt_freq counts follow type", {
  test_gt <- load_example_gt("grouped_gen_tbl")
  counts_map <- group_map(test_gt, ~ loci_alt_freq(.x, as_counts = TRUE))
  # tidy (the default): the rows of the frequencies, with n_alt and n_valid
  counts_tbl <- loci_alt_freq(test_gt, as_counts = TRUE)
  freq_tbl <- loci_alt_freq(test_gt)
  expect_named(counts_tbl, c("loci", "group", "n_alt", "n_valid"))
  expect_equal(counts_tbl[c("loci", "group")], freq_tbl[c("loci", "group")])
  valid <- counts_tbl$n_valid > 0
  expect_equal(
    counts_tbl$n_alt[valid] / counts_tbl$n_valid[valid],
    freq_tbl$value[valid]
  )
  # a grouping variable called n_valid keeps its values (renamed, with a
  # message, as by bind_cols())
  clash_gt <- test_gt %>%
    mutate(n_valid = population) %>%
    group_by(population, n_valid)
  expect_message(
    clash_tbl <- loci_alt_freq(clash_gt, as_counts = TRUE),
    "New names"
  )
  expect_named(
    clash_tbl,
    c("loci", "population", "n_valid...3", "n_alt", "n_valid...5")
  )
  expect_equal(clash_tbl$n_valid...3, clash_tbl$population)
  expect_equal(clash_tbl$n_valid...5, counts_tbl$n_valid)
  # list: one two-column matrix per group, as loci_alt_freq() on each group
  expect_equal(
    loci_alt_freq(test_gt, as_counts = TRUE, type = "list"),
    counts_map
  )
  # matrix: the two matrices, with loci in rows and groups in columns
  counts_mat <- loci_alt_freq(test_gt, as_counts = TRUE, type = "matrix")
  expect_named(counts_mat, c("n_alt", "n_valid"))
  expect_equal(colnames(counts_mat$n_valid), group_keys(test_gt)$population)
  expect_equal(rownames(counts_mat$n_alt), show_loci(test_gt)$name)
  expect_equal(
    unname(unclass(counts_mat$n_alt)[, 2]),
    unname(counts_map[[2]][, "n_alt"])
  )
  # with a single group, they are still matrices
  one_grp <- test_gt %>%
    filter(population == "pop1") %>%
    group_by(population)
  expect_equal(
    dim(loci_alt_freq(one_grp, as_counts = TRUE, type = "matrix")$n_alt),
    c(count_loci(one_grp), 1)
  )
})

test_that("grouped loci_ functions work with factor and numeric groups", {
  test_genotypes <- rbind(
    c(0, 1, 2, NA),
    c(2, 1, 0, 0),
    c(2, 2, 0, 2),
    c(0, 0, 2, 2)
  )
  test_loci <- data.frame(
    name = paste0("rs", 1:4),
    chromosome = 1L,
    position = as.integer(1:4 * 10),
    genetic_dist = as.double(rep(0, 4)),
    allele_ref = "A",
    allele_alt = "T"
  )
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = data.frame(
      id = c("a", "b", "c", "d"),
      population = c("p1", "p1", "p2", "p2")
    ),
    quiet = TRUE,
    backingfile = tempfile()
  )
  chr_grp <- test_gt %>% group_by(population)
  # factor groups
  test_gt$pop_factor <- factor(test_gt$population)
  fct_grp <- test_gt %>% group_by(pop_factor)
  # numeric groups that are not 1..k
  test_gt$pop_numeric <- c(2, 2, 5, 5)
  num_grp <- test_gt %>% group_by(pop_numeric)
  loci_funs <- list(
    loci_alt_freq, loci_maf, loci_missingness, loci_hwe, loci_pi
  )
  for (this_fun in loci_funs) {
    chr_mat <- this_fun(chr_grp, type = "matrix")
    chr_tidy <- this_fun(chr_grp, type = "tidy")
    fct_mat <- this_fun(fct_grp, type = "matrix")
    expect_equal(colnames(fct_mat), c("p1", "p2"))
    expect_equal(unclass(fct_mat), unclass(chr_mat))
    # the tidy group column keeps the type of the grouping variable
    fct_tidy <- this_fun(fct_grp, type = "tidy")
    expect_equal(fct_tidy$group, factor(chr_tidy$group))
    expect_equal(fct_tidy[-2], chr_tidy[-2])
    num_mat <- this_fun(num_grp, type = "matrix")
    expect_equal(colnames(num_mat), c("2", "5"))
    expect_equal(as.vector(num_mat), as.vector(chr_mat))
    num_tidy <- this_fun(num_grp, type = "tidy")
    expect_equal(num_tidy$group, rep(c(2, 5), 4))
    expect_equal(num_tidy$value, chr_tidy$value)
  }
})

test_that("grouped loci_ functions keep empty groups with .drop = FALSE", {
  test_genotypes <- rbind(
    c(0, 1, 2, NA),
    c(2, 1, 0, 0),
    c(2, 2, 0, 2),
    c(0, 0, 2, 2)
  )
  test_loci <- data.frame(
    name = paste0("rs", 1:4),
    chromosome = 1L,
    position = as.integer(1:4 * 10),
    genetic_dist = as.double(rep(0, 4)),
    allele_ref = "A",
    allele_alt = "T"
  )
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = data.frame(
      id = c("a", "b", "c", "d"),
      # the last level has no individuals
      population = factor(
        c("p1", "p1", "p2", "p2"),
        levels = c("p1", "p2", "p3")
      )
    ),
    quiet = TRUE,
    backingfile = tempfile()
  )
  drop_grp <- test_gt %>% group_by(population)
  keep_grp <- test_gt %>% group_by(population, .drop = FALSE)
  loci_funs <- list(
    loci_alt_freq, loci_maf, loci_missingness, loci_hwe, loci_pi
  )
  for (this_fun in loci_funs) {
    drop_mat <- this_fun(drop_grp, type = "matrix")
    keep_mat <- this_fun(keep_grp, type = "matrix")
    expect_equal(colnames(keep_mat), c("p1", "p2", "p3"))
    expect_equal(unclass(keep_mat)[, 1:2], unclass(drop_mat))
    keep_tidy <- this_fun(keep_grp, type = "tidy")
    expect_equal(nrow(keep_tidy), 4 * 3)
    # the tidy output, whose values the kernels return in the order of its
    # rows (by_locus), is the matrix output pivoted (also for the empty
    # group, which loci_hwe() sets to NA)
    expect_identical(
      keep_tidy,
      format_grouped_output(
        matrix(unclass(keep_mat), nrow = 4),
        group_ids = c("p1", "p2", "p3"),
        loci_names = loci_names(test_gt),
        type = "tidy",
        group_keys = dplyr::group_keys(keep_grp)
      )
    )
  }
  keep_counts <- loci_alt_freq(keep_grp, as_counts = TRUE, type = "matrix")
  expect_equal(ncol(keep_counts$n_alt), 3)
  expect_equal(unname(unclass(keep_counts$n_valid)[, 3]), rep(0, 4))
  # the tidy counts (by_locus) are the two matrices, pivoted
  expect_identical(
    loci_alt_freq(keep_grp, as_counts = TRUE),
    format_grouped_counts(
      n_alt = matrix(unclass(keep_counts$n_alt), nrow = 4),
      n_valid = matrix(unclass(keep_counts$n_valid), nrow = 4),
      groups = .group_info(keep_grp),
      loci_names = loci_names(test_gt),
      type = "tidy"
    )
  )
})

test_that("format_grouped_output tidy is the pivoted matrix", {
  out_mat <- matrix(c(0.1, 0.2, NA, 0.4, 0.5, 0.6), nrow = 3)
  # character and integer loci names
  for (loci_names in list(c("rs1", "rs2", "rs3"), c(10L, 20L, 30L))) {
    tidy <- format_grouped_output(out_mat, c("p1", "p2"), loci_names, "tidy")
    pivoted <- as.data.frame(out_mat)
    colnames(pivoted) <- c("p1", "p2")
    pivoted$loci <- loci_names
    pivoted <- tidyr::pivot_longer(
      pivoted,
      cols = c("p1", "p2"),
      names_to = "group"
    )
    expect_identical(tidy, pivoted)
  }
  # a single group, as a vector
  tidy <- format_grouped_output(c(0.1, 0.2), factor("p1"), 1:2, "tidy")
  expect_identical(tidy$loci, 1:2)
  expect_identical(tidy$group, c("p1", "p1"))
  expect_identical(tidy$value, c(0.1, 0.2))
})

test_that("loci_alt_freq matches a reference for reordered indiv and loci", {
  test_genotypes <- rbind(
    c(1, 1, 0, 1, 1, 0),
    c(2, 1, 0, NA, 0, 0),
    c(2, NA, 0, 0, 1, 1),
    c(1, 0, 0, 1, 0, 0),
    c(1, 2, 0, 1, 2, 1),
    c(0, 0, 0, 0, NA, 1),
    c(0, 1, 1, 0, 1, NA)
  )
  test_indiv_meta <- data.frame(
    id = c("a", "b", "c", "d", "e", "f", "g"),
    population = c("pop1", "pop2", "pop1", "pop2", "pop1", "pop3", "pop3")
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
  # reorder (and drop some) individuals and loci
  indiv_order <- c(7, 2, 5, 1, 4, 3)
  loci_order <- c(6, 2, 4, 1)
  sub_gt <- test_gt %>%
    dplyr::slice(indiv_order) %>%
    select_loci(all_of(loci_order))
  sub_geno <- test_genotypes[indiv_order, loci_order]
  # reference frequencies from the genotype matrix
  ref_freq <- function(geno) {
    colSums(geno, na.rm = TRUE) / (2 * colSums(!is.na(geno)))
  }
  expect_equal(loci_alt_freq(sub_gt), ref_freq(sub_geno))
  sub_grp <- sub_gt %>% group_by(population)
  grp_mat <- loci_alt_freq(sub_grp, type = "matrix")
  for (pop in colnames(grp_mat)) {
    expect_equal(
      unname(unclass(grp_mat)[, pop]),
      ref_freq(sub_geno[sub_gt$population == pop, , drop = FALSE])
    )
  }
  # codes that are not small integers (e.g. dosages) use a different code
  # path, which must give the same results (bytes 0 to 3 decode as with
  # CODE_012)
  attr(sub_gt$genotypes, "fbm")$code256 <- bigsnpr::CODE_DOSAGE
  expect_equal(loci_alt_freq(sub_gt), ref_freq(sub_geno))
  expect_equal(loci_alt_freq(sub_grp, type = "matrix"), grp_mat)
  attr(sub_gt$genotypes, "fbm")$code256 <- bigsnpr::CODE_012
})

test_that("n_cores is checked, and 0 uses all the available cores", {
  example_gt <- load_example_gt("gen_tbl")
  # not a whole number of at least 0
  for (bad in list(-1, 1.5, NA, c(1, 2), "2", NULL)) {
    expect_error(
      loci_alt_freq(example_gt, n_cores = bad),
      "'n_cores' should be a whole number"
    )
  }
  # more cores than the machine has
  expect_error(
    loci_alt_freq(
      example_gt,
      n_cores = getOption("bigstatsr.ncores.max") + 1
    ),
    "more than the"
  )
  # 0 is all the cores available to the process (at most 2 in the tests,
  # whose option mc.cores is 2, see setup.R)
  expect_identical(
    check_n_cores(0),
    as.integer(parallelly::availableCores())
  )
  expect_lte(check_n_cores(0), 2)
  expect_identical(check_n_cores(2), 2L)
  expect_identical(
    loci_alt_freq(example_gt, n_cores = 0),
    loci_alt_freq(example_gt, n_cores = 1)
  )
})
