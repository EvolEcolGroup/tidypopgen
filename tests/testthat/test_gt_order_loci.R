test_that("manually resorted table is respected by loci functions", {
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

  # test that loci functions can handle rearranged loci table
  original_freq_alt <- test_gt %>% loci_alt_freq()
  # create new tibble to reorder
  reorder_test_gt <- test_gt
  set.seed(123)
  new_order <- sample(seq_len(nrow(show_loci(test_gt))))
  show_loci(reorder_test_gt) <- show_loci(test_gt)[new_order, ]
  # estimate new frequencies
  reordered_freq_alt <- reorder_test_gt %>% loci_alt_freq()
  # check that the frequencies are the same
  expect_true(all(original_freq_alt[new_order] == reordered_freq_alt))
  # but clumping does generate an error
  expect_no_error(test_gt %>% loci_ld_clump(thr_r2 = 0.2))
  expect_error(
    reorder_test_gt %>% loci_ld_clump(thr_r2 = 0.2),
    "Your loci have been resorted"
  )
})

test_that("gt_update_backingfile correctly updates", {
  test_indiv_meta <- data.frame(
    id = c("a", "b", "c", "d", "e"),
    population = c("pop1", "pop1", "pop2", "pop2", "pop2")
  )
  test_genotypes <- rbind(
    c(1, 1, 0, 1, 1, 0),
    c(2, 1, 0, 0, 0, 0),
    c(2, 2, 0, 0, 1, 1),
    c(NA, 2, 0, NA, NA, 0),
    c(0, 1, 0, 0, 0, 1)
  )
  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = paste0("chr", c(2, 1, 1, 1, 1, 2)),
    position = as.integer(c(23, 3, 5, 65, 343, 46)),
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
  subset_reorder_test_gt <- test_gt %>% select_loci(c(2, 4, 5, 1, 6))
  expect_true(is_loci_table_ordered(
    subset_reorder_test_gt,
    error_on_false = FALSE
  ))
  subset_reorder_test_gt <- subset_reorder_test_gt[c(2, 1, 4, 5), ]
  # now save the updated backing matrix
  new_gt <- gt_update_backingfile(subset_reorder_test_gt, quiet = TRUE)

  # check a new .gt is saved
  expect_true(file.exists(bigstatsr::sub_bk(
    gt_get_file_names(new_gt)[2],
    ".gt"
  )))

  # the new gt should be identical to the original one, minus the big indices
  expect_identical(
    show_genotypes(new_gt),
    show_genotypes(subset_reorder_test_gt)
  )
  expect_identical(
    show_loci(new_gt)[, -1],
    show_loci(subset_reorder_test_gt)[, -1]
  )
  # loci big index should now be sequential
  expect_identical(show_loci(new_gt)$big_index, 1:count_loci(new_gt))

  # and if we reload the .gt it is the same
  path_gt <- bigstatsr::sub_bk(gt_get_file_names(new_gt)[2], ".gt")
  reload_gt <- gt_load(path_gt)
  expect_true(all.equal(new_gt, reload_gt, check.attributes = FALSE))

  # if loci are out of order, gt_update_backingfile proceeds, and does not error
  show_loci(subset_reorder_test_gt) <-
    show_loci(subset_reorder_test_gt)[c(1, 3, 2, 4, 5), ]
  out_of_order <- gt_update_backingfile(
    subset_reorder_test_gt,
    quiet = TRUE,
    rm_unsorted_dist = TRUE
  )
  expect_identical(
    show_loci(subset_reorder_test_gt)[, -1],
    show_loci(out_of_order)[, -1]
  )
})

test_that("gt_update_backingfile stores diploids of mixed data as diploid", {
  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = paste0("chr", c(1, 1, 1, 1, 2, 2)),
    position = as.integer(c(3, 5, 65, 343, 23, 456)),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", "G", "C", "G", "A")
  )
  # two diploids with missing genotypes, a pseudohaploid-looking diploid (all
  # homozygous) and a tetraploid: missing genotypes are byte 5
  mixed_genotypes <- rbind(
    c(1, 1, 0, NA, 1, 0),
    c(2, NA, 1, 0, 1, 1),
    c(0, 2, 0, 2, 0, 2),
    c(4, 3, 0, 1, 2, 4)
  )
  mixed_gt <- gen_tibble(
    x = mixed_genotypes,
    loci = test_loci,
    indiv_meta = data.frame(id = letters[1:4], population = "A"),
    ploidy = c(2, 2, 2, 4),
    backingfile = tempfile(),
    quiet = TRUE
  )
  dip_gt <- gt_update_backingfile(mixed_gt[1:3, ],
    backingfile = tempfile(), quiet = TRUE
  )
  expect_identical(attr(dip_gt$genotypes, "fbm")$code256, bigsnpr::CODE_012)
  expect_equal(show_genotypes(dip_gt), mixed_genotypes[1:3, ])
  expect_equal(show_ploidy(dip_gt), 2)
  # missing genotypes are byte 3 (the raw bytes), as in other diploid data
  raw_bytes <- .gt_get_fbm(dip_gt)$copy(code = as.numeric(0:255))[, ]
  expect_true(all(raw_bytes[is.na(mixed_genotypes[1:3, ])] == 3))
  # also with pseudohaploids
  pseudo_gt <- gt_pseudohaploid(mixed_gt[1:3, ], test_n_loci = 6)
  expect_equal(show_ploidy(pseudo_gt), -2)
  pseudo_gt <- gt_update_backingfile(pseudo_gt,
    backingfile = tempfile(), quiet = TRUE
  )
  expect_identical(attr(pseudo_gt$genotypes, "fbm")$code256, bigsnpr::CODE_012)
  expect_equal(show_genotypes(pseudo_gt), mixed_genotypes[1:3, ])
  expect_equal(show_ploidy(pseudo_gt), -2)
  expect_equal(indiv_ploidy(pseudo_gt), c(2, 2, 1))
  # mixed data keep their code256
  mixed_new <- gt_update_backingfile(mixed_gt,
    backingfile = tempfile(), quiet = TRUE
  )
  expect_identical(
    attr(mixed_new$genotypes, "fbm")$code256,
    attr(mixed_gt$genotypes, "fbm")$code256
  )
  expect_equal(show_genotypes(mixed_new), mixed_genotypes)
})

test_that("gt_update_backingfile needs individuals and loci", {
  test_gt <- load_example_gt("gen_tbl")
  expect_error(
    gt_update_backingfile(test_gt[0, ], backingfile = tempfile(), quiet = TRUE),
    "no individuals to write"
  )
  expect_error(
    gt_update_backingfile(select_loci(test_gt, integer(0)),
      backingfile = tempfile(), quiet = TRUE
    ),
    "no loci to write"
  )
})

test_that("gt_order_loci reorders and regenerates backingfiles", {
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

  # create new tibble to reorder
  reorder_test_gt <- test_gt
  set.seed(123)
  new_order <- sample(seq_len(nrow(show_loci(test_gt))))
  show_loci(reorder_test_gt) <- show_loci(test_gt)[new_order, ]

  # write out to plink
  path <- paste0(tempfile(), "_outoforder")
  gt_as_plink(reorder_test_gt, path)
  path_bed <- paste0(path, ".bed")

  # read back in
  reorder_test_gt <- gen_tibble(path_bed, quiet = TRUE)
  expect_true(is.integer(show_loci(reorder_test_gt)$position))

  # loci are out of order
  expect_false(is_loci_table_ordered(reorder_test_gt))
  expect_error(
    is_loci_table_ordered(reorder_test_gt, error_on_false = TRUE),
    "Your loci are not sorted within chromosomes"
  )

  # test gt_order_loci
  reorder_test_gt <- gt_order_loci(
    reorder_test_gt,
    use_current_table = FALSE,
    quiet = TRUE
  )

  # loci are now ordered, and backingfiles updated (v2)
  expect_true(is_loci_table_ordered(reorder_test_gt))
  expect_equal(
    normalizePath(gt_get_file_names(reorder_test_gt)),
    normalizePath(c(paste0(path, "_v2.rds"), paste0(path, "_v2.bk")))
  )

  # now save the gen_tibble
  gt_save(reorder_test_gt, quiet = TRUE)

  path_gt <- paste0(path, "_v2.gt")
  # reload and check the backingfile is updated
  reorder_test_gt_reload <- gt_load(path_gt)
  gt_get_file_names(reorder_test_gt_reload)
})

test_that("gt_order_loci catches unsorted and duplicated positions", {
  # gt_order_loci catches unsorted and duplicated positions when
  # use_current_table = TRUE, and duplicated positions
  # when use_current_table = FALSE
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
    chromosome = paste0("chr", c(2, 1, 1, 1, 1, 2)),
    position = as.integer(c(23, 3, 5, 65, 343, 46)),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )
  path <- tempfile()
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE,
    backingfile = path
  )

  # manually reorder the loci
  loci <- show_loci(test_gt)
  new_order <- c(2, 3, 4, 5, 1, 6)
  show_loci(test_gt) <- show_loci(test_gt)[new_order, ]
  expect_true(is_loci_table_ordered(test_gt))

  # test gt_order_loci use_current_table = TRUE
  test_gt <- gt_order_loci(test_gt, use_current_table = TRUE, quiet = TRUE)
  # now save the gen_tibble
  gt_save(test_gt, quiet = TRUE)

  # loci are still as they were reordered manually
  expect_equal(
    show_loci(test_gt) %>% select(-big_index),
    loci[new_order, ] %>% select(-big_index)
  )

  # but the backingfile has been updated
  expect_equal(
    normalizePath(gt_get_file_names(test_gt)),
    normalizePath(c(paste0(path, "_v2.rds"), paste0(path, "_v2.bk")))
  )

  # if use_current_table = TRUE, but the loci are not ordered, check for errors
  # manually reorder the loci for chromosomes to be out of order
  new_order <- c(5, 1, 2, 3, 4, 6)
  show_loci(test_gt) <- show_loci(test_gt)[new_order, ]
  expect_error(
    gt_order_loci(test_gt, use_current_table = TRUE, quiet = TRUE),
    "All SNPs in a chromosome should be adjacent in the loci table"
  )
  gt_save(test_gt, quiet = TRUE)
  # manually reorder the loci for positions to be out of order
  new_order <- c(3, 4, 2, 5, 1, 6)
  show_loci(test_gt) <- show_loci(test_gt)[new_order, ]
  expect_false(
    is_loci_table_ordered(test_gt),
    "Your loci are not sorted within chromosomes"
  )
  expect_error(
    gt_order_loci(test_gt, use_current_table = TRUE, quiet = TRUE),
    "Your loci are not sorted within chromosomes"
  )
  # if use_current_table = TRUE, but loci contains duplicates, check for errors
  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = paste0("chr", c(1, 1, 1, 1, 1, 1)),
    position = as.integer(c(3, 3, 5, 65, 343, 46)),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )
  path <- tempfile()
  expect_warning(test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE,
    allow_duplicates = TRUE,
    backingfile = path
  ), "You have allowed duplicated loci")
  new_order <- c(1, 2, 3, 6, 4, 5)
  # manually reorder so loci are ordered, but have duplicates
  show_loci(test_gt) <- show_loci(test_gt)[new_order, ]
  expect_error(
    is_loci_table_ordered(test_gt, error_on_false = TRUE),
    "Your loci table contains duplicates"
  )

  expect_setequal(
    find_duplicated_loci(test_gt$genotypes,
      error_on_false = FALSE,
      list_duplicates = TRUE
    ),
    c("rs1", "rs2")
  )

  expect_error(
    gt_order_loci(test_gt, use_current_table = TRUE, quiet = TRUE),
    "Your loci table contains duplicates"
  )
  # and if use_current_table = FALSE, check for errors too
  expect_error(
    gt_order_loci(test_gt, use_current_table = FALSE, quiet = TRUE),
    "Your loci table contains duplicates"
  )
})

test_that("gt_order_loci catches unsorted and duplicated genetic_dist", {
  # gt_order_loci catches unsorted and duplicated genetic_dist
  # when use_current_table = TRUE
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
    position = as.integer(c(3, 5, 65, 343, 27, 83)),
    genetic_dist = as.double(c(0.3, 0.7, 0, 0.2, 0.0, 0.3)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )
  path <- tempfile()
  test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE,
    backingfile = path
  )
  expect_true(is_loci_table_ordered(test_gt, ignore_genetic_dist = TRUE))
  expect_false(is_loci_table_ordered(test_gt, ignore_genetic_dist = FALSE))
  # now order it
  ordered_test_gt <-
    gt_order_loci(test_gt,
      use_current_table = FALSE,
      ignore_genetic_dist = TRUE,
      quiet = TRUE
    )

  expect_error(
    gt_order_loci(
      test_gt,
      use_current_table = TRUE,
      ignore_genetic_dist = FALSE,
      quiet = TRUE
    ),
    "Your genetic distances are not sorted within chromosomes"
  )
  expect_error(
    gt_order_loci(
      test_gt,
      use_current_table = FALSE,
      ignore_genetic_dist = FALSE,
      quiet = TRUE
    ),
    "Your genetic distances are not sorted within chromosomes"
  )

  # now we pass the test as we set genetic distances to zero
  expect_true(is_loci_table_ordered(
    ordered_test_gt,
    ignore_genetic_dist = FALSE,
    error_on_false = FALSE
  ))
  # check that genetic_dist is all zero
  expect_equal(show_loci(ordered_test_gt)$genetic_dist, rep(0, 6))
})

test_that("gt_update_backingfile catches unsorted and duplicated genetic_dist", { # nolint
  # gt_update_backingfile catches unsorted and duplicated genetic_dist
  # when rm_unsorted_dist = TRUE
  test_indiv_meta <- data.frame(
    id = c("a", "b", "c"),
    population = c("pop1", "pop1", "pop2")
  )
  test_genotypes <- rbind(
    c(1, 1, 0, 1, 1, 0),
    c(2, 1, 0, 0, 0, 0),
    c(2, 2, 0, 0, 1, 1)
  )
  # Test dist out of order
  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = as.character(c(1, 1, 1, 1, 1, 1)),
    position = as.integer(c(3, 5, 25, 46, 65, 343)),
    genetic_dist = c(0.1, 0.3, 0.2, 0.4, 0.5, 0.6),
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
  expect_equal(show_loci(test_gt)$genetic_dist, c(0.1, 0.3, 0.2, 0.4, 0.5, 0.6))

  test_gt <- gt_update_backingfile(test_gt,
    rm_unsorted_dist = TRUE,
    quiet = TRUE
  )
  # after updating backingfile, genetic_dist should all be zero
  expect_equal(show_loci(test_gt)$genetic_dist, c(0, 0, 0, 0, 0, 0))
})

test_that("genetic_dist sorted within chromosomes are kept", {
  test_genotypes <- rbind(
    c(1, 1, 0, 1, 1, 0),
    c(2, 1, 0, 0, 0, 0),
    c(2, 2, 0, 0, 1, 1)
  )
  # sorted within each chromosome, but restarting at each chromosome (so
  # unsorted across the table), or sorted across the whole table
  for (gen_dist in list(
    c(0.1, 0.2, 0.3, 0, 0.5, 0.6),
    c(0.1, 0.2, 0.3, 0.3, 0.5, 0.6)
  )) {
    test_gt <- gen_tibble(
      x = test_genotypes,
      loci = data.frame(
        name = paste0("rs", 1:6),
        chromosome = c("chr1", "chr1", "chr1", "chr2", "chr2", "chr2"),
        position = as.integer(c(3, 5, 25, 4, 65, 343)),
        genetic_dist = gen_dist,
        allele_ref = c("A", "T", "C", "G", "C", "T"),
        allele_alt = c("T", "C", NA, "C", "G", "A")
      ),
      indiv_meta = data.frame(id = c("a", "b", "c")),
      quiet = TRUE,
      backingfile = tempfile()
    )
    expect_true(is_loci_table_ordered(test_gt, ignore_genetic_dist = FALSE))
    test_gt <- gt_update_backingfile(test_gt, quiet = TRUE)
    expect_equal(show_loci(test_gt)$genetic_dist, gen_dist)
  }
})


test_that("is_loci_table_ordered catches unsorted genetic_dist", { # nolint
  # is_loci_table_ordered catches unsorted genetic_dist
  # when ignore_genetic_dist = FALSE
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
    chromosome = as.character(c(1, 1, 1, 1, 1, 1)),
    position = as.integer(c(3, 5, 25, 46, 65, 343)),
    genetic_dist = c(0.1, 0.3, 0.2, 0.4, 0.5, 0.6),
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
  expect_false(is_loci_table_ordered(test_gt, ignore_genetic_dist = FALSE))
  expect_error(
    is_loci_table_ordered(
      test_gt,
      error_on_false = TRUE,
      ignore_genetic_dist = FALSE
    ),
    "Your genetic distances are not sorted within chromosomes"
  )
  # is_loci_table_ordered ignores duplication and returns TRUE warning
  # when all genetic_dist is set to 0
  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = as.character(c(1, 1, 1, 1, 1, 1)),
    position = as.integer(c(3, 4, 25, 46, 65, 343)),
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
  expect_true(is_loci_table_ordered(test_gt, ignore_genetic_dist = FALSE))
})

test_that("is_loci_table_ordered catches unsorted and duplicated positions", {
  # is_loci_table_ordered catches duplicated positions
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
    chromosome = as.character(c(1, 1, 1, 1, 1, 1)),
    position = as.integer(c(3, 3, 25, 46, 65, 343)),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("A", "T", "C", "G", "C", "T"),
    allele_alt = c("T", "C", NA, "C", "G", "A")
  )
  expect_warning(test_gt <- gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    quiet = TRUE,
    allow_duplicates = TRUE,
    backingfile = tempfile()
  ), "You have allowed duplicated loci")
  expect_false(is_loci_table_ordered(test_gt))
  expect_error(
    is_loci_table_ordered(test_gt, error_on_false = TRUE),
    "Your loci table contains duplicates"
  )
  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = paste0("chr", c(2, 1, 1, 1, 1, 2)),
    position = as.integer(c(23, 3, 5, 65, 343, 46)),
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
  # subset and reorder
  expect_false(is_loci_table_ordered(test_gt, error_on_false = FALSE))
  expect_error(
    is_loci_table_ordered(test_gt, error_on_false = TRUE),
    "All SNPs in a chromosome should be adjacent"
  )
  test_loci <- data.frame(
    name = paste0("rs", 1:6),
    chromosome = paste0("chr", c(1, 1, 1, 1, 2, 2)),
    position = as.integer(c(5, 3, 65, 343, 23, 456)),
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
  # loci are out of order
  expect_false(is_loci_table_ordered(test_gt))
  expect_error(
    is_loci_table_ordered(test_gt, error_on_false = TRUE),
    "Your loci are not sorted within chromosomes"
  )
})


test_that("check updated positions/distances are inherited by the merged gt", {
  raw_path_pop_b <- system.file("extdata/pop_b.bed", package = "tidypopgen")
  bigsnp_path_b <- bigsnpr::snp_readBed(
    raw_path_pop_b,
    backingfile = tempfile("test_b_")
  )
  pop_b_gt <- gen_tibble(bigsnp_path_b, quiet = TRUE)
  raw_path_pop_a <- system.file("extdata/pop_a.bed", package = "tidypopgen")
  bigsnp_path_a <- bigsnpr::snp_readBed(
    raw_path_pop_a,
    backingfile = tempfile("test_a_")
  )
  pop_a_gt <- gen_tibble(bigsnp_path_a, quiet = TRUE)
  # Edit genetic_dist in loci table of pop_a_gt
  show_loci(pop_a_gt)$genetic_dist <- c(seq(0.01, 0.16, 0.01))
  # Update backingfiles to store this change
  pop_a_gt <- gt_update_backingfile(
    pop_a_gt,
    rm_unsorted_dist = FALSE,
    quiet = TRUE
  )
  # check we're now using the correct backingfiles
  # gt_get_file_names(pop_a_gt) #nolint
  merged_gen <- rbind.gen_tbl(
    pop_a_gt,
    pop_b_gt,
    flip_strand = TRUE,
    quiet = TRUE,
    backingfile = tempfile()
  )
  # check that the genetic_dist is as expected in the merged gt
  expect_equal(
    show_loci(merged_gen)$genetic_dist,
    c(seq(0.02, 0.06, 0.01), 0.08, 0.09, seq(0.12, 0.16, 0.01))
  )
})


test_that("cast_chromosome_to_int transforms correctly from character", {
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
    chromosome = as.character(c(2, 13, 8, 1, 2, 3)),
    position = as.integer(c(23, 3, 5, 65, 343, 46)),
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
  expect_equal(
    cast_chromosome_to_int(show_loci(test_gt)$chromosome),
    c(2, 13, 8, 1, 2, 3)
  )
  # use gt_order_loci to reorder
  test_gt <- gt_order_loci(test_gt, use_current_table = FALSE, quiet = TRUE)
  expect_equal(
    cast_chromosome_to_int(show_loci(test_gt)$chromosome),
    c(1, 2, 2, 3, 8, 13)
  )
})


test_that("cast_chromosome_to_int transforms correctly from factor", {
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
    chromosome = as.factor(c(2, 13, 8, 1, 2, 3)),
    position = as.integer(c(23, 3, 5, 65, 343, 46)),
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
  # check chr_int makes sense
  expect_equal(
    cast_chromosome_to_int(show_loci(test_gt)$chromosome),
    c(2, 13, 8, 1, 2, 3)
  )
  # use gt_order_loci to reorder
  test_gt <- gt_order_loci(test_gt, use_current_table = FALSE, quiet = TRUE)
  expect_equal(
    cast_chromosome_to_int(show_loci(test_gt)$chromosome),
    c(1, 2, 2, 3, 8, 13)
  )
  expect_equal(
    as.character(show_loci(test_gt)$chromosome),
    as.character(c(1, 2, 2, 3, 8, 13))
  )
})

test_that("cast_chromosome_to_int keeps numeric names with non-numeric ones", {
  # numeric names keep their own value, non-numeric ones are coded above the
  # largest numeric value, in order of first appearance
  expect_identical(
    cast_chromosome_to_int(c("1", "2", "10", "X", "Y", "MT", "2", "X")),
    c(1L, 2L, 10L, 11L, 12L, 13L, 2L, 11L)
  )
  expect_identical(
    cast_chromosome_to_int(c("chr1", "chr2", "chr10", "chrX")),
    c(1L, 2L, 10L, 11L)
  )
  # for factors, non-numeric names are coded in the order of the levels
  expect_identical(
    cast_chromosome_to_int(factor(c("chr2", "chrY", "chr10", "chrX"))),
    c(2L, 12L, 10L, 11L)
  )
  # missing values remain missing
  expect_identical(
    cast_chromosome_to_int(c("1", NA, "X")),
    c(1L, NA, 2L)
  )
  # all non-numeric names
  expect_identical(cast_chromosome_to_int(c("b", "a", "b")), c(1L, 2L, 1L))
  # prefixes in any case are stripped; names with a prefix and without it
  # are the same chromosome; a final newline is not a number
  expect_identical(
    cast_chromosome_to_int(
      c("Chr_2", "cHrX", "X", "CHROMOSOME_01", "c", "x", "3\n", "chr")
    ),
    c(2L, 3L, 3L, 1L, 4L, 5L, 6L, 7L)
  )
  # with unused levels, non-numeric names keep the order of all the levels
  # ("b" comes first, as "chrb")
  expect_identical(
    cast_chromosome_to_int(factor(c("b", "a"), levels = c("chrb", "a", "b"))),
    c(1L, 2L)
  )

  # gt_order_loci sorts numeric chromosomes numerically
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
    chromosome = c("X", "10", "2", "1", "MT", "2"),
    position = as.integer(c(23, 3, 5, 65, 343, 46)),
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
  test_gt <- gt_order_loci(test_gt, quiet = TRUE)
  expect_equal(
    as.character(show_loci(test_gt)$chromosome),
    c("1", "2", "2", "10", "MT", "X")
  )
})

test_that("gt_update_backingfile works if n loci is a multiple of chunk_size", {
  example_gt <- load_example_gt("gen_tbl")
  # 6 loci, processed in 2 chunks of 3 loci (no trailing partial chunk)
  new_gt <- gt_update_backingfile(
    example_gt,
    backingfile = tempfile(),
    chunk_size = 3,
    quiet = TRUE
  )
  expect_identical(show_genotypes(new_gt), show_genotypes(example_gt))
  # also through gt_order_loci
  shuffled_gt <- example_gt %>% select_loci(c(1, 5, 2, 6, 4, 3))
  ordered_gt <- gt_order_loci(shuffled_gt, chunk_size = 2, quiet = TRUE)
  expect_identical(show_genotypes(ordered_gt), show_genotypes(example_gt))
})

test_that("cast_chromosome_to_int gives the same codes for factors", {
  chr <- c("chr2", "chrX", NA, "chr10", "chrX", "MT")
  # unused levels (chr30, chrY) do not change the codes of the others
  chr_factor <- factor(
    chr,
    levels = c("chr10", "chr2", "chr30", "chrX", "chrY", "MT")
  )
  expect_identical(
    cast_chromosome_to_int(chr_factor),
    c(2L, 11L, NA, 10L, 11L, 12L)
  )
  # same codes as the character vector when levels follow first appearance
  expect_identical(
    cast_chromosome_to_int(factor(chr, levels = unique(chr[!is.na(chr)]))),
    cast_chromosome_to_int(chr)
  )
})

test_that("find_duplicated_loci lists duplicates by chromosome", {
  test_gt <- load_example_gt("gen_tbl")
  loci <- show_loci(test_gt)
  # duplicated positions on chr2 (first in the table) and chr1
  loci$chromosome <- factor(c("chr2", "chr1", "chr2", "chr1", "chr1", "chr3"))
  loci$position <- c(5L, 3L, 5L, 7L, 3L, 1L)
  show_loci(test_gt) <- loci
  # names are grouped by chromosome, and then in the order of the table
  expect_identical(find_duplicated_loci(test_gt), c("rs2", "rs5", "rs1", "rs3"))
  expect_false(find_duplicated_loci(test_gt, list_duplicates = FALSE))
  expect_false(is_loci_table_ordered(test_gt))
  # missing chromosomes split the runs of loci, as with rle()
  loci$chromosome <- factor(c("chr1", NA, NA, "chr2", "chr2", "chr3"))
  loci$position <- 1:6
  show_loci(test_gt) <- loci
  expect_error(
    is_loci_table_ordered(test_gt, error_on_false = TRUE),
    "should be adjacent"
  )
})

test_that("order checks in C++ match split() and is.unsorted()", {
  # reference implementations: split by integer chromosome, and runs with rle()
  ref_any_unsorted <- function(x, chromosome) {
    x_by_chr <- split(x, cast_chromosome_to_int(chromosome), drop = TRUE)
    # split() drops missing chromosomes, so add them as a group of their own
    x_by_chr <- c(x_by_chr, list(x[is.na(chromosome)]))
    any(vapply(x_by_chr, is.unsorted, logical(1)))
  }
  ref_not_adjacent <- function(chromosome) {
    anyDuplicated(rle(as.integer(chromosome))$values) > 0
  }
  # "chr1" and "1" are the same integer chromosome; chr2 is split in two runs
  chr <- factor(c("chr1", "1", "1", "chr2", "X", "chr2", NA, "Y", "Y"))
  positions <- list(
    c(1L, 2L, 3L, 5L, 1L, 6L, 9L, 1L, 2L), # sorted
    c(1L, 3L, 2L, 5L, 1L, 6L, 9L, 1L, 2L), # unsorted across "chr1" and "1"
    c(1L, 2L, 3L, 5L, 1L, 4L, 9L, 1L, 2L), # unsorted across the runs of chr2
    c(1, 2, 3, 5, 1, 6, NA, 1, 2), # NA alone in its group, as double
    c(1, 2, 3, 5, NA, 6, 9, 1, 2), # NA in a group of one locus
    c(1L, 2L, 3L, 5L, 1L, 6L, 9L, NA, 2L), # NA in a group of two loci
    c(1L, 2L, 3L, 5L, 1L, 4L, 9L, NA, 2L) # unsorted, and NA in another group
  )
  for (pos in positions) {
    expect_identical(
      any_unsorted_by_chromosome(pos, chr)[["unsorted"]],
      ref_any_unsorted(pos, chr)
    )
  }
  # ties are equal consecutive values within a chromosome (including across
  # "chr1" and "1"), but not across chromosomes
  expect_false(any_unsorted_by_chromosome(positions[[1]], chr)[["ties"]])
  pos <- c(1L, 1L, 3L, 5L, 1L, 6L, 9L, 1L, 2L)
  expect_true(any_unsorted_by_chromosome(pos, chr)[["ties"]])
  pos <- c(1L, 2L, 3L, 1L, 1L, 6L, 9L, 1L, 2L)
  expect_false(any_unsorted_by_chromosome(pos, chr)[["ties"]])
  # each level its own chromosome (no two names cast to the same integer):
  # each chromosome a single run of loci (checked run by run), or split in
  # two runs (checked by the general loop), and integer chromosomes
  chr_runs <- list(
    factor(c("a", "a", "b", "c", "c", "c", NA, NA)),
    factor(c("a", "a", "b", "c", "c", "a", NA, NA)),
    factor(c("a", "a", "b", NA, "c", "c", NA, "b")),
    c(3L, 3L, 1L, 2L, 2L, 2L, NA, NA),
    c(3L, 3L, 1L, 2L, 2L, 3L, NA, NA)
  )
  positions <- list(
    c(1L, 2L, 5L, 1L, 2L, 3L, 4L, 9L), # sorted
    c(2L, 1L, 5L, 1L, 2L, 3L, 4L, 9L), # unsorted in the first chromosome
    c(1L, 2L, 5L, 1L, 2L, 3L, 9L, 4L), # unsorted among missing chromosomes
    c(1, 2, 5, 1, NA, 3, 4, 9), # NA in a group of three loci
    c(1, 2, NA, 1, 2, 3, 4, 9) # NA in a group of one locus
  )
  for (this_chr in chr_runs) {
    for (pos in positions) {
      expect_identical(
        any_unsorted_by_chromosome(pos, this_chr)[["unsorted"]],
        ref_any_unsorted(pos, this_chr)
      )
    }
  }
  expect_true(any_unsorted_by_chromosome(
    c(1L, 1L, 5L, 1L, 2L, 3L, 4L, 9L), chr_runs[[1]]
  )[["ties"]])
  expect_false(any_unsorted_by_chromosome(
    c(1L, 2L, 2L, 2L, 3L, 4L, 4L, 5L), chr_runs[[1]]
  )[["ties"]])
  # the groups of levels, as cast_chromosome_to_int() gives them (prefixes in
  # any case, leading zeros, a prefix alone, missing levels, non-ASCII names,
  # numbers beyond the integer range)
  ref_level_group <- function(chr_levels) {
    levels_int <- suppressWarnings(cast_chromosome_to_int(chr_levels))
    match(levels_int, levels_int, incomparables = NA)
  }
  level_sets <- list(
    c("chr1", "1", "01", "Chr1", "CHROMOSOME_1", "chromosome1", "chr_1", "X",
      "chrX", "x"),
    c("chr", "chr_", "chromosome", "", "chrom1", "chromosome_", "c1", "C"),
    c("SNP_1", "SNP_2", "contig_3", "scaffold_4"),
    c("1", "2", "002", "10", "2147483647"),
    c("chr\u00e9", "\u00e9", "1"),
    c("2147483648", "1"),
    c(NA, "1", "chr1")
  )
  for (chr_levels in level_sets) {
    expect_identical(
      suppressWarnings(chromosome_level_group(chr_levels)),
      ref_level_group(chr_levels)
    )
  }
  # runs of chromosomes, with missing chromosomes counted as in rle()
  chr_list <- list(
    chr,
    factor(c("1", "1", "2", "2", NA)),
    factor(c("1", NA, NA, "2")),
    factor(c(NA, "1", "2", NA)),
    factor(c("2", "1", "1", "3"), levels = c("3", "2", "1"))
  )
  for (this_chr in chr_list) {
    expect_identical(
      chromosomes_not_adjacent(this_chr),
      ref_not_adjacent(this_chr)
    )
  }
})

test_that("missing positions and genetic distances give informative errors", {
  test_gt <- load_example_gt("gen_tbl")
  loci <- show_loci(test_gt)
  loci$genetic_dist <- c(0.1, 0.2, NA, 0.4, 0.5, 0.6)
  show_loci(test_gt) <- loci
  # genetic distances are ignored by default, and can then be missing
  expect_true(is_loci_table_ordered(test_gt))
  expect_error(
    is_loci_table_ordered(test_gt, ignore_genetic_dist = FALSE),
    "1 loci have a missing genetic distance"
  )
  expect_error(
    gt_order_loci(test_gt, ignore_genetic_dist = FALSE, quiet = TRUE),
    "ignore_genetic_dist = TRUE"
  )
  # gt_order_loci() then sets the genetic distances to zero
  # (the other messages, on the new backing files, are not tested)
  suppressMessages(expect_message(
    ordered_gt <- gt_order_loci(test_gt, quiet = FALSE),
    "genetic distances are missing"
  ))
  expect_true(all(show_loci(ordered_gt)$genetic_dist == 0))
  # positions are always needed
  loci$position[c(2, 5)] <- NA
  show_loci(test_gt) <- loci
  expect_error(
    is_loci_table_ordered(test_gt),
    "2 loci have a missing position"
  )
  expect_error(gt_order_loci(test_gt, quiet = TRUE), "missing position")
})
