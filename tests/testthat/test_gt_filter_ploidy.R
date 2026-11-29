# tests for .gt_refresh_ploidy(), used by vec_restore.vctrs_bigSNP() to keep
# the top-level ploidy label from going stale once individuals are dropped
# from a mixed-ploidy or pseudohaploid gen_tibble (by filter() or any other
# subset).

mixed_ploidy_gt <- function() {
  # a,b diploid; c,d tetraploid
  test_genotypes <- rbind(
    c(1, 2, 0, 1),
    c(0, 2, 1, 0),
    c(4, 4, 0, 2),
    c(0, 1, 4, 4)
  )
  test_indiv_meta <- data.frame(
    id = c("a", "b", "c", "d"),
    population = c("pop1", "pop1", "pop2", "pop2")
  )
  test_loci <- data.frame(
    name = paste0("rs", 1:4),
    chromosome = c(1, 1, 2, 2),
    position = c(3, 5, 23, 456),
    genetic_dist = as.double(rep(0, 4)),
    allele_ref = c("A", "T", "C", "G"),
    allele_alt = c("T", "C", "G", "A")
  )
  gen_tibble(
    x = test_genotypes,
    loci = test_loci,
    indiv_meta = test_indiv_meta,
    ploidy = c(2, 2, 4, 4),
    quiet = TRUE
  )
}

test_that("filter refreshes ploidy when a mixed-ploidy gen_tibble becomes uniform", { # nolint
  test_gt <- mixed_ploidy_gt()
  expect_equal(show_ploidy(test_gt), 0)

  # keep only the diploid individuals
  dip_gt <- test_gt %>% filter(id %in% c("a", "b"))
  expect_equal(show_ploidy(dip_gt), 2)
  expect_equal(indiv_ploidy(dip_gt), c(2, 2))
  expect_true(tidypopgen:::is_diploid_only(dip_gt))

  # a function gated by stopifnot_diploid() now works, purely because the
  # label was refreshed to a definite 2 (it would otherwise still be
  # blocked by the stale 0, even though the data are now all diploid)
  expect_no_error(indiv_inbreeding(dip_gt))

  # keep only the tetraploid individuals: refreshed to 4, not hardcoded to 2
  tetra_gt <- test_gt %>% filter(id %in% c("c", "d"))
  expect_equal(show_ploidy(tetra_gt), 4)
  expect_equal(indiv_ploidy(tetra_gt), c(4, 4))
})

test_that("filter leaves ploidy at 0 when the remaining individuals are still mixed", { # nolint
  test_gt <- mixed_ploidy_gt()

  # drop one diploid and one tetraploid individual: still mixed
  still_mixed_gt <- test_gt %>% filter(id %in% c("a", "c"))
  expect_equal(show_ploidy(still_mixed_gt), 0)
  expect_equal(indiv_ploidy(still_mixed_gt), c(2, 4))
})

test_that("filter refreshes ploidy for grouped mixed-ploidy gen_tibbles", {
  test_gt <- mixed_ploidy_gt() %>% dplyr::group_by(population)
  expect_equal(show_ploidy(test_gt), 0)

  # pop1 is entirely diploid (a, b); pop2 is entirely tetraploid (c, d)
  dip_gt <- test_gt %>% filter(population == "pop1")
  expect_equal(show_ploidy(dip_gt), 2)

  tetra_gt <- test_gt %>% filter(population == "pop2")
  expect_equal(show_ploidy(tetra_gt), 4)
})

test_that("filter refreshes ploidy for grouped pseudohaploid gen_tibbles", {
  # filter.grouped_gen_tbl() previously did not refresh the ploidy label at
  # all (only filter.gen_tbl() did), so a grouped filter that dropped all
  # pseudohaploid individuals left the gen_tibble incorrectly flagged -2
  test_genotypes <- rbind(
    c(2, NA, 0, NA, 2, 0),
    c(2, 2, 0, NA, 0, NA),
    c(2, NA, 0, 0, 1, 1),
    c(2, 0, 0, 1, 0, 0),
    c(1, 2, 0, 1, 2, 1),
    c(0, 0, 1, 0, 1, 2),
    c(0, 1, 2, 0, 1, 1)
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
  test_gt <- gt_pseudohaploid(test_gt) %>% dplyr::group_by(population)
  expect_equal(show_ploidy(test_gt), -2)

  clean_gt <- test_gt %>% filter(indiv_missingness(genotypes) < 0.15)
  expect_equal(show_ploidy(clean_gt), 2)
  expect_no_error(indiv_het_obs(clean_gt))
})

test_that("filter does not error when it drops all individuals", {
  test_gt <- mixed_ploidy_gt()
  empty_gt <- test_gt %>% filter(id == "nonexistent")
  expect_equal(nrow(empty_gt), 0)
  # ploidy label is left untouched (still mixed) rather than erroring
  expect_equal(show_ploidy(empty_gt), 0)
})

test_that("any subset of a mixed-ploidy gen_tibble refreshes its ploidy", {
  test_gt <- mixed_ploidy_gt()
  # the diploids, by `[`, slice() and vctrs::vec_slice() of the genotypes
  dip_gt <- test_gt[1:2, ]
  expect_equal(show_ploidy(dip_gt), 2)
  expect_equal(show_ploidy(dplyr::slice(test_gt, 1:2)), 2)
  expect_equal(show_ploidy(vctrs::vec_slice(test_gt$genotypes, 1:2)), 2)
  # functions that need diploid data accept them
  expect_no_error(indiv_inbreeding(dip_gt))
  expect_no_error(indiv_inbreeding(dplyr::slice(test_gt, 1:2)))
  # the tetraploids
  expect_equal(show_ploidy(test_gt[3:4, ]), 4)
  # a subset that is still mixed (here also reordered) keeps 0
  expect_equal(show_ploidy(test_gt[c(3, 1), ]), 0)
  expect_error(indiv_inbreeding(test_gt[c(3, 1), ]), "only works on diploid")
  # the subsets of grouped computations (pop1 is diploid, pop2 tetraploid)
  grouped_gt <- test_gt %>% dplyr::group_by(population)
  expect_equal(dplyr::group_map(grouped_gt, ~ show_ploidy(.x)), list(2, 4))
})

test_that("subsets of a mixed-ploidy gen_tibble can be combined again", {
  test_gt <- mixed_ploidy_gt()
  # the diploids (2) and the tetraploids (4) combine into mixed data (0)
  combined_gt <- dplyr::bind_rows(test_gt[1:2, ], test_gt[3:4, ])
  expect_equal(show_ploidy(combined_gt), 0)
  expect_equal(indiv_ploidy(combined_gt), c(2, 2, 4, 4))
  # two diploid subsets combine into diploid data
  expect_equal(
    show_ploidy(vctrs::vec_c(test_gt$genotypes[1], test_gt$genotypes[2])),
    2
  )
  # the tetraploids followed by the diploids, by functions that cast the
  # second to the type of the first
  appended_gt <- dplyr::rows_append(test_gt[3:4, ], test_gt[1:2, ])
  expect_equal(show_ploidy(appended_gt), 0)
  expect_equal(indiv_ploidy(appended_gt), c(4, 4, 2, 2))
  test_df <- as.data.frame(test_gt)
  expect_equal(show_ploidy(rbind(test_df[3:4, ], test_df[1:2, ])$genotypes), 0)
  unsplit_df <- unsplit(split(test_df, test_df$population), test_df$population)
  expect_equal(show_ploidy(unsplit_df$genotypes), 0)
})

test_that("assigning individuals refreshes the ploidy label", {
  test_gt <- mixed_ploidy_gt()
  # the diploids replace the tetraploids: all diploid
  dip_gt <- test_gt
  dip_gt$genotypes[3:4] <- test_gt$genotypes[1:2]
  expect_equal(show_ploidy(dip_gt), 2)
  expect_no_error(indiv_inbreeding(dip_gt))
  # a diploid among tetraploids: mixed
  tetra_gt <- test_gt[3:4, ]
  tetra_gt$genotypes[1] <- test_gt$genotypes[1]
  expect_equal(show_ploidy(tetra_gt), 0)
  expect_equal(indiv_ploidy(tetra_gt), c(2, 4))
  tetra_gt <- test_gt[3:4, ]
  tetra_gt$genotypes[[1]] <- test_gt$genotypes[[1]]
  expect_equal(show_ploidy(tetra_gt), 0)
  # also with vctrs::vec_assign(), which keeps the label of the column
  # assigned to
  assigned <- vctrs::vec_assign(
    test_gt$genotypes[3:4], 1, test_gt$genotypes[1]
  )
  expect_equal(show_ploidy(assigned), 0)
})

test_that("indiv_ploidy is NA for rows without an individual", {
  test_gt <- mixed_ploidy_gt()
  # (a row of NA, e.g. as added by a join)
  expect_equal(indiv_ploidy(test_gt[c(1, NA), ]), c(2, NA))
  expect_equal(indiv_ploidy(test_gt[c(1, 3, NA), ]), c(2, 4, NA))
})

test_that("the label of single-ploidy FBMs is not refreshed", {
  # "fbm_ploidy_single" flags FBMs whose rows all have the same ploidy, whose
  # labels can not be stale
  test_gt <- mixed_ploidy_gt()
  expect_false(attr(test_gt$genotypes, "fbm_ploidy_single"))
  dip_gt <- gt_update_backingfile(test_gt[1:2, ],
    backingfile = tempfile(), quiet = TRUE
  )
  expect_true(attr(dip_gt$genotypes, "fbm_ploidy_single"))
  # gt_pseudohaploid() updates it with the ploidy of the individuals
  pseudo_gt <- gt_pseudohaploid(dip_gt, test_n_loci = 2)
  expect_equal(indiv_ploidy(pseudo_gt), c(2, 1))
  expect_false(attr(pseudo_gt$genotypes, "fbm_ploidy_single"))
  expect_equal(show_ploidy(pseudo_gt[1, ]), 2)
  # objects saved without it get it from gt_load(), and in the meantime it
  # is computed when needed
  old_gt <- test_gt
  attr(old_gt$genotypes, "fbm_ploidy_single") <- NULL
  expect_equal(show_ploidy(old_gt[1:2, ]), 2)
  gt_file <- gt_save(old_gt, file_name = tempfile(), quiet = TRUE)[1]
  expect_false(attr(gt_load(gt_file)$genotypes, "fbm_ploidy_single"))
})

test_that("assigning missing genotypes keeps or refines the ploidy label", {
  test_loci <- data.frame(
    name = paste0("rs", 1:4),
    chromosome = c(1, 1, 2, 2),
    position = c(3, 5, 23, 456),
    genetic_dist = as.double(rep(0, 4)),
    allele_ref = c("A", "T", "C", "G"),
    allele_alt = c("T", "C", "G", "A")
  )
  # single-ploidy data keep their label (NA adds no individual)
  for (ploidy in c(1, 2, 4)) {
    single_gt <- gen_tibble(
      x = matrix(c(0, 1, 1, 0, 1, 0, 0, 1, 1, 1, 0, 0, 0, 0, 1, 1), 4),
      loci = test_loci,
      indiv_meta = data.frame(id = letters[1:4], population = "A"),
      ploidy = ploidy, backingfile = tempfile(), quiet = TRUE
    )
    z <- single_gt
    z$genotypes[1] <- NA
    expect_equal(show_ploidy(z), ploidy)
    expect_equal(show_ploidy(z[2:4, ]), ploidy)
    # (diploid functions accept such diploids)
    if (ploidy == 2) {
      expect_no_error(indiv_inbreeding(z[2:4, ]))
    }
    z <- single_gt
    z$genotypes[[1]] <- NA
    expect_equal(show_ploidy(z), ploidy)
    expect_equal(show_ploidy(replace(single_gt$genotypes, 1, NA)), ploidy)
    z <- as.data.frame(single_gt)
    z[1, ] <- NA
    expect_equal(show_ploidy(z$genotypes), ploidy)
  }
  # mixed data are refined from the individuals that remain
  test_gt <- mixed_ploidy_gt()
  z <- test_gt
  z$genotypes[3] <- NA
  expect_equal(show_ploidy(z), 0)
  z$genotypes[4] <- NA
  expect_equal(show_ploidy(z), 2)
})
