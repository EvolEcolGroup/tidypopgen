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

test_that("pop_* basic stats functions work correctly", {
  skip_if_not_installed("hierfstat")
  test_gt <- test_gt %>% dplyr::group_by(population)
  test_hier <- gt_as_hierfstat(test_gt)
  basic_hier <- hierfstat::basic.stats(test_hier)

  # observed heterozygosity by locus
  test_het_obs <- test_gt %>% pop_het_obs(by_locus = TRUE)
  expect_true(all.equal(
    basic_hier$Ho,
    round(test_het_obs, 4),
    check.attributes = FALSE
  ))
  # overall (mean of by locus values)
  test_het_obs <- test_gt %>% pop_het_obs(by_locus = FALSE)
  expect_true(all.equal(
    colMeans(basic_hier$Ho, na.rm = TRUE),
    test_het_obs,
    check.attributes = FALSE
  ))
  # check the overall value
  test_het_obs <- test_gt %>%
    pop_het_obs(by_locus = TRUE, include_global = TRUE)
  expect_true(all.equal(
    round(test_het_obs[, 4], 4),
    basic_hier$perloc$Ho,
    check.attributes = FALSE
  ))
  test_het_obs <- test_gt %>%
    pop_het_obs(by_locus = FALSE, include_global = TRUE)
  expect_true(all.equal(
    round(test_het_obs[4], 4),
    basic_hier$overall["Ho"],
    check.attributes = FALSE
  ))

  # test expected heterozygosity by locus
  test_het_exp <- test_gt %>% pop_het_exp(by_locus = TRUE)
  expect_true(all.equal(
    basic_hier$Hs,
    round(test_het_exp, 4),
    check.attributes = FALSE
  ))
  # overall (mean of by locus values)
  test_het_exp <- test_gt %>% pop_het_exp(by_locus = FALSE)
  expect_true(all.equal(
    colMeans(basic_hier$Hs, na.rm = TRUE),
    test_het_exp,
    check.attributes = FALSE
  ))
  # check the overall value
  test_het_exp <- test_gt %>%
    pop_het_exp(by_locus = TRUE, include_global = TRUE)
  expect_true(all.equal(
    round(test_het_exp[, 4], 4),
    basic_hier$perloc$Hs,
    check.attributes = FALSE
  ))
  test_het_exp <- test_gt %>%
    pop_het_exp(by_locus = FALSE, include_global = TRUE)
  expect_true(all.equal(
    round(test_het_exp[4], 4),
    basic_hier$overall["Hs"],
    check.attributes = FALSE
  ))

  # test Fis by locus
  test_fis <- test_gt %>% pop_fis(by_locus = TRUE, method = "Nei87")
  expect_true(all.equal(
    basic_hier$Fis,
    round(test_fis, 4),
    check.attributes = FALSE
  ))
  # overall (mean of by locus values)
  test_fis <- test_gt %>% pop_fis(by_locus = FALSE)
  expect_true(all.equal(
    round(colMeans(basic_hier$Fis, na.rm = TRUE), 4),
    round(test_fis, 4),
    check.attributes = FALSE
  ))
  # check the overall value
  test_fis <- test_gt %>% pop_fis(by_locus = TRUE, include_global = TRUE)
  expect_true(all.equal(
    round(test_fis[, 4], 4),
    basic_hier$perloc$Fis,
    check.attributes = FALSE
  ))
  test_fis <- test_gt %>% pop_fis(by_locus = FALSE, include_global = TRUE)
  expect_true(all.equal(
    round(test_fis[4], 4),
    basic_hier$overall["Fis"],
    check.attributes = FALSE
  ))

  # test global stats by locus
  test_global_stats <- test_gt %>% pop_global_stats(by_locus = TRUE)
  expect_true(all.equal(
    basic_hier$perloc,
    round(test_global_stats, 4),
    check.attributes = FALSE
  ))
  # test global stats overall
  test_global_stats <- test_gt %>% pop_global_stats(by_locus = FALSE)
  expect_true(all.equal(
    basic_hier$overall,
    round(test_global_stats, 4),
    check.attributes = FALSE
  ))

  # test Fis errors for incorrect parameters for Nei87
  expect_error(
    test_gt %>%
      pop_fis(
        by_locus = TRUE,
        method = "Nei87",
        allele_sharing_mat = matrix(1, nrow = 7, ncol = 7)
      ),
    "allele_sharing_mat not relevant for Nei87"
  )
  # test Fis errors for incorrect parameters for WG17
  expect_error(
    test_gt %>%
      pop_fis(
        by_locus = TRUE,
        method = "WG17",
        allele_sharing_mat = matrix(1, nrow = 7, ncol = 7)
      ),
    "by_locus not implemented for WG17"
  )
  # test alias for pop_het_exp
  expect_identical(
    test_het_exp,
    test_gt %>% pop_gene_div(by_locus = FALSE, include_global = TRUE)
  )
})

test_that("pop_* basic stats work on a single population", {
  test_het_obs <- test_gt %>% pop_het_obs(by_locus = TRUE)
  # just one column, as we only have one population
  expect_true(ncol(test_het_obs) == 1)
  test_fis <- test_gt %>% pop_fis(by_locus = TRUE)
  # just one column, as we only have one population
  expect_true(ncol(test_fis) == 1)
  test_het_exp <- test_gt %>% pop_het_exp(by_locus = TRUE)
  # just one column, as we only have one population
  expect_true(ncol(test_het_exp) == 1)
  test_global_stats <- test_gt %>% pop_global_stats(by_locus = TRUE)
  expect_true(all(is.nan(test_global_stats$Fstp)))
  # Fstp is not defined for a single population
})

test_that("n_cores can be set", {
  # pop_het_obs
  one_core <- test_gt %>% pop_het_obs(by_locus = TRUE, n_cores = 1)
  two_core <- test_gt %>% pop_het_obs(by_locus = TRUE, n_cores = 2)
  expect_equal(one_core, two_core)
  # pop_het_exp
  one_core <- test_gt %>% pop_het_exp(by_locus = TRUE, n_cores = 1)
  two_core <- test_gt %>% pop_het_exp(by_locus = TRUE, n_cores = 2)
  expect_equal(one_core, two_core)
  # pop_global_stats
  one_core <- test_gt %>% pop_global_stats(by_locus = TRUE, n_cores = 1)
  two_core <- test_gt %>% pop_global_stats(by_locus = TRUE, n_cores = 2)
  expect_equal(one_core, two_core)
  # pop_fis
  one_core <- test_gt %>% pop_fis(by_locus = TRUE, n_cores = 1)
  two_core <- test_gt %>% pop_fis(by_locus = TRUE, n_cores = 2)
  expect_equal(one_core, two_core)
})

test_that("pop_stats_dip_pseudo_cpp does not depend on blocks or cores", {
  test_gt <- test_gt %>% dplyr::group_by(population)
  # call the cpp function directly, so that we can change the block size
  stats_cpp <- function(block_size, ncores) {
    pop_stats_dip_pseudo_cpp(
      .gt_get_fbm(test_gt),
      rowInd = .gt_fbm_rows(test_gt),
      colInd = .gt_fbm_cols(test_gt),
      groupIds = dplyr::group_indices(test_gt) - 1,
      ngroups = 3,
      ploidy = indiv_ploidy(test_gt),
      by_locus_ho = TRUE,
      by_locus_hs = TRUE,
      by_locus_fis = TRUE,
      by_locus_global = TRUE,
      block_size = block_size,
      ncores = ncores
    )
  }
  # a single block of loci, on a single core
  one_block <- stats_cpp(1024, 1)
  # blocks of different sizes (including blocks that do not divide the
  # number of loci), on multiple cores, give identical results
  expect_identical(stats_cpp(1, 1), one_block)
  expect_identical(stats_cpp(4, 2), one_block)
  # codes that are not small integers (e.g. dosages) use a different code
  # path (doubles summed by individual instead of integer lookup tables),
  # which gives identical results (bytes 0 to 3 decode in the same way)
  old_code <- attr(test_gt$genotypes, "fbm")$code256
  attr(test_gt$genotypes, "fbm")$code256 <- bigsnpr::CODE_DOSAGE
  expect_identical(stats_cpp(4, 2), one_block)
  attr(test_gt$genotypes, "fbm")$code256 <- old_code
  # the means across loci match those of the statistics by locus
  expect_equal(one_block$mean_hs, unname(colMeans(one_block$hs, na.rm = TRUE)))
  expect_equal(
    one_block$mean_global,
    unname(colMeans(one_block$global, na.rm = TRUE))
  )
})

test_that("pop_stats_dip_pseudo_cpp means are colMeans with infinite values", {
  # at loci where a single population has data, some global statistics by
  # locus (Htp, Dstp, Dest) are infinite, of either sign (from the rounding
  # of a difference that should be 0); the kernel adds the infinities to the
  # means once, at the end, which must give the same means, bit for bit
  # (including the NaN of infinities of both signs), as colMeans(), which
  # sums the values in the order of the loci
  set.seed(1)
  inf_pops <- rep(c("a", "b", "c"), times = c(5, 6, 2))
  inf_genotypes <- matrix(sample(c(0, 1, 2), 13 * 40, replace = TRUE),
    nrow = 13
  )
  inf_genotypes[inf_pops != "a", 1:15] <- NA
  inf_genotypes[inf_pops != "b", 16:30] <- NA
  inf_gt <- gen_tibble(
    x = inf_genotypes,
    loci = data.frame(
      name = paste0("rs", 1:40),
      chromosome = 1L,
      position = as.integer(1:40 * 10),
      genetic_dist = as.double(rep(0, 40)),
      allele_ref = "A",
      allele_alt = "T"
    ),
    indiv_meta = data.frame(id = paste0("i", 1:13), population = inf_pops),
    quiet = TRUE,
    backingfile = tempfile()
  ) %>%
    dplyr::group_by(population)
  # the bits of a vector of doubles
  bits <- function(x) writeBin(unname(x), raw())
  # all loci (infinities of both signs), and two subsets of the loci
  for (loci in list(1:40, c(1:15, 31:40), 16:40)) {
    sub_gt <- select_loci(inf_gt, .sel_arg = dplyr::all_of(loci))
    res <- pop_stats_dip_pseudo_cpp(
      .gt_get_fbm(sub_gt),
      rowInd = .gt_fbm_rows(sub_gt),
      colInd = .gt_fbm_cols(sub_gt),
      groupIds = dplyr::group_indices(sub_gt) - 1,
      ngroups = 3,
      ploidy = indiv_ploidy(sub_gt),
      by_locus_ho = TRUE,
      by_locus_hs = TRUE,
      by_locus_fis = TRUE,
      by_locus_global = TRUE,
      block_size = 7,
      ncores = 2
    )
    expect_identical(bits(res$mean_ho), bits(colMeans(res$ho, na.rm = TRUE)))
    expect_identical(bits(res$mean_hs), bits(colMeans(res$hs, na.rm = TRUE)))
    expect_identical(
      bits(res$mean_fis),
      bits(colMeans(res$fis, na.rm = TRUE))
    )
    expect_identical(
      bits(res$mean_global),
      bits(colMeans(res$global, na.rm = TRUE))
    )
    # dropping the infinite values
    finite_global <- res$global
    finite_global[is.infinite(finite_global)] <- NA
    expect_identical(
      bits(res$mean_global_finite),
      bits(colMeans(finite_global, na.rm = TRUE))
    )
  }
})

test_that("pop_global_stats handles a population with no data at a locus", {
  skip_if_not_installed("hierfstat")
  set.seed(3)
  missing_genotypes <- matrix(
    sample(c(0, 1, 2), 12 * 30, replace = TRUE, prob = c(0.4, 0.35, 0.25)),
    nrow = 12
  )
  missing_pops <- rep(c("a", "b", "c"), each = 4)
  # population "a" has no valid genotypes at locus 5
  missing_genotypes[missing_pops == "a", 5] <- NA
  missing_gt <- gen_tibble(
    x = missing_genotypes,
    loci = data.frame(
      name = paste0("rs", 1:30),
      chromosome = 1L,
      position = as.integer(1:30 * 10),
      genetic_dist = as.double(rep(0, 30)),
      allele_ref = "A",
      allele_alt = "T"
    ),
    indiv_meta = data.frame(
      id = paste0("i", 1:12),
      population = missing_pops
    ),
    quiet = TRUE,
    backingfile = tempfile()
  ) %>%
    dplyr::group_by(population)
  basic_hier <- hierfstat::basic.stats(gt_as_hierfstat(missing_gt))
  # by locus, including the locus where population "a" has no data
  test_global_stats <- missing_gt %>% pop_global_stats(by_locus = TRUE)
  expect_false(anyNA(test_global_stats[5, ]))
  expect_true(all.equal(
    basic_hier$perloc,
    round(test_global_stats, 4),
    check.attributes = FALSE
  ))
  # overall
  test_global_stats <- missing_gt %>% pop_global_stats(by_locus = FALSE)
  expect_true(all.equal(
    basic_hier$overall,
    round(test_global_stats, 4),
    check.attributes = FALSE
  ))
})

test_that("by_locus and stat_mode outputs match full kernel on edge cases", {
  set.seed(7)
  # 3 populated groups (a, b, c) plus an empty group level ("empty")
  pops <- factor(
    rep(c("a", "b", "c"), times = c(4, 4, 2)),
    levels = c("a", "b", "c", "empty")
  )
  n_ind <- length(pops)
  n_loc <- 25L
  gmat <- matrix(
    sample(c(0, 1, 2), n_ind * n_loc, replace = TRUE),
    nrow = n_ind
  )
  # locus 1: all missing
  gmat[, 1] <- NA
  # loci 2-6: only group "a" has data (infinite global stats)
  gmat[pops != "a", 2:6] <- NA
  # loci 7-11: only group "b" has data (infinities of opposite sign)
  gmat[pops != "b", 7:11] <- NA
  # locus 12: monomorphic (all 0)
  gmat[, 12] <- 0
  # locus 13: single individual with data in group "c"
  gmat[pops == "c", 13] <- c(1, NA)

  edge_gt <- gen_tibble(
    x = gmat,
    loci = data.frame(
      name = paste0("rs", seq_len(n_loc)),
      chromosome = 1L,
      position = seq_len(n_loc) * 10L,
      genetic_dist = as.double(rep(0, n_loc)),
      allele_ref = "A",
      allele_alt = "T"
    ),
    indiv_meta = data.frame(
      id = paste0("i", seq_len(n_ind)),
      population = pops
    ),
    quiet = TRUE,
    backingfile = tempfile()
  )
  bits <- function(x) writeBin(as.double(x), raw())
  stat_names <- c(
    "Ho", "Hs", "Ht", "Dst", "Htp", "Dstp", "Fst", "Fstp", "Fis", "Dest"
  )

  # check both grouped (with empty group) and ungrouped, and single-locus
  cases <- list(
    grouped = dplyr::group_by(edge_gt, population, .drop = FALSE),
    ungrouped = edge_gt,
    one_locus = dplyr::group_by(
      select_loci(edge_gt, .sel_arg = 1L),
      population,
      .drop = FALSE
    )
  )

  for (case_gt in cases) {
    groups <- if (inherits(case_gt, "grouped_df")) {
      .group_info(case_gt)
    } else {
      list(n = 1L, ids = rep(0L, nrow(case_gt)), labels = "pop")
    }
    # reference from legacy STAT_ALL path with all matrices requested
    ref <- pop_stats_dip_pseudo_cpp(
      .gt_get_fbm(case_gt),
      rowInd = .gt_fbm_rows(case_gt),
      colInd = .gt_fbm_cols(case_gt),
      groupIds = groups$ids,
      ngroups = groups$n,
      ploidy = indiv_ploidy(case_gt),
      by_locus_ho = TRUE,
      by_locus_hs = TRUE,
      by_locus_fis = TRUE,
      by_locus_global = TRUE,
      block_size = 7L,
      ncores = 1L
    )
    ref_df <- data.frame(ref$global)
    names(ref_df) <- stat_names

    # pop_global_stats by_locus = TRUE: exact class, attributes, and bits
    g1 <- pop_global_stats(case_gt, by_locus = TRUE, n_cores = 1L)
    g2 <- pop_global_stats(case_gt, by_locus = TRUE, n_cores = 2L)
    expect_identical(g1, ref_df)
    expect_identical(g1, g2)
    expect_identical(
      lapply(g1, bits),
      lapply(ref_df, bits)
    )
    expect_identical(
      pop_global_stats(case_gt, by_locus = FALSE, n_cores = 1L),
      pop_global_stats(case_gt, by_locus = FALSE, n_cores = 2L)
    )

    # pop_het_obs, pop_het_exp, pop_fis: by_locus = TRUE/FALSE,
    # include_global = FALSE/TRUE, n_cores = 1/2
    for (inc_g in c(FALSE, TRUE)) {
      ho1 <- pop_het_obs(
        case_gt,
        by_locus = TRUE, include_global = inc_g, n_cores = 1L
      )
      ho2 <- pop_het_obs(
        case_gt,
        by_locus = TRUE, include_global = inc_g, n_cores = 2L
      )
      ref_ho <- ref$ho
      colnames(ref_ho) <- groups$labels
      if (inc_g) {
        global <- ref$global[, 1]
        ref_ho <- cbind(ref_ho, global)
      }
      expect_identical(ho1, ref_ho)
      expect_identical(bits(ho1), bits(ref_ho))
      expect_identical(ho1, ho2)
      expect_identical(
        bits(pop_het_obs(
          case_gt,
          by_locus = FALSE, include_global = inc_g, n_cores = 1L
        )),
        bits(pop_het_obs(
          case_gt,
          by_locus = FALSE, include_global = inc_g, n_cores = 2L
        ))
      )

      hs1 <- pop_het_exp(
        case_gt,
        by_locus = TRUE, include_global = inc_g, n_cores = 1L
      )
      hs2 <- pop_het_exp(
        case_gt,
        by_locus = TRUE, include_global = inc_g, n_cores = 2L
      )
      ref_hs <- ref$hs
      colnames(ref_hs) <- groups$labels
      if (inc_g) {
        global <- ref$global[, 2]
        ref_hs <- cbind(ref_hs, global)
      }
      expect_identical(hs1, ref_hs)
      expect_identical(bits(hs1), bits(ref_hs))
      expect_identical(hs1, hs2)
      expect_identical(
        bits(pop_het_exp(
          case_gt,
          by_locus = FALSE, include_global = inc_g, n_cores = 1L
        )),
        bits(pop_het_exp(
          case_gt,
          by_locus = FALSE, include_global = inc_g, n_cores = 2L
        ))
      )

      fis1 <- pop_fis(
        case_gt,
        by_locus = TRUE, include_global = inc_g, n_cores = 1L
      )
      fis2 <- pop_fis(
        case_gt,
        by_locus = TRUE, include_global = inc_g, n_cores = 2L
      )
      ref_fis <- ref$fis
      colnames(ref_fis) <- groups$labels
      if (inc_g) {
        global <- ref$global[, 9]
        ref_fis <- cbind(ref_fis, global)
      }
      expect_identical(fis1, ref_fis)
      expect_identical(bits(fis1), bits(ref_fis))
      expect_identical(fis1, fis2)
      expect_identical(
        bits(pop_fis(
          case_gt,
          by_locus = FALSE, include_global = inc_g, n_cores = 1L
        )),
        bits(pop_fis(
          case_gt,
          by_locus = FALSE, include_global = inc_g, n_cores = 2L
        ))
      )
    }
  }
})

test_that("by_locus buffered path (>16 groups) matches full kernel", {
  set.seed(11)
  n_grp <- 20L
  n_ind <- n_grp * 2L
  n_loc <- 30L
  gmat <- matrix(
    sample(c(0, 1, 2, NA), n_ind * n_loc,
      replace = TRUE, prob = c(0.4, 0.3, 0.2, 0.1)
    ),
    nrow = n_ind
  )
  gmat[, 1] <- NA
  gt20 <- gen_tibble(
    x = gmat,
    loci = data.frame(
      name = paste0("rs", seq_len(n_loc)),
      chromosome = 1L,
      position = seq_len(n_loc) * 10L,
      genetic_dist = as.double(rep(0, n_loc)),
      allele_ref = "A",
      allele_alt = "T"
    ),
    indiv_meta = data.frame(
      id = paste0("i", seq_len(n_ind)),
      population = rep(paste0("g", sprintf("%02d", seq_len(n_grp))), each = 2L)
    ),
    quiet = TRUE,
    backingfile = tempfile()
  ) |>
    dplyr::group_by(population)

  groups <- .group_info(gt20)
  ref <- pop_stats_dip_pseudo_cpp(
    .gt_get_fbm(gt20),
    rowInd = .gt_fbm_rows(gt20),
    colInd = .gt_fbm_cols(gt20),
    groupIds = groups$ids,
    ngroups = groups$n,
    ploidy = indiv_ploidy(gt20),
    by_locus_ho = TRUE,
    by_locus_hs = TRUE,
    by_locus_fis = TRUE,
    by_locus_global = TRUE,
    block_size = 7L,
    ncores = 1L
  )

  # Exercises buffered memcpy path (n_out_cols = 20 or 21 > 16) with no_init
  ho_g1 <- pop_het_obs(
    gt20, by_locus = TRUE, include_global = TRUE, n_cores = 1L
  )
  ho_g2 <- pop_het_obs(
    gt20, by_locus = TRUE, include_global = TRUE, n_cores = 2L
  )
  ref_ho <- ref$ho
  colnames(ref_ho) <- groups$labels
  global <- ref$global[, 1]
  expect_identical(ho_g1, cbind(ref_ho, global))
  expect_identical(ho_g1, ho_g2)

  hs_g1 <- pop_het_exp(
    gt20, by_locus = TRUE, include_global = TRUE, n_cores = 1L
  )
  hs_g2 <- pop_het_exp(
    gt20, by_locus = TRUE, include_global = TRUE, n_cores = 2L
  )
  ref_hs <- ref$hs
  colnames(ref_hs) <- groups$labels
  global <- ref$global[, 2]
  expect_identical(hs_g1, cbind(ref_hs, global))
  expect_identical(hs_g1, hs_g2)

  fis_g1 <- pop_fis(gt20, by_locus = TRUE, include_global = TRUE, n_cores = 1L)
  fis_g2 <- pop_fis(gt20, by_locus = TRUE, include_global = TRUE, n_cores = 2L)
  ref_fis <- ref$fis
  colnames(ref_fis) <- groups$labels
  global <- ref$global[, 9]
  expect_identical(fis_g1, cbind(ref_fis, global))
  expect_identical(fis_g1, fis_g2)
})
