# Tests for Phase 3a: sex-aware allele-count population genetics
# (Hudson Fst, PBS, Tajima's D, SFS and their windowed / jackknife / bootstrap
# variants on X/Z, Y/W and MT).

make_popstats_sex_gt <- function(system = c("XY", "ZW")) {
  system <- match.arg(system)
  # 3 populations:
  # pop1: 3 homogametic, 2 heterogametic, 1 unknown sex
  # pop2: 2 homogametic, 3 heterogametic
  # pop3: 3 homogametic, 2 heterogametic
  sex_hom <- if (system == "XY") "female" else "male"
  sex_het <- if (system == "XY") "male" else "female"
  sex_vec <- c(
    rep(sex_hom, 3), rep(sex_het, 2), NA_character_,
    rep(sex_hom, 2), rep(sex_het, 3),
    rep(sex_hom, 3), rep(sex_het, 2)
  )
  pop_vec <- c(rep("pop1", 6), rep("pop2", 5), rep("pop3", 5))
  n_ind <- length(sex_vec)

  x_chr <- if (system == "XY") "X" else "Z"
  y_chr <- if (system == "XY") "Y" else "W"
  chrs <- c(
    rep("1", 6),
    rep(x_chr, 6),
    rep(y_chr, 6),
    rep("MT", 6)
  )
  n_loci <- length(chrs)
  loci <- tibble::tibble(
    name = paste0("rs", seq_len(n_loci)),
    chromosome = chrs,
    position = rep(seq(1000L, 6000L, by = 1000L), 4),
    genetic_dist = rep(seq(0.1, 0.6, by = 0.1), 4),
    allele_ref = rep("A", n_loci),
    allele_alt = rep("G", n_loci)
  )

  set.seed(20260301L)
  mat <- matrix(
    sample(c(0L, 1L, 2L, NA_integer_), n_ind * n_loci,
      replace = TRUE, prob = c(0.4, 0.25, 0.25, 0.1)
    ),
    nrow = n_ind, ncol = n_loci
  )
  # make heterogametic X/Z, Y/W and MT mostly 0/2 with deliberate het-haploid
  # calls (1) and homogametic calls on Y/W to verify they are excluded/missing
  het_idx <- which(sex_vec == sex_het)
  hom_idx <- which(sex_vec == sex_hom)
  # X/Z loci (7..12): mostly 0/2 in heterogametic, plus one het haploid (1)
  mat[het_idx, 7:12] <- sample(
    c(0L, 2L, NA_integer_), length(het_idx) * 6L,
    replace = TRUE, prob = c(0.45, 0.45, 0.1)
  )
  mat[het_idx[1], 7] <- 1L
  mat[het_idx[4], 9] <- 1L
  # ensure polymorphic in every pop on X/Z
  mat[hom_idx[1], 7:12] <- c(0L, 1L, 2L, 1L, 0L, 2L)
  mat[hom_idx[4], 7:12] <- c(2L, 1L, 0L, 1L, 2L, 0L)
  mat[hom_idx[6], 7:12] <- c(1L, 2L, 1L, 0L, 1L, 2L)

  # Y/W loci (13..18): 0/2 in heterogametic, deliberate calls in homogametic,
  # and one het-haploid call in a heterogametic individual
  mat[het_idx, 13:18] <- rep(c(0L, 2L), length.out = length(het_idx) * 6L)
  mat[het_idx[2], 14] <- 1L
  mat[het_idx[5], 16] <- NA_integer_
  mat[hom_idx, 13:18] <- 2L

  # MT loci (19..24): mostly 0/2, plus deliberate het calls (1)
  mat[, 19:24] <- sample(
    c(0L, 2L, NA_integer_), n_ind * 6L,
    replace = TRUE, prob = c(0.45, 0.45, 0.1)
  )
  mat[1, 19] <- 1L
  mat[7, 21] <- 1L
  # ensure polymorphic on MT
  mat[2, 19:24] <- c(0L, 2L, 0L, 2L, 0L, 2L)
  mat[3, 19:24] <- c(2L, 0L, 2L, 0L, 2L, 0L)
  mat[8, 19:24] <- c(0L, 2L, 2L, 0L, 2L, 0L)
  mat[9, 19:24] <- c(2L, 0L, 0L, 2L, 0L, 2L)
  mat[12, 19:24] <- c(0L, 2L, 0L, 0L, 2L, 2L)
  mat[13, 19:24] <- c(2L, 0L, 2L, 2L, 0L, 0L)

  gt <- suppressMessages(gen_tibble(
    mat,
    loci = loci,
    indiv_meta = tibble::tibble(
      id = paste0("id", seq_len(n_ind)),
      population = pop_vec,
      sex = sex_vec
    ),
    backingfile = tempfile()
  ))
  if (system == "ZW") {
    gt <- suppressMessages(
      gt_set_chromosome_types(gt, types = c(Z = "Z", W = "W"))
    )
  }
  gt
}

# Independent R oracle for Hudson Fst from loci_alt_freq(as_counts = TRUE)
hudson_oracle <- function(gt_grp) {
  counts <- suppressMessages(
    loci_alt_freq(gt_grp, as_counts = TRUE, type = "list")
  )
  n_grp <- length(counts)
  comb <- utils::combn(n_grp, 2)
  m <- nrow(counts[[1]])
  num_mat <- matrix(NA_real_, nrow = m, ncol = ncol(comb))
  den_mat <- matrix(NA_real_, nrow = m, ncol = ncol(comb))
  fst_tot <- numeric(ncol(comb))
  for (k in seq_len(ncol(comb))) {
    c1 <- counts[[comb[1, k]]]
    c2 <- counts[[comb[2, k]]]
    fa1 <- c1[, 1] / c1[, 2]
    fr1 <- 1 - fa1
    h1 <- (fa1 * fr1) / (c1[, 2] - 1)
    fa2 <- c2[, 1] / c2[, 2]
    fr2 <- 1 - fa2
    h2 <- (fa2 * fr2) / (c2[, 2] - 1)
    num <- (fa1 - fa2)^2 - h1 - h2
    den <- fa1 * fr2 + fa2 * fr1
    num_mat[, k] <- num
    den_mat[, k] <- den
    valid <- !is.nan(num) & !is.nan(den) & !is.na(num) & !is.na(den)
    fst_tot[k] <- sum(num[valid]) / sum(den[valid])
  }
  list(num = num_mat, den = den_mat, fst_tot = fst_tot)
}

# Independent R oracle for 1D unfolded SFS projection from alt/valid counts
sfs_1d_oracle <- function(alt, valid, n_proj) {
  sfs <- numeric(n_proj + 1L)
  for (j in seq_along(valid)) {
    n <- valid[j]
    k <- alt[j]
    if (n < n_proj) next
    sfs <- sfs + stats::dhyper(0:n_proj, k, n - k, n_proj)
  }
  sfs
}

test_that("Hudson pairwise_pop_fst and PBS work on X, Y, MT and ZW", {
  gt_xy <- make_popstats_sex_gt("XY") %>% dplyr::group_by(population)
  gt_zw <- make_popstats_sex_gt("ZW") %>% dplyr::group_by(population)

  # Mixed dataset defaults to autosomes only (with message)
  gt_auto <- gt_xy %>%
    select_loci_if(loci_chromosome_types(genotypes) == "autosome")
  expect_message(
    fst_mixed <- pairwise_pop_fst(gt_xy, method = "Hudson"),
    "Using autosomal loci only"
  )
  expect_equal(fst_mixed, pairwise_pop_fst(gt_auto, method = "Hudson"))

  # Pure X, Y, MT match R oracle from loci_alt_freq(as_counts = TRUE)
  for (chr_type in c("X", "Y", "MT")) {
    gt_sub <- gt_xy %>%
      select_loci_if(loci_chromosome_types(genotypes) == chr_type)
    ora <- hudson_oracle(gt_sub)
    if (chr_type %in% c("X", "Y")) {
      expect_message(
        fst_res <- pairwise_pop_fst(gt_sub, method = "Hudson", by_locus = TRUE,
          by_locus_type = "matrix"
        ),
        "unknown sex"
      )
    } else {
      expect_no_message(
        fst_res <- pairwise_pop_fst(gt_sub, method = "Hudson", by_locus = TRUE,
          by_locus_type = "matrix"
        )
      )
    }
    expect_equal(fst_res$Fst$value, ora$fst_tot, tolerance = 1e-12)
    expect_equal(
      unname(as.matrix(fst_res$Fst_by_locus)),
      ora$num / ora$den,
      tolerance = 1e-12
    )
    nd <- suppressMessages(
      pairwise_pop_fst(gt_sub, method = "Hudson", return_num_dem = TRUE)
    )
    expect_equal(unname(as.matrix(nd$Fst_by_locus_num)), ora$num,
      tolerance = 1e-12
    )
    expect_equal(unname(as.matrix(nd$Fst_by_locus_den)), ora$den,
      tolerance = 1e-12
    )
    # Multi-core invariance
    fst_c2 <- suppressMessages(
      pairwise_pop_fst(gt_sub, method = "Hudson", by_locus = TRUE,
        by_locus_type = "matrix", n_cores = 2
      )
    )
    expect_equal(fst_c2$Fst$value, fst_res$Fst$value, tolerance = 1e-14)
    expect_equal(
      as.matrix(fst_c2$Fst_by_locus),
      as.matrix(fst_res$Fst_by_locus),
      tolerance = 1e-14
    )
  }

  # ZW symmetry: Z matches X and W matches Y
  gt_x <- gt_xy %>% select_loci_if(loci_chromosome_types(genotypes) == "X")
  gt_z <- gt_zw %>% select_loci_if(loci_chromosome_types(genotypes) == "Z")
  gt_y <- gt_xy %>% select_loci_if(loci_chromosome_types(genotypes) == "Y")
  gt_w <- gt_zw %>% select_loci_if(loci_chromosome_types(genotypes) == "W")
  expect_equal(
    suppressMessages(pairwise_pop_fst(gt_x, method = "Hudson")),
    suppressMessages(pairwise_pop_fst(gt_z, method = "Hudson")),
    tolerance = 1e-14
  )
  expect_equal(
    suppressMessages(pairwise_pop_fst(gt_y, method = "Hudson")),
    suppressMessages(pairwise_pop_fst(gt_w, method = "Hudson")),
    tolerance = 1e-14
  )

  # Mixed non-autosomal (X + Y) without autosomes errors clearly
  gt_xy_only <- gt_xy %>%
    select_loci_if(loci_chromosome_types(genotypes) %in% c("X", "Y"))
  expect_error(
    pairwise_pop_fst(gt_xy_only, method = "Hudson"),
    "multiple non-autosomal chromosome types"
  )

  # Nei87 and WC84 are rejected on sex chromosomes and MT
  expect_error(
    suppressMessages(pairwise_pop_fst(gt_x, method = "Nei87")),
    "only `method = 'Hudson'`"
  )
  expect_error(
    suppressMessages(pairwise_pop_fst(gt_x, method = "WC84")),
    "only `method = 'Hudson'`"
  )
  expect_error(
    suppressMessages(nwise_pop_pbs(gt_x, fst_method = "Nei87")),
    "only `method = 'Hudson'`"
  )

  # PBS on pure X and MT matches manual PBS from Hudson Fst
  pbs_x <- suppressMessages(
    nwise_pop_pbs(gt_x, fst_method = "Hudson", type = "matrix",
      return_fst = TRUE
    )
  )
  fst_x_mat <- suppressMessages(
    pairwise_pop_fst(gt_x, method = "Hudson", by_locus = TRUE,
      by_locus_type = "matrix"
    )$Fst_by_locus
  )
  expect_equal(
    unname(as.matrix(pbs_x)[, 1:3]),
    unname(as.matrix(fst_x_mat)),
    tolerance = 1e-12
  )
  # Check one PBS formula explicitly: pbs_pop1.pop2.pop3 = (t12 + t13 - t23)/2
  t12 <- -log(1 - as.matrix(fst_x_mat)[, "fst_pop1.pop2"])
  t13 <- -log(1 - as.matrix(fst_x_mat)[, "fst_pop1.pop3"])
  t23 <- -log(1 - as.matrix(fst_x_mat)[, "fst_pop2.pop3"])
  expect_equal(
    as.numeric(as.matrix(pbs_x)[, "pbs_pop1.pop2.pop3"]),
    unname((t12 + t13 - t23) / 2),
    tolerance = 1e-12
  )
})

test_that("windows and jackknife Fst/PBS support sex chromosomes and MT", {
  gt_xy <- make_popstats_sex_gt("XY") %>% dplyr::group_by(population)

  # windows_pairwise_pop_fst(sex_chromosomes = TRUE) matches per-class scans
  win_all <- suppressMessages(
    windows_pairwise_pop_fst(
      gt_xy,
      method = "Hudson",
      window_size = 3, step_size = 3, size_unit = "snp",
      sex_chromosomes = TRUE
    )
  )
  expect_setequal(unique(win_all$chromosome), c("1", "X", "Y", "MT"))

  for (chr in c("1", "X", "Y", "MT")) {
    gt_sub <- gt_xy %>% select_loci_if(loci_chromosomes(genotypes) == chr)
    win_sub <- suppressMessages(
      windows_pairwise_pop_fst(
        gt_sub,
        method = "Hudson",
        window_size = 3, step_size = 3, size_unit = "snp"
      )
    )
    expect_equal(
      win_all[win_all$chromosome == chr, ],
      win_sub,
      ignore_attr = TRUE,
      tolerance = 1e-12
    )
  }

  # Multi-core invariance for windowed Fst with sex_chromosomes = TRUE
  win_all_c2 <- suppressMessages(
    windows_pairwise_pop_fst(
      gt_xy,
      method = "Hudson",
      window_size = 3, step_size = 3, size_unit = "snp",
      sex_chromosomes = TRUE,
      n_cores = 2
    )
  )
  expect_equal(win_all_c2, win_all, tolerance = 1e-14)

  # Nei87/WC84 rejected with sex_chromosomes = TRUE
  expect_error(
    suppressMessages(
      windows_pairwise_pop_fst(
        gt_xy,
        method = "WC84",
        window_size = 3, step_size = 3, size_unit = "snp",
        sex_chromosomes = TRUE
      )
    ),
    "only `method = 'Hudson'`"
  )

  # windows_nwise_pop_pbs(sex_chromosomes = TRUE) scans all chromosomes
  pbs_win <- suppressMessages(
    windows_nwise_pop_pbs(
      gt_xy,
      fst_method = "Hudson",
      window_size = 3, step_size = 3, size_unit = "snp",
      sex_chromosomes = TRUE
    )
  )
  expect_setequal(unique(pbs_win$chromosome), c("1", "X", "Y", "MT"))

  # Jackknife Fst and PBS on pure X match genome-wide estimate
  gt_x <- gt_xy %>% select_loci_if(loci_chromosome_types(genotypes) == "X")
  fst_x <- suppressMessages(pairwise_pop_fst(gt_x, method = "Hudson"))
  jk_fst_x <- suppressMessages(
    jackknife_pairwise_pop_fst(
      gt_x,
      method = "Hudson", type = "tidy",
      block_size = 2, size_unit = "snp"
    )
  )
  expect_equal(jk_fst_x$estimate, fst_x$value, tolerance = 1e-12)
  expect_true(all(jk_fst_x$n_blocks == 3))

  jk_pbs_x <- suppressMessages(
    jackknife_nwise_pop_pbs(
      gt_x,
      fst_method = "Hudson", type = "tidy", return_fst = TRUE,
      block_size = 2, size_unit = "snp"
    )
  )
  expect_equal(jk_pbs_x$estimate[1:3], fst_x$value, tolerance = 1e-12)
  expect_error(
    suppressMessages(
      jackknife_pairwise_pop_fst(
        gt_x,
        method = "Nei87", block_size = 2, size_unit = "snp"
      )
    ),
    "only `method = 'Hudson'`"
  )
})

test_that("Tajima's D (global, windowed, jackknife) works on X, Y, MT and ZW", {
  gt_xy <- make_popstats_sex_gt("XY")
  gt_zw <- make_popstats_sex_gt("ZW")
  gt_xy_grp <- dplyr::group_by(gt_xy, population)
  gt_zw_grp <- dplyr::group_by(gt_zw, population)

  for (chr_type in c("X", "Y", "MT")) {
    gt_sub <- gt_xy %>%
      select_loci_if(loci_chromosome_types(genotypes) == chr_type)
    gt_sub_grp <- gt_xy_grp %>%
      select_loci_if(loci_chromosome_types(genotypes) == chr_type)

    # Ungrouped gen_tibble uses sex column and matches loci_pi/alt_freq oracle
    pi_u <- suppressMessages(loci_pi(gt_sub))
    n_u <- suppressMessages(loci_alt_freq(gt_sub, as_counts = TRUE))[, 2]
    td_ora_u <- tajimas_d_from_pi_vec(pi_u, n_u)
    td_u <- suppressMessages(pop_tajimas_d(gt_sub))
    expect_equal(td_u, td_ora_u, tolerance = 1e-12)

    # Grouped gen_tibble matches per-group oracle
    pi_g <- suppressMessages(loci_pi(gt_sub_grp, type = "list"))
    cnt_g <- suppressMessages(
      loci_alt_freq(gt_sub_grp, as_counts = TRUE, type = "list")
    )
    td_ora_g <- lapply(seq_along(pi_g), function(i) {
      tajimas_d_from_pi_vec(pi_g[[i]], cnt_g[[i]][, 2])
    })
    td_g <- suppressMessages(pop_tajimas_d(gt_sub_grp))
    expect_equal(td_g, td_ora_g, tolerance = 1e-12)

    # Jackknife estimate matches pop_tajimas_d()
    # (with a warning on Y and MT, which do not recombine)
    jk_u <- suppressWarnings(suppressMessages(
      jackknife_pop_tajimas_d(gt_sub, block_size = 2, size_unit = "snp")
    ))
    expect_equal(jk_u$estimate, td_u, tolerance = 1e-12)
    jk_g <- suppressWarnings(suppressMessages(
      jackknife_pop_tajimas_d(
        gt_sub_grp,
        type = "tidy", block_size = 2, size_unit = "snp"
      )
    ))
    expect_equal(jk_g$estimate, unlist(td_g), tolerance = 1e-12)
  }

  # ZW symmetry for Tajima's D
  expect_equal(
    suppressMessages(pop_tajimas_d(
      gt_xy_grp %>% select_loci_if(loci_chromosome_types(genotypes) == "X")
    )),
    suppressMessages(pop_tajimas_d(
      gt_zw_grp %>% select_loci_if(loci_chromosome_types(genotypes) == "Z")
    )),
    tolerance = 1e-14
  )

  # windows_pop_tajimas_d(sex_chromosomes = TRUE) matches per-class windows
  win_td_all <- suppressMessages(
    windows_pop_tajimas_d(
      gt_xy_grp,
      window_size = 3, step_size = 3, size_unit = "snp",
      sex_chromosomes = TRUE
    )
  )
  expect_setequal(unique(win_td_all$chromosome), c("1", "X", "Y", "MT"))
  for (chr in c("1", "X", "Y", "MT")) {
    gt_sub_grp <- gt_xy_grp %>%
      select_loci_if(loci_chromosomes(genotypes) == chr)
    win_sub <- suppressMessages(
      windows_pop_tajimas_d(
        gt_sub_grp,
        window_size = 3, step_size = 3, size_unit = "snp"
      )
    )
    expect_equal(
      win_td_all[win_td_all$chromosome == chr, ],
      win_sub,
      ignore_attr = TRUE,
      tolerance = 1e-12
    )
  }

  # Multi-core invariance
  win_td_c2 <- suppressMessages(
    windows_pop_tajimas_d(
      gt_xy_grp,
      window_size = 3, step_size = 3, size_unit = "snp",
      sex_chromosomes = TRUE, n_cores = 2
    )
  )
  expect_equal(win_td_c2, win_td_all, tolerance = 1e-14)
})

test_that("SFS (1D, preview, pairwise, nwise, bootstrap) work on X, Y, MT", {
  gt_xy <- make_popstats_sex_gt("XY")
  gt_zw <- make_popstats_sex_gt("ZW")
  gt_xy_grp <- dplyr::group_by(gt_xy, population)
  gt_zw_grp <- dplyr::group_by(gt_zw, population)

  # Pure X: pop1 has 3F+2M+1NA -> max_n = 8; pop2 has 2F+3M -> max_n = 7;
  # pop3 has 3F+2M -> max_n = 8
  gt_x <- gt_xy %>% select_loci_if(loci_chromosome_types(genotypes) == "X")
  gt_x_grp <- gt_xy_grp %>%
    select_loci_if(loci_chromosome_types(genotypes) == "X")
  prev_x <- suppressMessages(pop_sfs_preview(gt_x_grp))
  expect_equal(
    tapply(prev_x$n_proj, prev_x$group, max),
    c(pop1 = 8L, pop2 = 7L, pop3 = 8L),
    ignore_attr = TRUE
  )
  # Exceeding sex-aware max_n errors cleanly
  expect_error(
    suppressMessages(
      pop_sfs(gt_x_grp, n_proj = c(pop1 = 9, pop2 = 7, pop3 = 8))
    ),
    "larger than the number of allele copies"
  )

  # Unfolded 1D SFS matches R hypergeometric oracle on X, Y, MT
  for (chr_type in c("X", "Y", "MT")) {
    gt_sub <- gt_xy %>%
      select_loci_if(loci_chromosome_types(genotypes) == chr_type)
    gt_sub_grp <- gt_xy_grp %>%
      select_loci_if(loci_chromosome_types(genotypes) == chr_type)
    cnt_u <- suppressMessages(loci_alt_freq(gt_sub, as_counts = TRUE))
    n_p <- if (chr_type == "Y") 2L else 4L
    sfs_u <- suppressMessages(
      pop_sfs(gt_sub, n_proj = n_p, folded = FALSE, type = "array")
    )
    expect_equal(
      as.numeric(sfs_u),
      sfs_1d_oracle(cnt_u[, 1], cnt_u[, 2], n_p),
      tolerance = 1e-12
    )

    cnt_g <- suppressMessages(
      loci_alt_freq(gt_sub_grp, as_counts = TRUE, type = "list")
    )
    n_pg <- if (chr_type == "Y") 2L else 4L
    sfs_g <- suppressMessages(
      pop_sfs(gt_sub_grp, n_proj = n_pg, folded = FALSE, type = "array")
    )
    for (i in seq_along(cnt_g)) {
      expect_equal(
        as.numeric(sfs_g[[i]]),
        sfs_1d_oracle(cnt_g[[i]][, 1], cnt_g[[i]][, 2], n_pg),
        tolerance = 1e-12
      )
    }
  }

  # Pairwise, nwise and bootstrap SFS on pure X (and ZW symmetry)
  gt_z_grp <- gt_zw_grp %>%
    select_loci_if(loci_chromosome_types(genotypes) == "Z")
  pw_x <- suppressMessages(
    pairwise_pop_sfs(gt_x_grp, n_proj = 4, folded = TRUE, type = "array")
  )
  pw_z <- suppressMessages(
    pairwise_pop_sfs(gt_z_grp, n_proj = 4, folded = TRUE, type = "array")
  )
  expect_equal(pw_x, pw_z, tolerance = 1e-14)

  nw_x <- suppressMessages(
    nwise_pop_sfs(gt_x_grp, n_proj = 4, folded = FALSE, type = "array")
  )
  nw_x_c2 <- suppressMessages(
    nwise_pop_sfs(gt_x_grp, n_proj = 4, folded = FALSE, type = "array",
      n_cores = 2
    )
  )
  expect_equal(nw_x_c2, nw_x, tolerance = 1e-14)
  expect_equal(dim(nw_x), c(5L, 5L, 5L))

  # Ancestral polarisation on pure X
  sfs_anc <- suppressMessages(
    pop_sfs(
      gt_x,
      n_proj = 4, folded = FALSE,
      ancestral = c("A", "G", "A", "G", NA, "A"),
      type = "array"
    )
  )
  expect_equal(attr(sfs_anc, "n_loci_unpolarised"), 1)

  # Bootstrap SFS (1D, pairwise, nwise) on pure X
  set.seed(42)
  b1 <- suppressMessages(
    bootstrap_pop_sfs(
      gt_x_grp,
      n_bootstrap = 4, block_size = 2, n_proj = 4, type = "array"
    )
  )
  expect_length(b1, 4L)
  set.seed(42)
  b2 <- suppressMessages(
    bootstrap_pairwise_pop_sfs(
      gt_x_grp,
      n_bootstrap = 3, block_size = 2, n_proj = 4, type = "array"
    )
  )
  expect_length(b2, 3L)
  set.seed(42)
  b3 <- suppressMessages(
    bootstrap_nwise_pop_sfs(
      gt_x_grp,
      n_bootstrap = 3, block_size = 2, n_proj = 4, type = "array"
    )
  )
  expect_length(b3, 3L)

  # All-female group on Y has 0 eligible allele copies -> clear error
  gt_y_fem <- gt_xy %>%
    dplyr::filter(sex == "female") %>%
    select_loci_if(loci_chromosome_types(genotypes) == "Y")
  expect_error(
    pop_sfs(gt_y_fem),
    "no eligible allele copies"
  )
})

test_that("a declared PAR is never pooled with X loci", {
  # 20 PAR loci at the start of X, then 40 X loci; 10 autosomal loci
  set.seed(1)
  n <- 30L
  male <- rep(c(TRUE, FALSE), n / 2)
  x <- matrix(stats::rbinom(n * 40, 2, 0.4), n)
  x[male, ] <- 2L * stats::rbinom(sum(male) * 40, 1, 0.4)
  mat <- cbind(matrix(stats::rbinom(n * 30, 2, 0.4), n), x)
  gt <- suppressMessages(gen_tibble(
    mat,
    loci = tibble::tibble(
      name = paste0("l", 1:70), chromosome = rep(c("1", "X"), c(10, 60)),
      position = c(1:10, 1:60) * 100L, genetic_dist = 0,
      allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = tibble::tibble(
      id = paste0("i", seq_len(n)), sex = ifelse(male, "male", "female"),
      population = rep(c("a", "b", "c"), each = 10)
    ),
    backingfile = tempfile("par_x_"), quiet = TRUE
  )) %>%
    gt_set_chromosome_types(
      par = data.frame(chromosome = "X", start = 1, end = 2000)
    ) %>%
    dplyr::group_by(population)
  chr_x <- gt %>% select_loci_if(loci_chromosomes(genotypes) == "X")
  # chromosome X with its PAR: an error, rather than the PAR only
  expect_error(pairwise_pop_fst(chr_x, method = "Hudson"), "\\(X, PAR\\)")
  expect_error(pop_tajimas_d(chr_x), "\\(X, PAR\\)")
  # windows: the PAR has its own, and those of X are as without the PAR
  only_x <- gt %>%
    select_loci_if(loci_chromosome_types(genotypes) == "X")
  for (fun in list(
    function(x, ...) windows_pairwise_pop_fst(x, ...),
    function(x, ...) windows_pop_tajimas_d(x, type = "tidy", ...)
  )) {
    win <- fun(gt, window_size = 15, step_size = 15, sex_chromosomes = TRUE)
    expect_setequal(win$chromosome, c("1", "PAR1", "X"))
    expect_equal(
      as.data.frame(win[win$chromosome == "X", ]),
      as.data.frame(fun(only_x, window_size = 15, step_size = 15)),
      ignore_attr = TRUE
    )
  }
})

test_that("windows name each PAR after its region", {
  # 10 loci in each PAR of the human build b38, 20 X and 10 Y loci
  set.seed(2)
  n <- 30L
  male <- rep(c(TRUE, FALSE), n / 2)
  hap <- function(m) {
    2L * matrix(stats::rbinom(n * m, 1, 0.4), n)
  }
  x <- matrix(stats::rbinom(n * 20, 2, 0.4), n)
  x[male, ] <- hap(20)[male, ]
  y <- hap(10)
  y[!male, ] <- NA
  mat <- cbind(
    matrix(stats::rbinom(n * 10, 2, 0.4), n), x,
    matrix(stats::rbinom(n * 10, 2, 0.4), n), y
  )
  gt <- suppressMessages(gen_tibble(
    mat,
    loci = tibble::tibble(
      name = paste0("l", 1:50), chromosome = rep(c("X", "Y"), c(40, 10)),
      position = as.integer(
        c(1:10 * 1e5, 1:20 * 5e6, 155800000 + 1:10 * 1e3, 1:10 * 1e5)
      ),
      genetic_dist = 0, allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = tibble::tibble(
      id = paste0("i", seq_len(n)), sex = ifelse(male, "male", "female"),
      population = rep(c("a", "b", "c"), each = 10)
    ),
    backingfile = tempfile("par_names_"), quiet = TRUE
  )) %>%
    gt_set_chromosome_types(par = "b38") %>%
    dplyr::group_by(population)
  chromosomes <- function(loci) {
    win <- windows_nwise_pop_pbs(gt %>% select_loci(all_of(loci)),
      window_size = 20, step_size = 20, sex_chromosomes = TRUE
    )
    win$chromosome
  }
  expect_identical(chromosomes(1:50), c("PAR1", "X", "PAR2", "Y"))
  # PAR2 keeps its name without PAR1
  expect_identical(chromosomes(11:50), c("X", "PAR2", "Y"))
  # and the two PARs are not pooled without X loci
  expect_identical(chromosomes(c(1:10, 31:50)), c("PAR1", "PAR2", "Y"))
})

test_that("jackknife and bootstrap warn on chromosomes without recombination", {
  gt <- make_popstats_sex_gt("XY") %>% dplyr::group_by(population)
  x <- gt %>% select_loci_if(loci_chromosome_types(genotypes) == "X")
  mt <- gt %>% select_loci_if(loci_chromosome_types(genotypes) == "MT")
  expect_warning(
    jackknife_pairwise_pop_fst(mt, block_size = 2, size_unit = "snp"),
    "do not recombine"
  )
  expect_warning(
    jackknife_pop_tajimas_d(mt, block_size = 2, size_unit = "snp"),
    "do not recombine"
  )
  expect_warning(
    bootstrap_pop_sfs(mt, n_bootstrap = 2, block_size = 2, size_unit = "snp"),
    "do not recombine"
  )
  expect_no_warning(suppressMessages(
    jackknife_pairwise_pop_fst(x, block_size = 2, size_unit = "snp")
  ))
})

test_that("Hudson Fst on X uses dosages of 1.00 in hemizygous individuals", {
  # 6 X loci in 2 populations of 6 females and 6 males, with a dosage of 1.00
  # (byte 107 of CODE_DOSAGE) in a male at the first locus
  set.seed(2)
  sex <- rep(c("female", "male"), 12)
  geno <- matrix(rbinom(24 * 6, 2, rep(c(0.3, 0.7), each = 12)), nrow = 24)
  geno[sex == "male", ][geno[sex == "male", ] == 1] <- 0
  gt <- gen_tibble(
    geno,
    loci = data.frame(
      name = paste0("x", 1:6), chromosome = "X", position = 1:6 * 1000L,
      genetic_dist = 0, allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = data.frame(
      id = paste0("i", 1:24), population = rep(c("a", "b"), each = 12),
      sex = sex
    ),
    backingfile = tempfile("fst_dosage_"), quiet = TRUE
  )
  fbm <- attr(gt$genotypes, "fbm")
  fbm[2, 1] <- as.raw(107)
  attr(gt$genotypes, "fbm") <- fbm$copy(code = bigsnpr::CODE_DOSAGE)
  # Hudson Fst from the allele frequencies, which already use these dosages
  freq <- loci_alt_freq(dplyr::group_by(gt, population), type = "matrix")
  n <- 6 * 2 + 6 # allele copies in each population
  within <- rowSums(freq * (1 - freq)) / (n - 1)
  between <- freq[, 1] * (1 - freq[, 2]) + freq[, 2] * (1 - freq[, 1])
  fst <- ((freq[, 1] - freq[, 2])^2 - within) / between
  res <- pairwise_pop_fst(
    dplyr::group_by(gt, population),
    method = "Hudson", by_locus = TRUE
  )
  expect_equal(res$Fst_by_locus$value, unname(fst))
})
