# Helper to build a small, realistic XY gen_tibble with autosomes, PAR, X, Y,
# and MT loci (40 X, 20 Y, 4 autosomes, 2 PAR, 4 MT) so sporadic errors (1-2
# loci) stay <= 5% while large errors trigger max_incoherent_rate.
make_sex_test_gt <- function(sex = NULL, add_sporadic = FALSE,
                             add_xxy = FALSE, add_xo = FALSE,
                             add_nodata = FALSE, add_ambig_f = FALSE,
                             add_suspicious_x = FALSE,
                             backingfile = tempfile("sex_test_")) {
  set.seed(42)
  # base: 4 females, 4 males
  n_base <- 8L
  n_extra <- sum(c(add_xxy, add_xo, add_nodata, add_ambig_f))
  n_ind <- n_base + n_extra

  n_auto <- 4L
  n_par <- 2L
  n_x <- 40L
  n_y <- 20L
  n_mt <- 4L

  # autosomes and PAR: diploid in everyone
  auto <- matrix(
    sample(c(0L, 1L, 2L), n_ind * n_auto, replace = TRUE),
    nrow = n_ind, ncol = n_auto
  )
  par_g <- matrix(
    sample(c(0L, 1L, 2L), n_ind * n_par, replace = TRUE),
    nrow = n_ind, ncol = n_par
  )
  # ensure males have hets on autosomes and PAR (must never be erased)
  auto[5:8, 1] <- 1L
  par_g[5:8, 1] <- 1L

  # X loci: females heterozygous at ~half of loci, males strictly 0/2
  p_x <- rep(0.5, n_x)
  x_g <- matrix(0L, nrow = n_ind, ncol = n_x)
  for (i in seq_len(4L)) {
    x_g[i, ] <- rep(c(0L, 1L, 2L, 1L), length.out = n_x)
    # vary phase slightly across females so all X loci are polymorphic
    x_g[i, ] <- c(
      x_g[i, seq.int(i, n_x)],
      if (i > 1L) x_g[i, seq_len(i - 1L)] else integer(0)
    )
  }
  for (i in 5:8) {
    x_g[i, ] <- 2L * stats::rbinom(n_x, 1L, p_x)
  }

  # Y loci: NA in females, homozygous 0/2 in males
  y_g <- matrix(NA_integer_, nrow = n_ind, ncol = n_y)
  for (i in 5:8) {
    y_g[i, ] <- 2L * stats::rbinom(n_y, 1L, 0.5)
  }

  # MT loci: homozygous 0/2 in everyone
  mt_g <- matrix(
    2L * stats::rbinom(n_ind * n_mt, 1L, 0.5),
    nrow = n_ind, ncol = n_mt
  )

  # add sporadic incoherent calls (<= 5% on X and Y, plus MT hets)
  if (add_sporadic) {
    x_g[5, 1] <- 1L # 1/40 = 2.5% male X het
    y_g[6, 1] <- 1L # 1/20 = 5.0% male Y het
    y_g[1, 1] <- 0L # 1/20 = 5.0% female Y call
    mt_g[2, 1] <- 1L # female MT het
    mt_g[7, 2] <- 1L # male MT het
  }

  # make 2 X loci heterozygous in 3 of 4 males (>5% and >= 2 calls)
  if (add_suspicious_x) {
    x_g[5:7, 39:40] <- 1L
  }

  # extra edge-case individuals
  idx <- n_base
  ids <- paste0("ind", seq_len(n_base))
  if (add_xxy) {
    idx <- idx + 1L
    ids <- c(ids, "xxy")
    x_g[idx, ] <- x_g[1, ] # female-like X (F ~ 0)
    y_g[idx, ] <- y_g[5, ] # male-like Y (call rate = 1)
  }
  if (add_xo) {
    idx <- idx + 1L
    ids <- c(ids, "xo")
    x_g[idx, ] <- x_g[5, ] # male-like X (F = 1)
    y_g[idx, ] <- NA_integer_ # female-like Y (call rate = 0)
  }
  if (add_nodata) {
    idx <- idx + 1L
    ids <- c(ids, "nodata")
    x_g[idx, ] <- NA_integer_
    y_g[idx, ] <- NA_integer_
  }
  if (add_ambig_f) {
    idx <- idx + 1L
    ids <- c(ids, "ambig_f")
    # ~25% hets on X -> intermediate F around 0.5; intermediate Y call rate 0.25
    x_g[idx, ] <- c(rep(1L, 10L), rep(c(0L, 2L), 15L))
    y_g[idx, 1:5] <- 0L
  }

  geno <- cbind(auto, par_g, x_g, y_g, mt_g)
  loci <- data.frame(
    name = c(
      paste0("a", seq_len(n_auto)),
      paste0("par", seq_len(n_par)),
      paste0("x", seq_len(n_x)),
      paste0("y", seq_len(n_y)),
      paste0("mt", seq_len(n_mt))
    ),
    chromosome = c(
      rep("1", n_auto),
      rep("PAR1", n_par),
      rep("X", n_x),
      rep("Y", n_y),
      rep("MT", n_mt)
    ),
    position = c(
      seq_len(n_auto), seq_len(n_par), seq_len(n_x), seq_len(n_y),
      seq_len(n_mt)
    ) * 1000L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  meta <- data.frame(
    id = ids,
    population = rep(c("pop1", "pop2"), length.out = n_ind)
  )
  if (!is.null(sex)) {
    meta$sex <- sex
  }
  gen_tibble(
    geno,
    loci = loci,
    indiv_meta = meta,
    backingfile = backingfile,
    quiet = TRUE
  )
}

test_that("indiv_sex_check reports all coherence classes and diagnostics", {
  # 4 females + 4 males + xxy + xo + nodata + ambig_f
  # ind3 recorded male (mismatch), ind8 recorded NA (unassigned)
  sex_vec <- c(
    "female", "female", "male", "female",
    "male", "male", "male", NA,
    "male", "female", NA, NA
  )
  gt <- make_sex_test_gt(
    sex = sex_vec,
    add_sporadic = TRUE,
    add_xxy = TRUE,
    add_xo = TRUE,
    add_nodata = TRUE,
    add_ambig_f = TRUE
  )
  res <- indiv_sex_check(gt, ycount = "auto")
  expect_true(all(c(
    "id", "sex", "snp_sex", "status", "f",
    "n_x_called", "n_x_het", "n_y_called", "n_y_het", "y_call_rate",
    "n_mt_het", "coherence"
  ) %in% names(res)))
  expect_false("y_count" %in% names(res))

  # ind1: female with 1/20 Y call (5%) -> fixable
  # ind2: female with 1 MT het -> fixable
  # ind3: genetic female recorded male -> mismatch
  # ind4: clean female -> ok
  # ind5: male with 1/40 X het (2.5%) -> fixable
  # ind6: male with 1/20 Y het (5%) -> fixable
  # ind7: male with 1 MT het -> fixable
  # ind8: clean male with NA sex -> unassigned
  # xxy, xo, ambig_f -> ambiguous; nodata -> no_data
  expect_identical(
    res$coherence,
    c(
      "fixable", "fixable", "mismatch", "ok",
      "fixable", "fixable", "fixable", "unassigned",
      "ambiguous", "ambiguous", "no_data", "ambiguous"
    )
  )
  expect_identical(res$n_x_het[5], 1L)
  expect_identical(res$n_y_het[6], 1L)
  expect_identical(res$n_y_called[1], 1L)
  expect_equal(res$y_call_rate[1], 1 / 20)
  expect_identical(res$n_mt_het[c(2, 7)], c(1L, 1L))
  expect_true(is.na(res$snp_sex[9]))
  expect_true(is.na(res$snp_sex[10]))
  expect_true(is.na(res$snp_sex[11]))
  expect_true(is.na(res$snp_sex[12]))
  expect_identical(as.character(res$snp_sex[8]), "male")

  # stricter max_incoherent_rate turns ind1 (5% Y) and ind5 (2.5% X) to mismatch
  res_strict <- indiv_sex_check(gt, ycount = "auto", max_incoherent_rate = 0.01)
  expect_identical(res_strict$coherence[1], "mismatch")
  expect_identical(res_strict$coherence[5], "mismatch")
  expect_identical(res_strict$coherence[6], "mismatch")
  # MT hets alone remain fixable (not flagged as sex mismatch)
  expect_identical(res_strict$coherence[2], "fixable")
  expect_identical(res_strict$coherence[7], "fixable")
})

test_that("indiv_sex_check supports Y-only datasets and omits absent columns", {
  gt <- make_sex_test_gt(sex = c(rep("female", 4), rep("male", 3), NA))

  # X-only (no Y, no MT): Y and MT columns are absent
  x_only <- gt |>
    select_loci_if(loci_chromosome_types(genotypes) %in% c("autosome", "X"))
  res_x <- indiv_sex_check(x_only)
  expect_false("n_y_called" %in% names(res_x))
  expect_false("y_call_rate" %in% names(res_x))
  expect_false("n_mt_het" %in% names(res_x))
  expect_identical(res_x$coherence, c(rep("ok", 7), "unassigned"))

  # Y-only (no X): works with ycount = "auto" and ycount = TRUE
  y_only <- gt |>
    select_loci_if(loci_chromosome_types(genotypes) %in% c("autosome", "Y"))
  res_y_auto <- indiv_sex_check(y_only, ycount = "auto")
  expect_true(all(is.nan(res_y_auto$f)))
  expect_identical(
    as.character(res_y_auto$snp_sex),
    c(rep("female", 4), rep("male", 4))
  )
  expect_identical(res_y_auto$coherence, c(rep("ok", 7), "unassigned"))

  res_y_true <- indiv_sex_check(y_only, ycount = TRUE)
  expect_true("y_count" %in% names(res_y_true))
  expect_identical(res_y_true$snp_sex, res_y_auto$snp_sex)

  # Autosome-only: errors in all modes
  auto_only <- gt |>
    select_loci_if(loci_chromosome_types(genotypes) == "autosome")
  expect_error(indiv_sex_check(auto_only, ycount = "auto"), "no loci on the X")

  # Invalid arguments
  expect_error(indiv_sex_check(gt, ycount = "yes"), "'ycount'")
  expect_error(
    indiv_sex_check(gt, max_female_xf = 0.9, min_male_xf = 0.2),
    "max_female_xf"
  )
  expect_error(
    indiv_sex_check(gt, max_female_y_rate = 0.8, min_male_y_rate = 0.2),
    "max_female_y_rate"
  )
})

test_that("indiv_sex_check detects suspicious X loci with >5% male het", {
  gt_susp <- make_sex_test_gt(
    sex = c(rep("female", 4), rep("male", 4)),
    add_suspicious_x = TRUE
  )
  expect_message(
    res <- indiv_sex_check(gt_susp),
    "2 loci on X have >5% heterozygous genotypes in male individuals"
  )
  susp <- attr(res, "suspicious_x_loci")
  expect_s3_class(susp, "tbl_df")
  expect_identical(susp$name, c("x39", "x40"))
  expect_identical(susp$n_het, c(3L, 3L))
  expect_equal(susp$het_rate, c(0.75, 0.75))

  # quiet = TRUE suppresses message but still attaches attribute
  expect_no_message(res_q <- indiv_sex_check(gt_susp, quiet = TRUE))
  expect_identical(attr(res_q, "suspicious_x_loci"), susp)

  # single sporadic het does NOT trigger suspicious_x_loci
  gt_one <- make_sex_test_gt(
    sex = c(rep("female", 4), rep("male", 4)),
    add_sporadic = TRUE
  )
  expect_no_message(res_one <- indiv_sex_check(gt_one))
  expect_null(attr(res_one, "suspicious_x_loci"))
})

test_that("indiv_sex_check coherence and ZW system mirror XY symmetrically", {
  gt_xy <- make_sex_test_gt(
    sex = c("female", "female", "male", "female", "male", "male", "male", NA),
    add_sporadic = TRUE
  )
  swap <- function(x) {
    c(female = "male", male = "female")[x]
  }
  gt_zw <- gt_set_chromosome_types(gt_xy, types = c(X = "Z", Y = "W"))
  gt_zw$sex <- unname(swap(as.character(gt_xy$sex)))

  res_xy <- indiv_sex_check(gt_xy, ycount = "auto")
  res_zw <- indiv_sex_check(gt_zw, ycount = "auto")
  expect_identical(res_zw$coherence, res_xy$coherence)
  expect_identical(res_zw$f, res_xy$f)
  expect_identical(res_zw$y_call_rate, res_xy$y_call_rate)
  expect_identical(
    as.character(res_zw$snp_sex),
    unname(swap(as.character(res_xy$snp_sex)))
  )
})

test_that("gt_assign_sex assigns missing and partial sex metadata-only", {
  # no sex column at all
  gt <- make_sex_test_gt(sex = NULL)
  orig_bk <- gt_get_file_names(gt)[2]
  expect_message(
    assigned <- gt_assign_sex(gt),
    "Assigned sex to 8 individuals \\(4 female, 4 male\\)"
  )
  expect_s3_class(assigned, "gen_tbl")
  expect_identical(levels(assigned$sex), c("female", "male"))
  expect_identical(
    as.character(assigned$sex),
    c(rep("female", 4), rep("male", 4))
  )
  # metadata-only: backing file unchanged
  expect_identical(gt_get_file_names(assigned)[2], orig_bk)

  # partial NA sex column + Y-only dataset
  gt_partial <- make_sex_test_gt(
    sex = c("female", NA, "female", NA, "male", NA, "male", NA)
  ) |>
    select_loci_if(loci_chromosome_types(genotypes) %in% c("autosome", "Y"))
  res_partial <- gt_assign_sex(gt_partial, quiet = TRUE)
  expect_identical(
    as.character(res_partial$sex),
    c(rep("female", 4), rep("male", 4))
  )

  # ZW system
  gt_zw <- make_sex_test_gt(sex = NULL) |>
    gt_set_chromosome_types(types = c(X = "Z", Y = "W"))
  res_zw <- gt_assign_sex(gt_zw, quiet = TRUE)
  expect_identical(
    as.character(res_zw$sex),
    c(rep("male", 4), rep("female", 4))
  )
})

test_that("gt_assign_sex enforces on_mismatch modes and XXY discordance", {
  # ind3 is mismatch (female recorded male), ind8 is unassigned (NA),
  # ind9 is xxy (recorded male, X says female, Y says male),
  # ind10 is nodata (NA)
  gt <- make_sex_test_gt(
    sex = c(
      "female", "female", "male", "female",
      "male", "male", "male", NA,
      "male", NA
    ),
    add_xxy = TRUE,
    add_nodata = TRUE
  )

  # default "error" stops naming both mismatch and X/Y discordance
  expect_error(
    gt_assign_sex(gt),
    "1 sex mismatch \\(ind3\\) and 1 X/Y discordance \\(xxy\\)"
  )

  # "keep": keeps ind3="male" and xxy="male", assigns ind8="male", nodata=NA
  res_keep <- gt_assign_sex(gt, on_mismatch = "keep", quiet = TRUE)
  expect_identical(as.character(res_keep$sex)[c(3, 8, 9, 10)],
    c("male", "male", "male", NA)
  )

  # "overwrite": ind3->"female", ind8->"male", xxy->NA, nodata->NA
  res_over <- gt_assign_sex(gt, on_mismatch = "overwrite", quiet = TRUE)
  expect_identical(as.character(res_over$sex)[c(3, 8, 9, 10)],
    c("female", "male", NA, NA)
  )

  # "na": ind3->NA, ind8->"male", xxy->NA, nodata->NA
  res_na <- gt_assign_sex(gt, on_mismatch = "na", quiet = TRUE)
  expect_identical(as.character(res_na$sex)[c(3, 8, 9, 10)],
    c(NA, "male", NA, NA)
  )

  # ZW system reports "Z/W discordance" rather than "X/Y discordance"
  gt_zw_disc <- make_sex_test_gt(sex = NULL, add_xxy = TRUE) |>
    gt_set_chromosome_types(types = c(X = "Z", Y = "W"))
  expect_error(
    gt_assign_sex(gt_zw_disc, quiet = TRUE),
    "1 Z/W discordance \\(xxy\\)"
  )
})

test_that("gt_assign_sex preserves grouping and supports fix_incoherent", {
  gt <- make_sex_test_gt(
    sex = c("female", "female", NA, "female", "male", "male", NA, "male"),
    add_sporadic = TRUE
  ) |>
    dplyr::group_by(population)
  orig_bk <- gt_get_file_names(gt)[2]
  orig_md5 <- unname(tools::md5sum(orig_bk))
  orig_geno <- show_genotypes(gt)

  fixed <- gt_assign_sex(
    gt,
    fix_incoherent = TRUE,
    backingfile = tempfile("assign_fix_"),
    quiet = TRUE
  )
  expect_s3_class(fixed, "grouped_gen_tbl")
  expect_identical(dplyr::group_vars(fixed), "population")
  expect_false(identical(gt_get_file_names(fixed)[2], orig_bk))
  # original backing file and genotypes untouched
  expect_identical(unname(tools::md5sum(orig_bk)), orig_md5)
  expect_identical(show_genotypes(gt), orig_geno)
  # incoherent cells are now NA
  chk <- indiv_sex_check(fixed, ycount = "auto")
  expect_true(all(chk$coherence == "ok"))

  # grouped by sex itself stays valid
  gt_by_sex <- make_sex_test_gt(
    sex = c("female", "female", "female", NA, "male", "male", "male", NA)
  ) |>
    dplyr::group_by(sex)
  assigned_by_sex <- gt_assign_sex(gt_by_sex, quiet = TRUE)
  expect_s3_class(assigned_by_sex, "grouped_gen_tbl")
  expect_identical(dplyr::group_vars(assigned_by_sex), "sex")
  expect_identical(nrow(dplyr::group_data(assigned_by_sex)), 2L)

  # suspicious X message is emitted once (not duplicated) with
  # inspect-with-indiv_sex_check wording whether fix_incoherent is FALSE or TRUE
  gt_susp <- make_sex_test_gt(sex = NULL, add_suspicious_x = TRUE)
  msgs_no_fix <- testthat::capture_messages(
    gt_assign_sex(gt_susp, max_incoherent_rate = 0.1)
  )
  susp_hits_no_fix <- grepl(">5% heterozygous genotypes", msgs_no_fix)
  expect_identical(sum(susp_hits_no_fix), 1L)
  expect_true(grepl("inspect with indiv_sex_check\\(\\)",
    msgs_no_fix[susp_hits_no_fix]
  ))
  expect_false(any(grepl("attr\\(res", msgs_no_fix)))

  msgs_fix <- testthat::capture_messages(
    gt_assign_sex(
      gt_susp,
      fix_incoherent = TRUE,
      backingfile = tempfile("assign_susp_fix_"),
      max_incoherent_rate = 0.1
    )
  )
  susp_hits_fix <- grepl(">5% heterozygous genotypes", msgs_fix)
  expect_identical(sum(susp_hits_fix), 1L)
  expect_true(any(grepl("Set 6 incoherent genotypes to NA", msgs_fix)))
})

test_that("gt_fix_sex_genotypes erases exact incoherent cells immutably", {
  # ind4 and ind8 have sex = NA: their X/Y must be untouched, MT still fixed
  gt <- make_sex_test_gt(
    sex = c("female", "female", "female", NA, "male", "male", "male", NA),
    add_sporadic = TRUE
  )
  # add an X het on NA-sex ind8, a Y call on NA-sex ind4, and an MT het on ind8
  raw_f <- .gt_get_fbm(gt)
  loci_tbl <- show_loci(gt)
  x1_col <- loci_tbl$big_index[loci_tbl$name == "x1"]
  y1_col <- loci_tbl$big_index[loci_tbl$name == "y1"]
  mt1_col <- loci_tbl$big_index[loci_tbl$name == "mt1"]
  raw_f[8L, x1_col] <- as.raw(1L)
  raw_f[4L, y1_col] <- as.raw(0L)
  raw_f[8L, mt1_col] <- as.raw(1L)

  orig_bk <- gt_get_file_names(gt)[2]
  orig_md5 <- unname(tools::md5sum(orig_bk))
  orig_geno <- show_genotypes(gt)

  expect_message(
    fixed <- gt_fix_sex_genotypes(gt, backingfile = tempfile("fixed_")),
    "Set 6 incoherent genotypes to NA"
  )
  new_bk <- gt_get_file_names(fixed)[2]
  expect_false(identical(new_bk, orig_bk))
  # original .bk and genotypes 100% unchanged
  expect_identical(unname(tools::md5sum(orig_bk)), orig_md5)
  expect_identical(show_genotypes(gt), orig_geno)

  # build exact expected matrix
  expected <- orig_geno
  expected[5, which(loci_tbl$name == "x1")] <- NA # male X het
  expected[6, which(loci_tbl$name == "y1")] <- NA # male Y het
  expected[1, which(loci_tbl$name == "y1")] <- NA # female Y call
  expected[2, which(loci_tbl$name == "mt1")] <- NA # female MT het
  expected[7, which(loci_tbl$name == "mt2")] <- NA # male MT het
  expected[8, which(loci_tbl$name == "mt1")] <- NA # NA-sex MT het
  # NA-sex ind8 X het and NA-sex ind4 Y call remain untouched!
  expect_identical(show_genotypes(fixed), expected)
  expect_identical(show_genotypes(fixed)[8, which(loci_tbl$name == "x1")], 1)
  expect_identical(show_genotypes(fixed)[4, which(loci_tbl$name == "y1")], 0)
  # autosomes and PAR hets in males remain untouched
  expect_identical(
    show_genotypes(fixed)[5:8, which(loci_tbl$name == "a1")],
    rep(1, 4)
  )
  expect_identical(
    show_genotypes(fixed)[5:8, which(loci_tbl$name == "par1")],
    rep(1, 4)
  )

  # reloading from .gt file matches exactly
  gt_file <- bigstatsr::sub_bk(new_bk, ".gt")
  reloaded <- gt_load(gt_file)
  expect_identical(show_genotypes(reloaded), expected)
})

test_that("gt_fix_sex_genotypes enforces guard, clean path, PAR, ZW, groups", {
  # 1. Safety guard aborts BEFORE writing any backing file
  gt_bad <- make_sex_test_gt(
    sex = c(
      "female", "female", "male", "female",
      "male", "male", "male", "male"
    )
  )
  guard_bk <- tempfile("should_not_exist_")
  expect_error(
    gt_fix_sex_genotypes(gt_bad, backingfile = guard_bk),
    "1 individual exceeds max_incoherent_rate.*ind3.*indiv_sex_check"
  )
  expect_false(file.exists(paste0(guard_bk, ".bk")))

  # 2. Clean dataset with 0 incoherent genotypes
  gt_clean <- make_sex_test_gt(sex = c(rep("female", 4), rep("male", 4)))
  expect_message(
    same_gt <- gt_fix_sex_genotypes(gt_clean),
    "No incoherent sex-chromosome genotypes found"
  )
  expect_identical(gt_get_file_names(same_gt), gt_get_file_names(gt_clean))

  # Clean dataset with explicit backingfile writes new file
  new_clean_bk <- tempfile("clean_copy_")
  copied_gt <- gt_fix_sex_genotypes(
    gt_clean,
    backingfile = new_clean_bk,
    quiet = TRUE
  )
  expect_true(file.exists(paste0(new_clean_bk, ".bk")))
  expect_identical(show_genotypes(copied_gt), show_genotypes(gt_clean))

  # 3. Declared PAR on X is left untouched even when males are heterozygous
  gt_par <- make_sex_test_gt(
    sex = c(rep("female", 4), rep("male", 4)),
    add_suspicious_x = TRUE
  )
  # without PAR declaration, x39 & x40 trigger suspicious X message
  expect_message(
    suppressMessages(gt_fix_sex_genotypes(
      gt_par,
      backingfile = tempfile("unsplit_par_"),
      max_incoherent_rate = 0.1
    )),
    NA
  )
  msgs <- testthat::capture_messages(
    gt_fix_sex_genotypes(
      gt_par,
      backingfile = tempfile("unsplit_par2_"),
      max_incoherent_rate = 0.1
    )
  )
  expect_true(any(grepl("2 loci on X have >5% heterozygous genotypes", msgs)))
  # declaring positions 39000..40000 on X as PAR leaves them untouched
  gt_par_decl <- gt_set_chromosome_types(
    gt_par,
    par = data.frame(chromosome = "X", start = 39000, end = 40000)
  )
  expect_message(
    gt_par_fixed <- gt_fix_sex_genotypes(gt_par_decl),
    "No incoherent sex-chromosome genotypes found"
  )
  expect_identical(
    show_genotypes(gt_par_fixed)[5:7, show_loci(gt_par_decl)$name == "x39"],
    c(1, 1, 1)
  )

  # 4. ZW system: females are heterogametic (Z/W hets erased), males homogametic
  # (W calls erased)
  gt_zw <- make_sex_test_gt(
    sex = c(rep("male", 4), rep("female", 4)),
    add_sporadic = TRUE
  ) |>
    gt_set_chromosome_types(types = c(X = "Z", Y = "W")) |>
    dplyr::group_by(population)
  fixed_zw <- gt_fix_sex_genotypes(
    gt_zw,
    backingfile = tempfile("fixed_zw_"),
    quiet = TRUE
  )
  expect_s3_class(fixed_zw, "grouped_gen_tbl")
  expect_identical(dplyr::group_vars(fixed_zw), "population")
  chk_zw <- indiv_sex_check(fixed_zw, ycount = "auto")
  expect_true(all(chk_zw$coherence == "ok"))

  # 5. Subsetted (filtered) gen_tibble works cleanly without mutating original
  gt_sub <- make_sex_test_gt(
    sex = c(rep("female", 4), rep("male", 4)),
    add_sporadic = TRUE
  ) |>
    dplyr::filter(id %in% c("ind1", "ind5", "ind6"))
  sub_orig <- show_genotypes(gt_sub)
  sub_fixed <- gt_fix_sex_genotypes(
    gt_sub,
    backingfile = tempfile("sub_fixed_"),
    quiet = TRUE
  )
  expect_identical(show_genotypes(gt_sub), sub_orig)
  expect_identical(sum(is.na(show_genotypes(sub_fixed))) - sum(is.na(sub_orig)),
    3L
  )

  # 6. Phased gen_tibble preserves phase on untouched cells and erases both
  # 0|1 and 1|0 hets on male X
  haps <- rbind(
    # female ind1: 0|1 on a1, 1|0 on x1, 0|1 on x2, 1|1 on x3
    c(0L, 1L, 0L, 1L),
    c(1L, 0L, 1L, 1L),
    # male ind2: 1|0 on a1 (untouched), 0|0 on x1, 1|0 on x2 and 0|1 on x3
    c(1L, 0L, 1L, 0L),
    c(0L, 0L, 0L, 1L)
  )
  ph_loci <- data.frame(
    name = c("a1", "x1", "x2", "x3"),
    chromosome = c("1", "X", "X", "X"),
    position = c(100L, 200L, 300L, 400L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  ph_gt <- gen_tibble(
    haps,
    loci = ph_loci,
    indiv_meta = data.frame(id = c("f1", "m1"), sex = c("female", "male")),
    phased = TRUE,
    backingfile = tempfile("phased_sex_"),
    quiet = TRUE
  )
  # both 1|0 and 0|1 hets are counted in indiv_sex_check()
  expect_identical(indiv_sex_check(ph_gt)$n_x_het, c(2L, 2L))
  ph_fixed <- gt_fix_sex_genotypes(
    ph_gt,
    backingfile = tempfile("phased_fixed_"),
    max_incoherent_rate = 0.7,
    quiet = TRUE
  )
  expect_true(is_phased(ph_fixed))
  exp_haps <- haps
  exp_haps[3:4, c(3L, 4L)] <- NA_integer_
  expect_identical(unname(show_haplotypes(ph_fixed)), exp_haps)
  # original phased gen_tibble untouched
  expect_identical(unname(show_haplotypes(ph_gt)), haps)
})

test_that("sex check/assign/fix edge cases and backingfile guard work", {
  # 1. gt_fix_sex_genotypes() refuses backingfile matching source .bk/.rds
  loci <- data.frame(
    name = c("x1", "x2", "y1", "y2"),
    chromosome = c("X", "X", "Y", "Y"),
    position = c(100L, 200L, 100L, 200L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  geno <- rbind(
    c(0L, 2L, NA_integer_, NA_integer_),
    c(2L, 0L, 2L, 0L)
  )
  stem <- tempfile("guard_src_")
  gt <- gen_tibble(
    geno,
    loci = loci,
    indiv_meta = data.frame(id = c("f1", "m1"), sex = c("female", "male")),
    backingfile = stem,
    quiet = TRUE
  )
  expect_error(
    gt_fix_sex_genotypes(gt, backingfile = stem, quiet = TRUE),
    "must differ from the source backing file"
  )
  expect_error(
    gt_fix_sex_genotypes(gt, backingfile = paste0(stem, ".bk"), quiet = TRUE),
    "must differ from the source backing file"
  )

  # 2. Overlapping inclusive Y/W cutoffs are rejected
  expect_error(
    indiv_sex_check(
      gt,
      max_female_y_rate = 0.5,
      min_male_y_rate = 0.5,
      quiet = TRUE
    ),
    "strictly less than"
  )

  # 3. Named logical ycount dispatches identically to unnamed logical
  chk_f <- indiv_sex_check(gt, ycount = FALSE, quiet = TRUE)
  chk_fn <- indiv_sex_check(gt, ycount = c(use_y = FALSE), quiet = TRUE)
  expect_identical(chk_fn, chk_f)
  chk_t <- indiv_sex_check(gt, ycount = TRUE, quiet = TRUE)
  chk_tn <- indiv_sex_check(gt, ycount = c(use_y = TRUE), quiet = TRUE)
  expect_identical(chk_tn, chk_t)

  # 4. Monomorphic X + Y: zero Y calls -> no_data, low sporadic Y calls ->
  # ambiguous (not female), high Y calls -> heterogametic; ycount = TRUE -> NA
  mono_loci <- data.frame(
    name = c("x1", "x2", paste0("y", seq_len(20L))),
    chromosome = c("X", "X", rep("Y", 20L)),
    position = seq_len(22L) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  mono_geno <- rbind(
    c(0L, 0L, rep(NA_integer_, 20L)),
    c(0L, 0L, 0L, rep(NA_integer_, 19L)),
    c(0L, 0L, rep(2L, 20L))
  )
  mono_gt <- gen_tibble(
    mono_geno,
    loci = mono_loci,
    indiv_meta = data.frame(id = c("i1", "i2", "i3")),
    backingfile = tempfile("mono_x_"),
    quiet = TRUE
  )
  chk_mono <- indiv_sex_check(mono_gt, ycount = "auto", quiet = TRUE)
  expect_identical(chk_mono$coherence, c("no_data", "ambiguous", "unassigned"))
  expect_true(is.na(chk_mono$snp_sex[1]))
  expect_true(is.na(chk_mono$snp_sex[2]))
  expect_identical(as.character(chk_mono$snp_sex[3]), "male")
  chk_mono_t <- indiv_sex_check(
    mono_gt,
    ycount = TRUE,
    min_male_ycount = 10L,
    quiet = TRUE
  )
  expect_true(all(is.na(chk_mono_t$snp_sex)))

  # 5. gt_assign_sex() preserves .drop = FALSE when grouped by sex
  gt_male_only <- gen_tibble(
    rbind(
      c(0L, 2L, 2L, 0L),
      c(2L, 0L, 2L, 2L)
    ),
    loci = loci,
    indiv_meta = data.frame(
      id = c("m1", "m2"),
      sex = factor(c(NA, NA), levels = c("female", "male"))
    ),
    backingfile = tempfile("drop_false_"),
    quiet = TRUE
  )
  gt_grp <- dplyr::group_by(gt_male_only, sex, .drop = FALSE)
  gt_assigned <- gt_assign_sex(gt_grp, quiet = TRUE)
  expect_false(dplyr::group_by_drop_default(gt_assigned))
  expect_identical(
    as.character(dplyr::group_data(gt_assigned)$sex),
    c("female", "male")
  )

  # 6. Ploidy guards: polyploids rejected everywhere; pseudohaploids rejected
  # in indiv_sex_check()/gt_assign_sex() but accepted in gt_fix_sex_genotypes()
  gt_poly <- gen_tibble(
    rbind(
      c(0L, 2L, NA_integer_, NA_integer_),
      c(4L, 0L, 4L, 0L)
    ),
    loci = loci,
    indiv_meta = data.frame(id = c("f1", "m1"), sex = c("female", "male")),
    ploidy = 4L,
    backingfile = tempfile("poly_sex_"),
    quiet = TRUE
  )
  expect_error(
    indiv_sex_check(gt_poly),
    "only works on diploid or pseudohaploid data"
  )
  expect_error(
    gt_assign_sex(gt_poly),
    "only works on diploid or pseudohaploid data"
  )
  expect_error(
    gt_fix_sex_genotypes(gt_poly),
    "only works on diploid or pseudohaploid data"
  )

  pseudo_loci <- rbind(
    data.frame(
      name = "a1", chromosome = "1", position = 100L,
      genetic_dist = 0, allele_ref = "A", allele_alt = "G"
    ),
    loci
  )
  gt_pseudo <- suppressMessages(
    gen_tibble(
      rbind(
        c(0L, 0L, 2L, 0L, NA_integer_),
        c(2L, 2L, 0L, 2L, 0L)
      ),
      loci = pseudo_loci,
      indiv_meta = data.frame(id = c("f1", "m1"), sex = c("female", "male")),
      backingfile = tempfile("pseudo_sex_"),
      quiet = TRUE
    ) |>
      gt_pseudohaploid(test_n_loci = 1L)
  )
  # indiv_sex_check() now supports pseudohaploids via Y/W call-rate ratio
  chk_ps <- indiv_sex_check(gt_pseudo, quiet = TRUE)
  expect_true(all(is.nan(chk_ps$f)))
  expect_true("y_auto_ratio" %in% names(chk_ps))
  pseudo_fixed <- gt_fix_sex_genotypes(
    gt_pseudo,
    backingfile = tempfile("pseudo_fixed_"),
    max_incoherent_rate = 0.6,
    quiet = TRUE
  )
  expect_true(is.na(show_genotypes(pseudo_fixed)[1, 4]))
  expect_identical(show_genotypes(pseudo_fixed)[2, 4], 2)
})

test_that("gt_fix_sex_genotypes handles imputed data via reimpute_method", {
  gt <- make_sex_test_gt(
    sex = c(rep("female", 4), rep("male", 4)),
    add_sporadic = TRUE
  )
  # introduce one missing autosomal call (to verify autosomal imputation is
  # kept) and force one pre-existing imputed het byte (5) on male X
  loci_tbl <- show_loci(gt)
  a2_col <- loci_tbl$big_index[loci_tbl$name == "a2"]
  x2_col <- loci_tbl$big_index[loci_tbl$name == "x2"]
  fbm <- .gt_get_fbm(gt)
  fbm[1L, a2_col] <- as.raw(3L)

  gt_imp <- gt_impute_simple(gt, method = "mode", n_cores = 1L)
  fbm_imp <- .gt_get_fbm(gt_imp)
  fbm_imp[5L, x2_col] <- as.raw(5L)
  gt_set_imputed(gt_imp, TRUE)
  auto_imp_val <- show_genotypes(gt_imp)[1L, which(loci_tbl$name == "a2")]
  expect_false(is.na(auto_imp_val))
  expect_identical(show_genotypes(gt_imp)[5L, which(loci_tbl$name == "x2")], 1)

  orig_bk <- gt_get_file_names(gt_imp)[2]
  orig_md5 <- unname(tools::md5sum(orig_bk))

  # 1. Default reimpute_method = "mode": preserves autosomal imputations,
  # re-imputes erased male X/Y and MT hets to homozygotes (0 or 2, never 1),
  # leaves female Y as NA, and keeps gt_uses_imputed() = TRUE
  fixed_mode <- gt_fix_sex_genotypes(
    gt_imp,
    backingfile = tempfile("imp_mode_"),
    reimpute_method = "mode",
    quiet = TRUE
  )
  expect_identical(unname(tools::md5sum(orig_bk)), orig_md5)
  expect_true(gt_has_imputed(fixed_mode))
  expect_true(gt_uses_imputed(fixed_mode))
  g_mode <- show_genotypes(fixed_mode)
  # autosomal imputation untouched
  expect_identical(g_mode[1L, which(loci_tbl$name == "a2")], auto_imp_val)
  # erased and pre-existing imputed haploid hets re-imputed to 0 or 2 (never 1)
  expect_true(g_mode[5L, which(loci_tbl$name == "x1")] %in% c(0, 2))
  expect_true(g_mode[5L, which(loci_tbl$name == "x2")] %in% c(0, 2))
  expect_true(g_mode[6L, which(loci_tbl$name == "y1")] %in% c(0, 2))
  expect_true(g_mode[2L, which(loci_tbl$name == "mt1")] %in% c(0, 2))
  expect_true(g_mode[7L, which(loci_tbl$name == "mt2")] %in% c(0, 2))
  # female Y stays NA (both previously observed and previously imputed cells)
  y_cols <- which(loci_tbl$chromosome == "Y")
  expect_true(all(is.na(g_mode[1:4, y_cols])))
  # switching back to observed calls shows the erased cells are NA
  gt_set_imputed(fixed_mode, FALSE)
  g_obs <- show_genotypes(fixed_mode)
  expect_true(is.na(g_obs[5L, which(loci_tbl$name == "x1")]))
  expect_true(is.na(g_obs[6L, which(loci_tbl$name == "y1")]))
  expect_true(is.na(g_obs[1L, which(loci_tbl$name == "y1")]))
  expect_true(is.na(g_obs[2L, which(loci_tbl$name == "mt1")]))
  # reloading from .gt preserves imputed state and genotypes
  reloaded <- gt_load(
    bigstatsr::sub_bk(gt_get_file_names(fixed_mode)[2], ".gt")
  )
  expect_true(gt_has_imputed(reloaded))
  expect_true(gt_uses_imputed(reloaded))
  expect_identical(show_genotypes(reloaded), g_mode)

  # 2. reimpute_method = "mean0" and "random" also produce valid homozygotes
  fixed_mean0 <- gt_fix_sex_genotypes(
    gt_imp,
    backingfile = tempfile("imp_mean0_"),
    reimpute_method = "mean0",
    quiet = TRUE
  )
  g_mean0 <- show_genotypes(fixed_mean0)
  expect_true(g_mean0[5L, which(loci_tbl$name == "x1")] %in% c(0, 2))
  expect_true(all(is.na(g_mean0[1:4, y_cols])))

  set.seed(123)
  # also verify n_fill >= 2 at the same locus under reimpute_method = "random"
  gt_imp_multi <- make_sex_test_gt(
    sex = c(rep("female", 4), rep("male", 4)),
    add_sporadic = TRUE
  )
  multi_loci <- show_loci(gt_imp_multi)
  x1_multi_col <- multi_loci$big_index[multi_loci$name == "x1"]
  fbm_multi <- .gt_get_fbm(gt_imp_multi)
  fbm_multi[6L, x1_multi_col] <- as.raw(1L)
  gt_imp_multi <- gt_impute_simple(gt_imp_multi, method = "mode", n_cores = 1L)
  gt_set_imputed(gt_imp_multi, TRUE)
  fixed_rand <- gt_fix_sex_genotypes(
    gt_imp_multi,
    backingfile = tempfile("imp_rand_"),
    reimpute_method = "random",
    quiet = TRUE
  )
  g_rand <- show_genotypes(fixed_rand)
  x1_multi_idx <- which(multi_loci$name == "x1")
  expect_true(all(g_rand[c(5L, 6L), x1_multi_idx] %in% c(0, 2)))
  expect_true(g_rand[6L, which(multi_loci$name == "y1")] %in% c(0, 2))
  expect_true(all(is.na(g_rand[1:4, y_cols])))

  # 3. reimpute_method = "none" clears imputation metadata, updates fbm_md5sum,
  # and leaves NA
  expect_message(
    fixed_none <- gt_fix_sex_genotypes(
      gt_imp,
      backingfile = tempfile("imp_none_"),
      reimpute_method = "none"
    ),
    "cleared imputation metadata"
  )
  expect_false(gt_has_imputed(fixed_none))
  expect_identical(
    unname(attr(fixed_none$genotypes, "fbm_md5sum")),
    unname(tools::md5sum(gt_get_file_names(fixed_none)[1]))
  )
  g_none <- show_genotypes(fixed_none)
  expect_true(is.na(g_none[5L, which(loci_tbl$name == "x1")]))
  expect_true(is.na(g_none[1L, which(loci_tbl$name == "a2")]))
  reloaded_none <- gt_load(
    bigstatsr::sub_bk(gt_get_file_names(fixed_none)[2], ".gt")
  )
  expect_false(gt_has_imputed(reloaded_none))
  expect_identical(
    unname(attr(reloaded_none$genotypes, "fbm_md5sum")),
    unname(tools::md5sum(gt_get_file_names(fixed_none)[1]))
  )

  # 3b. Imputed dataset with 0 observed incoherent calls but pre-existing
  # incoherent imputed bytes (e.g. imputed before declaring chromosome types
  # or assigning sex) cleans them and reports a concise summary
  gt_clean_imp <- make_sex_test_gt(sex = c(rep("female", 4), rep("male", 4))) |>
    gt_impute_simple(method = "mode", n_cores = 1L)
  fbm_ci <- .gt_get_fbm(gt_clean_imp)
  fbm_ci[1L, y_cols[1L]] <- as.raw(4L) # spurious imputed female Y call
  expect_message(
    gt_clean_fixed <- gt_fix_sex_genotypes(
      gt_clean_imp,
      backingfile = tempfile("imp_clean_"),
      reimpute_method = "mode"
    ),
    "Cleaned .* incoherent imputed genotype.*re-imputed haploid cells"
  )
  gt_set_imputed(gt_clean_fixed, TRUE)
  expect_true(all(is.na(show_genotypes(gt_clean_fixed)[1:4, y_cols])))

  # 3c. All-NA locus fallback in haploid re-imputation stays NA
  gt_na_mt <- make_sex_test_gt(sex = c(rep("female", 4), rep("male", 4)))
  mt1_idx <- show_loci(gt_na_mt)$big_index[show_loci(gt_na_mt)$name == "mt1"]
  fbm_na_mt <- .gt_get_fbm(gt_na_mt)
  fbm_na_mt[seq_len(8L), mt1_idx] <- as.raw(3L)
  fbm_na_mt[1L, mt1_idx] <- as.raw(1L)
  gt_na_mt <- gt_impute_simple(gt_na_mt, method = "mode", n_cores = 1L)
  gt_set_imputed(gt_na_mt, TRUE)
  gt_na_mt_fixed <- gt_fix_sex_genotypes(
    gt_na_mt,
    backingfile = tempfile("imp_all_na_"),
    reimpute_method = "mode",
    quiet = TRUE
  )
  expect_true(is.na(show_genotypes(gt_na_mt_fixed)[1L, mt1_idx]))

  # 4. indiv_sex_check() and gt_assign_sex() always read observed genotypes
  # even when gt_uses_imputed() is TRUE (without altering active imputation),
  # and gt_assign_sex() forwards reimpute_method when fix_incoherent = TRUE
  chk_imp_active <- indiv_sex_check(gt_imp, ycount = "auto", quiet = TRUE)
  expect_true(gt_uses_imputed(gt_imp))
  expect_identical(
    as.character(chk_imp_active$snp_sex),
    c(rep("female", 4), rep("male", 4))
  )
  expect_identical(chk_imp_active$n_y_called[1:4], c(1L, 0L, 0L, 0L))

  gt_imp_unassigned <- gt_imp
  gt_imp_unassigned$sex[c(3L, 8L)] <- NA
  expect_true(gt_uses_imputed(gt_imp_unassigned))
  assigned_imp <- gt_assign_sex(
    gt_imp_unassigned,
    fix_incoherent = TRUE,
    backingfile = tempfile("assign_imp_"),
    reimpute_method = "none",
    quiet = TRUE
  )
  expect_false(gt_has_imputed(assigned_imp))
  expect_identical(
    as.character(assigned_imp$sex),
    c(rep("female", 4), rep("male", 4))
  )
  expect_true(gt_uses_imputed(gt_imp_unassigned))
})

test_that("indiv_sex_check and gt_assign_sex support pseudohaploid datasets", {
  # Build a pseudohaploid aDNA dataset with autosomes (40), X (20), Y (20)
  # and MT (5):
  # ind1: high-coverage female (auto ~0.95, Y = 0)
  # ind2: moderate-coverage female (auto 0.55, Y = 0; a male would have at
  #       least 20 * 0.55 * 0.3 = 3.3 >= 3 Y calls on average)
  # ind3: high-coverage male (auto ~0.95, Y ~0.85, ratio ~0.89)
  # ind4: low-coverage male (auto ~0.20, Y ~0.10 -> raw y_call_rate 0.10 < 0.5,
  #       but y_auto_ratio = 0.50 >= 0.30 -> male!)
  # ind5: female with 1 sporadic Y call (auto 1.0, Y = 1/20 = 0.05 -> fixable)
  # ind6: ultra-low-coverage sample (auto 1/40 = 0.025 -> 20*0.025*0.3 < 3,
  #       Y = 0 -> ambiguous, not falsely called female)
  # ind7: all-NA sample -> no_data
  n_auto <- 40L
  n_x <- 20L
  n_y <- 20L
  n_mt <- 5L
  n_loci <- n_auto + n_x + n_y + n_mt
  loci <- tibble::tibble(
    name = c(
      paste0("a", seq_len(n_auto)),
      paste0("x", seq_len(n_x)),
      paste0("y", seq_len(n_y)),
      paste0("mt", seq_len(n_mt))
    ),
    chromosome = c(
      rep("1", n_auto), rep("X", n_x), rep("Y", n_y), rep("MT", n_mt)
    ),
    position = c(
      seq_len(n_auto) * 100L, seq_len(n_x) * 100L,
      seq_len(n_y) * 100L, seq_len(n_mt) * 100L
    ),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  set.seed(303)
  mat <- matrix(NA_integer_, nrow = 7L, ncol = n_loci)
  auto_i <- seq_len(n_auto)
  x_i <- n_auto + seq_len(n_x)
  y_i <- n_auto + n_x + seq_len(n_y)
  mt_i <- n_auto + n_x + n_y + seq_len(n_mt)
  # ind1: high-cov female
  mat[1L, c(auto_i[1:38], x_i, mt_i)] <- sample(c(0L, 2L), 63L, replace = TRUE)
  # ind2: moderate-cov female (22/40 = 0.55 auto, 0 Y)
  mat[2L, auto_i[1:22]] <- sample(c(0L, 2L), 22L, replace = TRUE)
  mat[2L, x_i[1:4]] <- sample(c(0L, 2L), 4L, replace = TRUE)
  # ind3: high-cov male (38/40 auto, 17/20 Y)
  mat[3L, c(auto_i[1:38], x_i, y_i[1:17], mt_i)] <-
    sample(c(0L, 2L), 80L, replace = TRUE)
  # ind4: low-cov male (8/40 = 0.20 auto, 2/20 = 0.10 Y -> ratio 0.50)
  mat[4L, c(auto_i[1:8], x_i[1:2], y_i[1:2])] <-
    sample(c(0L, 2L), 12L, replace = TRUE)
  # ind5: female with 1 sporadic Y call (auto 40/40, Y 1/20 = 0.05)
  mat[5L, c(auto_i, x_i, mt_i)] <- sample(c(0L, 2L), 65L, replace = TRUE)
  mat[5L, y_i[1L]] <- 2L
  # ind6: ultra-low-cov (1/40 auto -> expected Y < 1, 0 Y)
  mat[6L, auto_i[1L]] <- 0L
  # ind7: all NA

  gt_ph <- suppressMessages(gen_tibble(
    mat,
    loci = loci,
    indiv_meta = tibble::tibble(
      id = paste0("ph", 1:7),
      sex = c("female", NA, "male", NA, "female", NA, NA)
    ),
    backingfile = tempfile("pseudo_sex_")
  ))
  gt_ph <- gt_pseudohaploid(gt_ph)
  expect_true(is_pseudohaploid(gt_ph))

  chk <- indiv_sex_check(gt_ph, quiet = TRUE)
  expect_true(all(c("auto_call_rate", "y_auto_ratio") %in% names(chk)))
  expect_true(all(is.nan(chk$f)))
  expect_identical(
    as.character(chk$snp_sex),
    c("female", "female", "male", "male", "female", NA, NA)
  )
  expect_identical(
    chk$coherence,
    c("ok", "unassigned", "ok", "unassigned", "fixable", "ambiguous", "no_data")
  )
  expect_equal(chk$auto_call_rate[4L], 0.2)
  expect_equal(chk$y_auto_ratio[4L], 0.5)

  # gt_assign_sex with fix_incoherent = TRUE assigns ind2, ind4 and erases
  # sporadic female Y call in ind5
  gt_assigned <- gt_assign_sex(
    gt_ph,
    fix_incoherent = TRUE,
    backingfile = tempfile("pseudo_fixed_"),
    quiet = TRUE
  )
  expect_identical(
    as.character(gt_assigned$sex),
    c("female", "female", "male", "male", "female", NA, NA)
  )
  expect_true(is.na(show_genotypes(gt_assigned)[5L, y_i[1L]]))

  # Y-only pseudohaploid dataset (no autosomes) falls back to y_call_rate
  # (drop all-NA ind7 so all individuals are strictly pseudohaploid)
  gt_y_only <- gt_ph %>%
    dplyr::slice(1:6) %>%
    select_loci_if(loci_chromosome_types(genotypes) == "Y")
  chk_y <- indiv_sex_check(gt_y_only, quiet = TRUE)
  expect_false("auto_call_rate" %in% names(chk_y))
  expect_identical(
    as.character(chk_y$snp_sex[c(1L, 3L)]),
    c("female", "male")
  )
  # With all-NA ind7 retained (ploidy 2), ycount = "auto" handles Y-only too
  gt_y_all <- gt_ph %>%
    select_loci_if(loci_chromosome_types(genotypes) == "Y")
  chk_y_all <- indiv_sex_check(gt_y_all, ycount = "auto", quiet = TRUE)
  expect_identical(
    as.character(chk_y_all$snp_sex[c(1L, 3L)]),
    c("female", "male")
  )

  # X-only pure-pseudohaploid dataset (no Y) errors cleanly
  gt_x_only <- gt_ph %>%
    dplyr::slice(1:6) %>%
    select_loci_if(loci_chromosome_types(genotypes) == "X")
  expect_error(
    indiv_sex_check(gt_x_only),
    "requires loci on the Y \\(or W\\) chromosome"
  )

  # ZW pseudohaploid symmetry
  loci_zw <- loci
  loci_zw$chromosome[loci_zw$chromosome == "X"] <- "Z"
  loci_zw$chromosome[loci_zw$chromosome == "Y"] <- "W"
  gt_zw_ph <- suppressMessages(gen_tibble(
    mat,
    loci = loci_zw,
    indiv_meta = tibble::tibble(id = paste0("zw", 1:7)),
    backingfile = tempfile("pseudo_zw_")
  ))
  gt_zw_ph <- gt_pseudohaploid(gt_zw_ph)
  chk_zw <- indiv_sex_check(gt_zw_ph, quiet = TRUE)
  expect_identical(
    as.character(chk_zw$snp_sex),
    c("male", "male", "female", "female", "male", NA, NA)
  )
})

test_that("indiv_sex_check and gt_assign_sex handle mixed diploid + pseudo", {
  # 4 diploids (2F, 2M) + 2 pseudohaploids (1F, 1 low-cov M)
  n_auto <- 40L
  n_x <- 20L
  n_y <- 20L
  n_loci <- n_auto + n_x + n_y
  loci <- tibble::tibble(
    name = c(
      paste0("a", seq_len(n_auto)),
      paste0("x", seq_len(n_x)),
      paste0("y", seq_len(n_y))
    ),
    chromosome = c(rep("1", n_auto), rep("X", n_x), rep("Y", n_y)),
    position = c(
      seq_len(n_auto) * 100L, seq_len(n_x) * 100L, seq_len(n_y) * 100L
    ),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  set.seed(404)
  mat <- matrix(NA_integer_, nrow = 6L, ncol = n_loci)
  auto_i <- seq_len(n_auto)
  x_i <- n_auto + seq_len(n_x)
  y_i <- n_auto + n_x + seq_len(n_y)
  # Diploid females (rows 1-2): het on autosomes & X, 0 on Y
  mat[1:2, c(auto_i, x_i)] <- sample(
    c(0L, 1L, 2L), 2L * (n_auto + n_x),
    replace = TRUE, prob = c(0.25, 0.5, 0.25)
  )
  # Diploid males (rows 3-4): het on autosomes, 0/2 on X and Y
  mat[3:4, auto_i] <- sample(
    c(0L, 1L, 2L), 2L * n_auto,
    replace = TRUE, prob = c(0.25, 0.5, 0.25)
  )
  mat[3:4, c(x_i, y_i)] <- sample(c(0L, 2L), 2L * (n_x + n_y), replace = TRUE)
  # Pseudohaploid female (row 5): 0/2 on autosomes & X, 0 on Y
  mat[5L, c(auto_i[1:20], x_i[1:10])] <- sample(c(0L, 2L), 30L, replace = TRUE)
  # Low-cov pseudohaploid male (row 6): 10/40 auto, 3/20 Y -> ratio 0.60
  mat[6L, c(auto_i[1:10], x_i[1:4], y_i[1:3])] <-
    sample(c(0L, 2L), 17L, replace = TRUE)

  gt_mix <- suppressMessages(gen_tibble(
    mat,
    loci = loci,
    indiv_meta = tibble::tibble(id = paste0("m", 1:6)),
    backingfile = tempfile("mixed_sex_")
  ))
  gt_mix <- gt_pseudohaploid(gt_mix)
  expect_equal(indiv_ploidy(gt_mix), c(2, 2, 2, 2, 1, 1))

  chk <- indiv_sex_check(gt_mix, ycount = "auto", quiet = TRUE)
  expect_true(all(!is.nan(chk$f[1:4])))
  expect_true(all(is.nan(chk$f[5:6])))
  expect_identical(
    as.character(chk$snp_sex),
    c("female", "female", "male", "male", "female", "male")
  )
  expect_true(all(chk$coherence == "unassigned"))

  gt_mix_assigned <- gt_assign_sex(gt_mix, quiet = TRUE)
  expect_identical(
    as.character(gt_mix_assigned$sex),
    c("female", "female", "male", "male", "female", "male")
  )

  # Mixed X-only: diploids sexed, pseudohaploids NA with message
  gt_mix_x <- gt_mix %>%
    select_loci_if(loci_chromosome_types(genotypes) == "X")
  expect_message(
    chk_mix_x <- indiv_sex_check(gt_mix_x),
    "Pseudohaploid individuals cannot be sexed without Y"
  )
  expect_identical(
    as.character(chk_mix_x$snp_sex),
    c("female", "female", "male", "male", NA, NA)
  )

  # Purely diploid dataset does NOT add auto_call_rate / y_auto_ratio
  gt_dip <- gt_mix %>% dplyr::slice(1:4)
  chk_dip <- indiv_sex_check(gt_dip, ycount = "auto", quiet = TRUE)
  expect_false("auto_call_rate" %in% names(chk_dip))
  expect_false("y_auto_ratio" %in% names(chk_dip))
})

test_that("low-coverage pseudohaploid males are never called homogametic", {
  # 40 individuals with 20 Y loci and a coverage at which a male has about 2 Y
  # calls: some males have none by chance, and should be NA, not female
  set.seed(1)
  n <- 40L
  male <- rep(c(TRUE, FALSE), n / 2)
  call_rate <- cbind(
    matrix(0.2, n, 400), matrix(ifelse(male, 0.1, 0.2), n, 100),
    matrix(ifelse(male, 0.1, 0), n, 20)
  )
  mat <- matrix(2L * stats::rbinom(length(call_rate), 1, 0.5), n)
  mat[matrix(stats::runif(length(call_rate)), n) >= call_rate] <- NA
  chromosome <- rep(c("1", "X", "Y"), c(400, 100, 20))
  gt <- suppressMessages(gen_tibble(
    mat,
    loci = tibble::tibble(
      name = paste0("l", seq_along(chromosome)), chromosome = chromosome,
      position = seq_along(chromosome) * 100L, genetic_dist = 0,
      allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = tibble::tibble(id = paste0("i", seq_len(n))),
    backingfile = tempfile("low_cov_"), quiet = TRUE
  ))
  gt <- suppressMessages(gt_pseudohaploid(gt))
  # some males have no Y call
  expect_true(any(rowSums(!is.na(mat[male, 501:520])) == 0))
  # with autosomes, and with X as the reference
  gt_xy <- gt %>%
    select_loci_if(loci_chromosome_types(genotypes) != "autosome")
  for (x in list(gt, gt_xy)) {
    chk <- indiv_sex_check(x, ycount = "auto", quiet = TRUE)
    expect_false(any(chk$snp_sex[male] %in% "female"))
    expect_true(any(chk$snp_sex[male] %in% "male"))
  }
})
