# Regression tests for C++ safety, overflows, BLAS/numerical guards, tidyverse,
# sf, rbind, I/O, QC, PBS, ROH/LD, and PCA/DAPC/Q-matrix fixes.

make_core_gt <- function(n = 6L, m = 12L, seed = 1L, td = NULL) {
  if (is.null(td)) {
    td <- tempfile("cr_core_")
    dir.create(td, recursive = TRUE)
  }
  set.seed(seed)
  geno <- matrix(
    sample(c(0L, 1L, 2L), n * m, replace = TRUE),
    nrow = n,
    ncol = m
  )
  loci <- data.frame(
    name = paste0("rs", seq_len(m)),
    chromosome = rep(c("1", "2"), each = m %/% 2L, length.out = m),
    position = seq_len(m) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(
    id = paste0("ind", seq_len(n)),
    population = rep(c("p1", "p2"), length.out = n)
  )
  gen_tibble(
    geno,
    loci = loci,
    indiv_meta = indiv,
    backingfile = tempfile("bk_", tmpdir = td),
    quiet = TRUE
  )
}

test_that("0-row grouped gen_tibble does not overflow block_size", {
  td <- tempfile("b32_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt0 <- make_core_gt(6L, 8L, 1L, td)[0L, ] %>% dplyr::group_by(population)
  expect_no_warning(af0 <- loci_alt_freq(gt0))
  expect_no_warning(ms0 <- loci_missingness(gt0))
  expect_no_warning(pi0 <- loci_pi(gt0))
  expect_no_warning(hw0 <- loci_hwe(gt0))
  expect_equal(nrow(af0), 0L)
  expect_equal(nrow(ms0), 0L)
  expect_equal(nrow(pi0), 0L)
  expect_equal(nrow(hw0), 0L)
})

test_that("defensive C++/OpenMP guards and pairwise_grm class/auto skip", {
  td <- tempfile("b33_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_core_gt(6L, 8L, 2L, td)
  fbm <- tidypopgen:::.gt_get_fbm(gt)

  # Negative ngroups rejected cleanly (no signed->unsigned wraparound)
  expect_error(
    tidypopgen:::grouped_alt_freq_cpp(
      BM = fbm, rowInd = seq_len(6L), colInd = seq_len(8L),
      groupIds = rep(0L, 6L), ngroups = -1L,
      ploidy = rep(2L, 6L), is_pseudohaploid = FALSE,
      ncores = 1L, as_counts = FALSE, block_size = 100
    ),
    "ngroups must be non-negative"
  )

  # Inf weight in ibs_dist_weighted_cpp rejected before uint32_t cast UB
  expect_error(
    tidypopgen:::ibs_dist_weighted_cpp(
      BM = fbm, rowInd = seq_len(6L), colInd = seq_len(8L),
      wts = c(Inf, rep(1, 7L)), w_total = 8, ncores = 1L
    ),
    "wts should be non-negative integers"
  )

  # pairwise_grm with precomputed allele_sharing_mat does not duplicate
  # "pairwise_matrix" class and works on non-autosomal-only tibble
  asm <- pairwise_allele_sharing(gt, as_matrix = TRUE)
  gt_y <- gt
  l_y <- show_loci(gt_y)
  l_y$chromosome <- rep("Y", nrow(l_y))
  show_loci(gt_y) <- l_y
  grm <- pairwise_grm(gt_y, allele_sharing_mat = asm)
  expect_equal(sum(class(grm) == "pairwise_matrix"), 1L)
})

test_that("window_definitions_cpp handles >INT_MAX & validates args", {
  loci_big <- data.frame(
    chromosome = c("1", "1", "1"),
    position = c(2147400000, 2147450000, 2147480000)
  )
  res <- windows_stats_generic(
    c(1, 2, 3),
    loci_table = loci_big,
    size_unit = "bp",
    window_size = 3e9,
    step_size = 3e9,
    min_loci = 1L,
    operator = "mean"
  )
  expect_equal(nrow(res), 1L)
  expect_equal(res$stat[1L], 2)

  loci_small <- data.frame(chromosome = c("1", "1"), position = c(10L, 20L))
  expect_error(
    windows_stats_generic(
      c(1, 2), loci_small, size_unit = "bp",
      window_size = NA, step_size = 10L
    ),
    "window_size must be positive"
  )
  expect_error(
    windows_stats_generic(
      c(1, 2), loci_small, size_unit = "bp",
      window_size = Inf, step_size = 10L
    ),
    "window_size must be positive"
  )
  expect_error(
    windows_stats_generic(
      c(1, 2), loci_small, size_unit = "bp",
      window_size = 2.5, step_size = 1L
    ),
    "window_size must be positive"
  )
})

test_that("Tajima's D handles n=2/3 (NA), 1 tetraploid, and 0 loci", {
  td <- tempfile("b35_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # 1. n = 3 copies (with missingness across 2 diploid indivs -> mean n = 3)
  #    Must return NA, NOT NaN or +/-Inf!
  geno3 <- matrix(
    c(
      0, 1, 2,
      1, 2, NA
    ),
    nrow = 2L,
    ncol = 3L,
    byrow = TRUE
  )
  loci3 <- data.frame(
    name = c("s1", "s2", "s3"),
    chromosome = rep("1", 3L),
    position = c(10L, 20L, 30L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv3 <- data.frame(id = c("i1", "i2"), population = c("p1", "p1"))
  gt3 <- gen_tibble(
    geno3, loci = loci3, indiv_meta = indiv3,
    backingfile = file.path(td, "gt3"), quiet = TRUE
  )
  td_single <- pop_tajimas_d(gt3)
  expect_true(is.na(td_single) && !is.nan(td_single))
  td_win <- windows_pop_tajimas_d(
    gt3, size_unit = "snp", window_size = 3L, step_size = 3L, min_loci = 1L
  )
  expect_true(is.na(td_win$stat[1L]) && !is.nan(td_win$stat[1L]))

  # 2. Single tetraploid individual (n = 4 alleles -> finite Tajima's D!)
  gt4 <- gen_tibble(
    matrix(c(1L, 2L, 3L), nrow = 1L, ncol = 3L),
    loci = loci3,
    indiv_meta = data.frame(id = "t1", population = "p1"),
    ploidy = 4L,
    backingfile = file.path(td, "gt4"),
    quiet = TRUE
  )
  td4_ungrouped <- pop_tajimas_d(gt4)
  td4_grouped <- pop_tajimas_d(gt4 %>% dplyr::group_by(population))
  expect_true(is.finite(td4_ungrouped))
  expect_equal(td4_ungrouped, unname(td4_grouped[[1L]]), tolerance = 1e-12)

  # 3. 0-loci windows_pop_tajimas_d does not crash
  gt0l <- gt3 %>% select_loci(integer(0))
  w0 <- windows_pop_tajimas_d(
    gt0l, size_unit = "snp", window_size = 2L, step_size = 2L
  )
  expect_equal(nrow(w0), 0L)
})

test_that("jackknife_block_ids rejects NA positions for size_unit='bp'", {
  td <- tempfile("b36_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_core_gt(6L, 8L, 3L, td) %>% dplyr::group_by(population)
  l <- show_loci(gt)
  l$position[2L] <- NA_integer_
  show_loci(gt) <- l
  expect_error(
    jackknife_pairwise_pop_fst(gt, block_size = 200L, size_unit = "bp"),
    "position|NA",
    ignore.case = TRUE
  )
})

test_that("0-row inputs avoid BLAS crash in GRM and predict.gt_pca", {
  td <- tempfile("b37_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_core_gt(10L, 16L, 4L, td)
  gt_imp <- gt_impute_simple(gt)
  pca <- gt_pca(gt_imp, k = 3L, method = "random")

  # 0-row pairwise_grm (grm_plink_cpp BLAS dsyrk LDA = 0 guard)
  gt0 <- gt_imp[0L, ]
  grm0 <- pairwise_grm(gt0)
  expect_equal(dim(grm0), c(0L, 0L))

  # 0-row predict.gt_pca across all projection methods
  for (meth in c("simple", "least_squares", "OADP")) {
    pr <- predict(pca, new_data = gt0, project_method = meth, as_matrix = TRUE)
    expect_equal(nrow(pr), 0L)
    expect_equal(ncol(pr), 3L)
  }
})

test_that("pcadapt_tscores_cpp guards deno <= 0 and high missingness", {
  td <- tempfile("b38_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Locus 1 has 4 observed values perfectly collinear with u1 and 6 missing
  # entries with large u1 values. Before, uutot - uum cancellation turns
  # deno <= 0 into a spurious finite/NaN t-score (~362); lib_new sums observed
  # rows directly and guards deno <= 0 -> NA_real_ (not NaN).
  geno <- matrix(
    c(0L, 1L, 2L, 1L, rep(NA_integer_, 6L), rep(c(0L, 1L, 2L, 1L, 0L), 2L)),
    nrow = 10L,
    ncol = 2L
  )
  loci <- data.frame(
    name = c("s1", "s2"),
    chromosome = c("1", "1"),
    position = c(100L, 200L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  indiv <- data.frame(id = paste0("i", 1:10))
  gt <- gen_tibble(
    geno, loci = loci, indiv_meta = indiv,
    backingfile = file.path(td, "b38"), quiet = TRUE
  )
  fbm <- tidypopgen:::.gt_get_fbm(gt)
  u_mat <- matrix(c(0.1, 0.2, 0.3, 0.2, 1e5, -1e5, 0, 0, 0, 0), 10L, 1L)
  out <- tidypopgen:::pcadapt_tscores_cpp(
    BM = fbm, rowInd = seq_len(10L), colInd = seq_len(2L),
    U = u_mat, max_missing = 1.0, ncores = 1L
  )
  expect_true(is.na(out[1L, 1L]) && !is.nan(out[1L, 1L]))
})

test_that("ogk_step_cpp and ogk_dist_cpp handle 0-row inputs safely", {
  m0 <- matrix(numeric(0), nrow = 0L, ncol = 2L)
  st <- tidypopgen:::ogk_step_cpp(m0, ncores = 1L)
  expect_equal(dim(st$scaled), c(0L, 2L))
  expect_equal(dim(st$S), c(2L, 2L))
  ds <- tidypopgen:::ogk_dist_cpp(m0, ncores = 1L)
  expect_equal(length(ds), 0L)
})

test_that("ROH enforces fractional max_het & rejects window_snp = Inf", {
  td <- tempfile("b40_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # 10 SNPs with 2 heterozygotes: max_het = 1.5 must cap every run at <= 1 het!
  # Before, r.n_het == 1.5 was never true, emitting a run with n_het = 2.
  geno <- matrix(c(0L, 0L, 1L, 0L, 0L, 1L, 0L, 0L, 0L, 0L), nrow = 1L)
  loci <- data.frame(
    name = paste0("s", 1:10),
    chromosome = rep("1", 10L),
    position = seq_len(10L) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  gt <- gen_tibble(
    geno, loci = loci, indiv_meta = data.frame(id = "i1"),
    backingfile = file.path(td, "b40"), quiet = TRUE
  )
  roh <- windows_indiv_roh(
    gt,
    window_snp = 3L, window_het = 2L, min_snp = 3L, min_kb = 0.01,
    max_kb_per_snp = 1000, max_het = 1.5, window_missing = 0L
  )
  expect_true(nrow(roh) >= 1L)
  expect_true(all(roh$n_het <= 1L))
  expect_error(
    windows_indiv_roh(gt, window_snp = Inf),
    "window_snp should be a positive integer"
  )
})

test_that("gt_cluster_pca clusters as adegenet, and checks its inputs", {
  td <- tempfile("b41_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # 1. Ward clustering as in adegenet's find.clusters(method = "ward"), on the
  # squared distances between the scores
  set.seed(99L)
  x_scores <- rbind(
    matrix(c(0, 0, 0.2, 0, 0, 0.2), ncol = 2L, byrow = TRUE),
    matrix(c(3, 0, 3.2, 0, 3, 0.2), ncol = 2L, byrow = TRUE),
    matrix(c(7, 0, 7.2, 0, 7, 0.2), ncol = 2L, byrow = TRUE)
  )
  sv <- svd(scale(x_scores, center = TRUE, scale = FALSE))
  pca_fake <- structure(
    list(u = sv$u, d = sv$d, v = sv$v, center = colMeans(x_scores)),
    class = c("gt_pca", "list")
  )
  cl_w <- gt_cluster_pca(
    pca_fake, n_pca = 2L, k_clusters = c(1L, 3L),
    method = "ward", quiet = TRUE
  )
  scores_used <- sweep(pca_fake$u[, 1:2], 2L, pca_fake$d[1:2], "*")
  ref_k2 <- stats::cutree(
    stats::hclust(stats::dist(scores_used)^2, method = "ward.D2"),
    k = 2L
  )
  expect_identical(as.integer(cl_w$clusters$groups[[2L]]), as.integer(ref_k2))

  # 2. Validation: n_pca > ncol, descending k_clusters, and nrow < 5 default
  expect_error(
    gt_cluster_pca(pca_fake, n_pca = 5L, k_clusters = 2L, quiet = TRUE),
    "'n_pca' must be a single integer"
  )
  expect_error(
    gt_cluster_pca(pca_fake, n_pca = 2L, k_clusters = c(3L, 1L), quiet = TRUE),
    "first value of 'k_clusters'"
  )
  pca_small <- structure(
    list(u = sv$u[1:4, , drop = FALSE], d = sv$d, v = sv$v),
    class = c("gt_pca", "list")
  )
  cl_small <- gt_cluster_pca(pca_small, n_pca = 2L, quiet = TRUE)
  expect_equal(length(cl_small$clusters$k), 1L)

  # 3. gt_cluster_pca_best_k: monotonic goesup & goodfit min at index 1
  cl_mono <- cl_w
  cl_mono$clusters$BIC <- c(100, 80, 60)
  for (criterion in c("goesup", "smoothNgoesup")) {
    expect_warning(
      bk_up <- suppressMessages(
        gt_cluster_pca_best_k(cl_mono, stat = "BIC", criterion = criterion)
      ),
      "does not increase over the values of k"
    )
    expect_equal(bk_up$best_k, 3L)
  }

  cl_first <- cl_w
  cl_first$clusters$BIC <- c(10, 50, 90)
  bk_gf <- suppressMessages(
    gt_cluster_pca_best_k(cl_first, stat = "BIC", criterion = "goodfit")
  )
  expect_equal(length(bk_gf$best_k), 1L)
  expect_equal(bk_gf$best_k, 1L)
})

test_that("matrix_int_names indexing & is_integer_valued guards", {
  m <- matrix(seq_len(12L), nrow = 3L, ncol = 4L)
  mi <- tidypopgen:::matrix_int_names(
    m,
    row_names = c(10L, 20L, 30L),
    col_names = c(100L, 200L, 300L, 400L)
  )
  r20 <- mi[i_names = 20L]
  expect_equal(as.integer(r20), as.integer(m[2L, ]))

  v12 <- mi[1L, j_names = 200L]
  expect_equal(as.integer(v12), m[1L, 2L])

  mi2 <- mi
  mi2[i_names = 10L] <- 99L
  expect_identical(dim(mi2), c(3L, 4L))
  expect_true(all(as.integer(mi2[1L, ]) == 99L))

  expect_false(tidypopgen:::is_integer_valued(Inf))
  expect_false(tidypopgen:::is_integer_valued(NaN))
  expect_false(tidypopgen:::is_integer_valued(3e9))
})

test_that("format_grouped_output guards 32-bit integer row overflow", {
  big_mat <- matrix(0, nrow = 100000L, ncol = 1L)
  gids <- as.character(seq_len(30000L))
  loci <- as.character(seq_len(100000L))
  expect_error(
    tidypopgen:::format_grouped_output(big_mat, gids, loci, type = "tidy"),
    "2\\^31|exceeds|rows",
    ignore.case = TRUE
  )
})

test_that("sf attributes & grouped_gen_tbl S3 precedence preserved", {
  skip_if_not_installed("sf")
  td <- tempfile("b46_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_core_gt(6L, 10L, 6L, td)
  gt_sf <- gt_add_sf(
    gt %>% dplyr::mutate(lon = seq_len(nrow(gt)), lat = seq_len(nrow(gt))),
    coords = c("lon", "lat")
  )
  gt_cb <- cbind(gt_sf, extra = seq_len(nrow(gt_sf)))
  expect_s3_class(gt_cb, "sf")
  expect_false(is.null(attr(gt_cb, "sf_column")))
  expect_s3_class(sf::st_geometry(gt_cb), "sfc")

  gt_gsf <- gt_sf %>% dplyr::group_by(population)
  expect_identical(class(gt_gsf %>% select_loci(1:5))[1L], "grouped_gen_tbl")
  expect_identical(
    class(gt_gsf %>% select_loci_if(loci_maf(genotypes) >= 0))[1L],
    "grouped_gen_tbl"
  )
  gt_upd <- gt_update_backingfile(
    gt_gsf, backingfile = file.path(td, "upd_b46"), quiet = TRUE
  )
  expect_identical(class(gt_upd)[1L], "grouped_gen_tbl")

  gt_nogeno <- suppressMessages(gt_sf %>% dplyr::mutate(genotypes = NULL))
  expect_s3_class(gt_nogeno, "sf")
  expect_false(inherits(gt_nogeno, "gen_tbl"))
  gt_nogeno2 <- gt_sf
  suppressMessages(gt_nogeno2[["genotypes"]] <- NULL)
  expect_s3_class(gt_nogeno2, "sf")
  expect_false(inherits(gt_nogeno2, "gen_tbl"))

  v <- gt_gsf[, "id", drop = TRUE]
  expect_true(is.character(v))
  expect_false(inherits(v, "tbl_df"))
})

test_that("NA genotype rows format, print, and show_genotypes cleanly", {
  td <- tempfile("b47_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_core_gt(4L, 6L, 7L, td)
  gt_na <- gt[c(1L, NA_integer_, 2L), ]
  sg <- show_genotypes(gt_na)
  expect_true(all(is.na(sg[2L, ])))
  expect_false(all(is.na(sg[1L, ])))
  fm <- format(gt_na$genotypes)
  expect_true(is.na(fm[2L]))
  expect_false(is.na(fm[1L]))
  expect_no_error(capture.output(print(gt_na)))
})

test_that("rbind preserves column types, dry_run NA/NA, no file leaks", {
  td <- tempfile("b48_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt_a <- make_core_gt(3L, 6L, 10L, td)
  gt_b <- make_core_gt(3L, 6L, 11L, td)
  gt_b$id <- paste0("b", 1:3)
  gt_b$sex <- factor(c("male", "female", "male"))
  gt_b$dt <- as.Date("2020-01-01") + 1:3

  rb <- rbind(gt_a, gt_b, backingfile = file.path(td, "rb_b48"), quiet = TRUE)
  expect_true(is.factor(rb$sex))
  expect_s3_class(rb$dt, "Date")
  expect_true(all(is.na(rb$sex[1:3])))

  la <- show_loci(gt_a)
  lb <- show_loci(gt_b)
  la$allele_ref[1L] <- NA_character_
  la$allele_alt[1L] <- NA_character_
  lb$allele_ref[1L] <- NA_character_
  lb$allele_alt[1L] <- NA_character_
  show_loci(gt_a) <- la
  show_loci(gt_b) <- lb
  dr <- rbind_dry_run(gt_a, gt_b, flip_strand = FALSE, quiet = TRUE)
  expect_false(isTRUE(dr$to_swap[1L]))

  gt_x1 <- gt_set_chromosome_types(
    make_core_gt(3L, 6L, 12L, td), chr_set = "human"
  )
  gt_x2 <- gt_set_chromosome_types(make_core_gt(3L, 6L, 13L, td), chr_set = 29L)
  gt_x2$id <- paste0("x2_", 1:3)
  bf_fail <- file.path(td, "must_not_exist")
  expect_error(
    rbind(gt_x1, gt_x2, backingfile = bf_fail, quiet = TRUE),
    "different numbers of autosomes"
  )
  expect_false(file.exists(paste0(bf_fail, ".bk")))
  expect_false(file.exists(paste0(bf_fail, ".rds")))
})

test_that("core helpers, ordering, sidecar_subset, and file_ext", {
  td <- tempfile("b49_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_core_gt(4L, 6L, 14L, td)
  sv <- gt_save(gt, file = file.path(td, "sv.gt"), quiet = TRUE)
  ld <- gt_load(sv[1L], reattach_to = sv[2L])
  expect_identical(
    normalizePath(attr(ld$genotypes, "fbm_file")),
    normalizePath(sv[2L])
  )
  expect_error(gt_load(), "single non-empty file path")

  gt_ord <- make_core_gt(3L, 4L, 15L, td)
  lo <- show_loci(gt_ord)
  lo$chromosome <- factor(c("1", "chr2", "chr1", "2"))
  lo$position <- c(10L, 20L, 30L, 40L)
  show_loci(gt_ord) <- lo
  expect_false(is_loci_table_ordered(gt_ord, error_on_false = FALSE))

  ci <- suppressWarnings(
    tidypopgen:::cast_chromosome_to_int(c("1", "3000000000", "X", "Y", "MT"))
  )
  expect_identical(ci[1L], 1L)
  expect_false(anyNA(ci[3:5]))

  # loci_transitions/transversions on vctrs_bigSNP reject indels
  gt_in <- make_core_gt(3L, 4L, 16L, td)
  li <- show_loci(gt_in)
  li$allele_ref <- as.character(li$allele_ref)
  li$allele_ref[1L] <- "AT"
  attr(gt_in$genotypes, "loci") <- li
  expect_error(loci_transitions(gt_in$genotypes), "valid alleles are")
  expect_error(loci_transversions(gt_in$genotypes), "valid alleles are")

  expect_identical(tidypopgen:::file_ext("gt"), "")
  expect_identical(tidypopgen:::file_ext("a.b.gt"), "gt")
  expect_identical(tidypopgen:::file_ext("gt."), "")

  gt_ph0 <- gen_tibble(
    matrix(c(0L, 1L, 0L, 2L), 2L, 2L, byrow = TRUE),
    loci = data.frame(
      name = c("a", "b"), chromosome = "1", position = 1:2,
      genetic_dist = 0, allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = data.frame(id = c("i1", "i2")),
    ploidy = c(1L, 2L),
    backingfile = file.path(td, "ph0"),
    quiet = TRUE
  )[0L, ]
  expect_error(
    tidypopgen:::stopifnot_diploid(gt_ph0),
    "only works on diploid data"
  )

  sc_in <- file.path(td, "sc_in.tsv")
  sc_out <- file.path(td, "sc_out.tsv")
  writeLines(c("code\tchromosome", "1\tchr1", "2147483647\tchrHuge"), sc_in)
  tidypopgen:::sidecar_subset(sc_in, sc_out, "code\tchromosome", 2147483647L)
  expect_identical(
    readLines(sc_out),
    c("code\tchromosome", "2147483647\tchrHuge")
  )
})

test_that("PLINK ped/raw, read_ped_map, genlight, and genind fixes", {
  td <- tempfile("b50_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_core_gt(4L, 6L, 17L, td)
  raw_base <- file.path(td, "plink_raw")
  gt_as_plink(gt, file = raw_base, type = "raw", overwrite = TRUE)
  expect_error(
    gt_as_plink(gt, file = raw_base, type = "raw", overwrite = FALSE),
    "already exists"
  )

  p0 <- gt_as_plink(
    gt %>% select_loci(integer(0)),
    file = file.path(td, "zero_loci"),
    type = "ped",
    overwrite = TRUE
  )
  expect_true(file.exists(p0))

  # read_ped_map keeps numeric & T/F SNP IDs as character & supports duplicates
  ped_f <- file.path(td, "dup.ped")
  map_f <- file.path(td, "dup.map")
  writeLines(
    c("1 1001 0 0 1 1 A G C T A A G G", "1 1002 0 0 2 1 G G C C A G G A"),
    ped_f
  )
  writeLines(
    c("1 101 0 10", "1 101 0 20", "1 T 0 30", "1 F 0 40"),
    map_f
  )
  gt_ped <- suppressWarnings(
    gen_tibble(
      ped_f,
      allow_duplicates = TRUE,
      backingfile = file.path(td, "ped_dup_bk"),
      quiet = TRUE
    )
  )
  expect_true(is.character(show_loci(gt_ped)$name))
  expect_identical(show_loci(gt_ped)$name, c("101", "101", "T", "F"))

  if (requireNamespace("adegenet", quietly = TRUE)) {
    gt_nopop <- gt %>% dplyr::select(-population)
    expect_no_warning(gi <- gt_as_genind(gt_nopop))
    expect_no_warning(gl <- gt_as_genlight(gt_nopop))
    expect_s4_class(gi, "genind")
    expect_s4_class(gl, "genlight")
    gl0 <- gt_as_genlight(gt[0L, ])
    expect_equal(adegenet::nInd(gl0), 0L)
  }
})

test_that("QC reports, 1-indiv stats, king_hist, upset, and dispatch", {
  td <- tempfile("b51_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_core_gt(6L, 8L, 18L, td)
  qc_u <- suppressMessages(qc_report_loci(gt))
  expect_null(attr(qc_u, "n_hwe_groups"))
  qc_g0 <- qc_report_loci(gt[0L, ] %>% dplyr::group_by(population))
  expect_equal(nrow(qc_g0), count_loci(gt))

  expect_true(is.double(loci_missingness(gt[1L, ])))
  expect_equal(length(loci_hwe(gt[1L, ])), count_loci(gt))

  gt_row <- gt
  gt_row$id[1L] <- "row"
  km <- pairwise_king(gt_row, as_matrix = TRUE)
  p_kh <- tidypopgen:::king_hist_plot(km, kings_threshold = 0.25)
  expect_s3_class(p_kh, "ggplot")

  expect_error(indiv_inbreeding(gt, method = "invalid_method"), "should be")

  up_df <- data.frame(a = c(TRUE, FALSE, NA), b = c(TRUE, NA, FALSE))
  up_int <- tidypopgen:::compute_intersections(up_df, sets = c("a", "b"))
  expect_false(anyNA(up_int$count))
})

test_that("PBS dot-in-name collision, jackknife blocks, and Fst checks", {
  td <- tempfile("b52_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_core_gt(12L, 16L, 19L, td)
  gt$population <- rep(c("a.b", "c", "a", "b.c"), each = 3L)
  gt <- gt %>% dplyr::group_by(population)

  pbs <- nwise_pop_pbs(gt)
  expect_true(nrow(pbs) > 0L)

  # Map in identical alphabetical order (a < a.b < b.c < c -> p1 < p2 < p3 < p4)
  gt_clean <- gt
  gt_clean$population <- dplyr::recode(
    gt_clean$population,
    "a" = "p1", "a.b" = "p2", "b.c" = "p3", "c" = "p4"
  )
  gt_clean <- gt_clean %>% dplyr::group_by(population)
  pbs_clean <- nwise_pop_pbs(gt_clean)
  expect_equal(pbs$value, pbs_clean$value, tolerance = 1e-12)

  gt_1grp <- gt %>%
    dplyr::filter(population == "a") %>%
    dplyr::group_by(population)
  expect_error(
    pairwise_pop_fst(gt_1grp),
    "group|2",
    ignore.case = TRUE
  )

  expect_error(
    pop_fst(gt, allele_sharing_mat = matrix(0, 2L, 2L)),
    "must be a 12 x 12 matrix"
  )
})

test_that("pairwise_dist plot, ROH froh, relatedness, and LD checks", {
  td <- tempfile("b53_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_core_gt(6L, 10L, 20L, td)
  pd <- pairwise_dist(gt, as_matrix = FALSE)
  expect_s3_class(autoplot(pd), "ggplot")

  geno_hom <- matrix(0L, nrow = 2L, ncol = 10L)
  loci_2c <- data.frame(
    name = paste0("r", 1:10),
    chromosome = c(rep("1", 5L), rep("2", 5L)),
    position = c(100L, 200L, 300L, 400L, 500L, 100L, 200L, 300L, 400L, 500L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  gt_hom <- gen_tibble(
    geno_hom, loci = loci_2c, indiv_meta = data.frame(id = c("i1", "i2")),
    backingfile = file.path(td, "hom_b53"), quiet = TRUE
  )
  roh <- windows_indiv_roh(
    gt_hom,
    window_snp = 3L, min_snp = 3L, min_kb = 0.1,
    max_kb_per_snp = 1000, max_het = 0L, window_missing = 0L
  )
  p_froh <- autoplot(
    roh, type = "froh", froh_by = "individual", chromosome = "1"
  )
  # Run on chr 1 spans 401/500 = 0.802 (dividing by 1000 would give 0.401)
  expect_equal(p_froh$data$froh[1L], 401 / 500, tolerance = 1e-6)

  roh0 <- roh[0L, ]
  expect_no_error(gt_roh_loci(roh0, show_loci(gt_hom)))
  roh_0l <- roh0
  attr(roh_0l, "n_loci") <- 0L
  expect_no_error(gt_roh_islands(roh_0l, show_loci(gt_hom)[0L, ]))

  km <- pairwise_king(gt, as_matrix = TRUE)
  expect_error(filter_high_relatedness(km), "kings_threshold must be given")
  f0 <- filter_high_relatedness(
    matrix(numeric(0), 0L, 0L), kings_threshold = 0.25
  )
  expect_equal(length(f0[[1L]]), 0L)
  km_inf <- matrix(c(0.5, -Inf, 0.4, -Inf, 0.5, -Inf, 0.4, -Inf, 0.5), 3L, 3L)
  rownames(km_inf) <- colnames(km_inf) <- c("a", "b", "c")
  fi <- filter_high_relatedness(km_inf, kings_threshold = 0.25)
  expect_equal(length(fi[[1L]]), 2L)

  expect_error(loci_ld_clump(gt, thr_r2 = NA), "'thr_r2' should be")
  expect_error(loci_ld_clump(gt, thr_r2 = 1.5), "'thr_r2' should be")
  expect_error(
    loci_ld_prune(gt, window_size = Inf, step_size = 1, thr_r2 = 0.2),
    "'window_size' should be an integer"
  )
})

test_that("DAPC, Q-matrix, PCAdapt, PCA, subset_bigSNP fixes", {
  td <- tempfile("b54_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  gt <- make_core_gt(12L, 24L, 21L, td)
  gt <- gt_impute_simple(gt)
  pca <- gt_pca(gt, k = 3L, method = "random")

  dapc <- gt_dapc(
    pca, pop = factor(gt$population), n_pca = 3L, n_da = 1L,
    loadings_by_locus = FALSE
  )
  expect_error(
    tidy(dapc, matrix = "loadings"),
    "does not contain locus loadings"
  )
  aug_g <- augment(dapc, data = gt %>% dplyr::group_by(population))
  expect_identical(class(aug_g)[1L], "grouped_gen_tbl")

  qm <- q_matrix(
    matrix(c(0.8, 0.2, 0.3, 0.7, 0.5, 0.5), nrow = 3L, byrow = TRUE)
  )
  expect_equal(sum(class(qm) == "q_matrix"), 1L)
  expect_equal(nrow(augment(qm)), 3L)
  df_grp <- tibble::tibble(id = c("a", "b", "c"), group = c("g1", "g1", "g2"))
  expect_true("group" %in% names(augment(qm, data = df_grp)))

  qm4 <- q_matrix(
    matrix(c(0.8, 0.2, 0.3, 0.7, 0.4, 0.6, 0.5, 0.5), nrow = 4L, byrow = TRUE)
  )
  df4 <- tibble::tibble(id = paste0("i", 1:4), pop = c("A", NA, NA, "B")) %>%
    dplyr::group_by(pop)
  expect_s3_class(autoplot(qm4, data = df4, annotate_group = TRUE), "ggplot")

  expect_error(gt_pcadapt(gt, pca, k = 0L), "k must be a positive integer")
  expect_error(gt_pcadapt(gt, pca, k = NA), "k must be a positive integer")
  expect_error(gt_pca(gt, k = NA, method = "random"), "'k' should be between 1")
  expect_error(
    gt_pca(gt, k = 100L, method = "random"),
    "'k' should be between 1"
  )
  expect_error(
    suppressWarnings(gt_pca_autoSVD(gt, k = 1L)),
    "requires 'k' >= 2"
  )

  bsnp <- list(
    genotypes = tidypopgen:::.gt_get_fbm(gt),
    fam = data.frame(sample.ID = gt$id),
    map = show_loci(gt)
  )
  ss <- tidypopgen:::subset_bigSNP(bsnp, backingfile = file.path(td, "sub_b55"))
  expect_equal(nrow(ss$genotypes), nrow(gt))
  expect_equal(ncol(ss$genotypes), count_loci(gt))
})

test_that("extract_cross_entropy handles sci notation & spaces", {
  log_lines <- c(
    "sNMF K = 2  repetition 1",
    "Cross-Entropy (all data):   1.23e-04   ",
    "Cross-Entropy (masked data):  5.67E-03 ",
    "sNMF K = 3  repetition 2",
    "Cross-Entropy (all data): 0.456\t",
    "Cross-Entropy (masked data): NaN  "
  )
  res <- tidypopgen:::extract_cross_entropy(log_lines)
  expect_equal(nrow(res), 2L)
  expect_identical(res$K, c(2L, 3L))
  expect_identical(res$repetition, c(1L, 2L))
  expect_equal(res$cross_entropy_all[1L], 1.23e-4, tolerance = 1e-12)
  expect_equal(res$cross_entropy_masked[1L], 5.67e-3, tolerance = 1e-12)
  expect_equal(res$cross_entropy_all[2L], 0.456, tolerance = 1e-12)
  expect_true(is.na(res$cross_entropy_masked[2L]))
})
