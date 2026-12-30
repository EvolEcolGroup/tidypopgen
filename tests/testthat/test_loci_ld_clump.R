test_indiv_meta <- data.frame(
  id = c("a", "b", "c"),
  population = c("pop1", "pop1", "pop2")
)
test_genotypes <- rbind(
  c(2, 2, 0, 1, 1, 2),
  c(2, 2, 0, 0, 0, 1),
  c(2, 2, 0, 0, 1, 1)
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
  indiv_meta = test_indiv_meta,
  loci = test_loci,
  backingfile = tempfile(),
  quiet = TRUE
)

test_that("ld clumping runs", {
  keep <- loci_ld_clump(test_gt, thr_r2 = 0.2, return_id = TRUE)
  expect_true(all.equal(keep, c(1, 2, 3, 4, 6)) == TRUE)
})

test_that("loci_ld_clump with missing genotypes", {
  # the PLINK fixture: 60 individuals, two chromosomes of 100 loci in LD, with
  # missing genotypes (see data-raw/validate/create_plink_ld_test_data.R)
  ld_gt <- gen_tibble(test_path("testdata", "plink_ld", "ld.bed"),
    backingfile = tempfile("ld_"), quiet = TRUE
  )
  geno <- show_genotypes(ld_gt)
  loci <- show_loci(ld_gt)
  # the reference: bigsnpr's algorithm, sequentially, with r2 over the
  # individuals genotyped at both loci (loci in order of decreasing MAF; a
  # locus is kept unless linked to a kept locus within `size` of it, with
  # the loci at coordinates `coord`); pairs genotyped together in fewer than
  # `min_shared` individuals are linked if `remove` is TRUE
  maf <- loci_maf(ld_gt)
  clump_ref <- function(coord, size, min_shared = 2, remove = FALSE) {
    ref <- rep(FALSE, ncol(geno))
    for (chrom in unique(loci$chromosome)) {
      idx <- which(loci$chromosome == chrom)
      kept <- integer(0)
      for (j in idx[order(maf[idx], decreasing = TRUE)]) {
        linked <- FALSE
        for (k in kept[abs(coord[kept] - coord[j]) <= size]) {
          shared <- !is.na(geno[, j]) & !is.na(geno[, k])
          if (sum(shared) < min_shared) {
            linked <- remove
          } else {
            r2 <- suppressWarnings(
              stats::cor(geno[shared, j], geno[shared, k])^2
            )
            linked <- !is.na(r2) && r2 > 0.2
          }
          if (linked) break
        }
        if (!linked) kept <- c(kept, j)
      }
      ref[kept] <- TRUE
    }
    ref
  }
  # windows of 50 kb
  ref <- clump_ref(loci$position, 50000)
  expect_identical(loci_ld_clump(ld_gt, thr_r2 = 0.2, size = 50), ref)
  expect_identical(
    loci_ld_clump(ld_gt, thr_r2 = 0.2, size = 50, n_cores = 2),
    ref
  )
  # windows of 7 loci (the coordinate of a locus is its rank on its
  # chromosome)
  loci_rank <- stats::ave(seq_along(maf), loci$chromosome, FUN = seq_along)
  ref_loci <- clump_ref(loci_rank, 7)
  expect_false(identical(ref_loci, ref))
  expect_identical(
    loci_ld_clump(ld_gt, thr_r2 = 0.2, size = 7, use_positions = FALSE),
    ref_loci
  )
  # pairs genotyped together in fewer than 35 individuals (about a third of
  # the pairs within 50 kb) have no reliable r2: both loci are kept, or the
  # less important one is removed
  ref_keep <- clump_ref(loci$position, 50000, min_shared = 35)
  ref_remove <- clump_ref(loci$position, 50000,
    min_shared = 35, remove = TRUE
  )
  expect_false(identical(ref_keep, ref_remove))
  expect_identical(
    loci_ld_clump(ld_gt, thr_r2 = 0.2, size = 50, min_shared = 35),
    ref_keep
  )
  expect_identical(
    loci_ld_clump(ld_gt,
      thr_r2 = 0.2, size = 50, min_shared = 35, insufficient = "remove"
    ),
    ref_remove
  )
  # with a minimum above the number of individuals, no pair has an r2: with
  # "keep", every locus is kept; with "remove", every pair is linked, so that
  # no two loci kept on a chromosome are within 50 kb
  keep_all <- loci_ld_clump(ld_gt, thr_r2 = 0.2, size = 50, min_shared = 61)
  expect_true(all(keep_all))
  keep_few <- loci_ld_clump(ld_gt,
    thr_r2 = 0.2, size = 50, min_shared = 61, insufficient = "remove"
  )
  kept <- loci[keep_few, ]
  gaps <- tapply(kept$position, kept$chromosome, function(p) min(diff(p)))
  expect_true(all(gaps > 50000))
  expect_error(
    loci_ld_clump(ld_gt, thr_r2 = 0.2, min_shared = 1),
    "'min_shared' should be an integer of at least 2"
  )
  # (values above the largest integer would become NA in C++, and set no
  # minimum)
  for (too_large in c(1e10, Inf)) {
    expect_error(
      loci_ld_clump(ld_gt, thr_r2 = 0.2, min_shared = too_large),
      "and at most .Machine$integer.max",
      fixed = TRUE
    )
  }
  # imputed genotypes are used only if the gen_tibble is set to use them
  ld_gt <- gt_impute_simple(ld_gt, method = "mode")
  expect_identical(loci_ld_clump(ld_gt, thr_r2 = 0.2, size = 50), ref)
  gt_set_imputed(ld_gt, set = TRUE)
  imputed <- loci_ld_clump(ld_gt, thr_r2 = 0.2, size = 50)
  gt_set_imputed(ld_gt, set = FALSE)
  expect_false(identical(imputed, ref))
})

test_that("loci_ld_clump uses pairs genotyped together in min_shared", {
  # two loci with the same genotypes in the 4 individuals genotyped at both
  # (r2 = 1); the second locus has the higher MAF (0.5, against 0.4)
  pair_gt <- gen_tibble(
    x = cbind(c(0, 1, 2, 0, NA, 1), c(0, 1, 2, 0, 2, NA)),
    indiv_meta = data.frame(id = letters[1:6], population = "pop1"),
    loci = data.frame(
      name = c("rs1", "rs2"),
      chromosome = 1,
      position = c(1000, 2000),
      genetic_dist = 0,
      allele_ref = "A",
      allele_alt = "T"
    ),
    backingfile = tempfile(),
    quiet = TRUE
  )
  r2 <- ld_r2_pairs_cpp(
    .gt_get_fbm(pair_gt), .gt_fbm_rows(pair_gt), .gt_fbm_cols(pair_gt),
    matrix(1:2, 2)
  )
  expect_identical(r2$n_shared, 4L)
  expect_equal(r2$r2, 1)
  # with min_shared equal to the number of individuals genotyped at both
  # loci, their r2 is used, and the less important locus is removed
  expect_identical(loci_ld_clump(pair_gt, min_shared = 4), c(FALSE, TRUE))
  # with one more, the pair has no reliable r2, and both loci are kept
  expect_identical(loci_ld_clump(pair_gt, min_shared = 5), c(TRUE, TRUE))
  expect_identical(
    loci_ld_clump(pair_gt, min_shared = 5, insufficient = "remove"),
    c(FALSE, TRUE)
  )
  # the C++ code checks that the order of the loci is a permutation of the
  # loci of each chromosome, and that the chromosomes cover the loci
  # (otherwise threads could wait forever)
  clump_cpp <- function(ord, chrom_size = 2L) {
    ld_clump_cpp(.gt_get_fbm(pair_gt), .gt_fbm_rows(pair_gt),
      .gt_fbm_cols(pair_gt),
      chrom_size = chrom_size, ordInd = ord, pos = c(1000, 2000),
      size = 5000, thr = 0.2, min_shared = 2, remove_insufficient = FALSE,
      ncores = 1
    )
  }
  expect_identical(clump_cpp(2:1), c(0L, 1L))
  # as two chromosomes, both loci are kept
  expect_identical(clump_cpp(1:2, c(1L, 1L)), c(1L, 1L))
  expect_error(clump_cpp(c(2L, 3L)), "permutation")
  expect_error(clump_cpp(c(2L, NA)), "permutation")
  expect_error(clump_cpp(c(1L, 1L)), "permutation")
  expect_error(clump_cpp(2:1, c(1L, 1L)), "permutation")
  expect_error(clump_cpp(2:1, 1L), "chrom_size")
  expect_error(clump_cpp(2:1, c(1L, 2L)), "chrom_size")
  # positions must be numeric, with one per locus
  clump_pos <- function(pos) {
    ld_clump_cpp(.gt_get_fbm(pair_gt), .gt_fbm_rows(pair_gt),
      .gt_fbm_cols(pair_gt),
      chrom_size = 2L, ordInd = 2:1, pos = pos, size = 5000, thr = 0.2,
      min_shared = 2, remove_insufficient = FALSE, ncores = 1
    )
  }
  expect_identical(clump_pos(c(1000L, 2000L)), c(0L, 1L))
  expect_error(clump_pos(c("1000", "2000")), "numeric vector")
  expect_error(clump_pos(1000), "one value per locus")
})

test_that("loci_ld_clump windows include loci at their size", {
  # three loci with the same genotypes (r2 = 1, and the same MAF, so that
  # they are visited in order): the second is exactly 10 kb from the first,
  # the third 10 kb and 1 bp from the second
  window_gt <- gen_tibble(
    x = matrix(c(0, 1, 2, 0, 1, 2), nrow = 6, ncol = 3),
    indiv_meta = data.frame(id = letters[1:6], population = "pop1"),
    loci = data.frame(
      name = c("rs1", "rs2", "rs3"),
      chromosome = 1,
      position = c(1000, 11000, 21001),
      genetic_dist = 0,
      allele_ref = "A",
      allele_alt = "T"
    ),
    backingfile = tempfile(),
    quiet = TRUE
  )
  # with a window of 10 kb, the second locus is linked to the first, but the
  # third is outside the window of both (as bigsnpr::snp_clumping())
  expect_identical(
    loci_ld_clump(window_gt, thr_r2 = 0.2, size = 10),
    c(TRUE, FALSE, TRUE)
  )
})

test_that("loci_ld_clump excludes loci and checks the cores", {
  # example-missing has missing genotypes at 367 of its 500 loci: keep the
  # 133 complete loci, without resaving the backing matrix
  bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
  missing_gt <- gen_tibble(
    bed_file,
    backingfile = tempfile("missing_"),
    quiet = TRUE
  )
  complete_gt <- missing_gt %>%
    select_loci_if(loci_missingness(genotypes) == 0)
  keep_complete <- loci_ld_clump(complete_gt, thr_r2 = 0.2, size = 10)
  # with complete genotypes, the loci kept are those of bigsnpr (run on a
  # copy of the complete loci, as it does not allow missing genotypes)
  complete_fbm <- bigstatsr::big_copy(
    .gt_get_fbm(complete_gt),
    ind.row = .gt_fbm_rows(complete_gt),
    ind.col = .gt_fbm_cols(complete_gt),
    backingfile = tempfile()
  )
  complete_loci <- show_loci(complete_gt)
  expect_identical(
    which(keep_complete),
    bigsnpr::snp_clumping(
      complete_fbm,
      # (one integer per chromosome)
      infos.chr = as.integer(complete_loci$chromosome),
      infos.pos = complete_loci$position,
      thr.r2 = 0.2,
      size = 10
    )
  )
  expect_error(
    loci_ld_clump(complete_gt, thr_r2 = 0.2, size = 10, n_cores = -1),
    "'n_cores' should be a whole number"
  )
  # excluding the loci with missing genotypes gives the same clumps
  keep_excluded <- loci_ld_clump(missing_gt,
    thr_r2 = 0.2, size = 10,
    exclude = which(loci_missingness(missing_gt) > 0)
  )
  expect_identical(
    loci_names(missing_gt)[keep_excluded],
    loci_names(complete_gt)[keep_complete]
  )
  # (or a logical vector with one value per locus)
  expect_identical(
    loci_ld_clump(missing_gt,
      thr_r2 = 0.2, size = 10,
      exclude = loci_missingness(missing_gt) > 0
    ),
    keep_excluded
  )
  # values that are not indices of loci are an error (they used to exclude
  # nothing, or other loci, silently)
  for (bad_exclude in list(501, 2.5, -1, c(1, NA), c("snp_1", "snp_2"))) {
    expect_error(
      loci_ld_clump(missing_gt, thr_r2 = 0.2, exclude = bad_exclude),
      "'exclude' should be a vector of indices of loci"
    )
  }
  expect_error(
    loci_ld_clump(missing_gt, thr_r2 = 0.2, exclude = c(TRUE, FALSE)),
    "or a logical vector with one value per locus"
  )
})

test_that("ld clumping leaves no temporary FBMs in tempdir()", {
  # bigsnpr::snp_clumping() creates (and never removes) a temporary FBM for
  # each chromosome; their .bk files used to accumulate in tempdir(), where
  # a new tempfile() name could clash with them (tempfile() only checks the
  # name without the .bk)
  n_bk <- function() length(list.files(tempdir(), pattern = "\\.bk$"))
  bk_before <- n_bk()
  fbm_dir_before <- getOption("FBM.dir")
  keep <- loci_ld_clump(test_gt, thr_r2 = 0.2, return_id = TRUE)
  expect_identical(n_bk(), bk_before)
  # the option is restored
  expect_identical(getOption("FBM.dir"), fbm_dir_before)
})

test_that("with_private_fbm_dir() uses a fresh directory and deletes it", {
  fbm_dir_before <- getOption("FBM.dir")
  res <- with_private_fbm_dir({
    tmp_fbm <- bigstatsr::FBM(2, 2)
    list(
      dir = getOption("FBM.dir"),
      # (FBM() normalises the path of its backing file, with forward slashes
      # on Windows: both paths are normalised in the same way, while they
      # still exist)
      dir_norm = normalizePath(getOption("FBM.dir"), winslash = "/"),
      bk_dir_norm = normalizePath(dirname(tmp_fbm$backingfile),
        winslash = "/"
      ),
      bk = tmp_fbm$backingfile
    )
  })
  # the temporary FBM was created in the private directory
  expect_identical(res$bk_dir_norm, res$dir_norm)
  # and both are gone, and the option is restored
  expect_false(dir.exists(res$dir))
  expect_false(file.exists(res$bk))
  expect_identical(getOption("FBM.dir"), fbm_dir_before)
  # the option and the directory are cleaned up on error too
  expect_error(
    with_private_fbm_dir({
      err_dir <- getOption("FBM.dir")
      stop("boom")
    }),
    "boom"
  )
  expect_false(dir.exists(err_dir))
  expect_identical(getOption("FBM.dir"), fbm_dir_before)
  # the private directory is made inside the FBM.dir set by the user
  user_dir <- withr::local_tempdir()
  withr::local_options(FBM.dir = user_dir)
  private_dir <- with_private_fbm_dir(getOption("FBM.dir"))
  # (normalised, as dirname() changes the separators on Windows)
  expect_identical(
    normalizePath(dirname(private_dir), winslash = "/"),
    normalizePath(user_dir, winslash = "/")
  )
  expect_false(dir.exists(private_dir))
  expect_identical(getOption("FBM.dir"), user_dir)
  # a clear error if FBM.dir does not exist (and the option is unchanged)
  missing_dir <- file.path(user_dir, "not_a_dir")
  withr::local_options(FBM.dir = missing_dir)
  expect_error(
    with_private_fbm_dir(bigstatsr::FBM(2, 2)),
    "could not create a directory for temporary backing files"
  )
  expect_identical(getOption("FBM.dir"), missing_dir)
})

test_that("S statistic is the correct length", {
  s_stat <- loci_maf(test_gt)
  s_stat_subset <- s_stat[1:5]
  expect_error(
    loci_ld_clump(test_gt,
      thr_r2 = 0.2,
      return_id = TRUE,
      S = s_stat_subset
    ),
    "Length of 'S' must equal "
  )
  # but it works when using a full length S
  keep <- loci_ld_clump(test_gt, thr_r2 = 0.2, return_id = TRUE, S = s_stat)
  expect_true(all.equal(keep, c(1, 2, 3, 4, 6)) == TRUE)
})

test_that("loci_ld_clump returns the same as bigsnpr", {
  bedfile <- system.file("extdata/related/families.bed", package = "tidypopgen")
  rds <- bigsnpr::snp_readBed(bedfile, backingfile = tempfile())

  bigsnp <- bigsnpr::snp_attach(rds)

  gen_tbl <- gen_tibble(
    bedfile,
    quiet = TRUE,
    backingfile = tempfile(),
    valid_alleles = c("1", "2")
  )

  # also tests imputation
  bigsnp_imputed <- bigsnpr::snp_fastImputeSimple(
    bigsnp$genotypes,
    method = "mode"
  )
  bigsnp$genotypes <- bigsnp_imputed
  bigsnpr::snp_save(bigsnp)
  bigsnp_imputed <- bigsnpr::snp_attach(rds)

  gen_tbl_imputed <- gt_impute_simple(gen_tbl, method = "mode")
  gt_set_imputed(gen_tbl_imputed, TRUE)

  # set up bigsnpr
  G <- bigsnp_imputed$genotypes # nolint start
  POS <- bigsnp_imputed$map$physical.pos
  CHR <- bigsnp_imputed$map$chromosome

  ind.keep <- bigsnpr::snp_clumping( # nolint end
    G,
    infos.chr = CHR,
    infos.pos = POS,
    thr.r2 = 0.2
  )
  to_keep <- loci_ld_clump(gen_tbl_imputed, thr_r2 = 0.2)

  # convert our output to indices
  ind <- which(to_keep == TRUE)

  # check they match
  expect_true(all(ind.keep == ind))
})


test_that("loci_ld_clump matches bigsnpr with many small chromosomes", {
  # the loci of the example in 97 contigs of at most 10 loci: many small
  # chromosomes are clumped in parallel, each on one thread (a single
  # chromosome is clumped with its loci in parallel), and bigsnpr clumps
  # each chromosome on its own. (The threshold is not 0.2: one pair of these
  # loci has an r2 of exactly 0.2, which bigsnpr computes in floating point
  # a little above 0.2, so that it removes a locus kept here.)
  bedfile <- system.file("extdata/related/families.bed", package = "tidypopgen")
  contig_gt <- gen_tibble(bedfile,
    quiet = TRUE, backingfile = tempfile(),
    valid_alleles = c("1", "2")
  )
  contig_gt <- gt_impute_simple(contig_gt, method = "mode")
  gt_set_imputed(contig_gt, TRUE)
  contig <- (seq_len(count_loci(contig_gt)) - 1) %/% 10 + 1
  show_loci(contig_gt)$chromosome <- factor(contig)
  # bigsnpr on the genotypes imputed the same way
  bigsnp <- bigsnpr::snp_attach(
    bigsnpr::snp_readBed(bedfile, backingfile = tempfile())
  )
  bigsnp_keep <- bigsnpr::snp_clumping(
    bigsnpr::snp_fastImputeSimple(bigsnp$genotypes, method = "mode"),
    infos.chr = contig,
    infos.pos = bigsnp$map$physical.pos,
    thr.r2 = 0.21
  )
  for (n_cores in 1:2) {
    keep <- loci_ld_clump(contig_gt, thr_r2 = 0.21, n_cores = n_cores)
    expect_identical(which(keep), bigsnp_keep)
  }
})

test_that("pseudohaploid r2 is used on the small-chromosome path", {
  # a pseudohaploid copy of the example (each heterozygote becomes a random
  # homozygote), in 4 chromosomes. With 1 core, the 4 small chromosomes are
  # clumped in parallel, each on one thread; with 2 cores (fewer than 4 small
  # chromosomes per core), or one chromosome at a time, each chromosome is
  # clumped with its loci in parallel. The small-chromosome path used to
  # compute PLINK's r2 of diploid genotypes, and so kept more loci
  bedfile <- system.file("extdata/related/families.bed", package = "tidypopgen")
  dip_gt <- gen_tibble(bedfile,
    quiet = TRUE, backingfile = tempfile(),
    valid_alleles = c("1", "2")
  )
  geno <- show_genotypes(dip_gt)
  set.seed(1)
  het <- !is.na(geno) & geno == 1
  geno[het] <- sample(c(0, 2), sum(het), replace = TRUE)
  loci <- show_loci(dip_gt)[, c(
    "name", "chromosome", "position", "genetic_dist", "allele_ref",
    "allele_alt"
  )]
  loci$chromosome <- (seq_len(nrow(loci)) - 1) %/% ceiling(nrow(loci) / 4) + 1
  ph_gt <- gen_tibble(
    x = geno,
    indiv_meta = data.frame(id = dip_gt$id, population = "pop1"),
    loci = loci, valid_alleles = c("1", "2"),
    backingfile = tempfile("ph_"), quiet = TRUE
  )
  ph_gt <- gt_pseudohaploid(ph_gt, test_n_loci = NULL)
  # one chromosome at a time
  keep_chrom <- unlist(lapply(1:4, function(chrom) {
    loci_ld_clump(
      ph_gt %>% select_loci_if(loci_chromosomes(genotypes) == chrom),
      thr_r2 = 0.2, size = 10, use_positions = FALSE, n_cores = 1
    )
  }))
  for (n_cores in 1:2) {
    expect_identical(
      loci_ld_clump(ph_gt, thr_r2 = 0.2, size = 10, use_positions = FALSE,
                    n_cores = n_cores),
      keep_chrom
    )
  }
})

test_that("loci_ld_clump error unsorted loci", {
  pop_b <- gen_tibble(
    system.file("extdata/pop_b.bed", package = "tidypopgen"),
    backingfile = tempfile(),
    quiet = TRUE
  )

  # now scramble the loci
  set.seed(123)
  random_order <- sample(1:17)
  show_loci(pop_b) <- pop_b %>%
    select_loci(all_of(random_order)) %>%
    show_loci()

  # impute (and use the imputed genotypes)
  pop_b_imputed <- gt_impute_simple(pop_b, method = "mode")
  gt_set_imputed(pop_b_imputed, set = TRUE)

  # ld
  expect_error(
    loci_ld_clump(pop_b_imputed, thr_r2 = 0.2),
    "Your loci have been resorted"
  )
  expect_false(identical(
    show_loci(pop_b_imputed),
    pop_b_imputed %>% show_loci() %>% arrange(chromosome, position)
  ))

  # reorder the loci
  show_loci(pop_b_imputed) <- pop_b_imputed %>%
    show_loci() %>%
    arrange(chromosome, position)

  # try again
  expect_equal(
    loci_ld_clump(pop_b_imputed, thr_r2 = 0.2),
    c(
      FALSE,
      TRUE,
      TRUE,
      FALSE,
      TRUE,
      TRUE,
      FALSE,
      FALSE,
      TRUE,
      TRUE,
      TRUE,
      TRUE,
      TRUE,
      TRUE,
      TRUE,
      TRUE,
      TRUE
    )
  )
  expect_true(identical(
    show_loci(pop_b_imputed),
    pop_b_imputed %>% show_loci() %>% arrange(chromosome, position)
  ))
})

test_that("loci order", {
  test_indiv_meta <- data.frame(
    id = c("a", "b", "c"),
    population = c("pop1", "pop1", "pop2")
  )
  test_genotypes <- rbind(
    c(1, 2, 2, 0, 1, 2),
    c(0, 2, 2, 0, 0, 1),
    c(1, 2, 2, 0, 0, 1)
  )

  test_loci <- data.frame(
    name = paste0("rs", c(5, rep(1:4, 1), 6)),
    chromosome = c("chr2", "chr1", "chr1", "chr1", "chr1", "chr2"),
    position = c(23, 3, 5, 65, 343, 456),
    genetic_dist = as.double(rep(0, 6)),
    allele_ref = c("C", "A", "T", "C", "G", "T"),
    allele_alt = c("G", "T", "C", NA, "C", "A")
  )

  test_gt_new_order <- gen_tibble(
    x = test_genotypes,
    indiv_meta = test_indiv_meta,
    loci = test_loci,
    backingfile = tempfile(),
    quiet = TRUE
  )

  # clumping generates erro
  expect_error(
    loci_ld_clump(test_gt_new_order, thr_r2 = 0.2),
    "All SNPs in a chromosome should be adjacent in the loci table"
  )
  # reorder the loci
  show_loci(test_gt_new_order) <- test_gt_new_order %>%
    show_loci() %>%
    arrange(chromosome, position)

  # try again
  expect_error(
    loci_ld_clump(test_gt_new_order, thr_r2 = 0.2, return_id = TRUE),
    "Your loci have been resorted"
  )

  # TODO we need to resave the genotypes to the backing file in the right order

  # calculate the expected result
  #  keep <- loci_ld_clump(test_gt, thr_r2 = 0.2, return_id=TRUE) #nolint
  # compare
  #  expect_equal(keep, keep_reordered) #nolint
})

test_that("loci_ld_clump works on a grouped gt", {
  bedfile <- system.file("extdata/related/families.bed", package = "tidypopgen")
  gen_tbl <- gen_tibble(
    bedfile,
    quiet = TRUE,
    backingfile = tempfile(),
    valid_alleles = c("1", "2")
  )

  # (the missing genotypes do not need to be imputed)
  to_keep_ld_ungrouped <- loci_ld_clump(gen_tbl, thr_r2 = 0.2, size = 10)

  gen_tbl$population <- rep(c("population_1", "population_2"), each = 6)
  gen_tbl <- gen_tbl %>% group_by(population)

  to_keep_ld_grouped <- loci_ld_clump(gen_tbl, thr_r2 = 0.2, size = 10)

  # the groups do not change the loci kept (most loci are removed)
  expect_lt(sum(to_keep_ld_ungrouped), length(to_keep_ld_ungrouped) / 2)
  expect_identical(to_keep_ld_grouped, to_keep_ld_ungrouped)
})

test_that("n_cores can be set", {
  expect_true(getOption("bigstatsr.check.parallel.blas"))
  one_core <- loci_ld_clump(test_gt, thr_r2 = 0.2, n_cores = 1)
  two_core <- loci_ld_clump(test_gt, thr_r2 = 0.2, n_cores = 2)
  expect_equal(one_core, two_core)
  expect_true(getOption("bigstatsr.check.parallel.blas"))

  # test parallel blas is true on exit if function errors
  # scramble the loci
  set.seed(123)
  random_order <- sample(1:6)
  show_loci(test_gt) <- test_gt %>%
    select_loci(all_of(random_order)) %>%
    show_loci()
  # impute
  test_gt_imputed <- gt_impute_simple(test_gt, method = "mode")
  expect_error(
    loci_ld_clump(test_gt_imputed, thr_r2 = 0.2, n_cores = 2),
    "Your loci have been resorted"
  )
  expect_true(getOption("bigstatsr.check.parallel.blas"))
})


test_that("loci_ld_clump with pca matches sequential residual clumping", {
  ld_gt <- gen_tibble(test_path("testdata", "plink_ld", "ld.bed"),
    backingfile = tempfile("ld_clump_adj_"), quiet = TRUE
  )
  pca <- gt_pca(ld_gt, k = 3, n_cores = 1)
  u_mat <- unclass(pca$u)[, 1:2, drop = FALSE]
  geno <- show_genotypes(ld_gt)
  loci <- show_loci(ld_gt)
  maf <- loci_maf(ld_gt)

  # Precompute per-locus OLS residuals on observed individuals
  q <- ncol(u_mat) + 1L
  e_mat <- matrix(NA_real_, nrow = nrow(geno), ncol = ncol(geno))
  est <- rep(FALSE, ncol(geno))
  for (l in seq_len(ncol(geno))) {
    obs <- !is.na(geno[, l])
    if (sum(obs) > q) {
      # (lm.fit() drops collinear columns, as the kernel does)
      fit <- stats::lm.fit(cbind(1, u_mat[obs, , drop = FALSE]), geno[obs, l])
      e_mat[obs, l] <- fit$residuals
      est[l] <- TRUE
    }
  }

  clump_adj_ref <- function(chrom_vec, coord, size, min_shared = 2,
                            remove = FALSE) {
    ref <- rep(FALSE, ncol(geno))
    for (chrom in unique(chrom_vec)) {
      idx <- which(chrom_vec == chrom)
      kept <- integer(0)
      for (j in idx[order(maf[idx], decreasing = TRUE)]) {
        # a locus that can not be estimated has no r2 with any locus: it is
        # kept, or removed with `remove`
        if (!est[j]) {
          if (!remove) kept <- c(kept, j)
          next
        }
        linked <- FALSE
        for (k in kept[abs(coord[kept] - coord[j]) <= size]) {
          if (!est[k]) next
          shared <- !is.na(geno[, j]) & !is.na(geno[, k])
          nj <- sum(shared)
          if (nj < min_shared) {
            linked <- remove
          } else {
            ej <- e_mat[shared, j] - mean(e_mat[shared, j])
            ek <- e_mat[shared, k] - mean(e_mat[shared, k])
            vj <- sum(ej^2)
            vk <- sum(ek^2)
            if (vj <= 1e-11 * nj || vk <= 1e-11 * nj) {
              linked <- FALSE
            } else {
              r2 <- sum(ej * ek)^2 / (vj * vk)
              linked <- r2 > 0.2
            }
          }
          if (linked) break
        }
        if (!linked) kept <- c(kept, j)
      }
      ref[kept] <- TRUE
    }
    ref
  }

  ref_50kb <- clump_adj_ref(loci$chromosome, loci$position, 50000)
  expect_identical(
    loci_ld_clump(ld_gt, thr_r2 = 0.2, size = 50, pca = pca, n_pca = 2,
                  n_cores = 1),
    ref_50kb
  )
  expect_identical(
    loci_ld_clump(ld_gt, thr_r2 = 0.2, size = 50, pca = pca, n_pca = 2,
                  n_cores = 2),
    ref_50kb
  )
  expect_identical(
    loci_ld_clump(ld_gt, thr_r2 = 0.2, size = 50, pca = u_mat, n_cores = 1),
    ref_50kb
  )

  # min_shared and insufficient on incomplete pairs
  ref_keep <- clump_adj_ref(
    loci$chromosome, loci$position, 50000, min_shared = 35, remove = FALSE
  )
  ref_rem <- clump_adj_ref(
    loci$chromosome, loci$position, 50000, min_shared = 35, remove = TRUE
  )
  expect_false(identical(ref_keep, ref_rem))
  expect_identical(
    loci_ld_clump(ld_gt, thr_r2 = 0.2, size = 50, min_shared = 35,
                  pca = pca, n_pca = 2, n_cores = 2),
    ref_keep
  )
  expect_identical(
    loci_ld_clump(ld_gt, thr_r2 = 0.2, size = 50, min_shared = 35,
                  insufficient = "remove", pca = pca, n_pca = 2, n_cores = 2),
    ref_rem
  )

  # A locus genotyped in too few individuals to fit the regression (rs2: 3,
  # with q = 3) is removed itself with insufficient = "remove", rather than
  # the loci compared with it (rs1 and rs3, 80 kb apart, are not compared
  # with each other): as the most important locus (highest MAF), it used to
  # be kept, and to remove both of them
  sparse_gt <- gen_tibble(
    x = cbind(
      c(0, 0, 1, 0, 1, 0, 0, 1, 0, 1),
      c(0, 1, 2, rep(NA, 7)),
      c(1, 0, 0, 1, 0, 0, 1, 0, 0, 0)
    ),
    indiv_meta = data.frame(id = paste0("i", 1:10), population = "p"),
    loci = data.frame(
      name = c("rs1", "rs2", "rs3"),
      chromosome = "1",
      position = c(1L, 40001L, 80001L),
      genetic_dist = 0,
      allele_ref = "A",
      allele_alt = "T"
    ),
    backingfile = tempfile("sparse_clump_"),
    quiet = TRUE
  )
  u2 <- cbind(seq(-1, 1, length.out = 10), c(rep(1, 5), rep(-1, 5)))
  for (nc in 1:2) {
    expect_identical(
      loci_ld_clump(sparse_gt, thr_r2 = 0.2, size = 50, pca = u2,
                    insufficient = "keep", n_cores = nc),
      c(TRUE, TRUE, TRUE)
    )
    expect_identical(
      loci_ld_clump(sparse_gt, thr_r2 = 0.2, size = 50, pca = u2,
                    insufficient = "remove", n_cores = nc),
      c(TRUE, FALSE, TRUE)
    )
  }

  # Many small contigs (including single-locus contigs) on the parallel small
  # chromosome path
  contig_gt <- ld_gt
  contigs <- as.character(c(1:10, rep(11:48, each = 5)))
  show_loci(contig_gt)$chromosome <- contigs
  ref_contigs <- clump_adj_ref(contigs, loci$position, 50000)
  for (nc in 1:2) {
    expect_identical(
      loci_ld_clump(contig_gt, thr_r2 = 0.2, size = 50, pca = pca, n_pca = 2,
                    n_cores = nc),
      ref_contigs
    )
  }

  # SNP-count window (use_positions = FALSE), exclude, and grouped_gen_tbl
  ref_snpwin <- clump_adj_ref(
    loci$chromosome, seq_len(ncol(geno)), 8
  )
  expect_identical(
    loci_ld_clump(ld_gt, thr_r2 = 0.2, size = 8, use_positions = FALSE,
                  pca = pca, n_pca = 2, n_cores = 2),
    ref_snpwin
  )
  excl <- c(2L, 7L, 15L)
  keep_excl_logical <- loci_ld_clump(
    ld_gt, thr_r2 = 0.2, size = 50, exclude = excl,
    pca = pca, n_pca = 2, n_cores = 1
  )
  expect_false(any(keep_excl_logical[excl]))
  # excluded loci do not remove others: the other loci kept are those of
  # clumping without the excluded loci
  expect_identical(
    keep_excl_logical[-excl],
    loci_ld_clump(select_loci(ld_gt, -dplyr::all_of(excl)), thr_r2 = 0.2,
                  size = 50, pca = pca, n_pca = 2, n_cores = 1)
  )
  expect_identical(
    which(keep_excl_logical),
    loci_ld_clump(ld_gt, thr_r2 = 0.2, size = 50, exclude = excl,
                  pca = pca, n_pca = 2, return_id = TRUE, n_cores = 2)
  )
  grp_gt <- ld_gt
  grp_gt$population <- rep(c("p1", "p2"), length.out = nrow(grp_gt))
  grp_gt <- dplyr::group_by(grp_gt, population)
  expect_identical(
    loci_ld_clump(grp_gt, thr_r2 = 0.2, size = 50, pca = pca, n_pca = 2,
                  n_cores = 1),
    ref_50kb
  )

  # Validation errors (gen_tibble, vctrs_bigSNP, gt_admix, and q_matrix IDs)
  reordered_gt <- ld_gt[rev(seq_len(nrow(ld_gt))), ]
  expect_error(
    loci_ld_clump(reordered_gt, thr_r2 = 0.2, pca = pca),
    "do not correspond to those in 'pca'"
  )
  expect_error(
    reordered_gt %>% select_loci_if(
      loci_ld_clump(genotypes, thr_r2 = 0.2, pca = pca)
    ),
    "do not correspond to those in 'pca'"
  )
  q_raw <- cbind(seq(0.1, 0.9, length.out = nrow(ld_gt)))
  q_raw <- cbind(q_raw, 1 - q_raw)
  adm_obj <- structure(
    list(k = 2L, Q = list(q_matrix(q_raw)), id = ld_gt$id),
    class = c("gt_admix", "list")
  )
  expect_error(
    loci_ld_clump(ld_gt, thr_r2 = 0.2, pca = adm_obj),
    "get_q_matrix\\(\\)"
  )
  q_obj <- get_q_matrix(adm_obj, k = 2, run = 1)
  expect_error(
    loci_ld_clump(reordered_gt, thr_r2 = 0.2, pca = q_obj),
    "do not correspond to those in 'pca'"
  )
  # ids changed with mutate() (the names of the genotypes keep the old ids)
  # are those of a PCA run afterwards
  new_id_gt <- load_example_gt("gen_tbl") %>% mutate(id = paste0("new_", id))
  new_id_pca <- gt_pca(new_id_gt, k = 2, n_cores = 1)
  expect_identical(
    loci_ld_clump(new_id_gt, thr_r2 = 0.2, pca = new_id_pca, n_cores = 1),
    loci_ld_clump(new_id_gt, thr_r2 = 0.2, pca = unname(new_id_pca$u),
                  n_cores = 1)
  )
  expect_error(
    loci_ld_clump(ld_gt, thr_r2 = 0.2, n_pca = 2),
    "'n_pca' can only be used when 'pca' is supplied"
  )
})


test_that("ancestry-adjusted clumping matches PCAone", {
  pcaone_dir <- test_path("testdata", "pcaone_ld")
  p_gt <- gen_tibble(
    file.path(pcaone_dir, "pcaone_ld.bed"),
    backingfile = tempfile("pcaone_cl_"),
    quiet = TRUE
  )
  eigvecs <- as.matrix(utils::read.table(file.path(pcaone_dir, "pcs.eigvecs")))
  tpg_pca <- gt_pca(p_gt, k = 5, n_cores = 1)
  assoc <- utils::read.table(
    file.path(pcaone_dir, "assoc.tsv"), header = TRUE
  )
  s_score <- -log10(assoc$P[match(loci_names(p_gt), assoc$SNP)])

  settings <- list(
    list("clump_w15kb_r02.in", 15, 0.2),
    list("clump_w40kb_r05.in", 40, 0.5)
  )
  for (s in settings) {
    # (sorted in the C locale, whatever the collation of the session)
    expected_in <- sort(
      readLines(file.path(pcaone_dir, s[[1]])), method = "radix"
    )
    for (nc in 1:2) {
      keep_eig <- loci_ld_clump(
        p_gt, S = s_score, thr_r2 = s[[3]], size = s[[2]],
        pca = eigvecs, n_pca = 3, n_cores = nc
      )
      keep_tpg <- loci_ld_clump(
        p_gt, S = s_score, thr_r2 = s[[3]], size = s[[2]],
        pca = tpg_pca, n_pca = 3, n_cores = nc
      )
      expect_identical(
        sort(loci_names(p_gt)[keep_eig], method = "radix"), expected_in
      )
      expect_identical(
        sort(loci_names(p_gt)[keep_tpg], method = "radix"), expected_in
      )
    }
  }
})
