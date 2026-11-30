# limit number of threads for tests
data.table::setDTthreads(2)
if (rlang::is_installed("RhpcBLASctl")) {
  RhpcBLASctl::blas_set_num_threads(2)
  RhpcBLASctl::omp_set_num_threads(2)
}

bed_file <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
missing_gt <- gen_tibble(
  bed_file,
  backingfile = tempfile("missing_"),
  quiet = TRUE
)
missing_gt <- gt_impute_simple(missing_gt, method = "mode")
# the PCA of the imputed genotypes
gt_set_imputed(missing_gt, set = TRUE)
missing_pca <- missing_gt %>% gt_pca(n_cores = 2)
gt_set_imputed(missing_gt, set = FALSE)

test_that("gt_pcadapt works on gt_pca object", {
  missing_pcadapt <- gt_pcadapt(missing_gt, missing_pca, k = 3)
  expect_true((inherits(missing_pcadapt, "gt_pcadapt")))
  # with a PCA of imputed genotypes, the imputed genotypes are used (none is
  # missing, so every locus is tested, even with max_missing = 0), and the
  # gen_tibble is left as it was (not set to use them)
  expect_false(gt_uses_imputed(missing_gt))
  imputed_pcadapt <- gt_pcadapt(missing_gt, missing_pca, k = 3, max_missing = 0)
  expect_false(anyNA(imputed_pcadapt$score))
  expect_identical(imputed_pcadapt$score, missing_pcadapt$score)
  expect_false(gt_uses_imputed(missing_gt))
})

test_that("gt_pcadapt with a PCA of missing genotypes", {
  # a PCA that compared individuals over the loci genotyped in both
  pairwise_pca <- missing_gt %>% gt_pca(k = 3, n_cores = 2)
  expect_true(attr(pairwise_pca, "missing"))
  pairwise_pcadapt <- gt_pcadapt(missing_gt, pairwise_pca, k = 1)
  # each locus is tested on the individuals genotyped at it (not on the
  # imputed genotypes of missing_gt): with k = 1, the statistic is the
  # squared deviation from the median of the t-score of the regression of the
  # genotypes on the scores
  expect_false(gt_uses_imputed(missing_gt))
  geno <- show_genotypes(missing_gt)
  u <- pairwise_pca$u[, 1]
  t_scores <- apply(geno, 2, function(g) {
    obs <- !is.na(g)
    r <- stats::cor(g[obs], u[obs])
    r * sqrt((sum(obs) - 2) / (1 - r^2))
  })
  expect_equal(
    pairwise_pcadapt$score,
    (t_scores - stats::median(t_scores))^2
  )
  # loci with the same genotype in every individual genotyped are named
  het_gt <- gen_tibble(
    x = rbind(
      c(2, 1, 0, 1, 1, 1), c(0, 1, 2, 0, 1, NA), c(1, 2, 0, 1, 0, 1),
      c(2, 0, 1, 2, 1, 1), c(0, 2, 1, 0, 2, NA), c(1, 1, 2, 2, 0, 1),
      c(2, 0, 0, 1, 2, 1), c(0, 1, 1, 0, 1, 1)
    ),
    indiv_meta = data.frame(
      id = paste0("ind", 1:8), population = rep(c("a", "b"), each = 4)
    ),
    loci = data.frame(
      name = paste0("rs", 1:6), chromosome = 1, position = 1:6 * 100,
      genetic_dist = 0, allele_ref = "A", allele_alt = "T"
    ),
    backingfile = tempfile(), quiet = TRUE
  )
  het_pca <- gt_pca(het_gt, k = 2, n_cores = 1)
  expect_error(
    gt_pcadapt(het_gt, het_pca, k = 2),
    "1 loci are monomorphic or heterozygous in every individual \\(genotyped"
  )
  # also with k = 1, where snp_pcadapt() fails in its genomic control
  # (after warnings of its own)
  suppressWarnings(expect_error(
    gt_pcadapt(het_gt, het_pca, k = 1),
    "1 loci are monomorphic or heterozygous in every individual \\(genotyped"
  ))
})

test_that("gt_pcadapt gives the statistics of bigsnpr's snp_pcadapt()", {
  # (bigsnpr's check for missing values samples the whole backing matrix)
  withr::local_options(bigstatsr.check.args = FALSE)
  # with complete (here imputed) genotypes, the statistics are those of
  # bigsnpr (identical with the same compiler; the binary builds of bigsnpr,
  # e.g. on CI, can round the t-scores differently in the last bits)
  # (missing_gt is set back to its genotypes with missing values on leaving
  # local(), even if snp_pcadapt() fails)
  ref_imputed <- local({
    gt_set_imputed(missing_gt, set = TRUE)
    withr::defer(gt_set_imputed(missing_gt, set = FALSE))
    bigsnpr::snp_pcadapt(
      attr(missing_gt$genotypes, "fbm"),
      U.row = missing_pca$u[, 1:3],
      ind.row = vctrs::vec_data(missing_gt$genotypes),
      ind.col = show_loci(missing_gt)$big_index
    )
  })
  expect_false(gt_uses_imputed(missing_gt))
  imputed_pcadapt <- gt_pcadapt(missing_gt, missing_pca, k = 3)
  expect_equal(imputed_pcadapt$score, ref_imputed$score, tolerance = 1e-12)
  expect_equal(
    stats::predict(imputed_pcadapt), stats::predict(ref_imputed),
    tolerance = 1e-12
  )
  # with missing genotypes, individuals filtered and reordered (not
  # consecutive rows of the backing matrix) and loci reordered, they are
  # equal up to rounding (the sums of the t-scores are made in another
  # order)
  sub_gt <- missing_gt[c(20:1, 31:60, 200:150), ] %>%
    select_loci(c(400:1, 401:500)) %>%
    select_loci_if(loci_maf(genotypes) > 0.05)
  sub_pca <- gt_pca(sub_gt, k = 3, n_cores = 1)
  sub_pcadapt <- gt_pcadapt(sub_gt, sub_pca, k = 3, n_cores = 1)
  sub_ref <- bigsnpr::snp_pcadapt(
    attr(sub_gt$genotypes, "fbm"),
    U.row = sub_pca$u,
    ind.row = vctrs::vec_data(sub_gt$genotypes),
    ind.col = show_loci(sub_gt)$big_index
  )
  expect_equal(sub_pcadapt$score, sub_ref$score, tolerance = 1e-12)
  expect_equal(
    stats::predict(sub_pcadapt), stats::predict(sub_ref), tolerance = 1e-8
  )
  # the same with 2 cores, and with codes that are not all integers (an
  # unused byte decodes to a fractional dosage)
  expect_identical(
    gt_pcadapt(sub_gt, sub_pca, k = 3, n_cores = 2)$score, sub_pcadapt$score
  )
  fbm <- attr(sub_gt$genotypes, "fbm")
  code256 <- fbm$code256
  fbm$code256[256] <- 0.5
  dosage_pcadapt <- gt_pcadapt(sub_gt, sub_pca, k = 3, n_cores = 1)
  fbm$code256 <- code256
  expect_identical(dosage_pcadapt$score, sub_pcadapt$score)
})

test_that("the robust distance of gt_pcadapt is bigutilsr's", {
  skip_if_not_installed("bigutilsr")
  set.seed(1)
  # more rows than the sample of the medians of .dist_ogk() (8 x 16384), with
  # heavily tied values in the last column; an even, then an odd, number of
  # rows
  u <- cbind(
    stats::rnorm(140000), stats::rt(140000, df = 3),
    round(stats::rnorm(140000))
  )
  expect_identical(.dist_ogk(u, n_cores = 2), bigutilsr::dist_ogk(u))
  expect_identical(
    .dist_ogk(u[-1, 1:2], n_cores = 1), bigutilsr::dist_ogk(u[-1, 1:2])
  )
  # a column whose regular sample (every 8th row) holds only outliers: the
  # medians are found from all the values (in the buffer shared by the
  # workers)
  outl <- u[, 1]
  outl[seq(1, 140000, by = 8)] <- outl[seq(1, 140000, by = 8)] + 1000
  expect_identical(
    .dist_ogk(cbind(u[, 2], outl), n_cores = 2),
    bigutilsr::dist_ogk(cbind(u[, 2], outl))
  )
})

test_that("gt_pcadapt does not test loci with many missing genotypes", {
  set.seed(2)
  sim_gt <- gt_simulate_bn(n_indiv = c(10, 10, 10), n_loci = 200, fst = 0.2)
  sim_gt <- select_loci_if(sim_gt, loci_maf(genotypes) > 0.05)
  geno <- show_genotypes(sim_gt)
  # loci genotyped in 2 of the 30 individuals (fewer than 3, no t-score), in
  # 14 (more than half of the genotypes missing), in 15 (exactly half
  # missing, tested) and in 3, spread over the populations
  geno[-c(1, 11), 1] <- NA
  geno[-c(1:5, 11:15, 21:24), 2] <- NA
  geno[-c(1:5, 11:15, 21:25), 3] <- NA
  geno[-c(1, 11, 21), 4] <- NA
  # (all four are polymorphic among the individuals genotyped)
  geno[c(1, 11), 1:4] <- matrix(c(0, 2), nrow = 2, ncol = 4)
  miss_gt <- gen_tibble(geno,
    indiv_meta = sim_gt %>% select(id, population),
    loci = show_loci(sim_gt) %>% select(-big_index),
    backingfile = tempfile(), quiet = TRUE
  )
  miss_pca <- gt_pca(miss_gt, k = 4, n_cores = 1)
  # by default, the loci with more than half of their genotypes missing are
  # not tested, and get NA statistics
  miss_pcadapt <- gt_pcadapt(miss_gt, miss_pca, k = 2)
  sparse <- c(1L, 2L, 4L)
  expect_identical(which(is.na(miss_pcadapt$score)), sparse)
  expect_identical(
    which(is.na(miss_pcadapt$score)),
    which(loci_missingness(miss_gt) > 0.5)
  )
  # the other loci are tested as they would be on their own (the robust
  # distances and the genomic control are those of the loci tested)
  tested_gt <- select_loci_if(miss_gt, !is.na(miss_pcadapt$score))
  tested_pcadapt <- gt_pcadapt(tested_gt, miss_pca, k = 2)
  expect_identical(miss_pcadapt$score[-sparse], tested_pcadapt$score)
  expect_identical(
    stats::predict(miss_pcadapt)[-sparse], stats::predict(tested_pcadapt)
  )
  expect_true(all(is.na(stats::predict(miss_pcadapt)[sparse])))
  # with max_missing = 1, only the locus genotyped in fewer than 3
  # individuals is not tested (the t-scores are of simple regressions on each
  # component: 3 individuals are enough, whatever k)
  all_pcadapt <- gt_pcadapt(miss_gt, miss_pca, k = 2, max_missing = 1)
  expect_identical(which(is.na(all_pcadapt$score)), 1L)
  # the plots leave the loci not tested out
  expect_s3_class(
    ggplot2::ggplot_build(autoplot(miss_pcadapt, type = "qq")),
    "ggplot_built"
  )
  expect_s3_class(
    ggplot2::ggplot_build(autoplot(miss_pcadapt, type = "manhattan")),
    "ggplot_built"
  )
  # max_missing is checked
  expect_error(
    gt_pcadapt(miss_gt, miss_pca, k = 2, max_missing = 2),
    "'max_missing' should be a number between 0 and 1"
  )
})

test_that("gt_pcadapt names the right loci when some are not tested", {
  set.seed(4)
  sim_gt <- gt_simulate_bn(n_indiv = c(10, 10, 10), n_loci = 60, fst = 0.2)
  sim_gt <- select_loci_if(sim_gt, loci_maf(genotypes) > 0.05)
  geno <- show_genotypes(sim_gt)
  # a missing genotype at every locus
  geno[cbind(
    (seq_len(ncol(geno)) - 1) %% nrow(geno) + 1, seq_len(ncol(geno))
  )] <- NA
  # locus 1 genotyped in 3 individuals (not tested), and locus 2 with the
  # same genotype in every individual genotyped (it can not be tested)
  geno[-c(1, 11, 21), 1] <- NA
  geno[!is.na(geno[, 2]), 2] <- 0
  test_gt <- gen_tibble(geno,
    indiv_meta = sim_gt %>% select(id, population),
    loci = show_loci(sim_gt) %>% select(-big_index),
    backingfile = tempfile(), quiet = TRUE
  )
  test_pca <- gt_pca(test_gt, k = 3, n_cores = 1)
  # the error names locus 2, which comes after a locus not tested
  expect_error(
    gt_pcadapt(test_gt, test_pca, k = 2),
    paste0("(e.g. ", loci_names(test_gt)[2], ")"),
    fixed = TRUE
  )
  # with max_missing = 0, no locus can be tested
  expect_error(
    gt_pcadapt(test_gt, test_pca, k = 2, max_missing = 0),
    "no locus is genotyped in enough individuals to be tested"
  )
})

test_that("gt_pcadapt checks that individuals match the pca", {
  # same individuals, in a different order
  rev_gt <- missing_gt[rev(seq_len(nrow(missing_gt))), ]
  expect_error(
    gt_pcadapt(rev_gt, missing_pca, k = 3),
    "the individuals in 'x' do not correspond to those in 'pca'"
  )
})

test_that("gt_pcadapt looks for missing genotypes only where they are used", {
  # the 133 complete loci of example-missing, without resaving the backing
  # matrix (where the other loci keep their missing genotypes)
  raw_gt <- gen_tibble(
    bed_file,
    backingfile = tempfile("missing_"),
    quiet = TRUE
  )
  complete_gt <- raw_gt %>% select_loci_if(loci_missingness(genotypes) == 0)
  complete_pca <- gt_pca(complete_gt, k = 3, n_cores = 1)
  # bigsnpr's check sampled the whole backing matrix, and stopped with
  # "You can't have missing values"
  set.seed(1)
  expect_s3_class(gt_pcadapt(complete_gt, complete_pca, k = 3), "gt_pcadapt")
  # with missing genotypes in the loci used (and no imputed genotypes), each
  # locus is tested on the individuals genotyped at it, as with a PCA of
  # missing genotypes (it stopped: "needs complete or imputed genotypes");
  # with k = 1, the statistic is the squared deviation from the median of the
  # t-score of the regression of the genotypes on the scores
  raw_pcadapt <- gt_pcadapt(raw_gt, complete_pca, k = 1)
  geno <- show_genotypes(raw_gt)
  u <- complete_pca$u[, 1]
  t_scores <- apply(geno, 2, function(g) {
    obs <- !is.na(g)
    r <- stats::cor(g[obs], u[obs])
    r * sqrt((sum(obs) - 2) / (1 - r^2))
  })
  expect_equal(raw_pcadapt$score, (t_scores - stats::median(t_scores))^2)
  # and max_missing applies (with 0, only the complete loci are tested)
  complete_only <- gt_pcadapt(raw_gt, complete_pca, k = 1, max_missing = 0)
  expect_identical(
    which(!is.na(complete_only$score)),
    which(loci_missingness(raw_gt) == 0)
  )
})

test_that("n_cores can be set", {
  expect_true(getOption("bigstatsr.check.parallel.blas"))
  one_core <- gt_pcadapt(missing_gt, missing_pca, k = 3, n_cores = 1)
  expect_true(getOption("bigstatsr.check.parallel.blas"))
  two_core <- gt_pcadapt(missing_gt, missing_pca, k = 3, n_cores = 2)
  expect_identical(one_core$score, two_core$score)
  expect_true(getOption("bigstatsr.check.parallel.blas"))
})

skip_if_not_installed("pcadapt")

test_that("gt_pcadapt 'U' error with heavily imputed SNPs", {
  vcf_path <-
    system.file("/extdata/anolis/punctatus_t70_s10_n46_filtered.recode.vcf.gz",
      package = "tidypopgen"
    )
  anolis <- gen_tibble(
    vcf_path,
    quiet = TRUE,
    backingfile = tempfile(),
    parser = "vcfR"
  )
  # remove monomorphic SNPs
  anolis <- anolis %>% select_loci_if(loci_maf(genotypes) > 0.3)
  # update backingfile
  anolis <- gt_update_backingfile(anolis, quiet = TRUE)
  # impute
  anolis <- gt_impute_simple(anolis, method = "mode")
  # set imputed to TRUE (just to be sure)
  gt_set_imputed(anolis, TRUE)
  # test pca
  anolis_pca <- gt_pca(anolis, method = "random", n_cores = 1)
  # fails in gt_pcadapt (snp_pcadapt() reported "You can't have missing
  # values in 'U'"): the loci heterozygous in every individual are found
  expect_error(
    gt_pcadapt(anolis, anolis_pca, k = 2),
    "27 loci are monomorphic or heterozygous in every individual"
  )

  # double check our data is imputed (no missingness)
  expect_true(gt_has_imputed(anolis))
  expect_true(inherits(attributes(anolis$genotypes)$fbm, "FBM.code256"))
  # double check the pca scores do not contain NA's
  expect_false(any(is.na(anolis_pca$u)))

  # Now we write the same data out as a bed file
  path <- file.path(tempdir(), "anolis_plink")
  gt_as_plink(anolis, file = path)
  library(pcadapt)
  filename <- read.pcadapt(paste0(path, ".bed"), type = "bed")
  # and pcadapt works on this bed file
  # (although, this uses pcadapt, while our function uses snp_pcadapt)
  x <- pcadapt::pcadapt(input = filename, K = 2)
  expect_true(inherits(x, "pcadapt"))

  # next, we used bigsnpr:::multiLinReg directly to generate the tscores object
  # this shows that NA's are introduced
  # we find NA-causing SNPs from tscores
  # [1]   36   85  182  184  197  265  381  411  471  472  473  530  576  706
  # 713  762  823  846  854  855  856
  # [22]  873  878  886 1002 1073 1081
  # and write these as a vector to remove
  snps_to_remove <- c(
    36, 85, 182, 184, 197, 265, 381, 411, 471, 472, 473, 530, 576, 706,
    713, 762, 823, 846, 854, 855, 856,
    873, 878, 886, 1002, 1073, 1081
  )
  anolis_bad_snps <- anolis %>% select_loci(all_of(snps_to_remove))
  # all of these SNPs have a MAF of 0.5 (imputed)
  loci_maf(anolis_bad_snps)
  gt_set_imputed(anolis_bad_snps, TRUE)
  show_genotypes(anolis_bad_snps)

  # remove these SNPs
  anolis <- anolis %>% select_loci(-all_of(snps_to_remove))
  # check MAF is sensible
  loci_maf(anolis)
  # update backingfile
  anolis <- gt_update_backingfile(anolis, quiet = TRUE)
  # test pca
  anolis_pca <- gt_pca(anolis, method = "random", n_cores = 1)
  # and now it works
  anolis_pcadapt <- gt_pcadapt(anolis, anolis_pca, k = 2)
  expect_true(inherits(anolis_pcadapt, "gt_pcadapt"))
})

test_that("gt_pcadapt refuses data that are not diploid or pseudohaploid", {
  # a dosage of 3 would be read as missing (the code 3 is a missing genotype
  # for diploids, as in bigsnpr)
  tetra_gt <- gen_tibble(
    x = matrix(c(4, 3, NA, 1, 0, 2, 1, 4, 2, 2, 3, 0), nrow = 3, byrow = TRUE),
    loci = data.frame(
      name = paste0("rs", 1:4), chromosome = 1L, position = 1:4 * 100L,
      genetic_dist = 0, allele_ref = "A", allele_alt = "T"
    ),
    indiv_meta = data.frame(id = c("t1", "t2", "t3"), population = "popA"),
    ploidy = 4,
    quiet = TRUE,
    backingfile = tempfile()
  )
  expect_error(
    gt_pcadapt(tetra_gt, missing_pca, k = 2),
    "only works on diploid or pseudohaploid data"
  )
})
