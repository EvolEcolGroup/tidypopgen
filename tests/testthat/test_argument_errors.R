# Wrong arguments should give clear errors, rather than errors from the
# functions that they are passed to (or wrong results).

error_gt <- function() {
  set.seed(31)
  geno <- matrix(rbinom(12 * 30, 2, 0.5), 12)
  suppressMessages(gen_tibble(
    geno,
    loci = data.frame(
      name = paste0("l", 1:30), chromosome = rep(1:3, each = 10),
      position = rep(1:10, 3) * 1000L, genetic_dist = 0,
      allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = data.frame(
      id = paste0("i", 1:12), population = rep(c("a", "b", "c"), each = 4)
    ),
    backingfile = tempfile("err_"), quiet = TRUE
  ))
}

test_that("Q and P matrices are extracted with valid k and run", {
  q <- matrix(c(0.2, 0.8, 0.5, 0.5), 2, byrow = TRUE)
  adm <- structure(
    list(k = 2, Q = list(q), P = list(matrix(0.5, 3, 2))),
    class = c("gt_admix", "list")
  )
  for (get_matrix in list(get_q_matrix, get_p_matrix)) {
    expect_error(get_matrix(adm, k = "2", run = 1), "'k' must be a single")
    expect_error(get_matrix(adm, k = 1:2, run = 1), "'k' must be a single")
    expect_error(get_matrix(adm, k = 2, run = 1.5), "'run' must be a single")
    expect_error(get_matrix(adm, k = 2, run = NA), "'run' must be a single")
  }
  # a plain matrix is returned as a q_matrix
  expect_s3_class(get_q_matrix(adm, k = 2, run = 1), "q_matrix")
  expect_output(summary(adm), "$P for P matrices", fixed = TRUE)
  adm$P <- NULL
  adm$G <- list(matrix(0.5, 3, 2))
  expect_output(summary(adm), "$G for G matrices", fixed = TRUE)
})

test_that("clustering and DAPC check their arguments", {
  test_gt <- error_gt()
  pca <- suppressMessages(gt_pca(test_gt, k = 4))
  for (k_clusters in list(0, 1:3, 1.5, "2", NA)) {
    expect_error(
      gt_cluster_pca(pca, n_pca = 3, k_clusters = k_clusters),
      "'k_clusters' should be either"
    )
  }
  expect_error(
    gt_cluster_pca(pca, n_pca = 3, k_clusters = c(1, 13)),
    "cannot exceed the number of individuals \\(12\\)"
  )
  nobody <- pca
  nobody$u <- nobody$u[0, , drop = FALSE]
  expect_error(
    gt_cluster_pca(nobody, n_pca = 3, k_clusters = 1), "at least one individual"
  )
  pop <- factor(test_gt$population)
  expect_error(gt_dapc(pca, pop = factor(rep("a", 12))), "at least 2 non-empty")
  expect_error(gt_dapc(pca, pop = pop, n_pca = 1.5), "'n_pca' must be")
  expect_error(gt_dapc(pca, pop = pop, n_da = 0), "'n_da' must be")
  dapc <- gt_dapc(pca, pop = pop, n_pca = 3)
  expect_error(augment(dapc, k = 10), "'k' must be an integer between 1 and 2")
})

test_that("the best number of clusters needs enough values of k", {
  make_clusters <- function(stat) {
    structure(
      list(clusters = list(
        method = "kmeans", n_pca = 2, k = seq_along(stat), WSS = stat,
        AIC = stat, BIC = stat, groups = lapply(seq_along(stat), seq_len)
      )),
      class = c("gt_cluster_pca", "gt_pca")
    )
  }
  best_k <- function(stat, criterion) {
    gt_cluster_pca_best_k(make_clusters(stat),
      stat = "BIC", criterion = criterion, quiet = TRUE
    )$best_k
  }
  expect_error(best_k(numeric(0), "min"), "does not contain any clustering")
  expect_error(best_k(5, "goesup"), "at least 2 values of k")
  expect_error(best_k(c(5, 4), "diffNgroup"), "at least 3 values of k")
  expect_error(best_k(c(5, 4), "smoothNgoesup"), "at least 3 values of k")
  # a statistic that goes down, then up
  for (criterion in c("min", "goesup", "smoothNgoesup")) {
    expect_equal(best_k(c(9, 5, 3, 5, 9), criterion), 3, ignore_attr = TRUE)
  }
  # one that never goes up: its lowest value, with a warning
  for (criterion in c("goesup", "smoothNgoesup")) {
    expect_warning(k <- best_k(c(9, 7, 5, 3), criterion), "does not increase")
    expect_equal(k, 4, ignore_attr = TRUE)
  }
  # one that is constant
  expect_equal(best_k(c(5, 5, 5), "goodfit"), 1, ignore_attr = TRUE)
})

test_that("PCA functions check k and the chromosomes", {
  test_gt <- error_gt()
  expect_error(
    suppressWarnings(gt_pca_autoSVD(test_gt, k = 2.5)),
    "'k' must be a positive integer"
  )
  expect_error(
    gt_pca(select_loci(test_gt, 1:3), k = 5), "cannot be larger than the number"
  )
  loci <- show_loci(test_gt)
  loci$chromosome <- as.character(loci$chromosome)
  loci$chromosome[1] <- NA
  attr(test_gt$genotypes, "loci") <- loci
  expect_error(
    suppressWarnings(gt_pca_autoSVD(test_gt, k = 2)),
    "missing values in chromosome"
  )
})

test_that("other functions check their arguments", {
  test_gt <- error_gt()
  for (threshold in list("third", NA, c(0.1, 0.2), Inf, TRUE)) {
    expect_error(
      qc_report_indiv(test_gt, kings_threshold = threshold),
      "kings_threshold must be a numeric or one of"
    )
  }
  expect_error(
    loci_ld_clump(test_gt, thr_r2 = 0.2, size = -1),
    "'size' should be a positive finite number"
  )
  grouped <- dplyr::group_by(test_gt, population)
  sharing <- pairwise_allele_sharing(test_gt, as_matrix = TRUE)
  expect_error(
    pop_fst(grouped, allele_sharing_mat = as.data.frame(sharing)),
    "must be a numeric matrix"
  )
  renamed <- sharing
  colnames(renamed) <- rev(colnames(renamed))
  expect_error(
    pop_fst(grouped, allele_sharing_mat = renamed), "colnames of allele_sharing"
  )
  expect_equal(
    pop_fis(grouped, method = "WG17", allele_sharing_mat = sharing),
    pop_fis(grouped, method = "WG17")
  )
  geno <- matrix(0, 2, 2)
  loci <- data.frame(
    name = c("a", "b"), chromosome = 1, position = 1:2, genetic_dist = 0,
    allele_ref = "A", allele_alt = "G"
  )
  for (ploidy in list("2", numeric(0), 1.5, -1)) {
    expect_error(
      gen_tibble(geno,
        loci = loci, indiv_meta = data.frame(id = 1:2), ploidy = ploidy,
        backingfile = tempfile(), quiet = TRUE
      ),
      "ploidy"
    )
  }
})

test_that("gt_as_genind() needs individuals and loci", {
  skip_if_not_installed("adegenet")
  test_gt <- error_gt()
  no_loci <- select_loci(test_gt, -dplyr::everything())
  for (empty in list(no_loci, test_gt[0, ])) {
    expect_error(gt_as_genind(empty), "at least one individual and one locus")
  }
})

test_that("gt_load() checks where to reattach the genotypes", {
  test_gt <- error_gt()
  file <- gt_save(test_gt, file_name = tempfile(fileext = ".gt"), quiet = TRUE)
  expect_error(gt_load(file[1], reattach_to = ""), "single non-empty file path")
  expect_error(gt_load(file[1], reattach_to = 1), "single non-empty file path")
  alone <- tempfile(fileext = ".rds")
  saveRDS(1, alone)
  expect_error(gt_load(file[1], reattach_to = alone), "bk does not exist")
})

test_that("elements of a matrix with integer names are replaced", {
  mat <- matrix_int_names(matrix(1:6, 3), row_names = 11:13)
  expect_error(mat[1, , i_names = 1L] <- 0, "either i or i_names, not both")
  expect_error(mat[, 1, j_names = 1L] <- 0, "either j or j_names, not both")
})

test_that("the vcfR parser checks the variants, samples and ploidy", {
  skip_if_not_installed("vcfR")
  one_locus <- function(alt) {
    data.frame(chrom = "1", pos = 100, id = "v1", ref = "A", alt = alt)
  }
  read_vcf <- function(vcf, parser) {
    gen_tibble(vcf,
      backingfile = tempfile("bad_"), quiet = TRUE, parser = parser
    )
  }
  multi <- write_merge_vcf(
    c("i1", "i2"), one_locus("C,G"), matrix(c("0/1", "0/2"), 1)
  )
  ploid <- paste(rep("0", 254), collapse = "/")
  high <- write_merge_vcf(
    c("i1", "i2"), one_locus("C"), matrix(c(ploid, ploid), 1)
  )
  no_loci <- tempfile(fileext = ".vcf")
  writeLines(grep("^#", readLines(high), value = TRUE), no_loci)
  for (parser in c("cpp", "vcfR")) {
    expect_error(suppressWarnings(read_vcf(multi, parser)), "no biallelic SNPs")
    expect_error(read_vcf(no_loci, parser), "no biallelic SNPs")
    expect_error(read_vcf(high, parser), "ploidy larger than 253")
  }
})

test_that("gt_admixture() passes its arguments to ADMIXTURE", {
  skip_on_os("windows")
  # a program that writes its arguments, and files as those of ADMIXTURE
  bin <- tempfile("bin_")
  dir.create(bin)
  writeLines(c(
    "#!/bin/sh",
    "stem=$(basename \"$1\" .bed)",
    "for i in 1 2 3 4 5 6 7 8 9 10 11 12; do echo '0.4 0.6'; done > $stem.$2.Q",
    "for i in $(seq 30); do echo '0.1 0.9'; done > $stem.$2.P",
    "echo \"Arguments: $*\"",
    "echo 'Loglikelihood: -12.5'",
    "echo 'CV error (K=2): 0.5'"
  ), file.path(bin, "admixture"))
  Sys.chmod(file.path(bin, "admixture"), "0755")
  old_path <- Sys.getenv("PATH")
  on.exit(Sys.setenv(PATH = old_path))
  Sys.setenv(PATH = paste(bin, old_path, sep = .Platform$path.sep))
  outdir <- tempfile("adm_")
  dir.create(outdir)
  adm <- gt_admixture(error_gt(),
    k = 2, n_runs = 2, crossval = TRUE, n_cores = 2, seed = c(7, 8),
    conda_env = "none", out = outdir
  )
  expect_equal(adm$k, c(2, 2))
  expect_equal(adm$loglik, c(-12.5, -12.5))
  expect_equal(adm$cv, c(0.5, 0.5))
  expect_length(adm$Q, 2)
  expect_equal(dim(get_p_matrix(adm, k = 2, run = 2)), c(30, 2))
  expect_match(adm$log[[1]][1], "[.]bed 2 --cv -j2 -s 7$")
  expect_match(adm$log[[2]][1], "[.]bed 2 --cv -j2 -s 8$")
  expect_length(list.files(outdir, pattern = "2[.]rep[12][.][QP]$"), 4)
})
