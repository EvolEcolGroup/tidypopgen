# Results of the compiled kernels against independent calculations in R, for
# data that reach the parts of the kernels that the other tests do not.

make_ref_gt <- function(geno, chromosome = "1", sex = NULL, ...) {
  n_loci <- ncol(geno)
  indiv_meta <- data.frame(id = paste0("i", seq_len(nrow(geno))))
  indiv_meta$sex <- sex
  suppressMessages(gen_tibble(
    geno,
    loci = data.frame(
      name = paste0("l", seq_len(n_loci)), chromosome = chromosome,
      position = seq_len(n_loci) * 1000L, genetic_dist = 0,
      allele_ref = "A", allele_alt = "G"
    ),
    indiv_meta = indiv_meta, backingfile = tempfile("ref_"), quiet = TRUE, ...
  ))
}

# the exact test of Graffelman & Weir (2016) from the log-probabilities of all
# the tables with the same margins. Probabilities are relative to that of the
# observed table, so that tiny p-values do not underflow.
ref_hwe_x <- function(female, male, mid_p) {
  nf <- sum(female)
  nm <- sum(male)
  n_a <- 2 * female[1] + female[2] + male[1]
  lp <- function(ma, het) {
    faa <- (n_a - ma - het) / 2
    het * log(2) - lfactorial(ma) - lfactorial(nm - ma) - lfactorial(faa) -
      lfactorial(het) - lfactorial(nf - faa - het)
  }
  lp_all <- unlist(lapply(max(0, n_a - 2 * nf):min(nm, n_a), function(ma) {
    nfa <- n_a - ma
    lp(ma, seq(nfa %% 2, min(nfa, 2 * nf - nfa), by = 2))
  }))
  lp_obs <- lp(male[1], female[2])
  rel <- lp_all - lp_obs
  tail_p <- sum(exp(rel[rel <= 1e-9]))
  tie_p <- sum(exp(rel[abs(rel) <= 1e-9]))
  log_total <- max(lp_all) + log(sum(exp(lp_all - max(lp_all))))
  (tail_p - if (mid_p) tie_p / 2 else 0) * exp(lp_obs - log_total)
}

test_that("loci_hwe on X is exact for common, rare and extreme tables", {
  set.seed(11)
  n_f <- 400
  n_m <- 250
  n_loci <- 90
  # allele frequencies of females and males, and inbreeding, from none to a
  # complete lack (or excess) of heterozygotes
  freq_f <- c(runif(50, 0.02, 0.98), rep(0.5, 20), runif(20, 0.3, 0.7))
  freq_m <- c(freq_f[1:50], runif(20), freq_f[71:90])
  f_is <- c(
    rep(0, 25), runif(25, -0.2, 0.9), rep(0, 20), rep(c(1, -0.95), 10)
  )
  geno <- vapply(seq_len(n_loci), function(j) {
    p <- freq_f[j]
    h <- max(0, min(1, 2 * p * (1 - p) * (1 - f_is[j])))
    hom <- pmax(0, c(1 - p, p) - h / 2)
    female <- sample(0:2, n_f, replace = TRUE, prob = c(hom[1], h, hom[2]))
    male <- 2 * rbinom(n_m, 1, freq_m[j])
    g <- c(female, male)
    g[runif(n_f + n_m) < 0.05 * (j %% 3)] <- NA
    g
  }, numeric(n_f + n_m))
  sex <- rep(c("female", "male"), c(n_f, n_m))
  test_gt <- make_ref_gt(geno, chromosome = "X", sex = sex)
  for (mid_p in c(FALSE, TRUE)) {
    expected <- apply(geno, 2, function(g) {
      ref_hwe_x(
        tabulate(g[sex == "female"] + 1, 3),
        tabulate(g[sex == "male"] / 2 + 1, 2), mid_p
      )
    })
    observed <- loci_hwe(test_gt, mid_p = mid_p)
    # (relative differences, as p-values go from 1 down to less than 1e-100)
    expect_lt(min(expected), 1e-100)
    expect_gt(max(expected), 0.9)
    expect_lt(max(abs(observed / expected - 1)), 1e-8)
    expect_identical(loci_hwe(test_gt, mid_p = mid_p, n_cores = 2), observed)
  }
})

test_that("LD with pseudohaploids on X agrees with R, with and without PCA", {
  # females and males, some of each pseudohaploid (with homozygotes only), on
  # autosomes and X, with few and many missing genotypes
  set.seed(12)
  n <- 150
  sex <- rep(c("female", "male"), length.out = n)
  pcs <- matrix(rnorm(n * 2), n)
  # the squared correlation of (residual) dosages, in which the variance of
  # the pseudohaploids is halved (only that of females on X, where males have
  # one allele whether pseudohaploid or not)
  ref_r2 <- function(a, b, pseudo, adjust) {
    residuals_of <- function(v) {
      ok <- !is.na(v)
      if (adjust) v[ok] <- residuals(lm(v[ok] ~ pcs[ok, ]))
      v
    }
    a <- residuals_of(a)
    b <- residuals_of(b)
    ok <- !is.na(a) & !is.na(b)
    a <- a[ok] - mean(a[ok])
    b <- b[ok] - mean(b[ok])
    w <- ifelse(pseudo[ok], 0.5, 1)
    min(1, sum(a * b)^2 / (sum(w * a^2) * sum(w * b^2)))
  }
  pairs <- rbind(rep(1:5, each = 5), rep(6:10, 5))
  for (which_pseudo in c("females", "some", "all")) {
    for (chromosome in c("1", "X")) {
      for (missing in c(0.02, 0.7)) {
        pseudo <- switch(which_pseudo,
          females = sex == "female",
          some = seq_len(n) %% 3 == 0,
          all = rep(TRUE, n)
        )
        base <- matrix(rbinom(n * 2, 2, 0.4), n)
        geno <- base[, rep(1:2, 5)]
        noise <- runif(length(geno)) < 0.3
        geno[noise] <- rbinom(sum(noise), 2, 0.5)
        one_allele <- pseudo | (chromosome == "X" & sex == "male")
        geno[one_allele, ] <- 2 * (geno[one_allele, ] > 0)
        geno[runif(length(geno)) < missing] <- NA
        test_gt <- make_ref_gt(geno, chromosome = chromosome, sex = sex)
        locus_class <- indiv_mode <- NULL
        if (chromosome == "X") {
          plan <- .sex_class_plan(test_gt$genotypes,
            non_autosomal_locus_types(test_gt$genotypes),
            tbl = test_gt
          )
          locus_class <- plan$locus_class
          indiv_mode <- plan$indiv_mode
        }
        half <- pseudo & (chromosome == "1" | sex == "female")
        observed <- ld_r2_pairs_pca_cpp(
          .gt_get_fbm(test_gt), .gt_fbm_rows(test_gt), .gt_fbm_cols(test_gt),
          pairs = pairs, C = ld_pca_basis(test_gt$genotypes, pcs, 2),
          ph_ind = as.integer(pseudo),
          locus_class = locus_class, indiv_mode = indiv_mode
        )$r2
        expected <- apply(pairs, 2, function(p) {
          ref_r2(geno[, p[1]], geno[, p[2]], half, adjust = TRUE)
        })
        expect_equal(observed, expected,
          tolerance = 1e-5, label = paste(which_pseudo, chromosome, missing)
        )
      }
    }
  }
})

test_that("custom functions are applied to the same windows as mean and sum", {
  set.seed(13)
  values <- rnorm(60)
  values[c(3, 20:26)] <- NA
  loci <- data.frame(
    chromosome = rep(c("1", "2", "3"), c(30, 28, 2)),
    position = c(sort(sample(5000, 30)), sort(sample(5000, 28)), 10, 4000)
  )
  # (also with the loci of each chromosome not next to each other)
  shuffled <- order(rep(1:30, length.out = 60))
  for (rows in list(1:60, shuffled)) {
    for (size_unit in c("snp", "bp")) {
      for (complete in c(FALSE, TRUE)) {
        windows <- function(...) {
          windows_stats_generic(values[rows], loci[rows, ],
            window_size = if (size_unit == "snp") 7 else 900,
            step_size = if (size_unit == "snp") 3 else 400,
            size_unit = size_unit, complete = complete, min_loci = 2, ...
          )
        }
        expect_equal(
          windows(operator = "custom", f = mean, na.rm = TRUE),
          windows(operator = "mean")
        )
        expect_equal(
          windows(
            operator = "custom",
            f = function(x) if (all(is.na(x))) NA else sum(x, na.rm = TRUE)
          ),
          windows(operator = "sum")
        )
      }
    }
  }
})

test_that("the long tables of counts agree with the matrices", {
  set.seed(14)
  geno <- matrix(sample(c(0:2, NA), 12 * 9, replace = TRUE), 12)
  test_gt <- make_ref_gt(geno)
  test_gt$population <- rep(c("a", "b", "c"), 4)
  test_gt$year <- rep(1:2, each = 6)
  test_gt$loci <- rep(1:2, each = 6)
  counts_of <- function(x) {
    list(
      n_alt = colSums(x, na.rm = TRUE), n_valid = 2 * colSums(!is.na(x))
    )
  }
  check <- function(grouped, keys) {
    tidy <- loci_alt_freq(grouped, as_counts = TRUE, type = "tidy")
    groups <- dplyr::group_keys(grouped)
    rows <- dplyr::group_rows(grouped)
    for (g in seq_along(rows)) {
      expected <- counts_of(geno[rows[[g]], , drop = FALSE])
      this_group <- seq(g, nrow(tidy), by = length(rows))
      expect_equal(tidy$n_alt[this_group], expected$n_alt)
      expect_equal(tidy$n_valid[this_group], expected$n_valid)
      for (k in seq_along(keys)) {
        expect_true(all(tidy[[keys[k]]][this_group] == groups[[k]][g]))
      }
    }
    expect_equal(nrow(tidy), length(rows) * ncol(geno))
  }
  check(dplyr::group_by(test_gt, population), "group")
  check(
    dplyr::group_by(test_gt, population, year), c("population", "year")
  )
})

test_that("imputing and fixing reordered loci gives the same genotypes", {
  set.seed(15)
  n <- 40
  geno <- matrix(rbinom(n * 24, 2, 0.4), n)
  geno[runif(length(geno)) < 0.1] <- NA
  chromosome <- rep(c("1", "X"), each = 12)
  sex <- rep(c("female", "male"), n / 2)
  # (a few heterozygous males on X)
  on_x <- chromosome == "X"
  males <- geno[sex == "male", on_x]
  males[which(males == 1)[-(1:6)]] <- 2
  geno[sex == "male", on_x] <- males
  new_order <- sample(24)
  make <- function() make_ref_gt(geno, chromosome = chromosome, sex = sex)
  imputed <- function(x, n_cores) {
    x <- gt_impute_simple(x, method = "mode", n_cores = n_cores)
    gt_set_imputed(x, TRUE)
    show_genotypes(x)[, order(match(loci_names(x), paste0("l", 1:24)))]
  }
  expected <- imputed(make(), 1)
  expect_false(anyNA(expected))
  for (n_cores in 1:2) {
    reordered <- select_loci(make(), dplyr::all_of(paste0("l", new_order)))
    expect_equal(imputed(reordered, n_cores), expected)
  }
  fixed <- function(x) {
    x <- suppressMessages(gt_fix_sex_genotypes(x,
      backingfile = tempfile("fix_"), max_incoherent_rate = 1, quiet = TRUE
    ))
    show_genotypes(x)[, order(match(loci_names(x), paste0("l", 1:24)))]
  }
  expected <- fixed(make())
  het_males <- geno == 1 & sex == "male" & rep(on_x, each = n)
  expect_identical(is.na(expected), is.na(geno) | (!is.na(geno) & het_males))
  reordered <- select_loci(make(), dplyr::all_of(paste0("l", new_order)))
  expect_equal(fixed(reordered), expected)
})

test_that("integer chromosomes give the same results as their names", {
  set.seed(16)
  n <- 24
  per_chrom <- 12
  chroms <- c("1", "2", "X", "Y", "MT")
  chromosome <- rep(chroms, each = per_chrom)
  position <- rep(seq_len(per_chrom) * 100L, length(chroms))
  sex <- rep(c("female", "male"), n / 2)
  male <- sex == "male"
  calls <- matrix(
    sample(c("0/0", "0/1", "1/1"), n * length(chromosome), replace = TRUE),
    nrow = length(chromosome)
  )
  one_allele <- function(x) sub("/.*", "", x)
  # loci at 100 to 400 on X are pseudo-autosomal
  hemizygous <- chromosome == "X" & position > 400
  calls[hemizygous, male] <- one_allele(calls[hemizygous, male])
  calls[chromosome == "Y", male] <- one_allele(calls[chromosome == "Y", male])
  calls[chromosome == "Y", !male] <- "."
  calls[chromosome == "MT", ] <- one_allele(calls[chromosome == "MT", ])
  vcf <- write_merge_vcf(
    paste0("i", seq_len(n)),
    data.frame(
      chrom = chromosome, pos = position,
      id = paste0("v", seq_along(chromosome)), ref = "A", alt = "G"
    ), calls
  )
  read_as <- function(as_int) {
    x <- suppressMessages(gen_tibble(vcf,
      parser = "cpp", backingfile = tempfile("int_"), quiet = TRUE,
      names_as_int = as_int, chromosomes_as_int = as_int
    ))
    x$sex <- sex
    x$population <- rep(c("a", "b"), each = n / 2)
    x
  }
  by_name <- read_as(FALSE)
  by_int <- read_as(TRUE)
  expect_type(show_loci(by_int)$chromosome, "integer")
  par <- data.frame(chromosome = "X", start = 1, end = 450)
  results <- function(x) {
    grouped <- dplyr::group_by(x, population)
    windows <- function(f) {
      res <- as.data.frame(f(grouped,
        window_size = 5, step_size = 5, size_unit = "snp",
        sex_chromosomes = TRUE
      ))
      # (the tables have the codes of integer chromosomes, whose names are
      # those of the PARs or in the same order as `chroms`)
      code <- match(res$chromosome, seq_along(chroms))
      res$chromosome <- ifelse(is.na(code), res$chromosome, chroms[code])
      res
    }
    auto_or_x <- loci_chromosome_types(x) %in% c("autosome", "PAR", "X")
    list(
      types = loci_chromosome_types(x),
      autosomes = indiv_het_obs(x),
      hwe = loci_hwe(x),
      freq = loci_alt_freq(x),
      missing = loci_missingness(x),
      fst = windows(windows_pairwise_pop_fst),
      tajima = windows(windows_pop_tajimas_d),
      sex_check = as.data.frame(indiv_sex_check(x)),
      qc = as.data.frame(qc_report_loci(x))[, -1],
      king = pairwise_king(x, as_matrix = TRUE),
      ld = loci_ld_prune(x, window_size = 6, step_size = 1, thr_r2 = 0.3),
      x_only = pairwise_pop_fst(dplyr::group_by(
        select_loci_if(x, loci_chromosome_types(genotypes) == "X"), population
      )),
      kept = sum(auto_or_x)
    )
  }
  for (with_par in c(FALSE, TRUE)) {
    data <- list(by_name, by_int)
    if (with_par) data <- lapply(data, gt_set_chromosome_types, par = par)
    res <- suppressWarnings(suppressMessages(lapply(data, results)))
    expect_equal(sum(res[[1]]$types == "PAR"), if (with_par) 4 else 0)
    for (stat in names(res[[1]])) {
      expect_equal(res[[2]][[stat]], res[[1]][[stat]],
        ignore_attr = TRUE, label = paste(stat, "with integer chromosomes")
      )
    }
  }
})

test_that("gt_as_genind drops individuals without genotypes as adegenet does", {
  skip_if_not_installed("adegenet")
  geno <- rbind(c(0, 1, 2), NA, c(1, 1, 0), c(2, NA, 1))
  test_gt <- make_ref_gt(geno)
  test_gt$population <- c("a", "b", "a", "b")
  expect_warning(genind <- gt_as_genind(test_gt), "no scored loci")
  expect_identical(adegenet::indNames(genind), c("i1", "i3", "i4"))
  expect_identical(as.character(adegenet::pop(genind)), c("a", "a", "b"))
  alt <- adegenet::tab(genind)[, seq(2, 6, by = 2)]
  expect_equal(alt, geno[-2, ], ignore_attr = TRUE)
  expect_error(
    suppressWarnings(gt_as_genind(test_gt[2, ])), "no loci with scored alleles"
  )
})

test_that("filter_high_relatedness copes with infinite relatedness", {
  # individual 2 is related to all the others
  related <- diag(0.5, 4)
  related[2, ] <- related[, 2] <- Inf
  related[3, 4] <- related[4, 3] <- -Inf
  related[2, 2] <- 0.5
  res <- filter_high_relatedness(related, kings_threshold = 0.2)
  expect_equal(as.numeric(res[[1]]), c(1, 3, 4))
  expect_equal(as.numeric(res[[2]]), 2)
  expect_identical(res[[3]], c(TRUE, FALSE, TRUE, TRUE))
})

test_that("cbind keeps the geometry of a gen_tibble after a vector", {
  skip_if_not_installed("sf")
  test_gt <- make_ref_gt(rbind(c(0, 1), c(2, 1)))
  test_gt$longitude <- c(0, 10)
  test_gt$latitude <- c(50, 51)
  test_sf <- gt_add_sf(test_gt, coords = c("longitude", "latitude"))
  bound <- cbind(a = 1:2, test_sf)
  expect_s3_class(bound, "gen_tbl")
  expect_s3_class(bound, "sf")
  expect_identical(bound$a, 1:2)
  expect_equal(sf::st_coordinates(bound), sf::st_coordinates(test_sf))
  expect_identical(
    names(bound)[match(attr(bound, "sf_column"), names(bound))],
    attr(test_sf, "sf_column")
  )
})

test_that("unadjusted LD of pseudohaploids on X agrees with R", {
  # all individuals are pseudohaploid: the variance of their dosages (0 or 2)
  # is halved, but for that of males on X, which have one allele anyway
  # (the same variance is expected in females and males)
  set.seed(17)
  n <- 150
  sex <- rep(c("female", "male"), length.out = n)
  pairs <- utils::combn(6, 2)
  for (chromosome in c("1", "X")) {
    for (missing in c(0, 0.3)) {
      geno <- matrix(2 * rbinom(n * 2, 1, 0.4), n)[, rep(1:2, 3)]
      noise <- runif(length(geno)) < 0.6
      geno[noise] <- 2 * rbinom(sum(noise), 1, 0.5)
      geno[runif(length(geno)) < missing] <- NA
      test_gt <- make_ref_gt(geno, chromosome = chromosome, sex = sex)
      locus_class <- indiv_mode <- NULL
      if (chromosome == "X") {
        plan <- .sex_class_plan(test_gt$genotypes,
          non_autosomal_locus_types(test_gt$genotypes),
          tbl = test_gt
        )
        locus_class <- plan$locus_class
        indiv_mode <- plan$indiv_mode
      }
      observed <- ld_r2_pairs_cpp(
        .gt_get_fbm(test_gt), .gt_fbm_rows(test_gt), .gt_fbm_cols(test_gt),
        pairs = pairs, pseudohaploid = TRUE,
        locus_class = locus_class, indiv_mode = indiv_mode
      )$r2
      expected <- apply(pairs, 2, function(p) {
        ok <- !is.na(geno[, p[1]]) & !is.na(geno[, p[2]])
        one_allele <- if (chromosome == "X") mean(sex[ok] == "male") else 0
        scale <- (1 + one_allele) / 2
        min(1, cor(geno[ok, p[1]], geno[ok, p[2]])^2 / scale^2)
      })
      expect_equal(observed, expected, label = paste(chromosome, missing))
    }
  }
})
