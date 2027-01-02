# Suites for the speed changes of the January 2027 review (branch
# codereview-jan), for bench_run.R (BENCH_EXTRA=bench_extra_cr27.R):
#   cr27_rad: the RAD data (56 x 17.3M loci on 13M contigs; rad_int.gt, with
#     names and chromosomes as integers): exports and functions by chromosome
#   cr27_sex: simulated data with sex chromosomes (sexbig.gt, 2,000 x 500k,
#     see make_sex_data.R): kernels for sex chromosomes, and the others that
#     the branch changed
# Datasets are loaded by bench_run.R (load_dataset(), "rad_int" and "sexbig").

# a smaller copy of x, prepared before the timings
first_loci <- function(x, n) {
  select_loci(x, .sel_arg = seq_len(min(n, count_loci(x))))
}
# the files written by an export (given the path that it returns), whose
# contents are compared by bench_run.R, after the timing. Those of gt_as_vcf()
# differ from dev: chromosomes stored as integers have their original names.
written <- function(f) {
  stem <- tools::file_path_sans_ext(f)
  structure(
    list.files(dirname(f), full.names = TRUE,
      pattern = paste0("^", basename(stem), "\\.")),
    class = "bench_files"
  )
}

if (dataset == "rad_int") {
  x_2m <- first_loci(x, 2e6)
  x_5m <- first_loci(x, 5e6)
  xg_5m <- dplyr::group_by(x_5m, population)
  x_20k <- first_loci(x, 2e4)
  suites$cr27_rad <- list(
    # (the time to load the data was 6 times longer on codereview-jan)
    load = function() {
      attr(gt_load(file.path(art_dir, "rad", "rad_int.gt"))$genotypes, "loci")
    },
    as_vcf = function() written(gt_as_vcf(x_2m, rd_file("vcf.vcf"))),
    as_ped = function() written(gt_as_plink(x_2m, rd_file("ped"), type = "ped")),
    as_bed = function() written(gt_as_plink(x_5m, rd_file("bed"), type = "bed")),
    as_genlight = function() gt_as_genlight(x_2m),
    as_hierfstat = function() gt_as_hierfstat(x_20k),
    as_genind = function() {
      gi <- gt_as_genind(x_20k)
      gi@tab[, order(colnames(gi@tab))]
    },
    windows_fst = function() windows_pairwise_pop_fst(
      xg_5m, type = "tidy", window_size = 1000, step_size = 1000,
      size_unit = "bp", n_cores = nc
    ),
    windows_tajima = function() windows_pop_tajimas_d(
      xg_5m, type = "tidy", window_size = 1000, step_size = 1000,
      size_unit = "bp", n_cores = nc
    ),
    jackknife_fst = function() jackknife_pairwise_pop_fst(
      xg_5m, block_size = 1000, n_cores = nc
    ),
    pop_sfs = function() suppressWarnings(pop_sfs(xg_5m, n_proj = 4, n_cores = nc)),
    loci_transversions = function() loci_transversions(x),
    chromosome_types = function() loci_chromosome_types(x)
  )
}
if (dataset == "sexbig") {
  auto <- select_loci_if(x, loci_chromosome_types(genotypes) == "autosome")
  auto_g <- dplyr::group_by(auto, population)
  auto_50k <- first_loci(auto, 5e4)
  auto_50k_g <- dplyr::group_by(auto_50k, population)
  x_x <- select_loci_if(x, loci_chromosome_types(genotypes) == "X")
  pca_imp <- NULL
  new_copy <- function() {
    # a new backing file, as imputation writes into that of its input
    gt_update_backingfile(x, backingfile = rd_file("copy"), quiet = TRUE)
  }
  copies <- new.env()
  suites$cr27_sex <- list(
    fix_sex = function() show_genotypes(gt_fix_sex_genotypes(x,
      max_incoherent_rate = 1, backingfile = rd_file("fix"), quiet = TRUE
    ), loci_indices = which(loci_chromosome_types(x) == "X")[1:1000]),
    sex_check = function() indiv_sex_check(x, ycount = "auto", quiet = TRUE),
    x_hwe = function() round(loci_hwe(x_x, n_cores = nc), 12),
    x_alt_freq = function() loci_alt_freq(x_x, n_cores = nc),
    qc_report = function() as.data.frame(qc_report_loci(x, n_cores = nc)),
    impute_mode = function() gt_impute_simple(copies$gt, "mode", n_cores = nc),
    pop_global_stats = function() pop_global_stats(auto_g, n_cores = nc),
    king = function() pairwise_king(auto_50k, as_matrix = TRUE, n_cores = nc),
    king_grouped = function() pairwise_king(auto_50k_g, n_cores = nc),
    grm = function() pairwise_grm(auto_50k, n_cores = nc),
    fst_hudson = function() pairwise_pop_fst(auto_g, n_cores = nc),
    fst_wc84 = function() pairwise_pop_fst(auto_g, method = "WC84", n_cores = nc),
    windows_fst = function() windows_pairwise_pop_fst(
      auto_g, type = "tidy", window_size = 50, step_size = 10, n_cores = nc
    ),
    roh = function() windows_indiv_roh(auto, n_cores = nc),
    related = function() filter_high_relatedness(
      king_2k, kings_threshold = 0.02
    )
  )
  if (suite == "cr27_sex" || grepl("impute_mode", Sys.getenv("BENCH_ONLY"))) {
    copies$gt <- new_copy()
  }
  if (suite == "cr27_sex" || grepl("related", Sys.getenv("BENCH_ONLY"))) {
    king_2k <- pairwise_king(first_loci(auto, 2e4), as_matrix = TRUE, n_cores = nc)
  }
}
