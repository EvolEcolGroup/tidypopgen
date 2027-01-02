# One benchmark run of tidypopgen: one library, one dataset, one thread count,
# one suite of functions. Each function is timed once (elapsed seconds) after
# the dataset has been loaded and its backing file read once (page cache warm),
# and the digest of its output is stored to check that versions agree.
#
#   Rscript bench_run.R <lib> <dataset> <threads> <suite> <out.rds> <label>
#
# datasets: hgdp (1043 x 643k), aadr (17468 x 1.23M, all diploid),
#   aadr_dg (the ".DG" high-coverage diploids of AADR, 3764 x 1.23M, as a
#   compact copy made by make_aadr_dg.R, in 26 arbitrary groups),
#   sgdp (50 x 20.8M), rad (56 x 17.3M), rad_int (as rad, with integer names
#   of loci and chromosomes), sexbig (2,000 x 500k, simulated, with sex
#   chromosomes, made by make_sex_data.R)
# suites: locus (per-locus / per-individual kernels, ungrouped),
#   grouped (grouped kernels and population statistics), pairwise (KING, IBS,
#   allele sharing, LD, ROH, PCA), readers (gen_tibble() from .bed, .geno and
#   VCF files, gt_merge_vcfs(); give "files" as the dataset), only
#   (functions named in BENCH_ONLY)
args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
dataset <- args[2]
nc <- as.integer(args[3])
suite <- args[4]
out_file <- args[5]
label <- args[6]

suppressPackageStartupMessages(library(tidypopgen, lib.loc = lib))
stopifnot(normalizePath(dirname(find.package("tidypopgen"))) ==
  normalizePath(lib))
data_dir <- Sys.getenv("BENCH_DATA")
art_dir <- Sys.getenv("BENCH_ARTICLE_DATA")

# load a dataset, with a grouping variable `population`
load_dataset <- function(dataset) {
  if (dataset == "hgdp") {
    x <- gt_load(file.path(data_dir, "hgdp650.gt"))
  } else if (dataset == "aadr") {
    x <- gt_load(Sys.getenv("BENCH_AADR_GT"))
  } else if (dataset == "aadr_dg") {
    # compact copy of the ".DG" individuals, made by make_aadr_dg.R; its 287
    # populations would make 41,041 pairs, so that pairwise Fst would time
    # mostly the per-pair arithmetic: 26 arbitrary groups instead
    x <- gt_load(file.path(data_dir, "aadr_dg.gt"))
    x$population <- rep(paste0("g", 1:26), length.out = nrow(x))
  } else if (dataset == "sgdp") {
    x <- gt_load(file.path(art_dir, "sgdp", "all_subset.gt"))
    # five arbitrary groups of ten (only the grouping cost matters here)
    x$population <- rep(paste0("g", 1:5), length.out = nrow(x))
  } else if (dataset == "sexbig") {
    # simulated data with sex chromosomes, made by make_sex_data.R
    x <- gt_load(file.path(data_dir, "sexbig.gt"))
  } else if (dataset == "rad_int") {
    # as rad, with the names of loci and chromosomes as integers (rad_int.gt
    # of the RAD article)
    x <- gt_load(file.path(art_dir, "rad", "rad_int.gt"))
    strata <- utils::read.delim(
      file.path(art_dir, "rad", "discosnp.strata.tsv")
    )
    x$population <- strata$pop[match(x$id, strata$id)]
  } else if (dataset == "rad") {
    x <- gt_load(file.path(art_dir, "rad", "rad_default.gt"))
    strata <- utils::read.delim(
      file.path(art_dir, "rad", "discosnp.strata.tsv")
    )
    x$population <- strata$pop[match(x$id, strata$id)]
  }
  x
}

if (dataset != "files") {
  x <- load_dataset(dataset)
  xg <- dplyr::group_by(x, population)
  # read the whole backing file once, so that every version starts with the
  # same (warm) page cache
  invisible(loci_missingness(x, n_cores = nc))
}

# the readers suite writes its gen_tibbles into a temporary folder; each
# result is reduced (after timing) to the md5 of its backing file and of its
# sidecars, the digest of its loci table, its ids and ploidy, and its files
# are removed
rd_dir <- file.path(Sys.getenv("TMPDIR"), paste0("readers_", Sys.getpid()))
rd_file <- function(name) file.path(rd_dir, name)
rd_post <- function(x) {
  files <- gt_get_file_names(x)
  prefix <- sub("\\.rds$", "", files[1])
  side <- list.files(dirname(prefix), full.names = TRUE,
                     pattern = paste0("^", basename(prefix), "\\..*tsv$"))
  loci <- as.data.frame(show_loci(x))
  loci$big_index <- NULL
  out <- list(
    md5 = unname(tools::md5sum(c(files[2], sort(side)))),
    loci = digest::digest(loci), id = x$id, ploidy = indiv_ploidy(x)
  )
  unlink(list.files(dirname(prefix), full.names = TRUE,
                    pattern = paste0("^", basename(prefix), "\\.")))
  out
}

# a function per benchmark target; each returns the object whose digest is
# compared between versions
suites <- list(
  locus = list(
    loci_alt_freq = function() loci_alt_freq(x, n_cores = nc),
    loci_alt_freq_counts = function() loci_alt_freq(x, as_counts = TRUE,
                                                    n_cores = nc),
    loci_maf = function() loci_maf(x, n_cores = nc),
    loci_pi = function() loci_pi(x, n_cores = nc),
    loci_missingness = function() loci_missingness(x, n_cores = nc),
    loci_hwe = function() loci_hwe(x, n_cores = nc),
    indiv_het_obs = function() indiv_het_obs(x),
    indiv_missingness = function() indiv_missingness(x),
    qc_report_loci = function() as.data.frame(qc_report_loci(x, n_cores = nc))
  ),
  grouped = list(
    g_loci_alt_freq = function() loci_alt_freq(xg, n_cores = nc),
    g_loci_pi = function() loci_pi(xg, n_cores = nc),
    g_loci_missingness = function() loci_missingness(xg, n_cores = nc),
    g_loci_hwe = function() loci_hwe(xg, n_cores = nc),
    pop_het_obs = function() pop_het_obs(xg, n_cores = nc),
    pop_het_exp = function() pop_het_exp(xg, n_cores = nc),
    pop_global_stats = function() pop_global_stats(xg, n_cores = nc),
    pop_fis = function() pop_fis(xg, n_cores = nc),
    pairwise_pop_fst_hudson = function() pairwise_pop_fst(
      xg, method = "Hudson", n_cores = nc
    ),
    pairwise_pop_fst_nei87 = function() pairwise_pop_fst(
      xg, method = "Nei87", n_cores = nc
    ),
    pairwise_pop_fst_wc84 = function() pairwise_pop_fst(
      xg, method = "WC84", n_cores = nc
    ),
    qc_report_loci_grouped = function() as.data.frame(
      qc_report_loci(xg, n_cores = nc)
    )
  ),
  readers = list(
    read_bed_hgdp = function() gen_tibble(
      file.path(art_dir, "hgdp", "hgdp650.qc.hg19.bed"),
      backingfile = rd_file("bed_hgdp"), n_cores = nc, quiet = TRUE
    ),
    read_geno_ho = function() gen_tibble(
      file.path(art_dir, "NearEastPublic", "HumanOriginsPublic2068.geno"),
      backingfile = rd_file("geno_ho"), n_cores = nc, quiet = TRUE
    ),
    read_vcf_phased = function() gen_tibble(
      file.path(data_dir, "sgdp_phased.vcf"), phased = TRUE,
      backingfile = rd_file("vcf_phased"), n_cores = nc, quiet = TRUE
    ),
    read_vcf_rad = function() gen_tibble(
      file.path(art_dir, "rad", "discosnp.vcf"),
      names_as_int = TRUE, chromosomes_as_int = TRUE,
      backingfile = rd_file("vcf_rad"), n_cores = nc, quiet = TRUE
    ),
    read_vcf_sgdp = function() gen_tibble(
      file.path(art_dir, "sgdp", "all_subset.vcf.gz"), names_as_int = TRUE,
      backingfile = rd_file("vcf_sgdp"), n_cores = nc, quiet = TRUE
    ),
    merge_vcfs = function() gt_merge_vcfs(
      utils::head(sort(list.files(file.path(art_dir, "sgdp", "sgdp_vcfs"),
        pattern = "\\.vcf\\.gz$", full.names = TRUE
      )), 10),
      variants = "union", missing_to_ref = TRUE,
      backingfile = rd_file("merge"), n_cores = nc, quiet = TRUE
    )
  ),
  pairwise = list(
    pairwise_king = function() pairwise_king(x, as_matrix = TRUE,
                                             n_cores = nc),
    pairwise_ibs = function() pairwise_ibs(x, as_matrix = TRUE,
                                           n_cores = nc),
    pairwise_ibs_freq = function() pairwise_ibs(
      x, as_matrix = TRUE, missing_correction = "allele_freq", n_cores = nc
    ),
    pairwise_allele_sharing = function() pairwise_allele_sharing(
      x, as_matrix = TRUE, n_cores = nc
    ),
    loci_ld_clump = function() loci_ld_clump(x,
                                             n_cores = nc),
    loci_ld_prune = function() loci_ld_prune(
      x, window_size = 50, step_size = 5, thr_r2 = 0.2, n_cores = nc
    ),
    windows_indiv_roh = function() windows_indiv_roh(x, n_cores = nc),
    gt_pca = function() {
      p <- gt_pca(x, k = 10, n_cores = nc)
      # signs of singular vectors are arbitrary: compare rounded absolute
      # values only
      round(abs(p$u), 8)
    }
  )
)
# extra functions for the final check of the review (only through BENCH_ONLY):
# predict() on a PCA fitted before the timing, and rbind() of the two halves
# of the dataset (a new backing file)
if (dataset != "files") {
  suites$extra <- list(
    gt_pca_predict = function() round(abs(predict(pca_fit, new_data = x_pr, n_cores = nc)), 6),
    # indiv_*() with n_cores where the build has it (codereview_cpp after
    # 84f64de8), and without it otherwise (dev: single-threaded)
    indiv_het_obs_nc = function() {
      m <- utils::getS3method("indiv_het_obs", "tbl_df", envir = asNamespace("tidypopgen"))
      if ("n_cores" %in% names(formals(m))) indiv_het_obs(x, n_cores = nc) else indiv_het_obs(x)
    },
    indiv_missingness_nc = function() {
      m <- utils::getS3method("indiv_missingness", "tbl_df", envir = asNamespace("tidypopgen"))
      if ("n_cores" %in% names(formals(m))) indiv_missingness(x, n_cores = nc) else indiv_missingness(x)
    },
    # pruning with windows in kb (most of its time in the window loop)
    loci_ld_prune_kb = function() loci_ld_prune(
      x, window_size = 500, step_size = 1, window_in_kb = TRUE,
      thr_r2 = 0.2, n_cores = nc
    ),
    rbind_halves = function() {
      h <- floor(nrow(x) / 2)
      rbind(x[seq_len(h), ], x[(h + 1):nrow(x), ], quiet = TRUE,
            backingfile = rd_file("rbind_halves"))
    }
  )
  if (grepl("gt_pca_predict", Sys.getenv("BENCH_ONLY"))) {
    # loci with both alleles known (predict() of dev stops on an NA allele)
    lc <- show_loci(x)
    x_pr <- select_loci(x, .sel_arg = which(!is.na(lc$allele_alt) & !is.na(lc$allele_ref)))
    pca_fit <- gt_pca(x_pr, k = 10, n_cores = nc)
  }
}
# extra suites (one R file per area, listed in BENCH_EXTRA, comma-separated):
# each adds elements to `suites`, and may use x, xg, nc, dataset, data_dir
# and art_dir (e.g. dev_notes/speed_pcadapt/bench_extra.R)
extra_file <- Sys.getenv("BENCH_EXTRA")
if (nzchar(extra_file)) {
  for (f in strsplit(extra_file, ",")[[1]]) source(f, local = TRUE)
}
if (suite == "only") {
  only <- strsplit(Sys.getenv("BENCH_ONLY"), ",")[[1]]
  all_fns <- do.call(c, unname(suites))
  fns <- all_fns[only]
} else {
  fns <- suites[[suite]]
}

dir.create(rd_dir, showWarnings = FALSE, recursive = TRUE)
res <- lapply(names(fns), function(fn) {
  gc(verbose = FALSE)
  out <- NULL
  err <- NA_character_
  t <- tryCatch(
    system.time(out <- suppressMessages(fns[[fn]]()))[["elapsed"]],
    error = function(e) {
      err <<- conditionMessage(e)
      NA_real_
    }
  )
  if (inherits(out, "gen_tbl")) {
    out <- rd_post(out)
  }
  if (inherits(out, "bench_files")) {
    # files written by an export: compare their contents
    out_paths <- unclass(out)
    out <- unname(tools::md5sum(out_paths))
    unlink(out_paths)
  }
  data.frame(
    label = label, dataset = dataset, threads = nc, fn = fn, elapsed = t,
    digest = if (is.null(out)) NA_character_ else digest::digest(out),
    error = err, load = readLines("/proc/loadavg")[1],
    time = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  )
})
res <- do.call(rbind, res)
unlink(rd_dir, recursive = TRUE)
saveRDS(res, out_file)
print(res[, c("fn", "elapsed", "error")])
# a failed function (its error is saved) makes the run fail, so that the
# driver and the window scripts do not mark its phase as done
if (any(!is.na(res$error))) quit(status = 1)
