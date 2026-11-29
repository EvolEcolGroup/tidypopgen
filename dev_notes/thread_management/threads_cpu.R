# Thread use of one function call: CPU time of the whole process tree (R, its
# OpenMP and BLAS threads, and any PSOCK workers it starts) divided by the
# elapsed time. Run each case in its own cgroup, so that the workers count:
#   systemd-run --user --scope -q Rscript threads_cpu.R <lib> <data> <case> \
#     <n_cores> <out.csv>
# <n_cores> is a number, or "default" to leave the function's default. A
# function without an n_cores argument in the installed version runs with its
# default, and the row says so. The call is run once untimed, then repeated
# until 2 s have passed (at most 20 times).
args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
data_dir <- args[2]
case <- args[3]
n_cores_arg <- args[4]
out_csv <- args[5]
suppressPackageStartupMessages(library(tidypopgen, lib.loc = lib))
suppressPackageStartupMessages(library(dplyr))

# CPU time (s) of this process's cgroup, which holds every process it starts
cgroup_cpu <- function() {
  path <- sub("^0::", "", readLines("/proc/self/cgroup")[1])
  stat <- readLines(file.path("/sys/fs/cgroup", path, "cpu.stat"))
  as.numeric(sub("usage_usec ", "", grep("^usage_usec", stat, value = TRUE))) /
    1e6
}

# the data (see prepare_data.R): complete and with 5% missing genotypes
x <- gt_load(file.path(data_dir, "complete.gt"))
xm <- gt_load(file.path(data_dir, "missing.gt"))
xg <- x |> group_by(population)
xmg <- xm |> group_by(population)

# each case: the function whose formals tell whether it takes n_cores, and
# the call, with nc the cores (NULL: not passed)
cases <- list(
  loci_alt_freq = list("loci_alt_freq.gen_tbl", function(nc) loci_alt_freq(xm, n_cores = nc)),
  loci_alt_freq_grouped = list("loci_alt_freq.grouped_gen_tbl", function(nc) loci_alt_freq(xmg, n_cores = nc)),
  loci_missingness = list("loci_missingness.gen_tbl", function(nc) loci_missingness(xm, n_cores = nc)),
  loci_hwe = list("loci_hwe.gen_tbl", function(nc) loci_hwe(xm, n_cores = nc)),
  loci_pi = list("loci_pi.gen_tbl", function(nc) loci_pi(xm, n_cores = nc)),
  loci_ld_clump = list("loci_ld_clump.vctrs_bigSNP", function(nc) loci_ld_clump(xm, n_cores = nc)),
  loci_ld_prune = list("loci_ld_prune.vctrs_bigSNP", function(nc) loci_ld_prune(xm, window_size = 50, step_size = 5, thr_r2 = 0.2, n_cores = nc)),
  indiv_het_obs = list("indiv_het_obs.gen_tbl", function(nc) indiv_het_obs(xm, n_cores = nc)),
  indiv_missingness = list("indiv_missingness.gen_tbl", function(nc) indiv_missingness(xm, n_cores = nc)),
  indiv_inbreeding = list("indiv_inbreeding.gen_tbl", function(nc) indiv_inbreeding(xm, n_cores = nc)),
  pairwise_ibs = list("pairwise_ibs.tbl_df", function(nc) pairwise_ibs(xm, n_cores = nc)),
  pairwise_king = list("pairwise_king.tbl_df", function(nc) pairwise_king(xm, n_cores = nc)),
  pairwise_allele_sharing = list("pairwise_allele_sharing.tbl_df", function(nc) pairwise_allele_sharing(xm, n_cores = nc)),
  pairwise_grm_wg17 = list("pairwise_grm", function(nc) pairwise_grm(xm, n_cores = nc)),
  pairwise_grm_plink = list("pairwise_grm", function(nc) pairwise_grm(xm, method = "plink", n_cores = nc)),
  pairwise_dist = list("pairwise_dist.vctrs_bigSNP", function(nc) pairwise_dist(xm, n_cores = nc)),
  pop_het_obs = list("pop_het_obs.gen_tbl", function(nc) pop_het_obs(xmg, n_cores = nc)),
  pop_het_exp = list("pop_het_exp.gen_tbl", function(nc) pop_het_exp(xmg, n_cores = nc)),
  pop_fis = list("pop_fis.gen_tbl", function(nc) pop_fis(xmg, n_cores = nc)),
  pop_fis_wg17 = list("pop_fis.gen_tbl", function(nc) pop_fis(xmg, method = "WG17", n_cores = nc)),
  pop_fst = list("pop_fst", function(nc) pop_fst(xmg, n_cores = nc)),
  pop_global_stats = list("pop_global_stats.gen_tbl", function(nc) pop_global_stats(xmg, n_cores = nc)),
  pairwise_pop_fst = list("pairwise_pop_fst.gen_tbl", function(nc) pairwise_pop_fst(xmg, n_cores = nc)),
  nwise_pop_pbs = list("nwise_pop_pbs.gen_tbl", function(nc) nwise_pop_pbs(xmg, n_cores = nc)),
  pop_tajimas_d = list("pop_tajimas_d.gen_tbl", function(nc) pop_tajimas_d(xmg, n_cores = nc)),
  windows_pairwise_pop_fst = list("windows_pairwise_pop_fst.gen_tbl", function(nc) windows_pairwise_pop_fst(xmg, window_size = 1000, step_size = 1000, n_cores = nc)),
  windows_nwise_pop_pbs = list("windows_nwise_pop_pbs.gen_tbl", function(nc) windows_nwise_pop_pbs(xmg, window_size = 1000, step_size = 1000, n_cores = nc)),
  windows_pop_tajimas_d = list("windows_pop_tajimas_d.gen_tbl", function(nc) windows_pop_tajimas_d(xmg, window_size = 1000, step_size = 1000, n_cores = nc)),
  jackknife_pairwise_pop_fst = list("jackknife_pairwise_pop_fst.gen_tbl", function(nc) jackknife_pairwise_pop_fst(xmg, block_size = 5000, n_cores = nc)),
  jackknife_nwise_pop_pbs = list("jackknife_nwise_pop_pbs.gen_tbl", function(nc) jackknife_nwise_pop_pbs(xmg, block_size = 5000, n_cores = nc)),
  jackknife_pop_tajimas_d = list("jackknife_pop_tajimas_d.gen_tbl", function(nc) jackknife_pop_tajimas_d(xmg, block_size = 5000, n_cores = nc)),
  windows_indiv_roh = list("windows_indiv_roh.gen_tbl", function(nc) windows_indiv_roh(x, n_cores = nc)),
  qc_report_indiv = list("qc_report_indiv.gen_tbl", function(nc) qc_report_indiv(xmg, kings_threshold = 0.2, n_cores = nc)),
  qc_report_loci = list("qc_report_loci.gen_tbl", function(nc) qc_report_loci(xm, n_cores = nc)),
  gt_pca_blas = list("gt_pca", function(nc) gt_pca(xm, engine = "blas", n_cores = nc)),
  gt_pca_internal = list("gt_pca", function(nc) gt_pca(xm, engine = "internal", n_cores = nc)),
  gt_pca_random = list("gt_pca", function(nc) gt_pca(x, method = "random", n_cores = nc)),
  gt_pca_autoSVD = list("gt_pca_autoSVD", function(nc) gt_pca_autoSVD(x, verbose = FALSE, n_cores = nc)),
  gt_pca_randomSVD = list("gt_pca_randomSVD", function(nc) gt_pca_randomSVD(x, n_cores = nc)),
  gt_pcadapt = list("gt_pcadapt", function(nc) gt_pcadapt(x, pca_x, k = 5, n_cores = nc)),
  predict_least_squares = list("predict.gt_pca", function(nc) predict(pca_xm, new_data = xm, n_cores = nc)),
  predict_simple = list("predict.gt_pca", function(nc) predict(pca_xm, new_data = xm, project_method = "simple", n_cores = nc)),
  predict_oadp = list("predict.gt_pca", function(nc) predict(pca_x, new_data = x, project_method = "OADP", n_cores = nc)),
  gt_dapc = list("gt_dapc", function(nc) gt_dapc(pca_xmg, pop = factor(xmg$population), data = xmg, n_cores = nc)),
  # the imputations change their input: each call imputes a fresh copy
  gt_impute_simple = list("gt_impute_simple", function(nc) gt_impute_simple(xm_copy, n_cores = nc), function() copy_missing()),
  gt_impute_xgboost = list("gt_impute_xgboost", function(nc) gt_impute_xgboost(xm_copy, n_cores = nc), function() copy_missing(n_loci = 300)),
  gt_admixture = list("gt_admixture", function(nc) gt_admixture(x_admix, k = 3, seed = 123, n_cores = nc)),
  gt_extract_f2 = list("gt_extract_f2", function(nc) gt_extract_f2(xg, outdir = tempfile(), quiet = TRUE, n_cores = nc)),
  # the readers read from, and write their backing files to, the SSD
  # (VCF_DIR, see prepare_vcf.R), emptied of earlier outputs before each call
  gen_tibble_bed = list("gen_tibble.character", function(nc) gen_tibble(file.path(vcf_dir, "complete_plink.bed"), backingfile = out_file(), quiet = TRUE, n_cores = nc), function() clean_out()),
  gen_tibble_vcf = list("gen_tibble.character", function(nc) gen_tibble(file.path(vcf_dir, "all.vcf"), backingfile = out_file(), quiet = TRUE, n_cores = nc), function() clean_out()),
  gen_tibble_vcf_gz = list("gen_tibble.character", function(nc) gen_tibble(file.path(vcf_dir, "all.vcf.gz"), backingfile = out_file(), quiet = TRUE, n_cores = nc), function() clean_out()),
  gt_merge_vcfs = list("gt_merge_vcfs", function(nc) gt_merge_vcfs(file.path(vcf_dir, c("merge_a.vcf.gz", "merge_b.vcf.gz")), backingfile = out_file(), quiet = TRUE, n_cores = nc), function() clean_out()),
  gt_concat_vcfs = list("gt_concat_vcfs", function(nc) gt_concat_vcfs(file.path(vcf_dir, c("concat_a.vcf.gz", "concat_b.vcf.gz")), backingfile = out_file(), quiet = TRUE, n_cores = nc), function() clean_out())
)

# the folder of the VCF files on the SSD, and of the readers' outputs
vcf_dir <- Sys.getenv("VCF_DIR", "/tmp/claude/tidypopgen_vcf")
out_dir <- file.path(vcf_dir, "out")
out_file <- function() file.path(out_dir, "read")
clean_out <- function() {
  unlink(out_dir, recursive = TRUE)
  dir.create(out_dir, showWarnings = FALSE)
}
# a fresh copy of the data with missing genotypes (optionally its first
# n_loci loci), for the imputations
copy_missing <- function(n_loci = NULL) {
  y <- xm
  if (!is.null(n_loci)) {
    y <- select_loci_if(y, seq_len(count_loci(y)) <= n_loci)
  }
  xm_copy <<- gt_update_backingfile(y, backingfile = tempfile(), quiet = TRUE)
}
# the first 20,000 loci, for ADMIXTURE
if (case == "gt_admixture") {
  x_admix <- select_loci_if(x, seq_len(count_loci(x)) <= 20000)
}
stopifnot(case %in% names(cases))

# the fitted PCAs that some cases use (not timed)
if (case %in% c("gt_pcadapt", "predict_oadp")) {
  pca_x <- gt_pca(x, k = 5, n_cores = 1)
}
if (case %in% c("predict_least_squares", "predict_simple")) {
  pca_xm <- gt_pca(xm, k = 5, n_cores = 1)
}
if (case == "gt_dapc") {
  pca_xmg <- gt_pca(xmg, k = 10, n_cores = 1)
}

# pass n_cores only if the installed function has the argument
fun_name <- cases[[case]][[1]]
# the method may be defined for tbl_df rather than gen_tbl, or be a plain
# function: use the first that exists
ns <- asNamespace("tidypopgen")
candidates <- c(
  fun_name, sub("\\.gen_tbl$", ".tbl_df", fun_name),
  sub("\\.gen_tbl$", "", fun_name)
)
fun_name <- candidates[vapply(candidates, exists, logical(1),
  envir = ns, inherits = FALSE
)][1]
fun <- get(fun_name, envir = ns)
has_n_cores <- "n_cores" %in% names(formals(fun))
call_fun <- cases[[case]][[2]]
if (!has_n_cores || n_cores_arg == "default") {
  # drop n_cores from the call: rebuild the call without the argument
  body(call_fun) <- (function(b) {
    b <- as.list(b)
    b[names(b) == "n_cores"] <- NULL
    as.call(b)
  })(body(call_fun))
  nc <- NULL
  n_cores_label <- if (has_n_cores) "default" else "none"
} else {
  nc <- as.integer(n_cores_arg)
  n_cores_label <- n_cores_arg
}

# an untimed setup before each call (e.g. a fresh copy of the data for the
# imputations, which change their input), if the case has one
setup <- if (length(cases[[case]]) >= 3) cases[[case]][[3]] else function() NULL

# an untimed run (first-call overheads; WARMUP=0 skips it), then calls until
# 2 s have passed (at most 20); only the calls themselves are timed
if (Sys.getenv("WARMUP", "1") != "0") {
  setup()
  invisible(call_fun(nc))
}
reps <- 0
elapsed <- 0
cpu_all <- 0
cpu_r <- 0
repeat {
  setup()
  cpu0 <- cgroup_cpu()
  pt0 <- proc.time()
  invisible(call_fun(nc))
  pt <- proc.time() - pt0
  cpu_all <- cpu_all + cgroup_cpu() - cpu0
  elapsed <- elapsed + pt[["elapsed"]]
  cpu_r <- cpu_r + pt[["user.self"]] + pt[["sys.self"]]
  reps <- reps + 1
  if (elapsed >= 2 || reps >= 20) break
}

row <- data.frame(
  case = case, n_cores = n_cores_label,
  nb_cores = bigstatsr::nb_cores(),
  blas_threads = bigparallelr::get_blas_ncores(),
  reps = reps,
  elapsed_s = round(elapsed / reps, 4),
  cpu_s = round(cpu_all / reps, 4),
  cpu_r_process_s = round(cpu_r / reps, 4),
  ratio = round(cpu_all / elapsed, 2)
)
write.table(row, out_csv,
  sep = ",", row.names = FALSE,
  col.names = !file.exists(out_csv), append = file.exists(out_csv)
)
print(row)
