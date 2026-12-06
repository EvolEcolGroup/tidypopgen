# Extra suite for dev_notes/benchmarking/bench_run.R (passed via BENCH_EXTRA):
# benchmarks the autosome filter (.gt_autosomes_only()) and representative
# callers on SGDP (20.8M loci, 790k on X/Y/MT), RAD (17.3M loci on 13M contigs,
# both plain and with its first contig declared as MT) and HGDP (all autosomal).
if (dataset != "files") {
  # declare the first chromosome as MT so that loci are dropped even on
  # all-autosomal datasets (RAD and HGDP)
  chr_first <- as.character(show_loci(x)$chromosome[1])
  x_decl <- gt_set_chromosome_types(
    x,
    types = stats::setNames("MT", chr_first)
  )
  xg_decl <- dplyr::group_by(x_decl, population)

  autosomes_only_fn <- function(obj, cols = NULL) {
    fn <- tidypopgen:::.gt_autosomes_only
    if (!is.null(cols) && "loci_cols" %in% names(formals(fn))) {
      r <- fn(obj, loci_cols = cols)
    } else {
      r <- fn(obj)
    }
    # return big_index (never a gen_tbl, which bench_run.R's rd_post() would
    # treat as a temporary reader output and unlink)
    show_loci(r)$big_index
  }

  suites$autosome_filter <- list(
    autosomes_only = function() autosomes_only_fn(x),
    autosomes_only_cols = function() autosomes_only_fn(x, cols = "big_index"),
    autosomes_only_decl = function() autosomes_only_fn(x_decl),
    autosomes_only_decl_cols = function() {
      autosomes_only_fn(x_decl, cols = "big_index")
    },
    indiv_het_obs = function() indiv_het_obs(x, n_cores = nc),
    indiv_het_obs_decl = function() indiv_het_obs(x_decl, n_cores = nc),
    pairwise_king = function() {
      pairwise_king(x, as_matrix = TRUE, n_cores = nc)
    },
    pairwise_king_decl = function() {
      pairwise_king(x_decl, as_matrix = TRUE, n_cores = nc)
    },
    pop_het_obs = function() pop_het_obs(xg, n_cores = nc),
    pop_het_obs_decl = function() pop_het_obs(xg_decl, n_cores = nc),
    pop_global_stats = function() pop_global_stats(xg, n_cores = nc),
    pop_tajimas_d = function() pop_tajimas_d(xg, n_cores = nc),
    gt_pca = function() {
      p <- gt_pca(x, k = 10, n_cores = nc)
      # signs of singular vectors are arbitrary: compare rounded absolute values
      round(abs(p$u), 8)
    },
    qc_report_indiv = function() {
      qc_report_indiv(x, kings_threshold = "first", n_cores = nc)
    },
    qc_report_indiv_decl = function() {
      qc_report_indiv(x_decl, kings_threshold = "first", n_cores = nc)
    }
  )
}
