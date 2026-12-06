# Extra suite for `speed_by_locus` (sourced by dev_notes/benchmarking/bench_run.R
# through BENCH_EXTRA): times pop_global_stats(), pop_het_obs(), pop_het_exp()
# and pop_fis() with by_locus = TRUE (both include_global = FALSE and TRUE for
# the group statistics) and with by_locus = FALSE (genome-wide means, to verify
# speedup / zero regression on the means path as well).

suites$by_locus <- list(
  pop_global_stats_by_locus = function() {
    pop_global_stats(xg, by_locus = TRUE, n_cores = nc)
  },
  pop_het_obs_by_locus = function() {
    pop_het_obs(xg, by_locus = TRUE, include_global = FALSE, n_cores = nc)
  },
  pop_het_obs_by_locus_global = function() {
    pop_het_obs(xg, by_locus = TRUE, include_global = TRUE, n_cores = nc)
  },
  pop_het_exp_by_locus = function() {
    pop_het_exp(xg, by_locus = TRUE, include_global = FALSE, n_cores = nc)
  },
  pop_het_exp_by_locus_global = function() {
    pop_het_exp(xg, by_locus = TRUE, include_global = TRUE, n_cores = nc)
  },
  pop_fis_by_locus = function() {
    pop_fis(xg, by_locus = TRUE, include_global = FALSE, n_cores = nc)
  },
  pop_fis_by_locus_global = function() {
    pop_fis(xg, by_locus = TRUE, include_global = TRUE, n_cores = nc)
  },
  pop_global_stats_means = function() {
    pop_global_stats(xg, by_locus = FALSE, n_cores = nc)
  },
  pop_het_obs_means = function() {
    pop_het_obs(xg, by_locus = FALSE, include_global = FALSE, n_cores = nc)
  },
  pop_het_exp_means = function() {
    pop_het_exp(xg, by_locus = FALSE, include_global = FALSE, n_cores = nc)
  },
  pop_fis_means = function() {
    pop_fis(xg, by_locus = FALSE, include_global = FALSE, n_cores = nc)
  }
)
