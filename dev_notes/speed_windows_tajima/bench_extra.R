# Extra benchmark suite for branch speed_windows_tajima (sourced by
# dev_notes/benchmarking/bench_run.R through BENCH_EXTRA).
#
# Tests windows_pop_tajimas_d() (SNP and bp windows),
# jackknife_pop_tajimas_d() (SNP blocks), and windows_pairwise_pop_fst()
# (SNP windows, sharing .window_definitions()) on hgdp, sgdp and rad using
# the same window/block parameters as dev_notes/speed_x87.md.

suites$windows_tajima <- list(
  windows_pop_tajimas_d_snp = function() {
    windows_pop_tajimas_d(
      xg,
      window_size = 100,
      step_size = 50,
      size_unit = "snp",
      n_cores = nc
    )
  },
  windows_pop_tajimas_d_bp = function() {
    windows_pop_tajimas_d(
      xg,
      window_size = 1e6,
      step_size = 5e5,
      size_unit = "bp",
      n_cores = nc
    )
  },
  jackknife_pop_tajimas_d_snp = function() {
    jackknife_pop_tajimas_d(
      xg,
      block_size = 10000,
      size_unit = "snp",
      n_cores = nc
    )
  },
  windows_pairwise_pop_fst_snp = function() {
    windows_pairwise_pop_fst(
      xg,
      window_size = 100,
      step_size = 50,
      size_unit = "snp",
      n_cores = nc
    )
  }
)
