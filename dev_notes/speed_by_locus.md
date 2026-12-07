# Faster by-locus and selective `pop_*()` statistics (6 Dec 2026)

Branch `speed_by_locus`, from `dev` at `6e930c64`.

## Problem

On RAD (56 individuals × 17.3M loci, 4 groups), `pop_global_stats(by_locus = TRUE)`
cost 6.8 s at 8 threads vs 0.32 s for means (`dev_notes/speed_many_loci.md`):

1. `pop_stats_dip_pseudo_cpp()` zero-filled a `17.3M × 10` `NumericMatrix`
   (1.38 GB) on one thread, then `data.frame()` in R copied all 10 columns
   (2.77 GB peak), triggering full GC sweeps over RAD's ~30M strings.
2. `pop_het_obs()`, `pop_het_exp()`, and `pop_fis()` with `by_locus = TRUE,
   include_global = TRUE` allocated the entire 10-column global matrix just to
   extract 1 column and `cbind()` it onto `Ho`/`Hs`/`Fis`.
3. Every caller computed all per-group and global statistics and updated all
   running means even when `by_locus = TRUE` or only one statistic was needed.

## Design

- **`Rcpp::no_init` allocations** (`src/pop_stats_dip_pseudo_cpp.cpp`,
  `src/grouped_het_obs_polyploid.cpp`): every requested output element is
  unconditionally written across all code paths (all-missing loci, empty
  groups, single-pop loci, ungrouped).
- **Zero-copy `data.frame` for `pop_global_stats(by_locus = TRUE)`:** C++
  returns a `List` of 10 `no_init` `NumericVector`s wrapped directly with
  `names`, `class = "data.frame"`, and `.set_row_names()`, halving peak RAM.
- **Direct appended global column (`include_global = TRUE`):** C++ allocates
  `m × (ngroups + 1)` directly, eliminating the 10-column `global` matrix and
  `cbind()`.
- **Selective computation (`stat_mode`, `compute_means`):** templated
  `run_pop_stats_mode<MODE>` skips unneeded divisions, buffers, and running
  means; branchless IEEE-754 bit masking in `RunningSum::add()` (verified via
  `objdump -d` at `-O2`).
- **Write layout:** direct column-major writes when `!compute_means &&
  n_out_cols <= 16`; L2-buffered `b_stats` + parallel chunked `memcpy`
  otherwise (avoids TLB thrashing on 51-group HGDP).

## Timings on manica01

manica01 (i9-13900), 7 Dec 2026 02:05–02:36, quiet machine (load 0.13–0.95);
`dev` (`6e930c64`) vs `speed_by_locus` (`f63369f2`), both `-O2` installs;
`dev_notes/speed_by_locus/bench_extra.R` (`suite = by_locus`), A B B A A B,
1 thread on P-core 2, 8 threads on P-cores 0–7. Medians in seconds, `dev → new`
(ratio `new / dev`). **Every single output digest is 100% bit-identical (`TRUE`)**
across all datasets and thread counts.

| function | HGDP650 (51 groups) 1t / 8t | SGDP (5 groups) 1t / 8t | RAD (4 groups) 1t / 8t |
|---|---|---|---|
| `pop_global_stats(by_locus = TRUE)` | 0.778 → 0.367 (0.47) / 0.290 → 0.052 (0.18) | 4.018 → 2.276 (0.57) / 2.427 → 1.255 (0.52) | 8.060 → 3.206 (0.40) / 6.770 → 2.306 (0.34) |
| `pop_het_obs(by_locus = TRUE)` | 0.889 → 0.579 (0.65) / 0.392 → 0.310 (0.79) | 2.842 → 1.629 (0.57) / 1.274 → 1.063 (0.83) | 1.939 → 0.726 (0.37) / 0.600 → 0.306 (0.51) |
| `pop_het_obs(by_locus = TRUE, include_global = TRUE)` | 0.982 → 0.500 (0.51) / 0.480 → 0.224 (0.47) | 3.883 → 1.822 (0.47) / 2.279 → 1.220 (0.54) | 2.518 → 0.962 (0.38) / 1.164 → 0.368 (0.32) |
| `pop_het_exp(by_locus = TRUE)` | 0.718 → 0.573 (0.80) / 0.218 → 0.229 (1.05) | 2.846 → 1.826 (0.64) / 1.276 → 1.112 (0.87) | 1.941 → 0.831 (0.43) / 0.601 → 0.319 (0.53) |
| `pop_het_exp(by_locus = TRUE, include_global = TRUE)` | 0.978 → 0.610 (0.62) / 0.477 → 0.235 (0.49) | 3.906 → 2.146 (0.55) / 2.297 → 1.254 (0.55) | 2.520 → 1.122 (0.45) / 1.162 → 0.388 (0.33) |
| `pop_fis(by_locus = TRUE)` | 0.718 → 0.597 (0.83) / 0.218 → 0.232 (1.06) | 2.844 → 1.903 (0.67) / 1.275 → 1.113 (0.87) | 1.947 → 0.881 (0.45) / 0.599 → 0.324 (0.54) |
| `pop_fis(by_locus = TRUE, include_global = TRUE)` | 0.980 → 0.644 (0.66) / 0.479 → 0.240 (0.50) | 3.902 → 2.249 (0.58) / 2.292 → 1.269 (0.55) | 2.523 → 1.167 (0.46) / 1.161 → 0.392 (0.34) |
| `pop_global_stats()` (means) | 0.574 → 0.353 (0.62) / 0.084 → 0.049 (0.58) | 2.410 → 1.518 (0.63) / 0.872 → 0.752 (0.86) | 1.648 → 0.917 (0.56) / 0.324 → 0.202 (0.62) |
| `pop_het_obs()` (means) | 0.574 → 0.283 (0.49) / 0.084 → 0.043 (0.51) | 2.424 → 1.173 (0.48) / 0.879 → 0.723 (0.82) | 1.649 → 0.487 (0.30) / 0.323 → 0.152 (0.47) |
| `pop_het_exp()` (means) | 0.574 → 0.368 (0.64) / 0.083 → 0.053 (0.64) | 2.422 → 1.378 (0.57) / 0.885 → 0.754 (0.85) | 1.647 → 0.626 (0.38) / 0.323 → 0.169 (0.52) |
| `pop_fis()` (means) | 0.575 → 0.391 (0.68) / 0.084 → 0.055 (0.66) | 2.417 → 1.460 (0.60) / 0.878 → 0.759 (0.86) | 1.648 → 0.677 (0.41) / 0.322 → 0.175 (0.54) |

Note: SGDP times include `dev`'s ~0.7 s autosome filter in both builds (which
`speed_autosome_filter` removes separately). On HGDP at 8 threads,
`pop_het_exp(by_locus = TRUE)` and `pop_fis(by_locus = TRUE)` with
`include_global = FALSE` are +11–14 ms (`0.218 → 0.229/0.232 s`, buffered
51-group `memcpy`), while `include_global = TRUE` is 2.0x faster and
`pop_global_stats(by_locus = TRUE)` is **5.6x** faster.
