# Faster `windows_*()` and `jackknife_*()` on many-contig datasets (6 Dec 2026)

Branch `speed_windows_tajima`, from `dev` at `6e930c64`.

## Problem

On RAD (56 individuals × 17.3M loci across 13M contigs), `windows_pop_tajimas_d()`
and `jackknife_pop_tajimas_d()` ran >8 minutes in `dev` (`dev_notes/speed_x87.md`):

1. `.window_definitions()` (`R/windows_stats_generic.R`, shared by
   `windows_pop_tajimas_d()`, `windows_pairwise_pop_fst()`,
   `windows_nwise_pop_pbs()`, and `windows_stats_generic()`) looped in R over
   every chromosome (`for (i_chrom)`), running 13M R iterations calling
   `range()`, `seq()`, and `findInterval()` and allocating 52M SEXPs.
2. `windows_pop_tajimas_d(type = "matrix")` concatenated all groups (52M rows
   on RAD) and ran `tidyr::pivot_wider()` to rebuild the wide window table.
3. `jackknife_pop_tajimas_d()` and `.jackknife_block_ids()` allocated per-block
   temporary matrices (`>2 GB` extra RAM on RAD), recomputed `harmonic_sum()`
   across 13M identical copies of `n_var`, and sorted/hashed 17.3M chromosome
   keys even when already contiguous and sorted.

## Design (`66f0d735`)

- **`src/window_sums_cpp.cpp`:** `chromosome_groups_cpp()` (single linear pass
  for contiguous factors/integers/ASCII strings, counting-sort fallback),
  `window_definitions_cpp()` (two-pass O(n_loci + n_windows) monotone two-pointer
  C++ builder), `jackknife_block_ids_cpp()` (single-pass contiguous/sorted fast
  path), and `jackknife_weighted_cpp()` (weighted delete-m jackknife in `long
  double`, zero per-block temporaries).
- **`src/tajimas_d_window_sums.cpp`:** accumulates `seg`, `n_sum`, `n_loci`
  directly into output `NumericMatrix` buffers (saving ~1.25 GB RAM on RAD),
  adds `tajimas_d_windows_stat_cpp()` (precomputed `e1`/`e2` LUT + OpenMP) and
  `jackknife_tajimas_d_cpp()` (parallel over groups in `long double`), and
  builds wide `windows_pop_tajimas_d(type = "matrix")` directly via
  `tibble::new_tibble()`.

## Correctness & verification

- `dev_notes/speed_windows_tajima/verify_parity.R` (`lib_dev` vs
  `lib_speed_windows_tajima`, `-O2` on `manica01`, 6 Dec 2026): **ALL 667 / 667
  parity checks PASSED with `identical()`** across SNP/bp/cM, overlapping/gapped
  windows, `complete`, `min_loci`, `matrix`/`tidy`/`list`/ungrouped/empty
  groups, factor/integer/character/non-ASCII/non-contiguous chromosomes,
  `n_cores = 1` vs `4`, 20k-contig RAD-like fixtures, and
  `windows_pairwise_pop_fst()`, `windows_nwise_pop_pbs()`,
  `windows_stats_generic()`, and `jackknife_*()`.
- `testthat` (`window|jackknife|tajima|bootstrap`): **944 PASS, 0 FAIL, 0 WARN**.
- `lintr::lint()` on all 9 touched R files: **0 lints**.

## Timings

### Balanced `-O2` A B B A A B benchmark (`laptopX1gen14`, 7 Dec 2026)

Indicative local `-O2` benchmark (separate `R CMD INSTALL` libraries, `-O0 count = 0`, 3 balanced `dev`/`new` pairs in A B B A A B order, separate R process per run, `same` = exact `digest` match across all 6 runs):

- `hgdp_like`: 400 individuals × 500,000 loci, 22 autosomes, 20 populations.
- `rad_like`: 56 individuals × 1,000,000 loci, 750,000 contigs (`contig_1`..`contig_750000`), 4 populations.

| Dataset | Function | Threads | `dev` med (s) | `new` med (s) | Ratio (`new/dev`) | Speedup | Identical |
|---|---|---:|---:|---:|---:|---:|---|
| `hgdp_like` | `windows_pop_tajimas_d` (SNP) | 1 | 0.333 (0.332–0.334) | 0.110 (0.110–0.110) | 0.330 | **3.0×** | TRUE |
| `hgdp_like` | `windows_pop_tajimas_d` (SNP) | 4 | 0.228 (0.226–0.228) | 0.042 (0.042–0.044) | 0.184 | **5.4×** | TRUE |
| `hgdp_like` | `windows_pop_tajimas_d` (bp) | 1 | 0.175 (0.174–0.176) | 0.101 (0.101–0.102) | 0.577 | **1.7×** | TRUE |
| `hgdp_like` | `windows_pop_tajimas_d` (bp) | 4 | 0.071 (0.070–0.071) | 0.034 (0.034–0.041) | 0.479 | **2.1×** | TRUE |
| `hgdp_like` | `jackknife_pop_tajimas_d` (SNP) | 1 | 0.141 (0.141–0.142) | 0.090 (0.090–0.090) | 0.638 | **1.6×** | TRUE |
| `hgdp_like` | `jackknife_pop_tajimas_d` (SNP) | 4 | 0.060 (0.059–0.061) | 0.032 (0.032–0.033) | 0.533 | **1.9×** | TRUE |
| `hgdp_like` | `windows_pairwise_pop_fst` (SNP) | 1 | 0.540 (0.540–0.545) | 0.530 (0.529–0.530) | 0.981 | 1.02× | TRUE |
| `hgdp_like` | `windows_pairwise_pop_fst` (SNP) | 4 | 0.319 (0.314–0.487) | 0.306 (0.301–0.314) | 0.959 | 1.04× | TRUE |
| `rad_like` | `windows_pop_tajimas_d` (SNP) | 1 | 16.276 (16.271–16.322) | 0.828 (0.828–0.830) | 0.051 | **19.7×** | TRUE |
| `rad_like` | `windows_pop_tajimas_d` (SNP) | 4 | 16.241 (16.237–16.314) | 0.783 (0.783–0.785) | 0.048 | **20.7×** | TRUE |
| `rad_like` | `windows_pop_tajimas_d` (bp) | 1 | 15.946 (15.831–15.969) | 0.583 (0.581–0.586) | 0.037 | **27.4×** | TRUE |
| `rad_like` | `windows_pop_tajimas_d` (bp) | 4 | 15.870 (15.767–16.006) | 0.539 (0.534–0.543) | 0.034 | **29.4×** | TRUE |
| `rad_like` | `jackknife_pop_tajimas_d` (SNP) | 1 | 1.307 (1.220–1.308) | 0.535 (0.533–0.537) | 0.409 | **2.4×** | TRUE |
| `rad_like` | `jackknife_pop_tajimas_d` (SNP) | 4 | 1.283 (1.190–1.292) | 0.477 (0.477–0.479) | 0.372 | **2.7×** | TRUE |
| `rad_like` | `windows_pairwise_pop_fst` (SNP) | 1 | 14.727 (14.699–14.735) | 0.830 (0.826–0.839) | 0.056 | **17.7×** | TRUE |
| `rad_like` | `windows_pairwise_pop_fst` (SNP) | 4 | 14.734 (14.657–14.851) | 0.825 (0.825–0.835) | 0.056 | **17.9×** | TRUE |

Note: on `rad_like`, `new` spends ~0.38 s inside `.gt_autosomes_only()` (scanning the 750,000 short contig names in R's regex before the `ascii_is_recognised_chr()` fix on `sex_chromosomes_phase2`); combined with `speed_autosome_filter` + `ascii_is_recognised_chr()`, the `rad_like` end-to-end speedup will be even larger.

### Optional desktop P-core confirmation (`manica01`)

- `-O2` library already built on `manica01` (`~/project_temp/claude/tidypopgen/overnight_dec6/lib_speed_windows_tajima`, `-O0 count = 0`).
- Optional final confirmation on real `hgdp`, `sgdp`, and `rad` once `manica01` is idle: `BENCH_EXTRA=dev_notes/speed_windows_tajima/bench_extra.R`, `suite = windows_tajima`.
