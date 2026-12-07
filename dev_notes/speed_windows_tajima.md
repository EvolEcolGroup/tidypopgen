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

### Indicative local `-O2` A/B medians (laptopX1gen14, 4 threads, A B B A)

- Synthetic RAD (300k contigs, 435k loci, 56 indivs, 4 groups):
  - `.window_definitions()` SNP: `7.142 → 0.010 s` (**~714×**); bp: `5.978 → 0.036 s` (**~166×**)
  - `windows_pop_tajimas_d()` (100 SNPs, step 50): `6.70 → 0.257 s` (**26×**; ~0.15 s is `.gt_autosomes_only`)
  - `windows_pop_tajimas_d()` (200 bp, step 100): `7.56 → 0.270 s` (**28×**)
  - `jackknife_pop_tajimas_d()` (10,000 SNPs): `0.599 → 0.212 s` (**2.8×**)
  - `windows_pairwise_pop_fst()` (100 SNPs, step 50): `6.54 → 0.284 s` (**23×**)
- Synthetic HGDP (22 chroms, 440k loci, 200 indivs, 20 groups):
  - `windows_pop_tajimas_d()` SNP / bp: **2.3× / 2.1×**; `jackknife_pop_tajimas_d()`: **2.0×**.

### Desktop P-core timing window (`manica01`)

- `-O2` library already built on `manica01` (`~/project_temp/claude/tidypopgen/overnight_dec6/lib_speed_windows_tajima`, `-O0 count = 0`).
- Queued to run once `tidygensel`'s `05_run_selscan.sh` (pinned to P-core 2)
  finishes: `BENCH_EXTRA=dev_notes/speed_windows_tajima/bench_extra.R`,
  `suite = windows_tajima` on `hgdp`, `sgdp` (A B B A A B, 1 and 8 threads) and
  `rad` (`new` 1 and 8 threads + capped `dev` check).
