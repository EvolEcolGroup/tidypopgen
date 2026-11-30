# x87 arithmetic in the long double sums (overnight job, 30 Nov 2026)

Branch `speed_x87`, from `dev` at `28d374d9`.

## The question

The overnight job `speed_popstats` (commit `05a0a4ec`) found that
`pop_stats_dip_pseudo_cpp()` spent all its 11 s on RAD (56 x 17.3M loci) in
x87 microcode assists: it added per-locus statistics into `long double`
running sums, some statistics were +-Inf at loci with data in a single
population, so the sums became NaN early and every later x87 addition with a
NaN or Inf operand took a ~130 ns assist. Its fix (`RunningSum`) records the
infinities and adds them once at the end.

Do the other kernels with `long double` sums pay the same?
`src/window_sums_cpp.cpp`, `src/tajimas_d_window_sums.cpp` and
`src/sfs_cpp.cpp` are the only other files of `src/` with `long double`.

## The kernels and their callers

- `window_sums_cpp()` (`src/window_sums_cpp.cpp`): sums of a statistic in
  windows, for `windows_stats_generic()`, and of the blocks of the
  jackknife (`.block_sums()`, for `jackknife_stats_generic()` and the
  `jackknife_*()` functions built on it). Both R callers pass
  `long_double = FALSE`: the sums are in double (SSE), which handles
  infinite and NaN operands at full speed (SSE assists only on denormal
  numbers). Its long double branch is never used by the package. Infinite
  statistics (e.g. PBS where Fst is 1) can reach it, but cost nothing.
- `sfs_preview_cpp()` (`src/sfs_cpp.cpp`): the long double sums of
  `pop_sfs_preview()` and of `pop_sfs()` without `n_proj`, over the
  configurations (n, k) of each population, not over loci (a few thousand
  per population), with finite terms.
- `tajimas_d_window_sums_cpp()` (`src/tajimas_d_window_sums.cpp`): the sums
  of `pop_tajimas_d()` (one window), `windows_pop_tajimas_d()` (overlapping
  windows) and `jackknife_pop_tajimas_d()` (blocks as windows), five long
  double sums per locus, group and window (pi, segregating, theta_w, n and
  1), added after each block of loci (at most 4096 loci) in a serial loop.
  The terms are finite by construction (pi is 0 below two allele copies,
  loci without data are skipped), so there are no infinite or NaN operands,
  but the loop is serial and each addition loads and stores a 10-byte long
  double in memory.

## Measurements (perf on manica01)

`perf stat -I 200 -e cpu_core/assists.fp/u,cpu_core/cycles/u,cpu_core/instructions/u`
on the dev build (P-cores 4-7, 4 threads), the intervals matched to the
start and end of each function (`$B/x87/screen/` on manica01):

| dataset | function | s | FP assists | cycles | instructions |
|---|---|---|---|---|---|
| HGDP650 | `pop_tajimas_d()` | 0.46 | 0 | 3.0e9 | 6.0e9 |
| HGDP650 | `windows_pop_tajimas_d()` (100 SNPs, step 50) | 1.21 | 0 | 7.4e9 | 1.1e10 |
| HGDP650 | `jackknife_pop_tajimas_d()` (10000 SNPs) | 0.51 | 0 | 3.2e9 | 6.6e9 |
| HGDP650 | `pop_sfs_preview()` | 0.16 | 0 | 1.8e9 | 5.9e9 |
| HGDP650 | `windows_stats_generic()` (mean of `loci_pi()`) | 0.01 | 0 | 1.0e8 | 3.3e8 |
| HGDP650 | `loci_hwe()`, `qc_report_loci()`, grouped `loci_pi()`, `loci_hwe()` | 0.08-0.41 | 0 | | |
| RAD | `pop_tajimas_d()` | 1.37 | 0 | 8.6e9 | 2.1e10 |
| RAD | `pop_sfs_preview()` | 0.74 | 0 | 5.5e9 | 2.2e10 |
| RAD | `loci_hwe()` | 0.20 | 0 | 4.1e9 | 8.5e9 |

No FP assists anywhere (7 in total over the whole HGDP650 process): the
infinite values of `pop_stats_dip_pseudo_cpp()` have no counterpart in
these kernels, so the x87 assists were a problem of that kernel only (a
negative result for the other long double sums). But the Tajima's D kernel
spent most of its time at 4 threads in its serial long double loop (loads
and stores of 10-byte values), which the change below removes.

## The change

In `tajimas_d_window_sums_cpp()`:

- seg, n and n_loci are sums of integers (the number of allele copies of an
  individual is its ploidy), which double holds exactly up to 2^53, so they
  are accumulated in double (SSE) instead of long double, with the same
  results; pi and theta_w stay in long double (as `colSums()`).
- After each block, the groups are added in parallel (one OpenMP task per
  group when there are several), each group adding its loci in order, so
  the sums still do not depend on the number of cores or the block size.
- With a single window (`pop_tajimas_d()`), the five sums of a group are
  local variables during the block (`add_block_single_window()`), so the
  two long double sums stay in x87 registers instead of a load and a store
  of 10 bytes per locus, and the loop has no branch on missing data: a
  locus without valid allele copies has pi, seg, theta_w and n equal to 0,
  and adding +0 to these sums of non-negative values (which start at +0)
  leaves them unchanged, so only n_loci needs the test.

## Correctness

- New test in `test_pop_tajimas_d.R`: the genome-wide sums of 300 loci with
  missing genotypes in two groups are identical, bit for bit, to `colSums()`
  of the terms of each locus, for block sizes 7 and 1000 and 1 and 2 cores.
- Outputs of the kernel, `pop_tajimas_d()`, `windows_pop_tajimas_d()`
  (SNP and bp windows) and `jackknife_pop_tajimas_d()` compared with
  `identical()` against dev (see the smoke timings for the datasets).

## Smoke timings (P-cores 4-7 of manica01 between timing windows, indicative)

One run of each build at 4 threads (except `kernel, 1 thread`), the
functions in this order in one R process (`taj_cmp.R`), elapsed seconds;
every output identical to dev. "kernel" is `.tajimas_d_sums_by_group()` on
the grouped data (genome-wide sums, as `pop_tajimas_d()` calls it, without
the autosome filter), "ungrouped" the same with all individuals in one
group.

| dataset | function | dev | new |
|---|---|---|---|
| RAD (4 groups) | kernel | 0.906 | 0.223 |
| RAD | kernel, ungrouped | 0.267 | 0.108 |
| RAD | `pop_tajimas_d()` | 1.374 | 0.696 |
| HGDP650 (51 groups) | kernel | 0.405 | 0.083 |
| HGDP650 | kernel, 1 thread | 0.549 | 0.275 |
| HGDP650 | kernel, ungrouped | 0.038 | 0.032 |
| HGDP650 | `pop_tajimas_d()` | 0.401 | 0.084 |
| HGDP650 | `windows_pop_tajimas_d()`, 100 SNPs, step 50 | 1.071 | 0.574 |
| HGDP650 | `windows_pop_tajimas_d()`, 1 Mb, step 500 kb | 0.727 | 0.241 |
| HGDP650 | `jackknife_pop_tajimas_d()`, blocks of 10000 SNPs | 0.446 | 0.156 |

The serial loop was most of the kernel's time at 4 threads: the genotypes
are read in parallel in 0.1-0.2 s on RAD. Even at one thread the kernel is
twice as fast (the sums in registers, and no branch on missing data). The
windows (two windows per locus) and the jackknife keep long double sums in
memory, but gain from the groups in parallel and the counts in double.
`pop_tajimas_d()` on RAD also includes dev's autosome filter (about 0.45 s,
being sped up on branch `speed_autosomes`).

On RAD, a first comparison that also ran `windows_pop_tajimas_d()` (SNP
and bp windows) and `jackknife_pop_tajimas_d()` was still running in dev
after 8 minutes, when it was stopped (not timed function by function;
probably the definition of the windows over millions of contigs, in R), so
the window script times the windows and the jackknife on HGDP650 only. That
slowness is outside this change and worth a look.

## Timings on manica01

manica01 (i9-13900), 30 Nov 2026 04:57-05:09, the other sessions' jobs
paused (load 0.6 at the start); `dev` (`28d374d9`) against this branch
(`63e32d26`), both -O2 installs; `$B/x87/window.sh` (HGDP650 at 1 and 8
threads, SGDP and RAD at 4 and 8); A B B A A B, one R process per run, 1
thread on P-core 2, more on P-cores 0-7. Medians in seconds, dev → new
(ratio); every output identical in every run.

| function | HGDP650, 1 / 8 threads | SGDP, 4 / 8 threads | RAD, 4 / 8 threads |
|---|---|---|---|
| kernel (genome-wide sums by group) | 0.55 → 0.28 (0.51) / 0.38 → 0.053 (0.14) | 1.39 → 0.31 (0.23) / 1.34 → 0.22 (0.17) | 0.91 → 0.23 (0.25) / 0.89 → 0.18 (0.21) |
| `pop_tajimas_d()` | 0.55 → 0.28 (0.51) / 0.38 → 0.054 (0.14) | 2.18 → 1.16 (0.53) / 2.16 → 1.06 (0.49) | 1.38 → 0.70 (0.50) / 1.34 → 0.65 (0.49) |
| `windows_pop_tajimas_d()`, 100 SNPs, step 50 | 1.22 → 0.96 (0.79) / 1.06 → 0.52 (0.49) | | |
| `jackknife_pop_tajimas_d()` | 0.59 → 0.45 (0.76) / 0.42 → 0.11 (0.26) | | |

On SGDP and RAD, what is left of `pop_tajimas_d()` is mostly the autosome
filter (`speed_autosomes`, PR #260).
