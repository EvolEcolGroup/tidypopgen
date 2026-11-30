# Overheads on data with millions of loci and contigs

Per-call overheads that only show on data with tens of millions of loci
and millions of contigs (the RAD data of the rad_seq article: 56 x 17.3M
loci on 13M contigs; SGDP: 50 x 20.8M on 25 chromosomes), found in the
overnight speed-up job of 29-30 Nov 2026. Each branch of that job adds its
own section: this one is `speed_popstats`, the kernel of the population
statistics of Nei (1987), `pop_stats_dip_pseudo_cpp()`
(`src/pop_stats_dip_pseudo_cpp.cpp`), used by `pop_het_obs()`,
`pop_het_exp()`, `pop_fis()` and `pop_global_stats()`.

## Population statistics (`speed_popstats`)

On RAD, `pop_het_obs()`, `pop_het_exp()`, `pop_fis()` and
`pop_global_stats()` took 11 s at any number of threads (2.5 s on SGDP),
while a pass over the genotypes takes about 0.25 s. The kernel computes the
statistics of each locus in parallel, then, after each block of 1024 loci,
added them to the genome-wide means in a serial loop, locus by locus, in
long double (x87), as R's `colMeans()` does (so that the means are
identical to those of R).

The cause: **x87 arithmetic on infinite or NaN operands takes a microcode
assist** (about 130 ns per addition instead of 3 ns: a micro-benchmark of
20M long double additions took 0.056 s with a finite sum and 2.6 s with an
infinite or NaN sum, laptopX1). At loci where only one population has data
(frequent with the missing genotypes of RAD loci), the global statistics
`Htp`, `Dstp` and `Dest` are infinite, of either sign, from the rounding of
a difference that should be 0 multiplied by `np / (np - 1) = 1 / 0`
(103,466 positive and 241,197 negative infinite values of each on RAD), as
are `Hs` and `Ht` where every population with data has a single individual
(29 and 95). Once a running sum is infinite (or NaN, after infinities of
both signs), every later addition to it takes the assist: on RAD, the five
global means that keep infinite values became NaN early, so about 86M
additions took the assist in the serial loop (86M x 130 ns = 11 s, the
whole time of the kernel). SGDP and HGDP650 have no infinite values; there
the serial loop itself (about 35 long double additions per locus, each a
load and a store of 10 bytes) was the part that did not scale.

### Design decisions

| decision | alternatives considered | why | date | decided by |
|---|---|---|---|---|
| Record whether each running sum met positive or negative infinite values, and add the infinities once, at the end | keep adding them; switch to double sums | identical to the sums in order, bit for bit (an infinite sum stays infinite, and infinities of both signs give the x87 "real indefinite" NaN either way); double sums would change the last bits of the means | 2026-11-29 | Claude |
| Update the running sums after each block in parallel, from a block buffer with the values of each statistic contiguous: a task per group (its Ho, Hs and Fis in one loop) and per global statistic (its sums with and without infinite values in one loop) | the serial loop, locus by locus; one statistic per task; a reduction of per-thread partial sums | each sum still adds its values in the order of the loci (identical results, independent of threads and block size); per-thread partial sums would change the order of the additions; with one statistic per task, each loop waited on the latency of its x87 addition, and the update was still 40% of the kernel at 1 thread on SGDP (perf); grouping the sums of a task made RAD 2.06 to 1.75 s at 1 thread and 0.91 to 0.47 s at 4 | 2026-11-30 | Claude |
| Blocks of about 2 MB of statistics, 1024 to 16384 loci (`.pop_stats_dip_pseudo()`), instead of 1024 | 1024, 4096, 16384 | two parallel regions per block: RAD at 4 threads 0.67 s (1024) and 0.47 s (16384), SGDP 0.87 and 0.65 s; HGDP (51 groups, 1608 loci per block) 0.19-0.21 s whatever the size | 2026-11-30 | Claude |

### How it works

- `RunningSum` holds the long double sum, the count and two flags of
  one statistic; `add<SKIP_INF>(v)` adds the value of the next locus:
  values that are not finite add +0 (the sum starts at +0 and can never be
  -0, so this changes nothing), infinite values set a flag, and the count
  follows the old rule (all but NaN, or only finite values for
  `mean_global_finite`). `mean()` adds +Inf and/or -Inf to the sum (once
  each) before dividing by the count, so that the means are bit-identical
  to `colMeans(na.rm = TRUE)` of the statistics by locus (including the
  sign of the NaN of infinities of both signs).
- The block buffer `b_stats` has one column of `bs` values per statistic
  (Ho, Hs and Fis of each group, then the 10 global statistics); the
  callback of each locus writes its values there, and an
  `omp parallel for` over `ngroups + 10` tasks updates the sums after each
  block, each task copying its two or three sums into local variables
  (registers) for the loop over the loci of the block.
- The statistics by locus, and their arithmetic, are unchanged.
- Tests: `test_pop_basic_stats.R`, "pop_stats_dip_pseudo_cpp means are
  colMeans with infinite values" (40 loci where a single population has
  data at 30 of them, giving infinite values of both signs or of one sign:
  the bits of every mean equal those of `colMeans()`), and the existing
  test that the results do not depend on the block size or the number of
  cores. A random check of the flag logic against the sums in order
  (40,000 vectors with infinities, NaN, -0 and denormals, 1 to 7 values per
  block) gave identical bits in every case (`flags.cpp`, not kept).

### Correctness

`probe_pop.R` (in `$B/popstats/` on manica01) saves the bits of every mean
and the digest of the bits of every statistic by locus of `dev`, and
compares the branch with them on RAD, SGDP and HGDP650, at 1 and 4 threads
and with blocks of 1024, 4096 and 16384 loci: identical in every case
(RAD has 1,034,237 infinite global statistics by locus, of both signs; SGDP
and HGDP650 none). The smoke runs of the `popstats` suite give identical
digests for every function. `edge_cases.R` (HGDP650: 300 reordered
individuals with 50,000 reordered loci, a single locus, ungrouped data, two
groups, at 1 and 3 threads, every `pop_*()` function with and without
`by_locus` and `include_global`) gives identical digests. The whole test
suite passes on manica01 (`run_suite.R`: 107 files, 5874 expectations, 0
failures; the 10 errors, in `test_gt_admixture.R` and
`test_gt_admix_methods.R`, come from ADMIXTURE not being installed on
manica01, as on `dev`).

### What was tried, and where the time goes now

- Only the flags for infinite values, with the serial loop (first
  version, not timed on its own): the micro-benchmark puts the assists at
  the whole 11 s on RAD; SGDP and HGDP650, which have no infinite values,
  would not have gained.
- One running mean per parallel task (second version): RAD 2.06 s at 1
  thread, 0.91 s at 4 (blocks of 16384); `perf record` at 1 thread on SGDP
  then showed the update of the means (`._omp_fn.0`) at 21% of the
  samples, as much as the statistics of each locus (the callback, 21%),
  and twice the sums over the genotypes (`block_sums`, 10%; the rest is
  loading the data). Grouping two or three sums per task (final version)
  gave 1.75 s and 0.47 s on RAD, 2.16 s and 0.65 s on SGDP.
- At 1 thread the kernel is now bound by the arithmetic of each locus
  (about 40 double divisions and 4 long double means for 5 groups), which
  must stay as it is for identical results: SGDP gains little at 1 thread
  (dev about 2.3-2.7 s, new 2.16 s), and gains with threads (dev does not
  scale).
- The GCC build compiles the choice of the value to add (`finite ? v :
  0.0`) to a branch in the grouped loop; an integer mask would make it
  branchless (missing genotypes come in no predictable order on RAD). Not
  tried: at most a few tenths of a second at 1 thread.
- The statistics by locus cost 5-7 s more than the means on RAD in both
  builds (3 GB of matrices for `by_locus` of all four, 1.4 GB for
  `pop_global_stats(by_locus = TRUE)`): the zero-filling and page faults of
  their allocation (Rcpp fills new matrices with zeros) and the writes.
  `Rcpp::no_init` would skip the zero-filling (every element is written).
  Not tried; a separate change.

### Smoke timings (indicative)

manica01, 30 Nov 2026, cores 4-7 (P-cores, allowed for this job while no
timing window ran; test suites ran on cores 0-3 at the same time), one
run each, seconds; `dev` is `28d374d9`, new is `05a0a4ec`. All digests
identical.

`bench_run.R`, `popstats` suite (`$B/popstats/bench_extra.R`), 2 threads
(dev 00:11-00:14, new 01:20-01:22):

| function | rad dev | rad new | sgdp dev | sgdp new | hgdp dev | hgdp new |
|---|---|---|---|---|---|---|
| kernel (`.pop_stats_dip_pseudo()`) | 10.323 | 0.815 | 2.284 | 1.017 | 0.460 | 0.302 |
| `pop_het_obs()` | 10.958 | 1.290 | 2.954 | 2.013 | 0.463 | 0.299 |
| `pop_het_exp()` | 10.935 | 1.325 | 2.992 | 1.963 | 0.465 | 0.299 |
| `pop_fis()` | 10.835 | 1.351 | 2.949 | 2.029 | 0.460 | 0.307 |
| `pop_global_stats()` | 10.615 | 1.295 | 2.954 | 1.991 | 0.459 | 0.311 |
| `pop_global_stats(by_locus = TRUE)` | 12.934 | 9.537 | 4.481 | 3.808 | 0.500 | 0.615 |
| `pop_het_obs()`, ungrouped | 3.254 | 1.002 | 2.382 | 1.401 | 0.202 | 0.081 |

The exported functions include `dev`'s autosome filter in both builds
(0.45 s per call on RAD, 0.7-1.1 s on SGDP, which leaves out its loci on
X, Y and MT; see `speed_autosomes`). The hgdp `by_locus` run of the new
build is a single run (0.35 s in an earlier run of the previous version,
whose by-locus path is the same): to be checked in the timing window.

The kernel alone (`probe_pop.R`, `pop_stats_dip_pseudo_cpp()`, means
only, blocks of 16384; the new build at 01:16-01:20, dev at 01:20-01:21
while a smoke run used the same cores, so dev's numbers are slightly high):

| dataset | dev 1 thread | new 1 thread | dev 4 threads | new 4 threads |
|---|---|---|---|---|
| rad | 10.3 (at 2 threads) | 1.75 | 10.3 (at 2 threads) | 0.47 |
| sgdp | 2.72 | 2.16 | 2.35 | 0.65 |
| hgdp | 0.72 | 0.73 | 0.49 | 0.21 |

### Timings on manica01

manica01 (i9-13900), 30 Nov 2026 02:31-03:00, the other sessions' jobs
paused (load 0.5 at the start); `dev` (`28d374d9`) against this branch
(`05a0a4ec`), both -O2 installs; suite of `$B/popstats/bench_extra.R`
(`kernel` is `pop_stats_dip_pseudo_cpp()` alone; the exported functions
include `dev`'s autosome filter in both builds); A B B A A B, one R process
per run, 1 thread on P-core 2, 8 threads on P-cores 0-7. Medians in seconds
at 1 / 8 threads, dev → new; every output identical in every run.

| function | HGDP650 (51 groups) | SGDP (5 groups) | RAD (4 groups) |
|---|---|---|---|
| kernel | 0.67 → 0.57 / 0.30 → 0.084 | 2.71 → 1.91 / 1.95 → 0.30 | 10.77 → 1.58 / 10.26 → 0.26 |
| `pop_het_obs()` | 0.67 → 0.58 / 0.29 → 0.084 | 3.46 → 2.69 / 2.77 → 1.15 | 11.24 → 2.06 / 10.89 → 0.73 |
| `pop_het_exp()` | 0.67 → 0.57 / 0.29 → 0.084 | 3.35 → 2.58 / 2.63 → 1.03 | 11.24 → 2.05 / 10.75 → 0.74 |
| `pop_fis()` | 0.67 → 0.57 / 0.29 → 0.084 | 3.35 → 2.58 / 2.61 → 1.04 | 11.24 → 2.05 / 10.77 → 0.73 |
| `pop_global_stats()` | 0.67 → 0.57 / 0.29 → 0.084 | 3.35 → 2.58 / 2.70 → 1.03 | 11.24 → 2.05 / 10.85 → 0.73 |
| `pop_global_stats(by_locus = TRUE)` | 0.88 → 0.78 / 0.50 → 0.29 | 4.73 → 4.02 / 4.08 → 2.42 | 17.30 → 8.15 / 16.95 → 6.79 |
| `pop_het_obs()` ungrouped | 0.26 → 0.14 / 0.17 → 0.028 | 2.42 → 1.65 / 2.17 → 0.87 | 3.49 → 1.39 / 3.27 → 0.64 |

The single run of `pop_global_stats(by_locus = TRUE)` on HGDP that looked
slower in the smoke runs (0.50 → 0.62 s) was noise: 0.89 / 0.58 here. What
is left on SGDP and RAD is mostly the autosome filter (`speed_autosomes`)
and, with `by_locus`, building the by-locus tibbles.

### Grouped `loci_*()` on RAD and SGDP

Not the same cause: grouped `loci_alt_freq()` on RAD at 4 threads takes
3.6 s with `type = "tidy"` (the default) and 0.27 s with `type =
"matrix"`, and its kernel 0.24 s (`rprof_grouped.R`, `dev`). `Rprof`: 48%
in `tibble::new_tibble()` and 12% in `t()` of `format_grouped_output()`,
which builds a long tibble of 17.3M x 4 = 69M rows (the locus names
repeated for each group, the group column, the values), with the garbage
collections that these vectors trigger. Left for later: a lighter tidy
output (e.g. a factor or compact representation of the repeated names)
would change the output.

### Open questions

- Whether to make the choice of the value to add branchless, and to skip
  the zero-filling of the by-locus matrices (`Rcpp::no_init`), as further
  commits (see above); neither changes the results.
- Other kernels that accumulate long double sums of values that can be
  infinite (`window_sums_cpp()`, `tajimas_d_window_sums.cpp`, `sfs_cpp.cpp`)
  may pay the same assists within windows that contain infinite values;
  not checked.
