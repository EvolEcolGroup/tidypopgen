# Speed of `gt_dapc()` with a PCA of missing genotypes (overnight, 29 Nov 2026)

Branch `speed_dapc`, from `dev` at `28d374d9` (1.1.0.9005). Part of the
overnight speed-ups (one area per PR); timings on manica01.

## The problem

With a PCA of missing genotypes (the default of `gt_pca()` when genotypes
are missing), `gt_dapc()` estimates the loadings of each locus by a least
squares regression on the scores (`loci_lsq_loadings()` ->
`grm_loci_lsq_cpp()`; see `gt_pca.md`, "DAPC and pcadapt with missing
genotypes"). On HGDP650 it took 2.6 s (0.09% missing) and 3.5 s (24%
missing), on SGDP (50 x 20.8M loci) 5.0 s and on RAD (56 x 17.3M loci, 45%
missing) 39-50 s (dev, 4 E-cores of manica01, `n_pca = 10`, one run each).

### Where the time went (dev)

Each step of `gt_dapc()` timed on its own (`profile_dapc.R`, the installed
-O2 build of dev, 4 E-cores of manica01, `n_pca = 10`, 29 Nov 2026), on RAD
(56 individuals, 17.3M loci, 45% missing genotypes; 7.9M loci with more
than half of their genotypes missing):

| Step | seconds |
|---|---|
| `V <- x$v[, 1:n_pca]` (method of `matrix_int_names`) | 1.38 |
| `pca_match_loci()` (`match()` of 17.3M names, allele checks) | 3.41 |
| `grm_loci_lsq_cpp()` | 11.57 |
| `sweep()` and `coefs[too_sparse, ] <- NA` | 3.45 |
| `V[] <- coefs` | 1.38 |
| `var.load` (`%*%`) | 0.39 |
| `apply(var.load, 2, f1)` (`var.contr`) | 3.08 |

The steps add up to 24.7 s, but the whole call took 37-50 s: with all its
copies of m x 10 matrices alive at once (1.4 GB each; 16.6 GB resident at
the peak), memory allocation and page faults cost the rest.

In the kernel, each locus had a branch on each genotype (unpredictable),
the sums of `w_i` over its missing individuals, and a Cholesky
decomposition (`LLT`) with Eigen's estimate of its condition number
(`rcond()`, up to 10 solves, with allocations), even for the loci without
missing genotypes, whose system is always `X^T X`. With 56 individuals, the
decomposition and the estimate dominate; perf of the new kernel on RAD
still gives about 40% of its time to Eigen's decompositions and solves.

## The design

Three changes, each giving the same objects as dev (bit for bit, checked
with `identical()` and the digests; see "Correctness").

1. **The regression kernel `grm_loci_lsq_cpp()`** (`src/gt_grm_plink.cpp`;
   only this function and new helpers just above it, away from the GRM code
   that another session edits):
   - the bytes of a locus are first turned into three bit masks (genotype 1,
     genotype 2, missing; 64 individuals per word), and the sums visit the
     set bits in the order of the individuals: no branch on each genotype,
     and the same summation order as before (so the same values);
   - the system `X_O^T X_O` of a locus depends only on its pattern of
     missing genotypes: the Cholesky decomposition of the complete pattern
     (`X^T X`) is computed once, and those of other patterns are kept in a
     direct-mapped cache of each thread (1,024 slots, keyed by a hash of the
     mask, with the mask compared on a hit). A locus whose pattern is cached
     needs neither the sums of `w_i` over its missing individuals nor a
     decomposition. The system of a pattern is the same whichever locus
     built it, so the results do not depend on the cache or the threads;
   - `LLT::rcond()` (the test of nearly singular systems, up to 10 solves
     and several allocations per call, the largest cost per locus with few
     individuals) is skipped when a cheap upper bound of `||A^-1||_1`,
     `||L^-1||_inf ||L^-1||_1` (q^3/6 multiply-adds), shows that the
     estimate is at least 100 times the tolerance (Eigen's estimate is a
     lower bound of `||A^-1||_1`, so it is then surely above): the decision
     is always that of `rcond() >= 1e-10`;
   - loci with more than `max_missing` of their genotypes missing (`NA`
     anyway) are not solved (`max_missing` is passed to the kernel);
   - the coefficients are multiplied by the scale of the scores in the
     kernel (`coef_scale`), instead of `sweep()` in R (which built two more
     m x n_pca arrays).
2. **`gt_dapc()` in R**: no copy of the loadings `x$v` (the regression's
   matrix is used directly, and with complete genotypes `x$v` itself, or
   its first columns); `var.contr` one column at a time instead of
   `apply()` (which copied the m x n_da matrix several times); the names
   of the loci are added back once.
3. **`pca_match_loci()`** (also used by `predict.gt_pca()`): when `data` has
   the loci of the PCA in the same order with the same alleles (the usual
   case, e.g. the `gen_tibble` of the PCA), the indices are `seq_len()`,
   without `match()` of millions of names (`identical()` compares the
   pointers of the strings); names are checked for duplicates
   (`any_duplicated_names()`), since `match()` gives the first locus of a
   duplicated name.


## Tried and dropped

- **`var.contr` by an R loop over the columns** (instead of `apply()`):
  on RAD's 17.3M loci and 3 functions, 2.7 s alone and about 4.5 s inside
  `gt_dapc()` (each column allocates and page-faults three vectors of
  138 MB), against 3.1 s for `apply()`; the C++ version
  (`dapc_var_contr_cpp()`) takes a fraction of a second.
- **Sums over the individuals added to the accumulators in memory** (two
  entries at a time, as in dev, after the bit masks and the cache): the
  kernel took 8.5 s on RAD and 1.97 s on masked HGDP650 (max_missing 1,
  4 E-cores) against 7.8 s and 1.59 s with the sums of blocks of 8 entries
  in registers (kept).
- **A bigger or associative cache** was not tried: on RAD the patterns of
  missing genotypes are diverse (45% missing over 56 individuals), so the
  cache mostly saves the complete loci and the loci missing in the same
  few individuals; counting the patterns in R took too long to finish.
- **A hand-written Cholesky decomposition and solve** (the rest of the
  kernel's time on RAD, about 40% in perf, with Eigen's dynamic-size
  kernels): not tried, as it would change the rounding of the
  coefficients (Eigen's order of operations depends on its version and on
  alignment), and the goal was outputs identical to dev's.
- **Summing over the genotyped individuals when more than half are
  missing** (the brief's idea): with `max_missing = 0.5` (the default)
  such loci are `NA` and are no longer solved; with `max_missing > 0.5` it
  would change the rounding of their coefficients, so it was left out.


## Correctness

All the outputs are identical to those of dev (`$B/lib_dev`, `28d374d9`):

- **The four datasets** (`gt_dapc(n_pca = 10)`, `max_missing = 0.5`,
  `n_cores = 4`): the digests of the whole `gt_dapc` objects (call
  included) of the smoke runs of `bench_run.R` are equal on hgdp, the
  masked hgdp, sgdp and rad, and `identical()` is `TRUE` on the saved
  objects (`save_dapc.R`, `compare_dapc.R`). So the assignments, the
  posteriors and the rankings of the loci are unchanged.
- **Edge cases** (`edge_cases.R`, on bigsnpr's `example-missing.bed`, 200
  individuals, 4 groups): `n_cores` 1 and 2, default `n_pca`, all the
  components, `max_missing` 1, 0 and 0.1, no loadings of the loci, grouped
  `data`, filtered and reordered individuals, loci filtered and reordered
  with `data` with more loci than the PCA, a PCA of imputed genotypes with
  `n_pca` below and equal to `k`, `data` set to imputed genotypes, three
  loci, a `gt_cluster_pca`, pseudohaploid individuals, and
  `loci_lsq_loadings()` alone: all identical, except one case below.
- **A single locus** (a PCA of one complete locus, `k = 1`): `var.contr`
  keeps `"LD1"` as its column name, as with more loci; dev's `apply()`
  simplified the single row to a vector, whose names became row names and
  were then replaced, so dev's `var.contr` had no column names. The values
  are the same. Kept as a fix (for Andrea to confirm).
- **Serialised bytes**: a first version reused the names of the loci of
  the PCA, whose vector can carry R's "growable" bit; `identical()` was
  `TRUE` but `serialize()` (and so the digests) differed on hgdp. The names
  are now copied, as dev's code did.
- **Tests**: `test_gt_dapc_and_tidiers.R` passes (102 expectations), with
  new tests for shared patterns of missing genotypes (the cache, two words
  per mask, complete loci, against `lm.fit()`, 1 and 2 cores), for
  `var.contr` against the R formula (`expect_identical()`), and for
  `pca_match_loci()` (same order, reordered, more loci, duplicated
  names). The whole suite passes except the 10 tests of `gt_admixture()`,
  which need the ADMIXTURE program (not installed on manica01).
- The decision on nearly singular systems is Eigen's `rcond() >= 1e-10`
  in every case: the bound only skips the estimate when it is surely above
  100 times the tolerance.


## Smoke timings (E-cores of manica01, indicative)

`bench_run.R` with the `dapc` suite, 4 threads on the E-cores 12-15 of
manica01 (other agents busy on other cores; indicative only), one run each,
30 Nov 2026, 01:04-01:10:

| Dataset | dev (s) | new (s) | ratio |
|---|---|---|---|
| hgdp (0.09% missing) | 3.16 | 1.00 | 3.2 |
| hgdp, 24% masked | 3.69 | 1.57 | 2.4 |
| sgdp | 5.71 | 1.27 | 4.5 |
| rad | 50.3 | 13.3 | 3.8 |

The kernel alone (`kernel_only.R`, `max_missing = 1` so that every locus
is solved, 4 threads, 2-3 calls): RAD 11.7 s (dev) against 7.7 s (from
the second call; see "Open questions"), masked hgdp 2.66 s against
1.48 s.


## Timings on manica01

manica01 (i9-13900), 30 Nov 2026 03:10-03:35, the other sessions' jobs
paused (load 0.2 at the start); `dev` (`28d374d9`) against this branch
(`400e208d`), both -O2 installs; `gt_dapc(n_pca = 10)` with the PCAs cached
beforehand (`$B/dapc/window.sh`, `bench_extra.R`); A B B A A B, one R
process per run, 1 thread on P-core 2, 8 threads on P-cores 0-7. Medians in
seconds (min-max); the digests of the whole `gt_dapc` objects agree in
every run.

| dataset | threads | dev | new | new / dev |
|---|---|---|---|---|
| HGDP650 | 1 | 4.22 (4.22-4.24) | 1.69 (1.69-1.70) | 0.40 |
| | 8 | 1.32 (1.32-1.33) | 0.37 (0.37-0.38) | 0.28 |
| HGDP650 with 24% missing | 1 | 6.61 (6.61-6.62) | 2.94 (2.94-2.95) | 0.45 |
| | 8 | 1.27 (1.27-1.27) | 0.44 (0.44-0.44) | 0.35 |
| SGDP | 1 | 2.63 (2.63-2.63) | 0.62 (0.62-0.63) | 0.24 |
| | 8 | 2.51 (2.51-2.59) | 0.49 (0.49-0.49) | 0.20 |
| RAD | 1 | 42.36 (42.32-42.43) | 11.45 (11.44-11.45) | 0.27 |
| | 8 | 19.74 (19.74-19.75) | 5.25 (5.24-5.26) | 0.27 |

These runs are first calls in their process, so they include the first-call
cost on RAD described below.

## Open questions

- **A first-call cost on RAD**: in one process, the first call of the new
  kernel on RAD took about 5 s longer than the next ones (12.9 s, then
  7.7 s; dev: 11.7 s each time), with more user time (31.7 s against
  26.5 s on 4 threads), not system time; reading the whole backing file
  again just before the kernel (`loci_missingness()`) removed it. Not seen
  on masked HGDP650. Not explained: the timed `gt_dapc()` runs are first
  calls, so this cost is in the smoke timings above.
- `var.contr` of a single locus now has the names of the discriminant
  functions as column names (see "Correctness"): a fix, for Andrea to
  confirm.
- The remaining time on RAD is mostly Eigen's dynamic-size Cholesky
  decompositions and solves; fixed-size code (or a hand-written
  decomposition) would be faster but would change the rounding of the
  loadings.

## Reproduce

The scripts are in `$B/dapc/` on manica01
(`B=~/project_temp/claude/tidypopgen/overnight`): `mask_hgdp.R` (the
masked copy of HGDP650), `bench_extra.R` (the `dapc` suite of
`bench_run.R`, with the PCAs cached in `$B/dapc/data/`), `profile_dapc.R`
(the time of each step of `gt_dapc()`), `kernel_only.R` (the kernel alone),
`save_dapc.R` and `compare_dapc.R` (the outputs of two builds), and
`window.sh` (the timing window).
