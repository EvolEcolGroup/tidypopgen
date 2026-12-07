# Speeding up `gt_pcadapt()` (overnight job, 29-30 Nov 2026)

Branch `speed_pcadapt` (from `dev` at `28d374d9`), two commits:

- `14c07b39` `gt_pcadapt()`: its own t-score kernel, in one pass that
  counts the missing genotypes;
- `8d0cf945` `gt_pcadapt()`: robust distances in parallel, with faster
  medians (identical to bigutilsr).

The scripts are in `speed_pcadapt/` (copies): `compare.R` (against
bigsnpr), `edge.R` and `compare_edge.R` (edge cases, dev against new),
`profile_new.R` (steps of the new code), `diag_rad.R` (the largest
differences on rad), `prep_masked.R` (the masked copy of HGDP650),
`bench_extra.R` (the `pcadapt` suite of `bench_run.R`) and `window.sh` (the
timing window). On manica01 they run from `$B/pcadapt/scripts/`
(`B=~/project_temp/claude/tidypopgen/overnight`), with the cached inputs in
`$B/pcadapt/data/` and the logs in `$B/pcadapt/logs*/`.

## The problem

`gt_pcadapt()` called `bigsnpr::snp_pcadapt()`, which does three things:

1. the t-scores of the regression of each locus on each of the `k` scores
   (bigsnpr's `multLinReg()`, C++): 3`k` multiply-adds for every genotype,
   read through bigstatsr's accessor (two index vectors, a decode to double
   and a branch on missing values for each genotype);
2. the robust Mahalanobis distance of the t-scores
   (`bigutilsr::dist_ogk()`): two steps of the OGK estimate (Maronna and
   Zamar 2002), each with the robust scale (tau-scale: two medians by
   `std::nth_element()` on a copy, then two passes) of each column and of
   the sum and difference of every pair of scaled columns, i.e. `k^2` scales
   of vectors of `m` values per step, all on one thread, then a reweighted
   estimate and `mahalanobis()` in R;
3. the genomic control (`bigsnpr::snp_gc()`).

Before calling it, `gt_pcadapt()` also counted the missing genotypes of every
locus in one more pass (`.loci_n_missing()`), for `max_missing`.

Breakdown of dev (bigsnpr's functions called directly by `compare.R`,
k = 5, 4 E-cores of manica01, 29-30 Nov; the machine was shared with
another session's work, so the numbers are indicative):

| dataset | loci tested | `multLinReg()` | `dist_ogk()` | `snp_pcadapt()` |
|---|---|---|---|---|
| hgdp (1,043 x 643,733, 0.09% missing) | 643,685 | 3.11 s | 1.55 s | 3.73 s |
| hgdp_m (the same with 25% missing) | 643,667 | 3.17 s | 1.40 s | 3.52 s |
| sgdp (50 x 20.8M, complete) | 19,851,715 autosomal | 5.75 s | 41.7 s | 46.4 s |
| rad (56 x 17.3M, 45% missing) | 9,243,671 | 2.90 s | 24.2 s | 25.5 s |

On HGDP-sized data the t-scores dominate; with tens of millions of loci and
few individuals, the robust distance does.

The benchmark data: loci with a single genotype among the individuals
genotyped are dropped first (`gt_pcadapt()` stops on them: 48 on hgdp,
124,832 on sgdp, 161,778 tested on rad); hgdp_m is HGDP650 with each
individual's genotypes set to missing with a probability drawn uniformly in
0.1-0.4 (seed 42; 24.7% missing; `prep_masked.R`); the PCA is
`gt_pca(k = 10)` (of genotypes with missing values, the default), computed
once with dev.

## The design

### t-scores (`pcadapt_tscores_cpp()`, `src/pcadapt_cpp.cpp`)

The t-score of a locus on a component needs, over the individuals genotyped
at the locus, sum(x), sum(x^2), sum(x y), sum(y), sum(y^2) and their number
(bigsnpr's formula). The kernel:

- reads the raw bytes of the locus once (lookup table from `code256`, so
  imputed codes and `gt_set_imputed()` work), and lists, without branches,
  the individuals with a genotype other than 0 (with their genotype) and
  those with a missing genotype; the same pass counts sum(x) and sum(x^2)
  in packed 16-bit integer fields (exact) and the missing genotypes as
  `loci_missingness()` counts them (so the extra pass of dev is gone);
- applies `max_missing` and the 3-individual minimum (the loci not tested
  get NA and no further work; `gt_pcadapt()` applies the same rule to the
  returned counts);
- sums x y over the genotypes other than 0 only, in the order of the
  individuals, multiply then add, so that it is bigsnpr's sum exactly;
- takes sum(y) and sum(y^2) as the totals over all individuals (computed
  once, in bigsnpr's order) minus the sums over the missing individuals;
- computes the t-scores with the arithmetic of `multLinReg()`.

Each genotype 1 or 2 costs `k` multiply-adds and each missing genotype 2`k`
adds; genotypes 0 cost nothing after the listing pass. The sums are kept in
registers in chunks of at most 8 components (a template with `#pragma GCC
unroll`, checked in the assembly). With complete genotypes all the sums are
bigsnpr's, so the t-scores are identical; with missing genotypes sum(y) and
sum(y^2) differ from bigsnpr's by rounding. Codes that are not small
integers (dosages) take a double path that sums x and x^2 in bigsnpr's
order. As in `multLinReg()`, a code of 3 is missing for the t-scores
(bigsnpr turns NA into 3): a tetraploid dosage of 3 is treated as missing
(kept for parity, see the open questions).

### Robust distance (`.dist_ogk()`, `ogk_step_cpp()`, `ogk_dist_cpp()`)

- The tau-scales of each step are independent: they run in parallel
  (OpenMP). Each worker has a buffer of an eighth of the `m` values (at
  least 131,072), and the workers share one buffer of `m` values for the
  rare medians that need all of them (taken one worker at a time); the
  number of workers is capped so that the buffers take at most max(16 `m`
  bytes, 1 GB), and they are allocated before the parallel regions (first
  version: one buffer of `m` doubles per thread, 5 GB with 20M loci and 32
  threads; changed after the review of PR #258).
- Each median takes one pass: two values from a regular sample (16,384
  values) bracket the order statistic with about 6 standard deviations of
  margin; one branch-free pass counts the values below and tied with the
  bracket ends, keeps the smallest above, and copies those strictly inside
  (about 5%) for `std::nth_element()`; ties with the bracket ends (many
  loci of SGDP have identical t-scores) are only counted; if the order
  statistic falls outside the bracket, all the values are copied, as in
  bigutilsr.
- The sum and difference vectors are computed on the fly (no copies).
- Medians are order statistics, and every other sum keeps bigutilsr's order
  and arithmetic, so the distances are identical to bigutilsr's; the
  products with the eigenvectors, the reweighting and `mahalanobis()` stay
  in R (bigutilsr's code), so that the BLAS gives the same results.

The `mhtest` object is built as in `snp_pcadapt()` (the same `predict`
function, built from the same text, and `bigsnpr::snp_gc()`), and the error
path for loci with a single genotype is unchanged (caught after the
failure, then `stopifnot_variable_loci()`). bigutilsr, a dependency of
bigsnpr, is in Suggests (the test of `.dist_ogk()`).

## Correctness

Against bigsnpr (what dev runs), `compare.R`, k = 5:

| dataset | t-scores | final scores, max rel. diff | genomic control | top-1000 ranking; outliers p < 1e-5 and q < 0.1 (BH) |
|---|---|---|---|---|
| hgdp | identical on the 488,797 complete loci; max abs. diff 3.9e-14 | 3e-15 | identical | identical (901 and 4,396 loci) |
| hgdp_m | max abs. diff 2e-13 | 1.1e-14 | rel. diff 4e-16 | identical (945 and 4,315) |
| sgdp | identical | identical (bit for bit) | identical | identical |
| rad | identical on the 1,514,978 complete loci; see below | 1.3e-8 | rel. diff 1.3e-11 | identical (1,307,552 and 2,047,870) |

On rad (`diag_rad.R`), the median relative difference of the t-scores is
1.2e-15; the largest relative differences (up to 1.2e-6) are of t-scores
near 0 (absolute differences ~1e-15), and those of loci fitted almost
exactly (1 - r^2 < 1e-6, huge t-scores) reach 6e-9 relative (8e-5
absolute): rounding amplified by ill-conditioning, where bigsnpr's own
values are no more accurate. The robust distances of the same t-scores are
identical to bigutilsr's on all four datasets.

Edge cases, dev against the new build (`edge.R`, `compare_edge.R`), all
with the same NA patterns, classes and attributes, and the same errors:

- lobsters (missing genotypes), k = 1, 2, 10, on 1 and 2 cores; grouped;
  filtered and reordered individuals and loci; `max_missing` = 0 (error
  "system is computationally singular", as dev), 0.02 and 1: max rel. diff
  of the scores 1.5e-15 to 1.4e-13;
- imputed genotypes with a PCA of imputed genotypes: identical; with a PCA
  of missing genotypes: 5e-15;
- a single locus (errors identical to dev's), a locus heterozygous in every
  individual (the same `stopifnot_variable_loci()` error, k = 1 and 3);
- pseudohaploid individuals (`gt_pseudohaploid()`): 6e-15; tetraploid
  dosages: 4.2e-15 (a dosage of 3 missing, as in bigsnpr).

Tests (`test_gt_pcadapt.R`, 43 expectations): identical to `snp_pcadapt()`
with imputed genotypes; equal (tolerance 1e-12) with missing genotypes and
filtered and reordered individuals and loci; identical with 1 and 2 cores
and through the double path of non-integer codes; `.dist_ogk()` identical
to `bigutilsr::dist_ogk()` on 140,000 rows (so that the bracketed medians
are used), with ties, and odd and even numbers of rows. The first commit
alone passes its 41. Full test suite with the final build (4 E-cores, 30 Nov): 5,853 passed, 0 failed, 15 skipped, and 10 errors, all in `test_gt_admixture.R` and `test_gt_admix_methods.R` (ADMIXTURE is not installed on manica01; dev fails the same way).

## Smoke timings (E-cores 8-11 of manica01, indicative)

`gt_pcadapt(k = 5)`, whole call, 4 threads (`compare.R`, dev's computation
and the new one back to back in one process), with the machine shared with
another session's timing runs (load 5-10):

| dataset | dev | new | t-scores dev / new | robust distance dev / new |
|---|---|---|---|---|
| hgdp | 3.73 s | 0.70 s | 3.11 / 0.29 s | 1.55 / 0.40 s |
| hgdp_m | 3.52 s | 0.69 s | 3.17 / 0.35 s | 1.40 / 0.51 s |
| sgdp | 46.4 s | 16.0 s | 5.75 / 0.96 s | 41.7 / 12.9 s |
| rad | 25.5 s | 12.4 s | 2.90 / 0.81 s | 24.2 / 11.2 s |

`bench_run.R` with the `pcadapt` suite, dev at 4 threads (the set-up runs): hgdp 3.5 s (hgdp_m 3.5 s), sgdp 48.6 s, rad 30.9 s; the same runs of the new build were under way on 30 Nov.

Steps of the new `gt_pcadapt()` on sgdp (`profile_new.R`), 4 threads / 1
thread: `.gt_autosomes_only()` 1.4 / 1.4 s; t-scores 0.9 / 2.7 s; OGK
scales (C++: two steps and the distances) 8.3 / 15.4 s; the R tail of the
distance (products, median, reweighting, `mahalanobis()`) 4.9 / 5.4 s;
`snp_gc()` and the `mhtest` object 3.2 / 3.2 s; whole 19.8 / 32.5 s. The
scales scale poorly from 1 to 4 E-cores (0.26 s per scale on one, about
0.5 s on four): they stream vectors of 20M values, and the four E-cores of
a cluster share their bandwidth (the P-cores of the timing window should do
better).

## Tried and dropped

- Accumulators in arrays indexed by the component, with a loop of run-time
  length: GCC kept them in memory (a load, an add and a store per
  individual), so the per-component loops are templates with `#pragma GCC
  unroll` (checked in the assembly: the sums stay in registers).
- Exact t-scores everywhere (sum(y) and sum(y^2) over the individuals
  genotyped, rather than the totals minus the missing ones): would match
  bigsnpr bit for bit on every dataset, for about 2`k` more operations per
  genotyped individual at loci with missing genotypes. Not implemented (see
  the open questions).

## Next steps

- The rest of `gt_pcadapt()` on tens of millions of loci, now as long as
  the OGK scales: `snp_gc()` takes 3.2 s on sgdp (`na.omit()` of a 20M-row
  data frame, then a median), the R tail of the distance about 5 s
  (`sweep()`, `mahalanobis()`, the median of the distances), and
  `.gt_autosomes_only()` 1.4 s. The first two could be reproduced exactly
  with fewer copies (the BLAS products would have to stay in R).
- The OGK scales are bandwidth-bound: fewer passes per scale would help
  most at 1 thread.
- Profile the t-score kernel at one thread on HGDP (its listing pass runs
  about 19 instructions per genotype); skipping 8-byte words of genotype 0
  would help data with many rare variants (sgdp, rad).

## Timings on manica01

manica01 (i9-13900), 30 Nov 2026 00:21-00:42, the other sessions' jobs
paused (load 0.6 at the start); `dev` (`28d374d9`) against this branch
(`8d0cf945`), both -O2 installs; `gt_pcadapt(k = 5)` with the PCA
(`gt_pca(k = 10)`) and the tested loci cached beforehand
(`dev_notes/speed_pcadapt/window.sh` and `bench_extra.R`); A B B A A B,
one R process per run, 1 thread on P-core 2, 8 threads on P-cores 0-7.
Medians in seconds (min-max); the outputs agree in every run (scores
within 1e-6 relative of dev's, same NAs, same outliers at p < 1e-5).

| dataset | threads | dev | new | new / dev |
|---|---|---|---|---|
| HGDP650 (1,043 x 643,733) | 1 | 6.37 (6.37-6.45) | 1.72 (1.72-1.72) | 0.27 |
| | 8 | 2.15 (2.14-2.16) | 1.01 (1.00-1.12) | 0.47 |
| HGDP650 with 25% missing | 1 | 6.37 (6.36-6.45) | 1.24 (1.24-1.25) | 0.20 |
| | 8 | 1.48 (1.48-1.48) | 0.40 (0.40-0.40) | 0.27 |
| SGDP (50 x 20.8M) | 1 | 37.31 (37.31-37.32) | 17.22 (17.22-17.26) | 0.46 |
| | 8 | 30.45 (30.39-30.56) | 9.45 (9.42-9.49) | 0.31 |
| RAD (56 x 17.3M, 45% missing) | 1 | 26.07 (26.05-26.16) | 15.64 (15.63-15.65) | 0.60 |
| | 8 | 22.39 (22.39-22.56) | 11.73 (11.70-11.73) | 0.52 |

What is left on SGDP and RAD (from the profile above): bigutilsr's R tail
of the distance, `snp_gc()`, and `.gt_autosomes_only()` (the
`speed_autosomes` branch), all shared by both builds.

## Open questions

- bigsnpr treats a code of 3 as missing in the t-scores, so a tetraploid
  dosage of 3 is missing in `gt_pcadapt()` (dev and new). Kept for parity;
  fixing it would change the results of polyploid data.
- Exact equality with bigsnpr on data with missing genotypes is possible at
  some cost (see "Tried and dropped"); the rounding differences change no
  outlier or ranking on the four datasets.

## Speeding up the OGK tail, genomic control and pair scales (6 Dec 2026, branch `speed_pcadapt_tail`)

Addressed the remaining R-level bottlenecks from "Next steps" above (`e2d86472`):

- **`.dist_ogk()` R tail:** replaced `stats::median(d)` (`ogk_median_range_cpp`),
  reweighting/covariance (`ogk_reweight_cov_cpp`, fixed 65,536-row blocks
  accumulated in `long double`, deterministic across thread counts), and
  `stats::mahalanobis()` (`ogk_mahalanobis_cpp`, L1-tiled OpenMP), keeping the
  small `k × k` `solve()` and BLAS matrix products in R.
- **Genomic control (`.snp_gc()`):** replaced `bigsnpr::snp_gc()` (`na.omit()`
  on a 20M-row `data.frame` + `stats::median()`) with `ogk_median_range_cpp(...,
  na_rm = TRUE)` + `stats::uniroot()` and zero-copy `mhtest` construction
  (100% bit-identical `lamGC` and `predict()`).
- **OGK pair scales (`ogk_step_cpp()`):** fused `col_j + col_k` and
  `col_j - col_k` passes (`order_stats_pair()`), tiled branchless bracket
  extraction, and row-tiled SIMD `ogk_dist_cpp()` (100% bit-identical to
  `bigutilsr` while keeping `OgkWork` strictly within `max(16 * m bytes, 1 GB)`).

### Timings on manica01 (7 Dec 2026)

manica01 (i9-13900), 7 Dec 2026 03:04–03:28, quiet machine; `dev` (`6e930c64`)
vs `speed_pcadapt_tail` (`64c99222`), `-O2` installs;
`dev_notes/speed_pcadapt_tail/bench_extra.R`, A B B A A B, 1 thread on
P-core 2, 8 threads on P-cores 0–7. Medians in seconds (`dev → new`, ratio
`new / dev`); **all digests agree (`TRUE`)** (scores within `1e-6` relative,
identical outlier sets at `p < 1e-5`, bit-identical `snp_gc` and OGK steps).

| dataset | function | 1 thread: dev → new (ratio) | 8 threads: dev → new (ratio) |
|---|---|---|---|
| HGDP650 (1,043 × 644k) | `gt_pcadapt(k = 5)` | 1.919 → 1.088 (0.57) | 1.009 → 0.294 (**0.29**) |
| | `.dist_ogk()` | 0.554 → 0.371 (0.67) | 0.187 → 0.112 (0.60) |
| | genomic control | 0.016 → 0.002 (0.13) | 0.017 → 0.002 (0.12) |
| SGDP (50 × 20.8M) | `gt_pcadapt(k = 5)` | 23.252 → 15.296 (0.66) | 9.951 → 5.457 (**0.55**) |
| | `.dist_ogk()` | 19.436 → 13.029 (0.67) | 7.254 → 4.359 (0.60) |
| | genomic control | 1.074 → 0.053 (**0.049**) | 1.086 → 0.054 (**0.050**) |
| RAD (56 × 17.3M) | `gt_pcadapt(k = 5)` | 16.592 → 10.108 (0.61) | 9.888 → 5.005 (**0.51**) |
| | `.dist_ogk()` | 9.418 → 5.817 (0.62) | 3.703 → 1.938 (0.52) |
| | genomic control | 0.501 → 0.026 (**0.052**) | 0.506 → 0.026 (**0.051**) |
