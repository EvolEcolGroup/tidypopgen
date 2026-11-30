# Faster pairwise Fst with Nei87 and WC84 (overnight job, 29-30 Nov 2026)

Branch `speed_fst`, from `dev` at `28d374d9` (1.1.0.9005). One area of the
overnight speed-up job: `pairwise_pop_fst()` with `method = "Nei87"` and
`"WC84"`, and every function built on the same kernel
(`pairwise_fst_blocks()` in `src/pairwise_pop_fst_cpp.cpp`):
`windows_pairwise_pop_fst()`, `nwise_pop_pbs()`, `windows_nwise_pop_pbs()`,
`jackknife_pairwise_pop_fst()` and `jackknife_nwise_pop_pbs()`.
`pop_fst()` does not use this kernel (it works from the allele sharing
matrix), so it is unchanged.

Commits: `721bf127` (Nei87 and WC84), `b231bf9e` (Fst by locus),
`546809d2` (window sums), `cef12f65` (layout of the per-group terms, one
summary callback per method). All outputs are identical to `dev`.

## The problem

The C++ review (`code_review_2026-11_cpp.md`, "Speed opportunities seen
while benchmarking") found that Nei87 and WC84 spend about 17 ns per pair of
populations and locus on the per-pair arithmetic, against a few for Hudson,
which precomputes its per-population terms. With 287 populations (41,041
pairs) that is about 500 s on 2 cores. On HGDP650 (51 populations, 1,275
pairs), one thread on an E-core of manica01, `dev`: Hudson 2.4 s, Nei87
13.9 s, WC84 14.1 s.

`perf record` of `dev` (HGDP, one E-core) put 84% of the run of Nei87 in the
pair loop, most of it on its divisions: Nei87 did 9 divisions per pair and
locus (1 / n_pair for each population, the harmonic mean mn, mn / (mn - 1),
and four more by expressions of mn), WC84 8, all scalar (`divsd`), in chains
of 4-5 dependent divisions. The summaries of the genotypes (`LutSums`) took
7-10%.

The speed review (`speed_review_2026-11.md`, further idea 8) had tried a
per-group precomputation and gained 2-3%: precomputing 1 / n alone leaves
the divisions that depend on both populations.

## The design

All results stay identical to the last bit: every value is computed with
the same operations, in the same order, on the same values as `dev`.

1. **Per-population terms**, computed once per population and locus when the
   block of loci is summarised, instead of once per pair: for Nei87,
   1 / (n / 2), the observed heterozygosity, both frequencies and their
   squares; for WC84, n / 2 and its square, the frequency, and the frequency
   and the heterozygosity times n / 2. A precomputed product or quotient is
   the same double as the one computed inside the pair loop.
2. **Fewer divisions per pair, exactly.** The number of valid alleles is a
   count, never NaN, so both populations always count as valid in the
   original loops (np = r = 2), and the divisions by np, np - 1, r - 1 and
   r are by constants (x / 2.0 and x * 0.5 give the same double). Nei87's
   mHo / (2 mn np) is half of mHo / (2 mn) (scaling by a power of two
   commutes with rounding; these ratios of counts are never subnormal).
   `dev`'s `mn = (inv_nsum > 0) ? ... : NA_REAL` never took the NA branch
   (1 / n_pair is positive, or infinite when n = 0), so the test is gone.
   Nei87 is down to 4 divisions per pair and locus (2 / sum of 1 / n_pair,
   mn / (mn - 1), mHo / (2 mn), mHs / (2 mn)); WC84 keeps its 8.
3. **Sample-size terms once per pair and block.** Most divisions depend only
   on the sample sizes of the two populations (Nei87: 2 of 4; WC84: 5 of 8),
   and the sample sizes are the same at every locus without missing
   genotypes. For each population and block of 1,024 loci, the most common
   sample size (Boyer-Moore majority vote on term 0, a function of n) and
   the loci where n differs are found once; each pair then computes its
   sample-size terms once for the two reference sizes, uses them at every
   locus, and recomputes the full formula at the loci listed for either
   population. If those loci are more than an eighth of the block (much
   missing data, e.g. RAD), the pair computes every locus in full instead.
   The three paths compute each locus with the same operations, so results
   do not depend on the path. Divisions left per pair and locus on HGDP:
   Nei87 2, WC84 3.
4. **SIMD over loci.** The loops over the loci of a pair are independent:
   `#pragma omp simd` (and always-inlined per-locus functions, macro
   `FST_ALWAYS_INLINE`) make GCC use packed SSE2 (`divpd`, `mulpd`), which
   give the same results as the scalar instructions, as long as no
   multiply-add is fused (`FST_NO_FP_CONTRACT`; see "Fused multiply-adds"
   below). Hudson's loop is vectorised too. On the E-cores `divpd`
   costs about twice `divsd` (WC84 gained nothing from SIMD alone there); on
   the P-cores (Golden Cove) both have the same throughput, so the P-core
   gain should be larger than the E-core smoke timings below.
5. **Fst by locus** (`by_locus = TRUE`, `b231bf9e`): the division num / den
   of each locus is a separate SIMD loop, out of the loop that sums the
   valid loci (a serial chain).
6. **Window sums in registers** (`546809d2`; all methods):
   `windows_pairwise_pop_fst_cpp()` (windows, `windows_nwise_pop_pbs()` and
   the jackknife blocks) added each locus to each of its windows in memory,
   i.e. four read-modify-write chains through memory per window at every
   locus. Consecutive loci are usually in the same windows, so each run of
   loci with the same first and last window is now added to each window in
   turn, with the window's sums in registers; each window still gets its
   loci in order, so the sums are identical.
7. **Layout of the per-group terms** (`cef12f65`): after the first commit,
   Hudson on SGDP (5 groups, 10 pairs, where the summaries of the genotypes
   dominate) was about 10% slower than `dev` on one E-core (steady-state
   calls 3.04-3.57 s against 2.77-3.21 s, three paired runs), with 7% fewer
   instructions (`perf stat`: 27.5 G against 29.5 G per call) but more
   cycles. Two causes, both fixed:
   - the terms were stored exactly one block (1,024 doubles, 8 KB) apart in
     one array, so all the term streams of all groups (15 for Hudson on 5
     groups, 30 for Nei87) mapped to the same L1 cache sets, more than its 8
     ways (in `dev` the four arrays were separate allocations at unrelated
     offsets): terms are now `bs + 8` doubles apart (one cache line more);
   - the callback that stores the terms held the three methods behind a
     run-time test, and GCC stopped inlining it into the loop over loci of
     `block_sums()` (`perf`: a separate `operator()` with 8.7% of the
     cycles): the terms are now stored by `fst_block_terms<METHOD>()`, one
     instantiation per method, inlined as in `dev`. Alone, this left SGDP
     Hudson at 3.04-3.37 s.
   With both: 2.68-2.89 s against `dev`'s 2.76-2.94 s (one paired run).

## Tried and dropped

- **Interleaving the sums of four pairs** (v2): pairs handled in chunks of
  four, with one consumer call per chunk adding the four pairs' numerators
  and denominators in one loop (independent addition chains instead of one
  chain per pair). Identical results, but 5-7% slower than without on an
  E-core (one thread, HGDP: Nei87 5.17-5.30 s against 4.86-4.93 s, WC84
  6.92-6.94 s against 6.70-6.73 s; Hudson equal): the four pairs' buffers
  (64 KB) no longer fit in the 32 KB L1 of the E-cores, and the addition
  chains were not the bottleneck there (the sum loop is about 8% of the
  pair function of WC84). Not tried on the P-cores (reserved for the timing
  windows); a version that interleaves pairs over sub-blocks of 256 loci
  (16 KB of buffers) is untried.

## Correctness

Outputs compared with `dev` (`$B/lib_dev`, `B=~/project_temp/claude/tidypopgen/overnight`)
by digest (`cmp_run.R`, `cmp_compare.R` in `$B/fst/scripts/` on manica01),
2 threads:

- HGDP (51 populations), after the first, the window and the callback
  changes: genome-wide Fst with the three methods; numerators
  and denominators by locus (`return_num_dem = TRUE`) and Fst by locus
  (matrix) on 5 populations; `windows_pairwise_pop_fst()` (51 populations,
  windows of 1,000 SNPs every 500), `nwise_pop_pbs()`,
  `windows_nwise_pop_pbs()`, `jackknife_pairwise_pop_fst()` (blocks of
  5,000 SNPs) and `jackknife_nwise_pop_pbs()` on 5 populations, each with
  the three methods: all 24 identical.
- SGDP (5 groups, 20.8M loci) and RAD (4 populations, 17.3M loci, much
  missing data): genome-wide, numerators and denominators by locus and Fst
  by locus, three methods: all identical (first commit). SGDP windows
  (1,000 SNPs every 500) and jackknife (blocks of 100,000 SNPs), three
  methods, after the window and the callback changes: identical.
- `cef12f65` (the padded layout) is checked in the gap before the timing
  window by `$B/fst/scripts/job5.sh` (the same HGDP and SGDP digests and
  test files), which copies the build into `$B/fst/lib` only if all pass;
  outcome in `$B/fst/STATUS` and `$B/fst/job5.log`. The padding changes
  only where the terms are stored, not how they are computed.

Tests: a new block in "pairwise_pop_fst does not depend on blocks, cores or
ordering" (`test_pairwise_pop_fst.R`): 64 loci with a few missing genotypes
(the reference path, with loci recomputed) and with a quarter missing (the
full path) give results identical to blocks of one locus, for Nei87 and
WC84. With the recomputation loops disabled (`lib_broken`) it fails (2
failures); with the final code it passes. The existing tests cover single
loci, two populations, empty populations at a locus, blocks of 1 and 4
loci, 1 and 2 cores, reordered and subset individuals and loci, the
hierfstat and scikit-allel references, and windows against
`windows_stats_generic()`. Passing with the window commit:
`test_pairwise_pop_fst.R` (116 expectations), the window, PBS, jackknife,
jackknife helpers, multiple grouping variables, pseudohaploid, group order
and autoplot test files; with the callback change, the Fst, windows, PBS,
jackknife and pseudohaploid test files.

### Fused multiply-adds (the CI failure on Ubuntu 26.04)

The first CI run of PR #263 failed on the Ubuntu jobs only (Ubuntu 26.04,
GCC 15.2): blocks of one locus gave results different in the last bit
from one block (`test_pairwise_pop_fst.R:481` and `:530`, Hudson, Nei87
and WC84). Cause, found on 30 Nov 2026:

- Ubuntu 26.04's GCC 15 targets x86-64-v3 by default: the `DW_AT_producer`
  of the CI build (artifact of run 46352483965) reads `-mtune=generic
  -march=x86-64-v3 -g -O2`, although the command line has no `-march`. So
  FMA is available, and GCC fuses multiply-adds by default in the GNU
  dialects (`-ffp-contract=fast`), across statements. Each instantiation
  of `pairwise_fst_blocks()` had 93 FMA instructions.
- GCC chooses the product to fuse separately in each copy of a loop. In
  Hudson's loop, `den = fa1 * fr2 + fa2 * fr1` became
  `fma(fa2, fr1, fa1 * fr2)` in the AVX2 body and `fma(fa1, fr2, fa2 * fr1)`
  in the scalar epilogue (GCC 15 `-fdump-tree-widening_mul` of the loop
  alone); a locus falls in the body or the epilogue depending on the block
  size. For Nei87 and WC84, the reference, full and recompute paths are
  further copies.
- Reproduced on manica01 with conda-forge GCC 15.2 and `-march=x86-64-v3`
  (the same 10 failures; `~/project_temp/claude/tidypopgen/gcc15/`, its
  `Makevars_g15`). GCC 13.3 with `-march=x86-64-v3` also fuses in these
  loops (93 FMA instructions too), but the test passed with it (laptop).
  `__builtin_assoc_barrier()` does not stop the fusion.

Fix: `pairwise_fst_blocks()` carries
`__attribute__((optimize("fp-contract=off")))` for GCC (macro
`FST_NO_FP_CONTRACT`); the per-locus functions and the callbacks are
inlined into it and compiled with its options, and its OpenMP regions
inherit them. The attribute is on this one function only: GCC does not
inline a callee with an `optimize` attribute into callers without it, so a
file-wide `#pragma GCC optimize` would stop the callback of
`fst_block_terms()` being inlined into `block_sums()` (the 8.7% of item 7).
For clang, `#pragma STDC FP_CONTRACT OFF` (clang fuses only within an
expression by default, the same way in every copy, but its results then
differ from those without FMA; the pragma has no effect if a user sets
`-ffp-contract=fast`). No Makevars flag (`-ffp-contract=off` there is
non-portable for CRAN). The per-group terms of `fst_block_terms()`, which
is not always inlined into `pairwise_fst_blocks()`, have no product that
could be fused (each product is stored), so it needs no attribute. Without
contraction every value is rounded as written, so results are identical
to builds without FMA, `dev` included, on every platform.

Checks of the fix (manica01, E-cores 20-23): with GCC 15.2
`-march=x86-64-v3`, no FMA is left in the Fst kernels (the AVX2 divisions
remain), and the Fst, windows, PBS, jackknife and pseudohaploid test files
pass; the 24 HGDP outputs of `cmp_run.R` are identical to `dev` (built
with GCC 13) both for the GCC 13 build and for the GCC 15 x86-64-v3 build.

## Smoke timings (manica01 E-core 20, one thread, load 4-7; indicative)

Two runs each, alternated, `pairwise_pop_fst()` genome-wide:

| data | method | dev | new |
|---|---|---|---|
| HGDP (51 populations) | Hudson | 2.37-2.38 s | 2.04-2.06 s |
| HGDP | Nei87 | 13.90-13.93 s | 4.86-4.93 s |
| HGDP | WC84 | 14.12-14.15 s | 6.70-6.73 s |

`windows_pairwise_pop_fst()` on HGDP (51 populations, windows of 1,000
SNPs every 500), two runs each:

| method | dev | before `546809d2` | after `546809d2` |
|---|---|---|---|
| Nei87 | 18.39-18.58 s | 9.42-9.71 s | 7.01-7.03 s |
| Hudson | 6.71-6.76 s | 6.40-6.50 s | 3.86-4.07 s |

SGDP Hudson, one thread, steady-state calls (calls 2-4 of 4), paired
runs: see item 7 of "The design".

SGDP and RAD (2 threads, two builds run at the same time on one E-core
cluster, first call without a warm page cache: rough; first commit): SGDP
Nei87 6.2 -> 4.6 s, WC84 6.2 -> 4.7 s, Hudson 4.3 -> 4.4 s; RAD within
noise (Hudson 9.5 / 9.7 s, Nei87 7.9 / 7.9 s, WC84 4.7 / 5.3 s).

## The timing window

`$B/fst/window.sh`: `bench_driver.sh` for hgdp, sgdp and rad (suite `fst`
of `$B/fst/bench_extra.R`: Hudson, Nei87 and WC84 genome-wide on all the
populations, WC84 by locus on at most 10 populations, and on hgdp
`windows_pairwise_pop_fst()` with Nei87), 1 and 8 threads, then
`bench_summary.R`. About 20-25 min.

## Timings on manica01

manica01 (i9-13900), 30 Nov 2026 03:58-04:17, the other sessions' jobs
paused (load 0.25 at the start); `dev` (`28d374d9`) against this branch
(`cef12f65`), both -O2 installs; `$B/fst/window.sh` (suite above); A B B A
A B, one R process per run, 1 thread on P-core 2, 8 threads on P-cores
0-7. Medians in seconds at 1 / 8 threads, dev → new; every output
identical in every run.

| function | HGDP650 (51 populations) | SGDP (5 groups) | RAD (strata) |
|---|---|---|---|
| Hudson | 1.51 → 1.10 / 0.216 → 0.165 | 1.67 → 1.60 / 1.61 → 1.51 | 1.22 → 1.20 / 1.20 → 1.17 |
| Nei87 | 5.96 → 1.71 / 0.776 → 0.249 | 2.63 → 1.75 / 2.57 → 1.59 | 1.77 → 1.61 / 1.81 → 1.43 |
| WC84 | 6.03 → 2.01 / 0.780 → 0.331 | 2.65 → 1.74 / 2.61 → 1.62 | 1.79 → 1.73 / 1.78 → 1.59 |
| WC84 by locus (10 populations) | 0.452 → 0.304 / 0.254 → 0.211 | 3.19 → 2.31 / 3.10 → 2.19 | 2.45 → 2.39 / 2.47 → 2.24 |
| `windows_pairwise_pop_fst()` Nei87 | 9.05 → 2.66 / 1.228 → 0.429 | | |

The SGDP Hudson slowdown of the smoke runs is gone (0.96 / 0.94). On SGDP
and RAD, with few groups, most of each call is outside the per-pair
arithmetic (the grouped counts and the autosome filter).
