# The pairwise kernels on hybrid Intel CPUs (P- and E-cores, Nov 2026)

The bit-packed pairwise kernels of `src/pairwise_bitpacked.h` (KING, IBS,
IBS with PLINK's weighted correction, allele sharing, and the count of loci
valid in both individuals of PLINK's relationship matrix in `gt_pca()` and
`pairwise_grm(method = "plink")`) have AVX2 versions, chosen at run time
(see `speed_pairwise.md` and `pairwise_bitpacked.md`). Hybrid Intel CPUs
(12th generation Core and later, Core Ultra) have performance cores
(P-cores) and efficient cores (E-cores, Atom microarchitectures: Gracemont on
manica01's i9-13900, P-cores 0-7, E-cores 8-23, SMT off). The E-cores split
256-bit instructions in two halves and run every AVX2 kernel more slowly than
the scalar one, so with all 24 threads the threads on E-cores ran the slower
kernel. This document covers branch `speed_avx2_hybrid` (from
`speed_pairwise` at `b9f5c64a`, PR #259), 30 Nov 2026: the kernel is now
chosen per unit of work by the type of the core, and the work of each chunk
is shared better between P- and E-cores when a team uses both.

## The problem, measured

One call of each kernel's C++ function on HGDP650 (1,043 x 643,733, 0.09%
missing), one thread, `perf stat -e cycles:u,instructions:u` around the call
only (control FIFO), the #259 build (`b9f5c64a`, -O2), manica01, 30 Nov
2026, 05:33-05:37 (load below 2.5, other agents' builds on other E-cores).
Gigacycles, mean of two runs (repeats within 1.5%); seconds in brackets.
"Scalar" is `TIDYPOPGEN_NO_AVX2=1` (scalar kernel, word-major layout).

| kernel | P-core 2 AVX2 | P-core 2 scalar | AVX2 / scalar | E-core 20 AVX2 | E-core 20 scalar | AVX2 / scalar |
|---|---|---|---|---|---|---|
| KING | 18.73 (3.47 s) | 25.41 (4.74 s) | 0.74 | 40.54 (9.58 s) | 30.55 (7.19 s) | **1.33** |
| IBS | 14.51 (2.68 s) | 18.35 (3.41 s) | 0.79 | 32.09 (7.56 s) | 27.55 (6.48 s) | **1.16** |
| IBS weighted | 15.71 (2.92 s) | 20.01 (3.73 s) | 0.79 | 33.92 (8.01 s) | 29.05 (6.84 s) | **1.17** |
| allele sharing | 16.84 (3.13 s) | 24.64 (4.62 s) | 0.68 | 34.09 (8.05 s) | 32.07 (7.57 s) | **1.06** |
| valid loci (GRM) | 5.39 (0.97 s) | 7.20 (1.30 s) | 0.75 | 11.39 (2.61 s) | 9.74 (2.22 s) | **1.17** |

The instructions are the same on both core types (e.g. KING 74.2G with
AVX2, 123.3G scalar): the E-cores run the AVX2 kernels at 1.8-2.2
instructions per cycle, the scalar ones at 3.6-4.0. AVX2 loses on the
E-cores for every kernel, so the rule applies to all five.

## Design decisions

| decision | alternatives considered | why | date | decided by |
|---|---|---|---|---|
| Read the type of the core with CPUID leaf 0x1A (EAX[31:24]: 0x20 Atom, 0x40 Core) at the start of each unit of work (a tile of pairs, or a chunk by chunks), only on hybrid CPUs (CPUID.(EAX=7,ECX=0):EDX[15]) | `sched_getcpu()` and a table of the cores (Linux only); OS calls (Windows' `EfficiencyClass`; nothing on macOS); time both kernels on each thread's first units and keep the faster (no detection, but noisy; not tried); cap the threads at the P-cores (loses the E-cores' work) | portable with GCC and clang (`<cpuid.h>`: Linux, Rtools on Windows, Intel macOS), ~100-200 cycles per unit, follows threads moved between cores (at most one unit with the other kernel); no effect on AMD, on Intel CPUs with one type of core, on arm64, or without GCC/clang | 2026-11-30 | Claude (Andrea's brief) |
| Keep one layout of the planes (the AVX2 layout, blocks of 4 words, whenever AVX2 is available) and add a scalar kernel for it (`pw_row_popcnt_blk4()`) for the E-cores | a layout per thread (only possible by chunks: by tiles, all threads share the planes of a chunk); pack both layouts | the planes are shared by tiles; the new kernel takes 0.90-1.05x the cycles of the scalar kernel on its own layout (below) | 2026-11-30 | Claude |
| The block's 4 words unrolled (`#pragma GCC unroll 4`), the planes of a word read through `PwBlk4Word` (`w[p]` is `p[4 p]`), the statistics' `add()` templated on the word accessor | gather the words of each plane into small arrays (GCC kept the arrays on the stack: a store and a reload per word); unroll 2 (an inner loop of two iterations per block: 1.4-1.6x the cycles of unroll 4 on E-core 20) | loads at fixed offsets, the same instructions as the word-major kernel; the existing scalar kernels compile to the same code (their loops in `loop_layout.py` are identical to #259's) | 2026-11-30 | Claude |
| An unknown core type (not 0x20) uses AVX2 | scalar | the rule before this change, on any core that is not known to be an E-core | 2026-11-30 | Claude |
| `TIDYPOPGEN_NO_AVX2` (scalar everywhere) kept; new `TIDYPOPGEN_AVX2_ALL_CORES` (AVX2 on every core, the rule before) and `TIDYPOPGEN_ALL_E_CORES` (every core treated as an E-core) | one variable with three values | presence tests like the existing variable; `TIDYPOPGEN_ALL_E_CORES` lets the tests check the new kernel on any CPU with AVX2 (CI) | 2026-11-30 | Claude |
| The packing of each chunk (by tiles) in units of 4 (one word x 64 individuals each) taken as threads become free (`schedule(dynamic, 4)`), and the weight planes and missing words likewise (#257's lesson: share small units dynamically so that faster cores take more), **only when the team has threads on both types of core** (read once per call, `bfba30b6`); otherwise the static schedules of #259 | always dynamic (`23b94dab`: 1-3% slower on 8 P-cores, 8-10% on grouped data, first window); `guided` (the first, large, shares go to all threads, so the E-cores' first shares still end last); units of 4 or 8 words x 64 individuals that never share a cache line of the planes, `dynamic, 1` or `2` (slower still on P-cores) | on 8 P-cores static was fastest (consecutive units per thread read whole columns and use the prefetch of the next block); with 8 P- and 4 E-cores dynamic was 17% faster on grouped KING, 1-2% on full matrices (below) | 2026-11-30 | Claude (main session's request) |
| With several threads, halve the tiles of pairs (down to 16) until each thread has 8 units per chunk; the diagonal units (half the pairs) last | tiles chosen for the cache only | with 24 threads, HGDP650 gave ~6 units per thread per chunk (KING: 153 units of 64), and an E-core takes twice as long on a unit, so the last units held up every chunk; first window: 0.74-0.95x with 24 threads, 0.94-1.00x with 8 (`03f8c239`, kept) | 2026-11-30 | Claude (kept by the main session) |

## How it works

- `pw_cpu_is_hybrid()` and `pw_on_e_core()` (top of the header, x86-64 with
  GCC/clang only).
- In `pw_bitpacked_counts()`: `use_avx2` (as before) decides the layout
  (`blk = 4`); `by_core` is set when AVX2 is used, `TIDYPOPGEN_AVX2_ALL_CORES`
  is unset, and the CPU is hybrid (or `TIDYPOPGEN_ALL_E_CORES` is set).
  `unit_avx2()` returns the kernel of the unit the calling thread starts:
  `use_avx2` if not `by_core`, otherwise whether the core is not an E-core.
  It is called once per tile of pairs (by tiles) or per chunk (by chunks),
  and `compare()` runs `PwAvx2<Stat>::run()` or `pw_row_popcnt_blk4<Stat>()`.
- `mixed_cores`: by tiles on a hybrid CPU with several threads, a parallel
  region at the start of each call counts the threads on E- and P-cores
  (CPUID leaf 0x1A); the packing, the weight planes and the missing words
  of each chunk use dynamic schedules only if both counts are positive.
- `pw_row_body_blk4()` visits each block of 4 words of a pair (the 4 words
  of each plane are contiguous), calling `Stat::add()` for each word with
  `PwBlk4Word` accessors; padding words are 0. `PwIbsWeighted::pair_end()`
  takes the layout as an argument (a constant where it is inlined).
- Tests (`test_snp_king.R`): "the pairwise kernels are correct across chunks
  of 4096 loci" (6 individuals x 4,200 loci: every kernel, groups included,
  identical with 1 core (by tiles) and 2 (by chunks) under
  `TIDYPOPGEN_ALL_E_CORES`), "the pairwise kernels give the same results with
  and without AVX2" (70 x 600: KING, IBS raw and weighted, allele sharing and
  `pairwise_grm(method = "plink")`, identical by default, with
  `TIDYPOPGEN_AVX2_ALL_CORES` and with `TIDYPOPGEN_ALL_E_CORES`).

## Numbers

**The new kernel on one core** (one call on HGDP650, as above, the build of
`d387e2bf`, one run each, 30 Nov 2026, 05:40-05:44). Gigacycles (seconds).

| kernel | E-core 20: new (blk 4 scalar, the default) | E-core 20: scalar (blk 1) | E-core 20: AVX2 (`TIDYPOPGEN_AVX2_ALL_CORES`) | new / scalar | new / AVX2 |
|---|---|---|---|---|---|
| KING | 32.41 (7.63 s) | 30.76 (7.24 s) | 40.38 (9.55 s) | 1.05 | 0.80 |
| IBS | 26.05 (6.12 s) | 28.77 (6.73 s) | 32.24 (7.58 s) | 0.91 | 0.81 |
| IBS weighted | 26.11 (6.14 s) | 29.13 (6.86 s) | 33.83 (7.99 s) | 0.90 | 0.77 |
| allele sharing | 32.76 (7.73 s) | 32.14 (7.58 s) | 34.08 (8.05 s) | 1.02 | 0.96 |
| valid loci | 8.70 (1.96 s) | 9.66 (2.21 s) | 11.38 (2.61 s) | 0.90 | 0.76 |

- On P-core 2 the default (AVX2) takes the cycles of #259 (KING 18.67 G
  against 18.73, IBS 14.53 / 14.51, weighted 15.71 / 15.71, allele sharing
  16.82 / 16.84, valid 5.39 / 5.39): no cost on P-cores and on other CPUs.
- The new kernel on P-core 2 (`TIDYPOPGEN_ALL_E_CORES`, tests only): 0.97-1.06x
  the cycles of the word-major scalar kernel.
- KING's new kernel has 2.4% more instructions than the word-major one (with
  4 words unrolled, GCC keeps some of its 4 counters on the stack), and its
  loop's closing branch straddles a 64-byte line (`loop_layout.py`: "x64
  jcc32"; allele sharing's loop "jcc32"). These loops run only on E-cores,
  where the JCC erratum does not apply (Skylake-family cores only).

**Smoke, one P- and one E-core** (cores 2 and 20, 2 threads, one call of the
C++ function on HGDP650 per R process, best of 3; indicative only: E-cores
16-19 busy with this job's identity checks), 30 Nov 2026:

| kernel | #259 | per-core kernel (`d387e2bf`) | + dynamic packing (`23b94dab`) |
|---|---|---|---|
| KING | 2.58 s | 2.44 s | 2.38 s |
| IBS | 2.02 s | 1.89 s | 1.86 s |
| IBS weighted | 2.18 s | 2.04 s | 2.01 s |
| allele sharing | 2.31 s | 2.27 s | 2.26 s |

**By chunks on E-cores** (few individuals: each thread packs and compares
whole chunks): one call of the C++ function on SGDP (50 x 20.8M), 4 threads
on E-cores 16-19, two runs each (within 0.5%), 30 Nov, 06:20:

| kernel | #259 | new (`d387e2bf`) | new with `TIDYPOPGEN_AVX2_ALL_CORES` | new / #259 |
|---|---|---|---|---|
| KING | 0.307 s (5.74 Gcycles) | 0.275 s (5.22) | 0.305 s (5.71) | 0.90 |
| IBS | 0.264 s (5.01) | 0.239 s (4.58) | 0.266 s (5.06) | 0.90 |
| allele sharing | 0.275 s (5.18) | 0.268 s (5.08) | 0.273 s (5.17) | 0.98 |

On SGDP the C++ call is a small part of each R function (1.5-2.5 s with 4
threads, mostly `.gt_autosomes_only()`, see `speed_pairwise.md`).

To reproduce: the scripts in `$B/hybrid/kern/` on manica01
(`kern_perf.sh <lib> <king|ibs|ibsw|as|valid> <cpus> <valid.so> <threads>`
counts one call; `step1.sh`, `step2.sh`, `mixed.sh` and `chunks.sh`, with
`KP_DATASET=sgdp`, ran the tables; `build_valid.sh` builds the wrapper that
times the valid-loci kernel alone); logs `step1.log`, `step2.log`,
`u2.log`, `mixed.log`, `chunks.log`.

**Checks.** Digests of `check_ident.R` (from the `pairwise` area, plus
`pairwise_grm(method = "plink")`; IBS proportion, adjusted counts tidy, raw
counts, both corrections, allele sharing matrix and tidy, KING, grouped KING,
grouped inbreeding, a reordered subset of 40 individuals and 300k loci, a
single locus, both GRMs on hgdp and rad; 1 and 4 threads on E-cores 16-19)
identical for dev (`28d374d9`), #259 (`b9f5c64a`), the new build
(`d387e2bf`; on these E-cores: the new scalar kernel) and the new build with
`TIDYPOPGEN_AVX2_ALL_CORES`: 40 items on hgdp, 36 on sgdp, 40 on rad (30
Nov, 05:48-06:17), and the build with the shorter tiles (`03f8c239`) on
hgdp (40 items). The window also compares the digests of each run, with P-
and E-cores mixed (24 threads). The test files of the
kernels (`test_snp_king.R`, `test_snp_ibs.R`,
`test_pairwise_allele_sharing.R`, `test_indiv_inbreeding.R`,
`test_pairwise_grm.R`) pass by default, with `TIDYPOPGEN_NO_AVX2`,
`TIDYPOPGEN_AVX2_ALL_CORES` and `TIDYPOPGEN_ALL_E_CORES`, for the builds of
`d387e2bf` and `03f8c239`; the whole suite passes with `03f8c239` (5,852
expectations), except `test_gt_admixture.R`, which also fails with #259 on
manica01 (the ADMIXTURE program is not installed there).

## Timings on manica01

The window (`$B/hybrid/window.sh`, run by the main session with
`$B/run_window.sh hybrid`): A B B A A B, one R process per run, suite of
`$B/hybrid/bench_extra.R` (IBS, allele sharing, KING, weighted IBS last; on
hgdp also grouped KING, grouped inbreeding and `pairwise_grm(method =
"plink")`), driver `$B/hybrid/hybrid_driver.sh` (all24: 24 threads on cores
0-23; p8: 8 threads on the P-cores; e1: one thread on E-core 20). Block 1:
#259 against `23b94dab` (all24 on hgdp, sgdp and rad, p8 on hgdp and sgdp,
e1 on hgdp); block 2: `23b94dab` against `03f8c239` (the shorter tiles), on
hgdp, all24 and p8.

**First window** (main session, 30 Nov 2026, 06:28-06:44): medians in
seconds (range), ratio B / A; every output identical.

Block 1, #259 (A) against `23b94dab` (B, per-core kernel and dynamic
packing):

| config | function | #259 | `23b94dab` | ratio |
|---|---|---|---|---|
| hgdp, 24 threads | `pairwise_ibs` | 0.281 (0.280-0.281) | 0.244 (0.244-0.282) | 0.87 |
| hgdp, 24 threads | `pairwise_allele_sharing` | 0.307 (0.305-0.308) | 0.294 (0.294-0.349) | 0.96 |
| hgdp, 24 threads | `pairwise_king` | 0.325 (0.325-0.335) | 0.298 (0.295-0.332) | 0.92 |
| hgdp, 24 threads | `pairwise_king_grouped` | 0.061 (0.061-0.062) | 0.053 (0.053-0.085) | 0.87 |
| hgdp, 24 threads | `indiv_inbreeding_grouped` | 0.057 (0.057-0.058) | 0.054 (0.052-0.086) | 0.95 |
| hgdp, 24 threads | `pairwise_grm_plink` | 2.287 (2.271-2.350) | 2.214 (2.192-2.247) | 0.97 |
| hgdp, 24 threads | `pairwise_ibs_freq` | 0.343 (0.341-0.363) | 0.301 (0.300-0.302) | 0.88 |
| hgdp, 8 P-cores | `pairwise_ibs` | 0.354 (0.354-0.355) | 0.364 (0.362-0.742) | 1.03 |
| hgdp, 8 P-cores | `pairwise_allele_sharing` | 0.412 (0.411-0.455) | 0.420 (0.419-0.424) | 1.02 |
| hgdp, 8 P-cores | `pairwise_king` | 0.455 (0.450-0.461) | 0.460 (0.459-0.463) | 1.01 |
| hgdp, 8 P-cores | `pairwise_king_grouped` | 0.051 (0.051-0.051) | 0.055 (0.055-0.055) | 1.08 |
| hgdp, 8 P-cores | `indiv_inbreeding_grouped` | 0.048 (0.047-0.048) | 0.053 (0.053-0.053) | 1.10 |
| hgdp, 8 P-cores | `pairwise_grm_plink` | 2.184 (2.170-2.185) | 2.180 (2.175-2.213) | 1.00 |
| hgdp, 8 P-cores | `pairwise_ibs_freq` | 0.429 (0.427-0.429) | 0.435 (0.434-0.436) | 1.01 |
| hgdp, 1 thread on E-core 20 | `pairwise_ibs` | 7.700 (7.507-7.702) | 5.765 (5.764-5.774) | 0.75 |
| hgdp, 1 thread on E-core 20 | `pairwise_allele_sharing` | 8.054 (8.051-8.125) | 7.873 (7.752-8.266) | 0.98 |
| hgdp, 1 thread on E-core 20 | `pairwise_king` | 9.532 (9.532-9.534) | 7.551 (7.543-7.555) | 0.79 |
| hgdp, 1 thread on E-core 20 | `pairwise_ibs_freq` | 8.341 (8.312-8.345) | 6.532 (6.509-6.540) | 0.78 |
| sgdp, 24 threads | `pairwise_king` | 0.810 (0.808-0.812) | 0.807 (0.806-0.808) | 1.00 |
| sgdp, 8 P-cores | `pairwise_king` | 0.841 (0.838-0.842) | 0.840 (0.838-0.841) | 1.00 |

On sgdp (24 and 8 threads) and rad (24 threads) every function was within
0.5% (ratios 1.00): with 50-56 individuals, each thread takes whole
chunks, and the R code around the kernels takes most of the time (KING on
sgdp: 0.81 s with 24 threads, 0.84 s with 8: the E-cores add little there).

Block 2, `23b94dab` (A) against `03f8c239` (B, shorter last tiles):

| function | 24 threads | 8 P-cores |
|---|---|---|
| `pairwise_ibs` | 0.245 -> 0.226 (0.92) | 0.362 -> 0.363 (1.00) |
| `pairwise_allele_sharing` | 0.295 -> 0.267 (0.91) | 0.419 -> 0.419 (1.00) |
| `pairwise_king` | 0.300 -> 0.286 (0.95) | 0.460 -> 0.459 (1.00) |
| `pairwise_king_grouped` | 0.053 -> 0.042 (0.79) | 0.055 -> 0.054 (0.98) |
| `indiv_inbreeding_grouped` | 0.053 -> 0.039 (0.74) | 0.054 -> 0.051 (0.94) |
| `pairwise_grm_plink` | 2.166 -> 2.042 (0.94) | 2.174 -> 2.140 (0.98) |
| `pairwise_ibs_freq` | 0.303 -> 0.286 (0.94) | 0.435 -> 0.436 (1.00) |

So `03f8c239` is kept. Overall, #259 -> `03f8c239` with 24 threads: IBS
0.80, KING 0.88, allele sharing 0.87, GRM 0.89, grouped 0.68-0.69; but on
the 8 P-cores the dynamic packing of `23b94dab` cost 1-3% on full matrices
and 8-10% on grouped data, which `03f8c239` only partly recovered.

**Where the cost on P-cores came from** (8 P-cores, cores 0-7, 8 threads,
HGDP650, 40 calls of the grouped functions or 5 of the C++ full matrices
per R process, 2 runs, 30 Nov 06:47-07:02, machine quiet; `p8.sh`,
`pack.sh`, `kp8.R` in `$B/hybrid/kern/`): the per-unit CPUID of
`d387e2bf` costs nothing (grouped KING 0.050-0.051 s, as #259); the
dynamic packing does. With the packing schedule chosen by an environment
variable in an experimental build (`lib_exp`, on top of `03f8c239`):

| grouped KING | 8 P-cores | 8 P + 4 E-cores (cores 0-7, 16-19) |
|---|---|---|
| #259 | 0.0514-0.0516 s | 0.0655-0.0656 s |
| static (as #259) | 0.0485-0.0486 | 0.0569-0.0575 |
| dynamic, 4 units (`23b94dab`) | 0.0533-0.0534 | 0.0472-0.0474 |
| units of 8 words x 64 individuals, dynamic 1 | 0.0581-0.0583 | 0.0476-0.0478 |
| same units, static / dynamic 2 | 0.0518-0.0548 / 0.0589-0.0592 | |
| units of 4 words x 64 individuals, dynamic 1 | 0.0583-0.0599 | 0.0481-0.0491 |

Full matrices (KING, IBS), 8 P-cores: #259 0.455-0.468 / 0.373-0.384 s,
static 0.469-0.470 / 0.369-0.375, dynamic 4 0.464-0.476 / 0.376-0.381; 8
P + 4 E-cores: #259 0.441-0.445 / 0.349-0.352, static 0.419 / 0.331-0.332,
dynamic 4 0.413-0.414 / 0.327-0.328. Hence `bfba30b6`: dynamic only when
the team mixes the two types of core. (A later count on 8 P-cores with the
fix, at 08:03, ran while the desktop was in use, load 1.2-6.8: discarded.)

**Re-time window** (`$B/hybrid/window.sh`; the first is now
`window1.sh`): hgdp only, 24 threads and 8 P-cores; block 1 #259 against
`bfba30b6` (`lib_c4`), block 2 `03f8c239` (`lib_c3`) against `bfba30b6`.

Run on 30 Nov 2026, 09:49-09:54, manica01 free (Andrea's break; load 0.5
at the start); A B B A A B; medians in seconds; every output identical.
The code is that of PR #266 (`f093ba81`, cherry-picked from `bfba30b6`).

| function | 24 threads: #259 → new | 8 P-cores: #259 → new | `03f8c239` → new, 24 / 8 threads |
|---|---|---|---|
| `pairwise_king()` | 0.330 → 0.289 (0.88) | 0.462 → 0.457 (0.99) | 1.00 / 0.98 |
| `pairwise_ibs()` | 0.317 → 0.228 (0.72) | 0.357 → 0.358 (1.00) | 1.00 / 0.98 |
| `pairwise_ibs(missing_correction = "allele_freq")` | 0.346 → 0.287 (0.83) | 0.438 → 0.447 (1.02, within the ranges 0.438-0.460 / 0.438-0.480) | 1.01 / 1.00 |
| `pairwise_allele_sharing()` | 0.309 → 0.268 (0.87) | 0.432 → 0.419 (0.97) | 1.00 / 0.99 |
| `pairwise_grm(method = "plink")` | 2.302 → 2.050 (0.89) | 2.195 → 2.159 (0.98) | 1.00 / 1.00 |
| grouped `pairwise_king()` | 0.063 → 0.042 (0.67) | 0.051 → 0.049 (0.96) | 1.00 / 0.93 |
| grouped `indiv_inbreeding()` | 0.058 → 0.040 (0.69) | 0.048 → 0.046 (0.96) | 1.03 / 0.89 |

The cost on the P-cores alone is gone (0.96-1.02 of #259), and the fix
keeps the gains on 24 threads (1.00 against `03f8c239`).

## Open questions

- Do the E-cores help at all with 24 threads? #257 found P- and E-cores
  together power-limited for `dsyrk`. Here, on HGDP650, 24 threads took
  0.62-0.75x the time of 8 P-cores with the new build (KING 0.286 against
  0.459 s, IBS 0.226 against 0.363 s), but on sgdp only 0.96x (the R code
  around the kernels dominates).
- Newer E-cores (Skymont, in Lunar Lake and Arrow Lake) have four 128-bit
  vector units: AVX2 may not lose there. The rule covers every Atom core;
  only a measurement on such a CPU would tell whether to restrict it (e.g. by
  the native model id of leaf 0x1A).
- KING's new kernel is 5% slower than the word-major scalar kernel on
  E-cores (spilled counters, branch across a 64-byte line); a different
  unrolling or alignment might recover it.
- The team composition is read once per call: threads that the OS moves
  between core types afterwards (unbound threads) keep the schedule chosen
  at the start; only the speed of the packing changes.
- Timing both kernels on each thread's first units (no CPUID) was not tried.
- Not tested on Windows (where the scheduler moves threads between core
  types more often; the per-unit check follows them) or in virtual machines
  (CPUID traps to the hypervisor, ~1-2 µs per unit; whether hypervisors show
  the hybrid bit and leaf 0x1A).
