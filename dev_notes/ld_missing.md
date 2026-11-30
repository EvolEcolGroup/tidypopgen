# LD clumping and pruning with missing genotypes

`loci_ld_clump()` (bigsnpr's clumping) and the new `loci_ld_prune()` (PLINK
1.9's `--indep-pairwise`) compute r^2 between two loci over the individuals
genotyped at both, as PLINK does, so that neither needs imputed genotypes.
Branch `ld_missing` (from `pca_missing_checks`), 19 Nov 2026, laptop.

## Decisions (19 Nov 2026)

- **Estimator** (Claude, checked against PLINK 1.9): r^2 of the allele counts
  over the individuals genotyped at both loci. PLINK 1.9's `--r2` is exactly
  this (largest difference 4.9e-7 on 772 pairs with 0-60% missing genotypes,
  PLINK writing 6 digits); mean imputation differed by up to 0.97. With
  complete data it is bigsnpr's r^2.
- **Minimum of shared individuals** (Andrea): `min_shared = 2` by default, as
  in PLINK (below 2, r^2 is undefined), for both functions. Andrea rejected
  reading very sparse pairs as "not linked" by design, so a new argument
  `insufficient` chooses what to do below the minimum: `"keep"` both loci
  (the default, PLINK's behaviour) or `"remove"` one (the less important
  locus in clumping, the one with the lower MAF in pruning), as if linked.
  A pair with enough shared individuals but no variance at either locus has
  an undefined r^2 and is never linked, as in PLINK and bigsnpr.
- **Imputed genotypes** (Andrea): used only if the `gen_tibble` is set to use
  them, as in `gt_pca()`. Before, `loci_ld_clump()` switched to imputed
  genotypes whenever they existed; scripts that imputed without setting now
  get missing-aware clumps (NEWS).
- **`loci_ld_prune()` matches `plink --indep-pairwise`** (Andrea), including
  pruning loci with no variance when they enter a window. Its parameters are
  checked as PLINK does; a step larger than a window counted in loci is
  refused: PLINK accepts it, but allocates its window buffers for
  `window_size` loci and then adds `step` loci to an emptied window, so its
  output is undefined (it differed from the port in 5 of 5 random tests).
- Differences from PLINK, documented: all individuals are used (PLINK: only
  founders), and all chromosomes are treated as autosomes.

- **Chromosome "0" is pruned as any other chromosome** (Andrea, 19 Nov
  2026, as Claude recommended). PLINK 1.9 ignores its loci, and writes them
  to neither `.prune.in` nor `.prune.out` (so `--extract prune.in` drops
  them, and `--exclude prune.out` keeps them); unplaced loci are often many
  in non-model data, and dropping them silently would surprise. Documented
  under "Differences from PLINK" in `loci_ld_prune()`.

- **Pruning in parallel over chromosomes** (29 Nov 2026; Andrea asked for
  it, the design is Claude's). One C++ call for all the chromosomes,
  pruned in parallel from the largest, each on one thread that packs its
  loci into a small ring buffer as they enter the window (a power of two
  larger than the most loci a window can span). Alternatives: packing each
  chromosome whole on its thread (memory up to n_cores chromosomes packed,
  e.g. 8 x 1.2 GB at 40M loci x 1,000 individuals), or parallelising the
  window loop (PLINK's algorithm is sequential). When one chromosome holds
  so many loci that packing it in parallel first is faster (a single
  chromosome on several cores), the chromosomes are pruned one after the
  other as before (cost model: packing takes about twice the window loop,
  from perf on HGDP650).
- **Clumping in one call** (29 Nov 2026; Andrea asked for "the same", the
  design is Claude's). Clumping is already parallel within a chromosome
  (5.5x on 8 threads on HGDP650), so large chromosomes keep that path;
  the gain is in removing the R loop over chromosomes, which cost an R
  call, a sort and two parallel regions per contig (RAD: 13M contigs).
  Many small chromosomes (packed loci of at most 4 MB, at least 4 per
  thread) are clumped in parallel, each on one thread. Not done: large
  chromosomes in parallel, as clumping visits loci in order of importance
  (jumping along the chromosome), so a ring buffer can not bound the memory.

## How it works (`src/ld_bitpacked.cpp`)

- `ld_pack_locus()`: a locus becomes three bit planes over the individuals
  (64 per word): genotyped, genotype >= 1, genotype == 2, plus its number
  of genotyped individuals, sum and sum of squares. Decoding goes through
  `code256` (`ld_source()`, the part that uses R's API, done before any
  parallel region), so imputed genotypes are used only when set.
  `ld_pack()` packs a range of loci in parallel (3 bits per genotype; e.g.
  1.2 GB for 3.2 million loci of 1,000 individuals). `LdPlanesT<Ring>`
  holds the packed loci, all of them (`LdPlanes`) or a ring buffer
  (`LdRing`, locus k in slot k & mask).
- `ld_r2_body()`: for a pair, the counts over the individuals genotyped at
  both are popcounts of ANDs (genotype = (>=1) + (==2), square = (>=1) +
  3 (==2)): 4 popcounts per word when neither locus has missing genotypes
  (the totals are precomputed), 9 otherwise. Compiled twice, with and without
  POPCNT, dispatched at run time (as `pairwise_bitpacked.h`).
- `ld_clump_cpp()`: bigsnpr's `clumping_chr()` and `which_to_check()`:
  loci visited in order of importance (`S`, MAF by default, `order(S,
  decreasing = TRUE)` as bigsnpr), each kept unless linked to a kept, more
  important locus within `size` (kb x 1000, or loci); threads wait on
  undecided loci, so the result is that of the sequential algorithm. One
  call for all the chromosomes: R gives the sizes of the chromosomes and
  the order of importance of the loci of each (one radix sort by
  chromosome, then decreasing `S`); large chromosomes are clumped one after
  the other with all the threads, many small ones in parallel, each on one
  thread (`ld_clump_locus()` is the decision on one locus, for both).
- `ld_prune_cpp()`: the pairwise branch of PLINK's `ld_prune()`
  (`plink_ld.c`), with its window bookkeeping (`live_indices`, `start_arr`,
  the copy-back of the loci still in the window), its threshold
  `thr * (1 + 2^-44)`, and its tie rule (the earlier locus is pruned only if
  its MAF is below `(1 - 2^-44)` times the other's). One guard added: the
  copy-back loop checks `v < cur` before reading `live[v]` (PLINK reads stale
  entries when no locus is left). Each chromosome is pruned on one thread
  (as PLINK prunes each on its own), the chromosomes in parallel, in one
  call (`ld_prune_body()` is the window loop, a template for the ring
  buffer and for all the loci packed). Interrupts inside the parallel
  region are checked on R's thread with `R_ToplevelExec()` (as
  `Rcpp::checkUserInterrupt()`, without its exception) and raised after
  it.

## Validation

- Pruning against PLINK 1.9 (scratch script): 5 random datasets (80
  individuals, two chromosomes, LD by haplotype copying, 0-50% missing per
  individual, a monomorphic locus, identical loci, a locus genotyped in 2
  individuals) x 8 settings (windows of 2-100 loci and 30-200 kb, steps 1-10,
  thresholds 0-0.8): 40 of 40 identical (step > window excluded, see above).
  The tests compare 4 settings with the committed fixture
  (`data-raw/validate/create_plink_ld_test_data.R`,
  `tests/testthat/testdata/plink_ld/`) and r^2 with PLINK's `--r2`.
- Clumping: identical to `bigsnpr::snp_clumping()` on 4 complete datasets x
  3 thresholds x 2 windows, and with `S`, `exclude` and windows in loci;
  identical to a sequential R implementation with pairwise-complete r^2 on
  data with missing genotypes (also with `min_shared`, on 1-4 cores).
- Clumping the complete SGDP data of the big_data article (50 individuals,
  7,482,060 loci after the MAF filter; manica01, 19 Nov 2026, `e3b2b69c`):
  511,656 loci kept against 511,652 with `bigsnpr::snp_clumping()`. The 10
  loci that differ come from pairs with r^2 exactly 0.2 (rational with 50
  individuals): the exact integer counts do not link them (r^2 > 0.2 is
  required), while bigsnpr's floating point put some just above 0.2.
- Test gaps found in the review (`code_review_2026-11_pca_missing.md`): the
  PLINK fixture had 60 individuals (one 64-bit word), and four plausible
  kernel bugs passed the tests. Closed on `codereview_missing` (19 Nov
  2026): the fixture stacked 3 times (180 individuals, 3 words), r^2 of
  complete and incomplete loci against `cor()`, the `min_shared` and window
  boundaries (checked against `plink1.9` and `bigsnpr::snp_clumping()`);
  each of the four mutants now fails.

- Chromosomes in parallel (29 Nov 2026, laptop, -O2 builds): the loci
  kept by pruning and clumping are identical to `dev` on HGDP650 (complete
  and with 44% missing genotypes), on all the chromosomes, one, two, and
  (clumping) cut into contigs of 2,000 and of 5 loci, over 8 settings of
  pruning (windows in loci and in kb, `insufficient = "remove"`) and 5 of
  clumping (size in kb and in loci, `S` and `exclude`,
  `insufficient = "remove"`), on 1-4 threads: 256 and 152 comparisons, both
  paths of each function. New tests: pruning with 1 and 2 cores against the
  PLINK fixture (all chromosomes and chromosome 1 alone), and clumping of 97
  contigs against `bigsnpr::snp_clumping()` (threshold 0.21, as one pair has
  an r^2 of exactly 0.2, see the SGDP note above).

## Numbers

HGDP650 with 44% missing genotypes (643,591 loci, 1,043 individuals; the
masked data of `gt_pca.md`, "DAPC and pcadapt on HGDP650"), laptopX1, 4
cores, -O2 installs (old: `d00d726b`; new: `0a38453b` of `ld_missing`, benchmarked as `8cbed569`, the same tree before the rebase onto `pca_missing`), 19
Nov 2026; medians (min-max) of 3 balanced runs; indicative (laptop).

| Clumping (`thr_r2 = 0.2`, 500 kb) | imputation | clumping | loci kept |
|---|---|---|---|
| old: impute, then bigsnpr (imputed genotypes) | 2.7 s | 61.5 s (49.8-61.7) | 365,628 |
| new, on the same imputed genotypes | 2.4 s | 1.84 s (1.83-1.85) | 365,628 (identical) |
| new, on the genotypes with missing values | - | 2.27 s (2.27-2.38) | 190,468 |

| Pruning (`--indep-pairwise 50 5 0.2`) | time | loci kept |
|---|---|---|
| PLINK 1.9 (reads the .bed, computes frequencies) | 1.95 s (1.93-1.97) | 154,656 |
| `loci_ld_prune()` (MAF and packing included) | 2.22 s (2.21-2.25) | 154,656 (identical) |

Accuracy of clumping, against clumping the original data (0.09% missing):

| | loci kept | Jaccard with complete | kept pairs within 500 kb with r^2 > 0.2 on the complete data |
|---|---|---|---|
| complete data | 195,663 | 1 | 0 |
| old: impute, then clump | 365,628 | 0.44 | 479,966 |
| new: missing genotypes | 190,468 | 0.66 | 13,648 |

Imputation dilutes LD, so nearly twice as many loci are kept, many of them
in LD; the r^2 over the shared individuals is noisier but unbiased.

Reproduce: scripts in `/media/andrea/annex/tmp/claude/tidypopgen/bench_ld/scripts/`
on laptopX1 (`run_ld.R`, `driver_clump.sh`, `driver_prune.sh`,
`accuracy_clump.R`, `write_plink.R`), with the masked data of
`bench_dapc/prepared_miss`.

### Chromosomes in parallel (29 Nov 2026, branch `ld_prune_parallel`)

manica01, P-cores (1 thread on core 2, more on cores 0-7), -O2 installs of
`dev` (`8f51b9a2`) and of the branch (`60df9cc9` for pruning;
`c1932dbb` and `a81a36f6` for clumping), `bench_driver.sh` (A B B A A B,
one R process per run, warm page cache), medians of 3 in seconds; every
output digest identical to `dev`. Windows `window_ldp.sh`, `window_ldc.sh`
and a rerun of clumping; summaries and logs in
`benchmarking/results_2026-11-29_ld/`.

| data | function | threads | dev | branch | branch / dev |
|---|---|---|---|---|---|
| HGDP650 (22 chromosomes) | prune, 50 loci, step 5 | 1 / 2 / 4 / 8 | 1.18 / 0.73 / 0.52 / 0.42 | 1.16 / 0.59 / 0.31 / 0.17 | 0.98 / 0.80 / 0.59 / 0.41 |
| HGDP650 | prune, 500 kb, step 1 | 1 / 2 / 4 / 8 | 1.89 / 1.44 / 1.19 / 1.08 | 1.82 / 0.91 / 0.48 / 0.26 | 0.97 / 0.63 / 0.40 / 0.24 |
| HGDP650 | clump (`a81a36f6`) | 1 / 8 | 1.94 / 0.37 | 1.89 / 0.31 | 0.98 / 0.84 |
| SGDP (50 x 20.8M, 25 chromosomes) | prune, 50 loci, step 5 | 1 / 2 / 4 / 8 | 5.26 / 4.55 / 4.18 / 4.02 | 4.66 / 2.52 / 1.46 / 0.92 | 0.89 / 0.55 / 0.35 / 0.23 |
| SGDP | prune, 500 kb, step 1 | 8 | 57.1 | 7.75 | 0.14 |
| SGDP | clump (`a81a36f6`) | 8 | 48.9 (48.2-49.6) | 50.0 (49.5-50.5) | 1.02 (ranges overlap) |

- With one thread, pruning is 2-11% faster: each locus is packed as it
  enters the window, while its bytes are in cache.
- RAD (rad_seq article, 56 x 17.3M, 13M contigs of 1-5 loci), smoke runs
  only (2 threads on loaded E-cores of manica01; too slow for a balanced
  A/B): pruning 1,070 s with `dev` (8 GB of RSS: `split()` makes a list of
  13M elements, then an R call per contig) against 16 s; clumping 1,379 s
  with `dev` against 14.5 s (identical output digests). On the laptop, HGDP650 cut into 128k contigs of 5 loci:
  clumping 19 -> 2.4 s on 1 thread, 27 -> 1.1 s on 4 (`dev` got slower
  with more threads: two parallel regions per contig).
- `c1932dbb` read the positions of the window scan of clumping through
  `LdPos` (a branch and a conversion per read): SGDP clumping 8.6% slower
  on 8 threads (49.4 -> 53.6 s), as SGDP's dense loci (about 7 per kb)
  make the scan read thousands of positions per locus. `a81a36f6` copies
  them into doubles, and the gap closed (1.02).
- Peak memory of the call, HGDP650 with missing genotypes (VmHWM, laptop):
  pruning +43 -> +15 MB; clumping +63 -> +60 MB, and +73 -> +42 MB in
  contigs of 5 loci. The memory check (`benchmarking/memory_check/`)
  passes in 1 GB with identical hashes.
- **Window scan without a branch per locus** (30 Nov, PR #267, `761bed39`):
  with few individuals (one word per locus) clumping is ~85% window scan,
  whose branch on the rank of each locus was mispredicted about half the
  time (SGDP chr 1-2: 967M branch misses; dev 9% more cycles than
  `e812c8d3` on a P-core with 5% fewer instructions). The extent of the
  window is found first, then the loci are listed in the same order
  without a branch. manica01, -O2, A B B A, identical loci kept: SGDP
  (article, after MAF) 8 threads 8.5 -> 3.3 s, 20 threads 4.35 -> 2.0 s;
  HGDP650 1/8/20 threads 1.94/0.31/0.21 -> 1.46/0.24/0.17 s; RAD and
  AADR unchanged (2.8 s; 15.6-15.8 and 11.6 s). Scripts:
  `~/project_temp/claude/tidypopgen/articles_2026-11-30/prof/` on manica01.

## Open questions

- Clumping packs a whole chromosome at once (3 bits per genotype): for very
  many individuals, a cache of packed blocks would bound the memory.
- *Done (29 Nov 2026, branch `ld_prune_parallel`):* pruning runs the
  chromosomes in parallel, and clumping takes all the chromosomes in one
  call (see "Chromosomes in parallel" in Numbers).
- `is_loci_table_ordered()`, run by both functions, takes 10.6 s of the 17 s
  of pruning on RAD (13M contigs; 1 thread on an E-core of manica01):
  `cast_chromosome_to_int()` casts every contig name (`grepl()`, `match()`)
  to group names such as "chr1" and "1". *PR #256 (29 Nov 2026):* the
  groups found in C++, and a check run by run: 4.85 -> 0.46 s on RAD
  (manica01).
- On data with millions of contigs, most of the rest is R's garbage
  collector: the loci table holds about 30M strings (contig and locus
  names), so each full collection takes seconds (`names_as_int` and
  `chromosomes_as_int` avoid them).
- Clumping HGDP650 with the refactored packing ran 0.7-4.3% slower than
  `dev` on 1-8 threads (manica01, non-overlapping ranges), with the same
  instructions per call (29.02 G against 29.07 G) and no badly placed loop;
  SGDP on 8 threads was 3% faster. Unexplained; within the 5% bar.
- `--indep-pairphase` and `--indep` (VIF) are not implemented.
