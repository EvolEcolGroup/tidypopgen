# Speeding up the pairwise kernels of IBS and allele sharing (overnight, Nov 2026)

`pairwise_ibs()` (both corrections for missing genotypes) and
`pairwise_allele_sharing()` share the bit-packed kernel of
`src/pairwise_bitpacked.h` with `pairwise_king()`, grouped
`indiv_inbreeding()` and the shared-loci counts of the GRM
(`src/snp_ibs.cpp`, `src/snp_as.cpp`, `src/snp_king.cpp`,
`src/gt_grm_plink.cpp`). KING had an AVX2 row kernel (about 1.8x over the
scalar one on manica01's P-cores) and returned its matrix directly; IBS and
allele sharing used the scalar kernels, and FBMs or count matrices divided
in R. This document covers the overnight job of 29-30 Nov 2026 on branch
`speed_pairwise` (from `dev` at `28d374d9`), timed on HGDP650, SGDP and RAD.
The kernel itself is described in the comments of the header and in
`pairwise_bitpacked.md`.

## The problem, from profiles of `dev`

One E-core of manica01 (core 17), `perf record -g` of the -O2 build and
`Rprof`, 29 Nov 2026:

- **HGDP650** (1,043 x 644k, 0.09% missing): the kernel is most of the time
  (IBS 6.5 s, allele sharing 7.6 s, KING 9.6 s on one E-core).
- **SGDP** (50 x 20.8M, no missing genotypes) and **RAD** (56 x 17.3M, 45%
  missing): the kernel is only 17-36% of `pairwise_ibs()`. Most of the rest
  is `.gt_autosomes_only()` (2.4 s of 3.4 s on RAD, called twice: by the
  method for the gen_tibble and again by that for the genotypes column),
  which another area of the overnight job (`autosomes`) took on.
- **Several threads did not help with few individuals**: 4 E-cores gave 1.9
  s against 2.3 s on one for IBS on SGDP. With 3 planes, a tile of pairs is
  85 individuals, so the 50 or 56 individuals made one tile: the pairs of
  every chunk of 4,096 loci were compared by one thread, and all threads
  met at three barriers per chunk (5,070 chunks on SGDP).
- **`missing_correction = "allele_freq"`** was 1.8x (HGDP), 3.4x (SGDP) and
  8x (RAD: 21 s against 2.6 s) slower than the flat correction: the kernel
  visited the loci missing in both individuals one bit at a time (7.4 s on
  RAD), and the allele frequencies came from `bigstatsr::big_counts()`
  (single-threaded; 1.4 s on RAD, 1.8 s on SGDP), followed by R vector
  operations over all loci.
- **AVX2 on E-cores:** KING's AVX2 kernel is slower than its scalar kernel
  on manica01's E-cores (Gracemont: 256-bit operations are split in two):
  9.6 s against 7.2 s (`TIDYPOPGEN_NO_AVX2=1`) on HGDP. Smoke timings on the
  E-cores therefore understate the AVX2 kernels; only the P-cores (the
  timing window) tell.

## Design decisions

| decision | alternatives considered | why | date | decided by |
|---|---|---|---|---|
| Sum the weights of the loci missing in both individuals from bit planes of the weights (plane k = bit k of each locus's weight; sum_k 2^k popcount(missing & plane k), by Horner's rule), built per chunk only if a genotype of the chunk is missing | PLINK's loop over the set bits (ctz); 8-bit lookup tables of weight sums per byte of each word (512 KB per chunk) | the bit loop costs one iteration per locus missing in both (RAD: ~13 per word, with a mispredicted exit), the planes cost one popcount per bit of the largest weight (9-14 on our data) whatever the missingness, and nothing for words without such loci; tables do not stay in L1 | 2026-11-29 | Claude |
| AVX2 kernels for IBS, weighted IBS, allele sharing and the GRM's valid loci: one template (`pw_row_avx2<Stat>`) over small per-statistic operation structs (`PwAvx2Ops<Stat>`), and a dedicated weighted kernel; KING keeps its own kernel unchanged | port KING onto the template too | KING's kernel was tuned and timed (alignment of its buffer, `pairwise_bitpacked.md`); leaving its code untouched keeps its timings comparable | 2026-11-29 | Claude |
| With several threads and few individuals (counts and planes of a thread within 512 KB), each thread packs and compares whole chunks into its own copy of the counts, summed at the end | smaller tiles of pairs (still a barrier per step of each chunk); a team for all loci (no user interrupts) | a single tile of pairs left the comparisons of a chunk to one thread; whole chunks per thread have no barriers and no shared writes; counts are exact integers, so summing the copies gives identical results | 2026-11-29 | Claude |
| Fill the IBS and allele sharing matrices in C++ while scattering the pair counts (the same floating point operations, in the same order, as the R code); keep the last steps (`2 * m * (1 - p)`, `1 - d * (0.5 / m)`) in R | compute everything in C++ | identical results: a compiler may fuse `a - b * c` into a multiply-add on arm64 (GCC's default `-ffp-contract=fast`), which R never does; type = "raw_counts" still returns FBMs | 2026-11-29 | Claude |
| Allele frequencies of the weighted correction in C++ (a 64-bit counter of alternate alleles and valid genotypes per locus, through a table of the 256 bytes), on `n_cores` threads | `bigstatsr::big_counts()` | single-threaded and slow on many loci; the C++ decodes bytes as the pairwise kernels do (values other than 0, 1 and 2 missing) | 2026-11-29 | Claude |

## How it works

- **Weight planes** (`PwWeights`, `PwIbsWeighted::add()`, the weighted AVX2
  kernel): `n_wbits` is the number of bits of the largest weight. While
  packing a chunk, each unit notes whether any genotype of its block is
  missing in its word (an OpenMP `|` reduction); if so, the weight planes
  of the chunk are built after packing (one pass per word, `n_wbits` words
  per word of loci, in the layout of the genotype planes; padding words and
  padding bits have weight 0). The kernels add, for each word (scalar) or
  block of 4 words (AVX2) where loci are missing in both individuals, the
  sum `s = 2 s + popcount(missing & plane k)` from the highest bit down; the
  AVX2 kernel sums each 64-bit lane with `vpsadbw`. Chunks without missing
  genotypes pass no planes (the AVX2 kernel then runs a version without the
  weights).
- **AVX2 kernels:** the planes are laid out in blocks of 4 words of each
  plane (`blk = 4`, see `pw_word_offset()`), and each kernel adds the
  popcounts of each byte (`PW_POPCNT8_AVX2`, a nibble lookup with
  `vpshufb`) into byte accumulators, at most 16 blocks per chunk (no
  overflow), summed per pair with `vpsadbw`. Dispatch as for KING:
  `__builtin_cpu_supports("avx2")`, off with `TIDYPOPGEN_NO_AVX2`.
- **By chunks** (`by_chunks` in `pw_bitpacked_counts()`): used when
  `ncores > 1`, there are at least two chunks, and a thread's counts and
  planes fit in 512 KB (up to ~150 individuals with 3 planes, or more within
  small groups). Teams of `min(ncores, n_chunks)` threads take 16 chunks
  per thread (dynamic schedule); each thread packs a chunk (word by word,
  blocks of 64 individuals within a word, as the shared packing), builds
  the weight planes if needed, and compares all its pairs into its own
  counts. The copies are summed in parallel at the end. With one thread,
  or more individuals, the chunks run by tiles as before. The four steps of
  a chunk are lambdas used by both ways.
- **Matrices from C++:** `ibs_prop_cpp()` (proportion, `ibs / (2 n_valid)`),
  `ibs_dist_weighted_cpp()` (PLINK's weighted distance, `(w_total /
  w_valid) * n_differ`, with `w_valid = w_total - (w_j + w_i) + w_both`, all
  integers below 2^33) and `allele_sharing_cpp()` (`0.5 * (1 + num /
  denom)`, NA if `denom` is 0).
- **Frequencies:** `alt_freq_cpp()`, `(n_alt) / (2 n_valid)` per locus.
- **Tests:** `test_snp_king.R` ("the pairwise kernels are correct across
  chunks of 4096 loci": the weighted distances against an exact R
  reference, and every kernel identical with 1 core (by tiles) and 2 cores
  (by chunks), also within groups; "the pairwise kernels give the same
  results with and without AVX2": KING, IBS raw counts, weighted IBS and
  allele sharing), `test_snp_ibs.R` ("the frequencies of the weighted
  correction use the code256"), and the existing PLINK comparisons
  (identical to PLINK's binary matrices for the weighted correction).

## Numbers

Indicative only: single runs on manica01's E-cores 16-19 (shared with other
agents), from the identity checks (`check_ident.R`) of 29 Nov 2026, dev
`28d374d9` against `7af494d2` (before the last two commits, word masks and
KING alignment). The E-cores run the AVX2 kernels slower than the scalar
ones (see above), so the P-core window is the judge.

| function, HGDP650 | dev 1 / 4 thr. | new 1 / 4 thr. | new without AVX2, 1 / 4 thr. |
|---|---|---|---|
| `pairwise_ibs()` | 6.82 / 1.72 s | 7.67 / 1.90 s | 6.64 / 1.68 s |
| `pairwise_ibs(missing_correction = "allele_freq")` | 11.71 / 4.01 s | 8.91 / 2.28 s | 12.05 / 3.42 s |
| `pairwise_allele_sharing()` | 7.66 / 2.06 s | 8.08 / 2.04 s | 7.62 / 2.06 s |
| `pairwise_king()` | 9.68 / 2.44 s | 9.64 / 2.45 s | 7.22 / 2.05 s |

| function, SGDP (50 x 20.8M) | dev 1 / 4 thr. | new 1 / 4 thr. |
|---|---|---|
| `pairwise_ibs()` | 3.01 / 2.03 s | 2.92 / 1.73 s |
| `pairwise_ibs(missing_correction = "allele_freq")` | 8.33 / 7.72 s | 4.53 / 3.82 s |
| `pairwise_allele_sharing()` | 2.20 / 1.93 s | 2.39 / 1.68 s |
| `pairwise_king()` | 2.49 / 2.26 s | 2.74 / 1.65 s |

On SGDP and RAD about 1.4-2.4 s of each call is `.gt_autosomes_only()`
(common to both builds). RAD: dev `pairwise_ibs(missing_correction =
"allele_freq")` took 21 s on one E-core (7.4 s in the weighted kernel, 1.4
s in `big_counts()`).

Outputs: every digest of `check_ident.R` (38 per dataset: IBS proportion,
adjusted counts tidy, raw counts, both corrections, allele sharing matrix
and tidy, KING, grouped KING, grouped inbreeding, a reordered subset of 40
individuals and 300k loci, a single locus, the GRM on HGDP; 1 and 4
threads) identical to dev on HGDP and SGDP, with and without AVX2. The
test files of the kernels pass with and without `TIDYPOPGEN_NO_AVX2`.

## Timings on manica01

First window (main session, 30 Nov 2026, 00:43-01:02): manica01 P-cores
(1 thread on core 2, 8 threads on cores 0-7), dev `28d374d9` against
`40cdd615`, A B B A A B, medians in seconds (range), ratio new / dev; every
output identical. The suite then ran `pairwise_ibs_freq` second (see below
for why it now runs last).

| dataset | function | threads | dev | new | ratio | same |
|---|---|---|---|---|---|---|
| hgdp | `pairwise_ibs` | 1 | 3.424 (3.422-3.425) | 2.675 (2.675-2.676) | 0.78 | TRUE |
| hgdp | `pairwise_ibs` | 8 | 0.489 (0.487-0.495) | 0.354 (0.354-0.354) | 0.72 | TRUE |
| hgdp | `pairwise_ibs_freq` | 1 | 6.099 (6.097-6.102) | 3.121 (3.120-3.122) | 0.51 | TRUE |
| hgdp | `pairwise_ibs_freq` | 8 | 1.638 (1.637-1.642) | 0.432 (0.432-0.433) | 0.26 | TRUE |
| hgdp | `pairwise_allele_sharing` | 1 | 4.555 (4.531-4.613) | 3.120 (3.118-3.120) | 0.69 | TRUE |
| hgdp | `pairwise_allele_sharing` | 8 | 0.594 (0.591-0.596) | 0.413 (0.412-0.437) | 0.69 | TRUE |
| hgdp | `pairwise_king` | 1 | 3.427 (3.426-3.428) | 3.472 (3.471-3.473) | 1.01 | TRUE |
| hgdp | `pairwise_king` | 8 | 0.453 (0.452-0.454) | 0.450 (0.450-0.490) | 0.99 | TRUE |
| hgdp | `pairwise_king_grouped` | 1 | 0.311 (0.310-0.312) | 0.308 (0.308-0.308) | 0.99 | TRUE |
| hgdp | `pairwise_king_grouped` | 8 | 0.051 (0.051-0.052) | 0.068 (0.051-0.103) | 1.33 | TRUE |
| hgdp | `indiv_inbreeding_grouped` | 1 | 0.335 (0.334-0.336) | 0.295 (0.294-0.295) | 0.88 | TRUE |
| hgdp | `indiv_inbreeding_grouped` | 8 | 0.055 (0.055-0.055) | 0.048 (0.047-0.158) | 0.87 | TRUE |
| sgdp | `pairwise_ibs` | 1 | 1.485 (1.485-1.563) | 1.408 (1.407-1.410) | 0.95 | TRUE |
| sgdp | `pairwise_ibs` | 8 | 1.307 (1.293-1.364) | 0.967 (0.967-0.968) | 0.74 | TRUE |
| sgdp | `pairwise_ibs_freq` | 1 | 4.816 (4.815-4.817) | 2.290 (2.287-2.306) | 0.47 | TRUE |
| sgdp | `pairwise_ibs_freq` | 8 | 4.634 (4.594-4.651) | 1.674 (1.672-1.675) | 0.36 | TRUE |
| sgdp | `pairwise_allele_sharing` | 1 | 1.414 (1.412-1.415) | 1.304 (1.299-1.304) | 0.92 | TRUE |
| sgdp | `pairwise_allele_sharing` | 8 | 1.184 (1.184-1.190) | 0.833 (0.831-0.836) | 0.70 | TRUE |
| sgdp | `pairwise_king` | 1 | 1.338 (1.337-1.348) | 1.339 (1.339-1.340) | 1.00 | TRUE |
| sgdp | `pairwise_king` | 8 | 1.107 (1.107-1.109) | 0.842 (0.837-0.848) | 0.76 | TRUE |
| sgdp | `pairwise_king_grouped` | 1 | 1.130 (1.129-1.130) | 1.126 (1.126-1.127) | 1.00 | TRUE |
| sgdp | `pairwise_king_grouped` | 8 | 0.887 (0.885-0.889) | 0.790 (0.786-0.791) | 0.89 | TRUE |
| sgdp | `indiv_inbreeding_grouped` | 1 | 1.138 (1.137-1.138) | 1.108 (1.107-1.110) | 0.97 | TRUE |
| sgdp | `indiv_inbreeding_grouped` | 8 | 0.916 (0.903-1.145) | 0.784 (0.784-0.785) | 0.86 | TRUE |
| rad | `pairwise_ibs` | 1 | 1.985 (1.983-1.986) | 1.902 (1.900-1.903) | 0.96 | TRUE |
| rad | `pairwise_ibs` | 8 | 1.803 (1.791-1.804) | 1.460 (1.458-1.461) | 0.81 | TRUE |
| rad | `pairwise_ibs_freq` | 1 | 13.027 (13.027-13.028) | 4.447 (4.446-4.447) | 0.34 | TRUE |
| rad | `pairwise_ibs_freq` | 8 | 12.926 (12.859-12.970) | 2.972 (2.963-2.974) | 0.23 | TRUE |
| rad | `pairwise_allele_sharing` | 1 | 1.619 (1.618-1.621) | 1.933 (1.932-1.942) | 1.19 (order artefact) | TRUE |
| rad | `pairwise_allele_sharing` | 8 | 1.420 (1.400-1.439) | 1.464 (1.460-1.464) | 1.03 | TRUE |
| rad | `pairwise_king` | 1 | 1.534 (1.533-1.534) | 1.969 (1.969-1.976) | 1.28 (order artefact) | TRUE |
| rad | `pairwise_king` | 8 | 1.518 (1.316-1.739) | 1.466 (1.466-1.474) | 0.97 | TRUE |
| rad | `pairwise_king_grouped` | 1 | 0.885 (0.884-0.886) | 0.887 (0.887-0.888) | 1.00 | TRUE |
| rad | `pairwise_king_grouped` | 8 | 0.648 (0.648-0.715) | 0.535 (0.534-0.537) | 0.83 | TRUE |
| rad | `indiv_inbreeding_grouped` | 1 | 0.907 (0.907-0.907) | 0.871 (0.870-0.873) | 0.96 | TRUE |
| rad | `indiv_inbreeding_grouped` | 8 | 0.680 (0.678-0.744) | 0.535 (0.533-0.589) | 0.79 | TRUE |

On the P-cores the AVX2 kernels pay (IBS 0.78, allele sharing 0.69 on HGDP
at one thread), unlike on the E-cores.

**The RAD "regression" of allele sharing and KING at one thread is an
artefact of the order of the suite**, not of the kernels (P-core 2, 30 Nov,
01:05-01:20):

- called directly, the kernels take the same time or less:
  `king_matrix_cpp()` 0.59-0.61 s (dev) against 0.60-0.62 s (new),
  `as_counts_cpp()` 0.67-0.68 s against 0.57-0.58 s (3 repeats each);
- with the suite order of the window (`pairwise_ibs`, `pairwise_ibs_freq`,
  then allele sharing and KING; two runs per build), dev's allele sharing
  took 1.68 / 1.72 s and KING 1.55 / 1.66 s, new's 2.13 / 2.15 s and 2.09 /
  2.17 s; with allele sharing and KING first, dev 2.05 / 2.29 s and 1.97 /
  2.09 s, new 2.32 / 2.12 s and 2.02 / 2.04 s: the same.
- Dev's `pairwise_ibs_freq` (14-16 s) allocates much more in R (the
  frequencies through `bigstatsr::big_counts()`, R vectors over 17.3M
  loci), which raises R's GC thresholds for the rest of the process; on
  RAD, the R code of each call (`.gt_autosomes_only()` over 13M contigs)
  triggers expensive full collections, so dev's next calls ran with fewer
  of them. New's `pairwise_ibs_freq` (5 s) leaves the heap smaller.

`bench_extra.R` therefore runs `pairwise_ibs_freq` last. Re-timed on RAD
in that order (main session, 30 Nov 2026, 02:04-02:16, same builds and
procedure; every output identical): allele sharing and KING are no longer
slower at one thread.

| dataset | function | threads | dev | new | ratio |
|---|---|---|---|---|---|
| rad | `pairwise_ibs` | 1 | 1.981 | 1.897 (1.895-1.900) | 0.96 |
| rad | `pairwise_ibs` | 8 | 1.799 | 1.455 (1.454-1.459) | 0.81 |
| rad | `pairwise_allele_sharing` | 1 | 2.043 | 1.927 (1.926-1.934) | 0.94 |
| rad | `pairwise_allele_sharing` | 8 | 1.824 | 1.458 (1.453-1.459) | 0.80 |
| rad | `pairwise_king` | 1 | 1.960 | 1.965 (1.963-1.973) | 1.00 |
| rad | `pairwise_king` | 8 | 1.740 | 1.462 (1.462-1.470) | 0.84 |
| rad | `pairwise_king_grouped` | 1 | 0.884 | 0.886 (0.884-0.887) | 1.00 |
| rad | `pairwise_king_grouped` | 8 | 0.649 | 0.534 (0.533-0.534) | 0.82 |
| rad | `indiv_inbreeding_grouped` | 1 | 0.904 | 0.869 (0.868-0.871) | 0.96 |
| rad | `indiv_inbreeding_grouped` | 8 | 0.678 | 0.532 (0.531-0.532) | 0.79 |
| rad | `pairwise_ibs_freq` | 1 | 13.003 | 4.438 (4.433-4.439) | 0.34 |
| rad | `pairwise_ibs_freq` | 8 | 12.908 | 2.966 (2.961-2.971) | 0.23 |

On SGDP and RAD most of what is left of each call is `.gt_autosomes_only()`
(the `speed_autosomes` branch makes it 6.7x faster on RAD).

## Open questions

- AVX2 on the E-cores of hybrid Intel CPUs is slower than the scalar
  kernels (KING 1.34x, IBS 1.12-1.17x on one E-core); threads placed on
  E-cores by the OS lose, those on P-cores gain. Dispatch per core type?
- The closing branch of the AVX2 IBS loop (and of dev's KING loop before
  it was aligned) crosses a 32-byte boundary ("jcc32"): a penalty on
  Skylake-family CPUs (JCC erratum), not on manica01.
- Super-chunks of loci for many individuals (AADR, n = 17k), where the pair
  counts do not fit in cache, were not attempted (our datasets have at most
  1,043 individuals).
- `.gt_autosomes_only()` dominates the pairwise functions on SGDP and RAD
  (taken on by the `autosomes` area).
