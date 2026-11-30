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

(for the main session: `window.sh`, 1 and 8 threads, A B B A A B)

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
