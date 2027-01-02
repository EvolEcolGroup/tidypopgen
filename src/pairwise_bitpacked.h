#ifndef PAIRWISE_BITPACKED_H
#define PAIRWISE_BITPACKED_H

/******************************************************************************/

#include <bigstatsr/BMAcc.h>
#include "fbm_geno_codes.h"
#include <vector>
#include <cstdint>
#include <algorithm>
#include <cstdlib>
#include <limits>
// (omp_get_thread_num(), in pw_bitpacked_counts())
#ifdef _OPENMP
#include <omp.h>
#endif

/******************************************************************************/

// Shared kernel for the pairwise (individual x individual) statistics IBS,
// KING-robust and allele sharing (see snp_ibs.cpp, snp_king.cpp and
// snp_as.cpp), and for the counts of loci valid in both individuals of
// PLINK-style relationship matrices (gt_grm_plink.cpp).
//
// All three statistics are sums over loci of simple functions of the two
// diploid genotypes (0, 1 or 2 alternate alleles, or missing). Rather than
// recoding blocks of genotypes as dense double indicator matrices and using
// matrix products (which needs several n x block_size double matrices in
// memory and O(n^2 m) floating point operations), genotypes are packed as
// bits, 64 loci per 64 bit word, into a few "planes" per individual (e.g. one
// bit plane for "genotype is valid", one for "genotype is 2", ...). The
// contribution of 64 loci to a pair of individuals is then obtained with a
// few bitwise operations and popcounts, as done by PLINK. Counts are exact
// integers, so the results are identical to those of the matrix products.
//
// Loci are processed in chunks (up to 64 words of 64 loci at a time), small
// enough that the planes of the individuals visited by each individual (all
// of them, or those of its group) stay in cache while its pairs are visited.
// Each pair is visited once (the statistics are symmetric, or computed for
// both directions at once), and per pair counts are accumulated in the
// packed lower triangle (column-major, including the diagonal).
//
// The bytes of the FBM are decoded through its code256, so that imputed
// genotypes (bytes 4 to 6) are used if the gen_tibble is set to use them
// (code256 is then CODE_IMPUTE_PRED, see gt_set_imputed()), and treated as
// missing otherwise (CODE_012). Decoded values other than 0, 1 and 2 (NA,
// or fractional dosages) are treated as missing.

/******************************************************************************/

// Hardware popcount (PW_X86_POPCNT, PW_ALWAYS_INLINE, pw_popcount() and
// pw_cpu_has_popcnt()): on x86, the inner loop is compiled a second time for
// CPUs with POPCNT (virtually all of them), chosen at run time (see
// popcount.h, shared with ld_bitpacked.cpp)
#include "popcount.h"

// AVX2 (x86-64 only): the counts of 4 words at a time, with a vectorised
// popcount (a lookup of each half byte with vpshufb, Mula, Kurz and Lemire
// 2018, https://doi.org/10.1093/comjnl/bxx046), compiled with the target
// attribute and chosen at run time on CPUs with AVX2 (no compiler flags
// needed)
#if defined(__GNUC__) && defined(__x86_64__)
#define PW_X86_AVX2 1
#include <immintrin.h>
#include <cpuid.h>
#endif

#ifdef PW_X86_AVX2
// Hybrid Intel CPUs (12th generation Core and later, Core Ultra) have cores
// of two types: performance cores (P-cores) and efficient cores (E-cores,
// Atom microarchitectures such as Gracemont). The E-cores run 256-bit AVX2
// instructions as two 128-bit halves, and run the AVX2 kernels below more
// slowly than the scalar ones (on an i9-13900, KING took 9.6 s with AVX2
// against 7.2 s with the scalar kernel on one E-core of HGDP650, while a
// P-core took 3.5 s with AVX2 against 4.7 s). The kernel is therefore
// chosen for each unit of work (a tile of pairs, or a chunk of loci), by the
// type of the core that runs it, see pw_bitpacked_counts().

/**
 * @brief Whether the CPU is a hybrid Intel one, which reports the type of
 *   each core.
 *
 * @details CPUID.(EAX=7,ECX=0):EDX[15] (hybrid), with the core type leaf 0x1A
 *   (Intel Software Developer's Manual, vol. 2A, CPUID). False on other CPUs
 *   (AMD, Intel CPUs with one type of core), on which the bit is 0, and on
 *   CPUs without leaf 0x1A.
 *
 * @return true on a hybrid CPU
 */
inline bool pw_cpu_is_hybrid() {
  unsigned int eax = 0, ebx = 0, ecx = 0, edx = 0;
  if (__get_cpuid_max(0, nullptr) < 0x1A) {
    return false;
  }
  if (!__get_cpuid_count(7, 0, &eax, &ebx, &ecx, &edx)) {
    return false;
  }
  return ((edx >> 15) & 1u) != 0;
}

/**
 * @brief Whether the calling thread runs on an E-core of a hybrid Intel CPU.
 *
 * @details The core type is in bits 31-24 of EAX of CPUID leaf 0x1A, for the
 *   core that executes the instruction: 0x20 for an Intel Atom core (E-core),
 *   0x40 for an Intel Core (P-core). Only called on hybrid CPUs (see
 *   pw_cpu_is_hybrid()); costs a CPUID instruction (~100-200 cycles), so it
 *   is called once per unit of work. The thread may be moved to another core
 *   during the unit: the counts are the same with either kernel, only the
 *   speed of that unit changes.
 *
 * @return true on an E-core (false on any other type)
 */
inline bool pw_on_e_core() {
  unsigned int eax = 0, ebx = 0, ecx = 0, edx = 0;
  __cpuid_count(0x1A, 0, eax, ebx, ecx, edx);
  return (eax >> 24) == 0x20;
}
#endif

/******************************************************************************/

// Each statistic is described by a small "policy" struct with:
// - N_PLANES: the number of bit planes per individual
// - N_COUNTS: the number of counts accumulated for each pair
// - WEIGHTED: whether the statistic also sums weights of the loci (only
//   PwIbsWeighted, see PwWeights below)
// - planes(g): a bitmask (bit p set if plane p is 1) for genotype g (0, 1 or
//   2); missing genotypes have no bit set (not even the valid plane)
// - add(wi, wj, c): add the counts for one word (64 loci) of individuals
//   i and j (wi[p] and wj[p] are the words of plane p of each: wi and wj
//   point at their N_PLANES words in layout blk = 1, or are PwBlk4Word in
//   layout blk = 4, see pw_word_offset()) to c

// IBS: planes are valid, (g >= 1) and (g == 2); counts are the number of loci
// valid in both individuals, and the sum of |g_i - g_j| over those loci
// (|g_i - g_j| is the number of the two thresholds g >= 1 and g == 2 at which
// the two genotypes differ).
struct PwIbs {
  static const int N_PLANES = 3;
  static const int N_COUNTS = 2;
  static const bool WEIGHTED = false;
  static uint8_t planes(int g) {
    return 1 | ((g >= 1) << 1) | ((g == 2) << 2);
  }
  template <class W>
  static PW_ALWAYS_INLINE void add(W wi, W wj, uint32_t* c) {
    uint64_t valid = wi[0] & wj[0];
    c[0] += pw_popcount(valid);
    c[1] += pw_popcount((wi[1] ^ wj[1]) & valid) +
      pw_popcount((wi[2] ^ wj[2]) & valid);
  }
};

// The integer weights of the loci of a chunk, for PwIbsWeighted, as bit
// planes: for each word (64 loci), n_bits words, word k with the bit of each
// locus set if bit k of its weight is set (in the layout of the genotype
// planes, see pw_word_offset(), with n_bits planes). The sum of the weights
// of the loci set in a mask is then sum_k 2^k popcount(mask & plane k),
// whatever the number of loci set. word_missing has, for each individual, a
// bit for each word of the chunk in which a genotype of the individual is
// missing: loci can only be missing in both individuals of a pair in the
// words set in both masks (or in the padding bits past the last locus, whose
// weight is 0). planes and word_missing are nullptr when no genotype of the
// chunk is missing, and for the other statistics.
struct PwWeights {
  const uint64_t* planes;
  int n_bits;
  const uint64_t* word_missing;
};

// IBS with PLINK 1.9's weighted correction for missing genotypes (see
// snp_ibs.cpp): the counts of PwIbs, plus the sum of the (integer) weights of
// the loci missing in both individuals. The counts of PwIbs are added word
// by word (add()); the weights are then added once for each pair, only for
// the words in which both individuals have missing genotypes (pair_end(),
// with the bit planes of the weights, see PwWeights), by Horner's rule (s =
// 2 s + popcount(missing & plane k), from the highest bit down); the padding
// bits past the last locus have weight 0. (PLINK visits the loci missing in
// both individuals one at a time, which is slow when many genotypes are
// missing, e.g. in RAD data, and tests each word for them, which slows the
// loop over the words when few are.) The 32-bit sums cannot overflow, as the
// caller keeps the sum of all the weights below 2^32.
struct PwIbsWeighted {
  static const int N_PLANES = 3;
  static const int N_COUNTS = 3;
  static const bool WEIGHTED = true;
  static uint8_t planes(int g) {
    return PwIbs::planes(g);
  }
  template <class W>
  static PW_ALWAYS_INLINE void add(W wi, W wj, uint32_t* c) {
    PwIbs::add(wi, wj, c);
  }
  // pi and pj are the planes of individuals i and j, in layout blk (see
  // pw_word_offset(): 1 for the scalar kernels, 4 for those of E-cores, see
  // pw_row_body_blk4()); blk is a constant where this is inlined, so that
  // its arithmetic is folded away
  static PW_ALWAYS_INLINE void pair_end(const uint64_t* pi,
                                        const uint64_t* pj, std::size_t i,
                                        std::size_t j, uint32_t* c,
                                        const PwWeights& wt,
                                        std::size_t blk) {
    if (wt.planes == nullptr) {
      return;
    }
    uint64_t both = wt.word_missing[i] & wt.word_missing[j];
    while (both != 0) {
      const std::size_t w = __builtin_ctzll(both);
      both &= both - 1; // clear the lowest set bit
      // word w of the valid plane (pw_word_offset(w, 0, blk))
      const std::size_t v = (w / blk) * blk * N_PLANES + w % blk;
      const uint64_t missing = ~(pi[v] | pj[v]);
      // (both may have missing genotypes in the word, but at other loci)
      if (missing == 0) {
        continue;
      }
      // word w of the weight planes (n_bits planes, in the same layout)
      const uint64_t* wp =
        wt.planes + (w / blk) * blk * wt.n_bits + w % blk;
      uint32_t s = 0;
      for (int k = wt.n_bits - 1; k >= 0; k--) {
        s = 2 * s + pw_popcount(missing & wp[blk * k]);
      }
      c[2] += s;
    }
  }
};

/**
 * @brief Add what the statistic adds once per pair, after its words (only
 *   the weights of PwIbsWeighted; nothing for the other statistics, see the
 *   specialisation below). (A function template, as `if constexpr` would
 *   need C++17.)
 *
 * @param pi,pj the planes of individuals i and j (layout blk)
 * @param i,j the individuals
 * @param c the counts of the pair
 * @param wt the weights of the chunk (PwIbsWeighted only)
 * @param blk the layout of the planes (see pw_word_offset())
 */
template <class Stat>
PW_ALWAYS_INLINE void pw_pair_end(const uint64_t*, const uint64_t*,
                                  std::size_t, std::size_t, uint32_t*,
                                  const PwWeights&, std::size_t) {}
template <>
PW_ALWAYS_INLINE void pw_pair_end<PwIbsWeighted>(const uint64_t* pi,
                                                 const uint64_t* pj,
                                                 std::size_t i,
                                                 std::size_t j, uint32_t* c,
                                                 const PwWeights& wt,
                                                 std::size_t blk) {
  PwIbsWeighted::pair_end(pi, pj, i, j, c, wt, blk);
}

// KING: planes are valid, heterozygous (g == 1), homozygous reference (g == 0)
// and homozygous alternate (g == 2); counts are the number of loci at which
// both are heterozygous, the number at which they are opposite homozygotes,
// the number at which i is heterozygous and j is valid, and the number at
// which j is heterozygous and i is valid.
struct PwKing {
  static const int N_PLANES = 4;
  static const int N_COUNTS = 4;
  static const bool WEIGHTED = false;
  static uint8_t planes(int g) {
    return 1 | ((g == 1) << 1) | ((g == 0) << 2) | ((g == 2) << 3);
  }
  template <class W>
  static PW_ALWAYS_INLINE void add(W wi, W wj, uint32_t* c) {
    c[0] += pw_popcount(wi[1] & wj[1]);
    c[1] += pw_popcount((wi[2] & wj[3]) | (wi[3] & wj[2]));
    c[2] += pw_popcount(wi[1] & wj[0]);
    c[3] += pw_popcount(wj[1] & wi[0]);
  }
};

// Allele sharing: planes are valid, homozygous reference and homozygous
// alternate; counts are the number of loci at which both are the same
// homozygote, the number at which they are opposite homozygotes (so that
// sum((g_i - 1) * (g_j - 1)) = same - opposite), and the number of loci valid
// in both.
struct PwAlleleSharing {
  static const int N_PLANES = 3;
  static const int N_COUNTS = 3;
  static const bool WEIGHTED = false;
  static uint8_t planes(int g) {
    return 1 | ((g == 0) << 1) | ((g == 2) << 2);
  }
  template <class W>
  static PW_ALWAYS_INLINE void add(W wi, W wj, uint32_t* c) {
    c[0] += pw_popcount((wi[1] & wj[1]) | (wi[2] & wj[2]));
    c[1] += pw_popcount((wi[1] & wj[2]) | (wi[2] & wj[1]));
    c[2] += pw_popcount(wi[0] & wj[0]);
  }
};

// Valid loci: one plane (valid) and one count, the number of loci valid in
// both individuals (the denominator of PLINK 1.9's relationship matrix with
// missing genotypes, see gt_pca()).
struct PwValid {
  static const int N_PLANES = 1;
  static const int N_COUNTS = 1;
  static const bool WEIGHTED = false;
  static uint8_t planes(int) {
    return 1;
  }
  template <class W>
  static PW_ALWAYS_INLINE void add(W wi, W wj, uint32_t* c) {
    c[0] += pw_popcount(wi[0] & wj[0]);
  }
};

/******************************************************************************/

// Layout of the planes of a chunk, for each individual: with blk = 1 (the
// scalar kernels), the N_PLANES words of word 0, then those of word 1, etc.;
// with blk = 4 (the AVX2 kernel), blocks of 4 words (256 loci), and within a
// block the 4 words of plane 0, then the 4 words of plane 1, etc. (so that
// SIMD code can load the 4 words of a plane at once). Word w of plane p is at
// (w / blk) * blk * N_PLANES + blk * p + w % blk. The number of words of an
// individual, ps, is the number of words of the chunk rounded up to a
// multiple of blk, and the padding words are 0. (The scalar kernels read the
// blocked layout of blk = 4 at half the speed when they compute the offset
// of each word, hence the two layouts; pw_row_body_blk4() reads it block by
// block instead, for the E-cores of hybrid CPUs, which share the planes of
// the AVX2 kernel with the P-cores.)
template <class Stat>
PW_ALWAYS_INLINE std::size_t pw_word_offset(std::size_t w, int p,
                                            std::size_t blk) {
  return (w / blk) * blk * Stat::N_PLANES + blk * p + w % blk;
}

// Counts for individual i against the individuals j with j0 <= j < j1 (and
// j >= i), over the n_words words of the current chunk (layout blk = 1, see
// above); cnt_i points at the counts of pair (i, i) in the packed lower
// triangle; wt holds the weights of the loci of the chunk (only used by
// PwIbsWeighted, see PwWeights).
template <class Stat>
PW_ALWAYS_INLINE void pw_row_body(std::size_t i, std::size_t j0,
                                  std::size_t j1, std::size_t n_words,
                                  const uint64_t* planes, uint32_t* cnt_i,
                                  const PwWeights& wt) {
  const std::size_t stride = n_words * Stat::N_PLANES;
  const uint64_t* pi = planes + i * stride;
  for (std::size_t j = j0; j < j1; j++) {
    const uint64_t* pj = planes + j * stride;
    uint32_t c[Stat::N_COUNTS] = {0};
    // two words per iteration (see PW_ALIGN_LOOPS below for why)
#pragma GCC unroll 2
    for (std::size_t w = 0; w < n_words; w++) {
      Stat::add(pi + w * Stat::N_PLANES, pj + w * Stat::N_PLANES, c);
    }
    pw_pair_end<Stat>(pi, pj, i, j, c, wt, 1);
    uint32_t* cnt_ij = cnt_i + (j - i) * Stat::N_COUNTS;
    for (int k = 0; k < Stat::N_COUNTS; k++) {
      cnt_ij[k] += c[k];
    }
  }
}

// One word (64 loci) of an individual in layout blk = 4 (see
// pw_word_offset()), for Stat::add(): w[p] is the word of plane p (p points
// at the word in plane 0; the planes of a block are 4 words apart), so that
// each read is a load at a fixed offset once add() is inlined
struct PwBlk4Word {
  const uint64_t* p;
  PW_ALWAYS_INLINE uint64_t operator[](int plane) const {
    return p[4 * plane];
  }
};

// The same counts from the planes in the layout of the AVX2 kernels (blk =
// 4, ps words per plane, a multiple of 4), for the E-cores of hybrid CPUs
// (see pw_cpu_is_hybrid()): a block (4 words of each plane, contiguous) at a
// time, its 4 words one after the other (the loop over them is unrolled).
// The padding words of the last block are 0 and add nothing.
template <class Stat>
PW_ALWAYS_INLINE void pw_row_body_blk4(std::size_t i, std::size_t j0,
                                       std::size_t j1, std::size_t ps,
                                       const uint64_t* planes,
                                       uint32_t* cnt_i,
                                       const PwWeights& wt) {
  const std::size_t stride = ps * Stat::N_PLANES;
  const std::size_t n_blocks = ps / 4;
  const uint64_t* pi = planes + i * stride;
  for (std::size_t j = j0; j < j1; j++) {
    const uint64_t* pj = planes + j * stride;
    uint32_t c[Stat::N_COUNTS] = {0};
    for (std::size_t b = 0; b < n_blocks; b++) {
      const uint64_t* bi = pi + b * 4 * Stat::N_PLANES;
      const uint64_t* bj = pj + b * 4 * Stat::N_PLANES;
#pragma GCC unroll 4
      for (int k = 0; k < 4; k++) {
        Stat::add(PwBlk4Word{bi + k}, PwBlk4Word{bj + k}, c);
      }
    }
    pw_pair_end<Stat>(pi, pj, i, j, c, wt, 4);
    uint32_t* cnt_ij = cnt_i + (j - i) * Stat::N_COUNTS;
    for (int k = 0; k < Stat::N_COUNTS; k++) {
      cnt_ij[k] += c[k];
    }
  }
}

// The loops of the row kernels are aligned to 64 bytes (a cache line) with
// GCC. Their machine code does not depend on the alignment, but their speed
// does: the loop over the words of a pair of PwIbs (66 bytes) ran 20% faster
// or slower depending only on where the linker happened to place it with
// respect to 32 and 64 byte boundaries, which moved whenever other code of
// the package changed (one build was 9-18% slower than dev on an i9-13900
// and 19% faster on an i7-10510U, with the same instructions; on the
// i7-10510U, half of the micro-operations of the slow placement came from
// the legacy decoders rather than the decoded micro-operation cache).
// Aligning the loops makes their placement deterministic. The optimize
// attribute only adds this option (the instructions are the same, with
// padding before the loops); clang and other compilers do not support it
// and keep their default alignment.
//
// Aligned at the start of a line, the 66-byte loop of PwIbs still ran 7-12%
// slower than dev on the i9-13900 at one thread: its closing compare and
// branch (bytes 61-65) straddled the 64-byte line, so the two were not
// fused into one micro-operation (Intel cores fuse them only within a
// line), and the pair also crossed a 32-byte boundary, which the microcode
// fix of the JCC erratum penalises on Skylake-family cores such as the
// i7-10510U. Dev's loop happened to start 48 bytes into a line on the
// i9-13900 (fast there) and 32 bytes in on the i7-10510U (slow there). The
// word loop of pw_row_body() is therefore unrolled twice (#pragma GCC
// unroll 2, ignored by other compilers): with GCC 13 at -O2, the loops of
// PwIbs (121 bytes), allele sharing, KING and the valid counts then end well
// inside a 32-byte window, and the loop control runs once per two words
// (9% fewer instructions for PwIbs); PwIbsWeighted has the loop of PwIbs
// (its weights are added after it).
// dev_notes/benchmarking/loop_layout.py lists the loops of a build and flags
// those whose closing branch is badly placed: check it after changing these
// kernels.
#if defined(__GNUC__) && !defined(__clang__)
#define PW_ALIGN_LOOPS __attribute__((optimize("align-loops=64")))
#else
#define PW_ALIGN_LOOPS
#endif

// generic version (software popcount on x86 without POPCNT)
template <class Stat>
PW_ALIGN_LOOPS
void pw_row_generic(std::size_t i, std::size_t j0, std::size_t j1,
                    std::size_t n_words, const uint64_t* planes,
                    uint32_t* cnt_i, PwWeights wt) {
  pw_row_body<Stat>(i, j0, j1, n_words, planes, cnt_i, wt);
}

#ifdef PW_X86_POPCNT
// the same code, compiled to use the POPCNT instruction
template <class Stat>
__attribute__((target("popcnt"))) PW_ALIGN_LOOPS
void pw_row_popcnt(std::size_t i, std::size_t j0, std::size_t j1,
                   std::size_t n_words, const uint64_t* planes,
                   uint32_t* cnt_i, PwWeights wt) {
  pw_row_body<Stat>(i, j0, j1, n_words, planes, cnt_i, wt);
}
#endif

#ifdef PW_X86_AVX2
// the scalar kernel for the layout of the AVX2 kernels (pw_row_body_blk4()),
// for the E-cores of hybrid CPUs; compiled for POPCNT only, which every CPU
// with AVX2 has
template <class Stat>
__attribute__((target("popcnt"))) PW_ALIGN_LOOPS
void pw_row_popcnt_blk4(std::size_t i, std::size_t j0, std::size_t j1,
                        std::size_t ps, const uint64_t* planes,
                        uint32_t* cnt_i, PwWeights wt) {
  pw_row_body_blk4<Stat>(i, j0, j1, ps, planes, cnt_i, wt);
}
#endif

// SIMD versions of the row kernel, for the statistics that have one (KING,
// IBS with both corrections for missing genotypes, allele sharing, and the
// valid loci of the GRM): PwAvx2<Stat>::available says whether there is one
template <class Stat>
struct PwAvx2 {
  static const bool available = false;
  static void run(std::size_t, std::size_t, std::size_t, std::size_t,
                  const uint64_t*, uint32_t*, PwWeights) {}
};

#ifdef PW_X86_AVX2
// the number of set bits of each byte of v (a lookup of each half byte)
#define PW_POPCNT8_AVX2(v)                                                \
  _mm256_add_epi8(                                                        \
    _mm256_shuffle_epi8(lut, _mm256_and_si256((v), low)),                 \
    _mm256_shuffle_epi8(lut,                                              \
                        _mm256_and_si256(_mm256_srli_epi16((v), 4), low)))

// sum of the 4 64-bit lanes of the byte sums of v
#define PW_HSUM8_AVX2(v, out)                                             \
  do {                                                                    \
    __m256i s_ = _mm256_sad_epu8((v), zero);                              \
    __m128i t_ = _mm_add_epi64(_mm256_castsi256_si128(s_),                \
                               _mm256_extracti128_si256(s_, 1));          \
    (out) = static_cast<uint32_t>(_mm_cvtsi128_si64(t_) +                 \
                                  _mm_extract_epi64(t_, 1));              \
  } while (0)

// KING counts (see PwKing) of individual i against individuals j0 <= j < j1,
// 4 words at a time; the byte counters cannot overflow, as a chunk has at
// most 64 words (16 blocks, at most 8 per byte and block). Its loops are
// aligned, as those of the other kernels (PW_ALIGN_LOOPS): otherwise their
// placement moves with the rest of the code (in one build, the closing
// branch of the loop over the blocks straddled a 64-byte line, which Intel
// cores do not fuse with its compare)
__attribute__((target("avx2"))) PW_ALIGN_LOOPS
inline void pw_row_king_avx2(std::size_t i, std::size_t j0, std::size_t j1,
                             std::size_t ps, const uint64_t* planes,
                             uint32_t* cnt_i) {
  const std::size_t stride = ps * PwKing::N_PLANES;
  const std::size_t n_blocks = ps / 4;
  const uint64_t* pi = planes + i * stride;
  const __m256i lut = _mm256_setr_epi8(0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3,
                                       2, 3, 3, 4, 0, 1, 1, 2, 1, 2, 2, 3,
                                       1, 2, 2, 3, 2, 3, 3, 4);
  const __m256i low = _mm256_set1_epi8(0x0f);
  const __m256i zero = _mm256_setzero_si256();
  for (std::size_t j = j0; j < j1; j++) {
    const uint64_t* pj = planes + j * stride;
    __m256i c0 = zero, c1 = zero, c2 = zero, c3 = zero;
    for (std::size_t b = 0; b < n_blocks; b++) {
      const __m256i* bi = reinterpret_cast<const __m256i*>(pi + b * 16);
      const __m256i* bj = reinterpret_cast<const __m256i*>(pj + b * 16);
      // planes: valid, heterozygous, homozygous reference and alternate
      const __m256i vi = _mm256_loadu_si256(bi);
      const __m256i hi = _mm256_loadu_si256(bi + 1);
      const __m256i ri = _mm256_loadu_si256(bi + 2);
      const __m256i ai = _mm256_loadu_si256(bi + 3);
      const __m256i vj = _mm256_loadu_si256(bj);
      const __m256i hj = _mm256_loadu_si256(bj + 1);
      const __m256i rj = _mm256_loadu_si256(bj + 2);
      const __m256i aj = _mm256_loadu_si256(bj + 3);
      const __m256i hethet = _mm256_and_si256(hi, hj);
      const __m256i opposite = _mm256_or_si256(_mm256_and_si256(ri, aj),
                                               _mm256_and_si256(ai, rj));
      const __m256i het_i = _mm256_and_si256(hi, vj);
      const __m256i het_j = _mm256_and_si256(hj, vi);
      c0 = _mm256_add_epi8(c0, PW_POPCNT8_AVX2(hethet));
      c1 = _mm256_add_epi8(c1, PW_POPCNT8_AVX2(opposite));
      c2 = _mm256_add_epi8(c2, PW_POPCNT8_AVX2(het_i));
      c3 = _mm256_add_epi8(c3, PW_POPCNT8_AVX2(het_j));
    }
    uint32_t* cnt_ij = cnt_i + (j - i) * PwKing::N_COUNTS;
    uint32_t s;
    PW_HSUM8_AVX2(c0, s);
    cnt_ij[0] += s;
    PW_HSUM8_AVX2(c1, s);
    cnt_ij[1] += s;
    PW_HSUM8_AVX2(c2, s);
    cnt_ij[2] += s;
    PW_HSUM8_AVX2(c3, s);
    cnt_ij[3] += s;
  }
}

template <>
struct PwAvx2<PwKing> {
  static const bool available = true;
  static void run(std::size_t i, std::size_t j0, std::size_t j1,
                  std::size_t ps, const uint64_t* planes, uint32_t* cnt_i,
                  PwWeights) {
    pw_row_king_avx2(i, j0, j1, ps, planes, cnt_i);
  }
};

// (an always inlined function compiled for AVX2, which can only be inlined
// into functions compiled for AVX2)
#define PW_AVX2_INLINE inline __attribute__((always_inline, target("avx2")))

// The AVX2 operations of the other statistics, for pw_row_avx2(): N_ACC byte
// accumulators; add() adds the counts of each byte of a block of 4 words of
// individuals i and j (bi[p] and bj[p] are the 4 words of plane p of each)
// to the accumulators acc (lut and low are those of PW_POPCNT8_AVX2), and
// store() adds the sums s of the accumulators to the counts c of the pair.
template <class Stat>
struct PwAvx2Ops;

// IBS (see PwIbs): the loci valid in both, and the differences at the two
// thresholds (g >= 1 and g == 2) over those loci, summed into one count
template <>
struct PwAvx2Ops<PwIbs> {
  static const int N_ACC = 3;
  static PW_AVX2_INLINE void add(const __m256i* bi, const __m256i* bj,
                                 const __m256i& lut, const __m256i& low,
                                 __m256i* acc) {
    const __m256i valid = _mm256_and_si256(_mm256_loadu_si256(bi),
                                           _mm256_loadu_si256(bj));
    const __m256i d1 = _mm256_and_si256(
      _mm256_xor_si256(_mm256_loadu_si256(bi + 1), _mm256_loadu_si256(bj + 1)),
      valid);
    const __m256i d2 = _mm256_and_si256(
      _mm256_xor_si256(_mm256_loadu_si256(bi + 2), _mm256_loadu_si256(bj + 2)),
      valid);
    acc[0] = _mm256_add_epi8(acc[0], PW_POPCNT8_AVX2(valid));
    acc[1] = _mm256_add_epi8(acc[1], PW_POPCNT8_AVX2(d1));
    acc[2] = _mm256_add_epi8(acc[2], PW_POPCNT8_AVX2(d2));
  }
  static PW_ALWAYS_INLINE void store(const uint32_t* s, uint32_t* c) {
    c[0] += s[0];
    c[1] += s[1] + s[2];
  }
};

// allele sharing (see PwAlleleSharing): the loci where both are the same
// homozygote, where they are opposite homozygotes, and valid in both
template <>
struct PwAvx2Ops<PwAlleleSharing> {
  static const int N_ACC = 3;
  static PW_AVX2_INLINE void add(const __m256i* bi, const __m256i* bj,
                                 const __m256i& lut, const __m256i& low,
                                 __m256i* acc) {
    const __m256i ri = _mm256_loadu_si256(bi + 1);
    const __m256i ai = _mm256_loadu_si256(bi + 2);
    const __m256i rj = _mm256_loadu_si256(bj + 1);
    const __m256i aj = _mm256_loadu_si256(bj + 2);
    const __m256i same = _mm256_or_si256(_mm256_and_si256(ri, rj),
                                         _mm256_and_si256(ai, aj));
    const __m256i opposite = _mm256_or_si256(_mm256_and_si256(ri, aj),
                                             _mm256_and_si256(ai, rj));
    const __m256i valid = _mm256_and_si256(_mm256_loadu_si256(bi),
                                           _mm256_loadu_si256(bj));
    acc[0] = _mm256_add_epi8(acc[0], PW_POPCNT8_AVX2(same));
    acc[1] = _mm256_add_epi8(acc[1], PW_POPCNT8_AVX2(opposite));
    acc[2] = _mm256_add_epi8(acc[2], PW_POPCNT8_AVX2(valid));
  }
  static PW_ALWAYS_INLINE void store(const uint32_t* s, uint32_t* c) {
    c[0] += s[0];
    c[1] += s[1];
    c[2] += s[2];
  }
};

// valid loci (see PwValid): the loci valid in both
template <>
struct PwAvx2Ops<PwValid> {
  static const int N_ACC = 1;
  static PW_AVX2_INLINE void add(const __m256i* bi, const __m256i* bj,
                                 const __m256i& lut, const __m256i& low,
                                 __m256i* acc) {
    const __m256i valid = _mm256_and_si256(_mm256_loadu_si256(bi),
                                           _mm256_loadu_si256(bj));
    acc[0] = _mm256_add_epi8(acc[0], PW_POPCNT8_AVX2(valid));
  }
  static PW_ALWAYS_INLINE void store(const uint32_t* s, uint32_t* c) {
    c[0] += s[0];
  }
};

// The counts (see PwAvx2Ops) of individual i against individuals
// j0 <= j < j1, 4 words at a time (layout blk = 4, see pw_word_offset(), with
// ps words per plane); the byte counters cannot overflow, as a chunk has at
// most 64 words (16 blocks, at most 8 per byte and block)
template <class Stat>
__attribute__((target("avx2"))) PW_ALIGN_LOOPS
void pw_row_avx2(std::size_t i, std::size_t j0, std::size_t j1,
                 std::size_t ps, const uint64_t* planes, uint32_t* cnt_i) {
  typedef PwAvx2Ops<Stat> Ops;
  const std::size_t stride = ps * Stat::N_PLANES;
  const std::size_t n_blocks = ps / 4;
  const uint64_t* pi = planes + i * stride;
  const __m256i lut = _mm256_setr_epi8(0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3,
                                       2, 3, 3, 4, 0, 1, 1, 2, 1, 2, 2, 3,
                                       1, 2, 2, 3, 2, 3, 3, 4);
  const __m256i low = _mm256_set1_epi8(0x0f);
  const __m256i zero = _mm256_setzero_si256();
  for (std::size_t j = j0; j < j1; j++) {
    const uint64_t* pj = planes + j * stride;
    __m256i acc[Ops::N_ACC];
    for (int k = 0; k < Ops::N_ACC; k++) {
      acc[k] = zero;
    }
    for (std::size_t b = 0; b < n_blocks; b++) {
      Ops::add(reinterpret_cast<const __m256i*>(pi + b * 4 * Stat::N_PLANES),
               reinterpret_cast<const __m256i*>(pj + b * 4 * Stat::N_PLANES),
               lut, low, acc);
    }
    uint32_t s[Ops::N_ACC];
    for (int k = 0; k < Ops::N_ACC; k++) {
      PW_HSUM8_AVX2(acc[k], s[k]);
    }
    Ops::store(s, cnt_i + (j - i) * Stat::N_COUNTS);
  }
}

template <>
struct PwAvx2<PwIbs> {
  static const bool available = true;
  static void run(std::size_t i, std::size_t j0, std::size_t j1,
                  std::size_t ps, const uint64_t* planes, uint32_t* cnt_i,
                  PwWeights) {
    pw_row_avx2<PwIbs>(i, j0, j1, ps, planes, cnt_i);
  }
};

template <>
struct PwAvx2<PwAlleleSharing> {
  static const bool available = true;
  static void run(std::size_t i, std::size_t j0, std::size_t j1,
                  std::size_t ps, const uint64_t* planes, uint32_t* cnt_i,
                  PwWeights) {
    pw_row_avx2<PwAlleleSharing>(i, j0, j1, ps, planes, cnt_i);
  }
};

template <>
struct PwAvx2<PwValid> {
  static const bool available = true;
  static void run(std::size_t i, std::size_t j0, std::size_t j1,
                  std::size_t ps, const uint64_t* planes, uint32_t* cnt_i,
                  PwWeights) {
    pw_row_avx2<PwValid>(i, j0, j1, ps, planes, cnt_i);
  }
};

// IBS with PLINK's weighted correction (see PwIbsWeighted): the counts of
// PwIbs, then the sum of the weights of the loci missing in both
// individuals, for each block of 4 words in which both have missing
// genotypes (see PwWeights), from the weight planes of the block (layout
// blk = 4), by Horner's rule on the sums of each 64-bit lane (one word);
// with_weights is false if no genotype of the chunk is missing (wt.planes is
// then nullptr)
template <bool with_weights>
__attribute__((target("avx2"))) PW_ALIGN_LOOPS
void pw_row_ibs_weighted_avx2(std::size_t i, std::size_t j0, std::size_t j1,
                              std::size_t ps, const uint64_t* planes,
                              uint32_t* cnt_i, PwWeights wt) {
  typedef PwAvx2Ops<PwIbs> Ops;
  const std::size_t stride = ps * PwIbsWeighted::N_PLANES;
  const std::size_t n_blocks = ps / 4;
  const uint64_t* pi = planes + i * stride;
  const __m256i lut = _mm256_setr_epi8(0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3,
                                       2, 3, 3, 4, 0, 1, 1, 2, 1, 2, 2, 3,
                                       1, 2, 2, 3, 2, 3, 3, 4);
  const __m256i low = _mm256_set1_epi8(0x0f);
  const __m256i zero = _mm256_setzero_si256();
  const __m256i ones = _mm256_set1_epi8(-1);
  for (std::size_t j = j0; j < j1; j++) {
    const uint64_t* pj = planes + j * stride;
    __m256i acc[Ops::N_ACC] = {zero, zero, zero};
    for (std::size_t b = 0; b < n_blocks; b++) {
      Ops::add(reinterpret_cast<const __m256i*>(pi + b * 12),
               reinterpret_cast<const __m256i*>(pj + b * 12), lut, low, acc);
    }
    uint32_t s[Ops::N_ACC];
    for (int k = 0; k < Ops::N_ACC; k++) {
      PW_HSUM8_AVX2(acc[k], s[k]);
    }
    uint32_t* cnt_ij = cnt_i + (j - i) * PwIbsWeighted::N_COUNTS;
    Ops::store(s, cnt_ij);
    if (with_weights) {
      // the words in which both have missing genotypes, block by block
      uint64_t both = wt.word_missing[i] & wt.word_missing[j];
      // the sums of the weights, in the 64-bit lanes
      __m256i w_sum = zero;
      while (both != 0) {
        const std::size_t b = __builtin_ctzll(both) / 4;
        both &= ~(0xFull << (4 * b));
        // the loci missing in both: neither is valid (in the other words of
        // the block, one of the two has no missing genotype)
        const __m256i missing = _mm256_andnot_si256(
          _mm256_or_si256(
            _mm256_loadu_si256(reinterpret_cast<const __m256i*>(pi + b * 12)),
            _mm256_loadu_si256(reinterpret_cast<const __m256i*>(pj + b * 12))),
          ones);
        // (both may have missing genotypes in the block, but at other loci)
        if (_mm256_testz_si256(missing, missing)) {
          continue;
        }
        const __m256i* wb =
          reinterpret_cast<const __m256i*>(wt.planes + b * 4 * wt.n_bits);
        __m256i sum = zero;
        for (int k = wt.n_bits - 1; k >= 0; k--) {
          const __m256i pc = PW_POPCNT8_AVX2(
            _mm256_and_si256(missing, _mm256_loadu_si256(wb + k)));
          sum = _mm256_add_epi64(_mm256_add_epi64(sum, sum),
                                 _mm256_sad_epu8(pc, zero));
        }
        w_sum = _mm256_add_epi64(w_sum, sum);
      }
      __m128i t = _mm_add_epi64(_mm256_castsi256_si128(w_sum),
                                _mm256_extracti128_si256(w_sum, 1));
      cnt_ij[2] += static_cast<uint32_t>(_mm_cvtsi128_si64(t) +
                                         _mm_extract_epi64(t, 1));
    }
  }
}

template <>
struct PwAvx2<PwIbsWeighted> {
  static const bool available = true;
  static void run(std::size_t i, std::size_t j0, std::size_t j1,
                  std::size_t ps, const uint64_t* planes, uint32_t* cnt_i,
                  PwWeights wt) {
    if (wt.planes != nullptr) {
      pw_row_ibs_weighted_avx2<true>(i, j0, j1, ps, planes, cnt_i, wt);
    } else {
      pw_row_ibs_weighted_avx2<false>(i, j0, j1, ps, planes, cnt_i, wt);
    }
  }
};
#endif

/******************************************************************************/

// Packing the genotypes into bit planes is a transposition: the FBM stores
// the bytes of the individuals of a locus next to each other, whereas a word
// of a plane holds 64 loci of one individual. Each byte is decoded with a
// "spread" table, which gives the bits of all planes of its genotype at once,
// plane p at bit 16 * p. Shifting the spread values of 16 consecutive loci by
// their position (0 to 15) and or-ing them gathers 16 loci of every plane in
// a single 64-bit accumulator (locus kk of plane p at bit 16 * p + kk), so
// that each genotype costs a lookup, a shift and an or, whatever the number
// of planes (at most 4).

// fully unroll the next loop (gcc and clang; other compilers ignore it)
#if defined(__GNUC__)
#define PW_UNROLL_16 _Pragma("GCC unroll 16")
#else
#define PW_UNROLL_16
#endif

// Pack one word (64 loci) of one individual: col_ptr[k] points at the column
// (in the FBM) of locus k of the word, r is the row of the individual in the
// FBM, spread is the table above, and loci_mask clears the bits of the
// loci past the end of the last word. The N_PLANES words are written to
// p_word[0], p_word[blk], ... (see pw_word_offset()).
template <class Stat>
PW_ALWAYS_INLINE void pw_pack_word(const unsigned char* const* col_ptr,
                                   std::size_t r, const uint64_t* spread,
                                   uint64_t loci_mask, std::size_t blk,
                                   uint64_t* p_word) {
  uint64_t acc[4];
  for (int q = 0; q < 4; q++) {
    const unsigned char* const* cp = col_ptr + 16 * q;
    uint64_t a = 0;
    PW_UNROLL_16
    for (int kk = 0; kk < 16; kk++) {
      a |= spread[cp[kk][r]] << kk;
    }
    acc[q] = a;
  }
  // the 16 bits of plane p of each accumulator are the q-th quarter of the
  // word of that plane
  PW_UNROLL_16
  for (int p = 0; p < Stat::N_PLANES; p++) {
    uint64_t word = 0;
    PW_UNROLL_16
    for (int q = 0; q < 4; q++) {
      word |= ((acc[q] >> (16 * p)) & 0xFFFFull) << (16 * q);
    }
    p_word[blk * p] = word & loci_mask;
  }
}

/******************************************************************************/

/**
 * @brief The first 64-byte boundary at or after p.
 *
 * @details Used to start the planes of the pairwise kernels on a cache line
 *   (see pw_bitpacked_counts()); the caller allocates 8 extra words, so that
 *   the aligned buffer stays inside the allocation.
 * @param p a pointer to an array of 64-bit words (8-byte aligned)
 * @return p rounded up to a multiple of 64 bytes
 */
inline uint64_t* pw_align64(uint64_t* p) {
  const std::uintptr_t a = reinterpret_cast<std::uintptr_t>(p);
  const std::uintptr_t mask = 63;
  return reinterpret_cast<uint64_t*>((a + mask) & ~mask);
}

/**
 * @brief Counts of a pairwise statistic for all pairs of individuals, over
 *   all the selected loci.
 *
 * @details The loci are processed in chunks (up to 4096 loci): the genotypes
 *   of a chunk are packed into bit planes (in parallel over words and blocks
 *   of individuals), then the counts of all pairs are updated with popcounts
 *   (in parallel over tiles of pairs); with few individuals (or few pairs
 *   within groups) and several threads, each thread instead packs and
 *   compares whole chunks into its own copy of the counts (see by_chunks
 *   below). User interrupts are checked between chunks (or teams of
 *   chunks), so callers can pass all their loci in a single call (rather
 *   than a block at a time). Per pair counts are 32-bit: they can reach
 *   twice the number of loci (the sum of |g_i - g_j| of PwIbs), so at most
 *   2^31 - 1 loci can be used in one call; the weighted counts of
 *   PwIbsWeighted are bounded by the sum of the weights, which the caller
 *   keeps below 2^32.
 *   For PwIbsWeighted, if any genotype of a chunk is missing, the weights
 *   of its loci are turned into bit planes after packing, and the words with
 *   missing genotypes of each individual are noted (see PwWeights).
 *
 * @param BM the FBM.code256 (an R environment), decoded through its code256
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param tri_start filled with the index of pair (i, i) in the result, for
 *   each individual i
 * @param ncores the number of OpenMP threads
 * @param row_end if not empty, only the pairs within groups of consecutive
 *   individuals are counted: row_end[i] is the (0-based, exclusive) end of
 *   the group of individual i in rowInd, and individual i is only paired with
 *   individuals j with i <= j < row_end[i] (so the packed triangles of the
 *   groups follow one another)
 * @param locus_wts (only for PwIbsWeighted, which requires it) one integer
 *   weight per locus of colInd
 * @return the counts for the packed lower triangle (pairs (j, i) with
 *   j >= i, column-major), N_COUNTS consecutive values per pair
 */
template <class Stat>
std::vector<uint32_t> pw_bitpacked_counts(Environment BM,
                                          const IntegerVector& rowInd,
                                          const IntegerVector& colInd,
                                          std::vector<std::size_t>& tri_start,
                                          int ncores,
                                          const std::vector<std::size_t>&
                                            row_end =
                                            std::vector<std::size_t>(),
                                          const std::vector<uint32_t>&
                                            locus_wts =
                                            std::vector<uint32_t>()) {

  ncores = std::max(ncores, 1);
  XPtr<FBM> xpBM = BM["address"];
  // raw (undecoded) bytes of the FBM, stored column-major
  const unsigned char* p_mat =
    static_cast<const unsigned char*>(xpBM->matrix());
  std::size_t nrow_fbm = xpBM->nrow();
  std::size_t ncol_fbm = xpBM->ncol();

  std::size_t n = rowInd.size(); // number of individuals
  std::size_t m = colInd.size(); // number of loci
  // the 32-bit counts of each pair can reach 2 m (see above)
  if (m > std::numeric_limits<uint32_t>::max() / 2) {
    Rcpp::stop("Too many loci for one call (at most 2^31 - 1).");
  }
  // (the callers that read blocks of loci in R stopped without loci)
  if (m == 0) {
    Rcpp::stop("There are no loci (colInd is empty).");
  }

  // checked 0-based rows of the individuals; the columns of the loci are
  // checked, and read from colInd itself (all the loci are used in one call,
  // so a copy as offsets would take 8 bytes per locus)
  std::vector<std::size_t> rows = fbm_offsets(rowInd, nrow_fbm);
  fbm_check_indices(colInd, ncol_fbm);
  const int* p_col = colInd.begin();

  // the end of the pairs of each individual (all individuals, or the end of
  // its group)
  std::vector<std::size_t> pair_end(n, n);
  if (!row_end.empty()) {
    if (row_end.size() != n) {
      Rcpp::stop("row_end should have one value per individual.");
    }
    for (std::size_t i = 0; i < n; i++) {
      if (row_end[i] <= i || row_end[i] > n) {
        Rcpp::stop("row_end should be after each individual.");
      }
      pair_end[i] = row_end[i];
    }
  }

  // start of each column of the packed lower triangle
  tri_start.resize(n);
  std::size_t n_pairs = 0;
  for (std::size_t i = 0; i < n; i++) {
    tri_start[i] = n_pairs;
    n_pairs += pair_end[i] - i;
  }
  std::vector<uint32_t> counts(n_pairs * Stat::N_COUNTS, 0);

  // weights of the loci (PwIbsWeighted), padded with zeros to a whole number
  // of words (so that the padding bits of the last word, which look missing
  // in both individuals, have no weight); chunks start at multiples of 64
  // loci, so the weights of a chunk start at p_wts + l0. n_wbits is the
  // number of bits of the largest weight, i.e. the number of weight planes
  // (see PwWeights)
  std::vector<uint32_t> wts_padded;
  int n_wbits = 0;
  if (Stat::WEIGHTED) {
    if (locus_wts.size() != m) {
      Rcpp::stop("locus_wts should have one value per locus.");
    }
    wts_padded.assign((m + 63) / 64 * 64, 0);
    std::copy(locus_wts.begin(), locus_wts.end(), wts_padded.begin());
    uint32_t w_max = *std::max_element(locus_wts.begin(), locus_wts.end());
    while (n_wbits < 32 && (w_max >> n_wbits) != 0) {
      n_wbits++;
    }
  }
  const uint32_t* p_wts = wts_padded.empty() ? nullptr : wts_padded.data();

  // planes for each possible raw byte, from its genotype decoded through the
  // code256 of the FBM (NA, and values other than 0, 1 and 2, are missing,
  // see fbm_geno_classes())
  uint8_t geno_of_byte[256];
  fbm_geno_classes(BM, geno_of_byte);
  // (spread table: plane p of the genotype at bit 16 * p, see pw_pack_word())
  static_assert(Stat::N_PLANES <= 4, "At most 4 planes can be packed.");
  uint64_t spread[256];
  for (int b = 0; b < 256; b++) {
    uint64_t bits = (geno_of_byte[b] != FBM_GENO_MISSING) ?
      Stat::planes(geno_of_byte[b]) : 0;
    spread[b] = 0;
    for (int p = 0; p < Stat::N_PLANES; p++) {
      spread[b] |= ((bits >> p) & 1) << (16 * p);
    }
  }

  // individuals are packed in the order of their rows in the FBM, so that
  // the bytes read for a block of individuals are close together in each
  // column (rowInd is in the order of the groups, not of the FBM); their
  // planes are stored at their position in rowInd
  std::vector<std::size_t> pack_order(n);
  for (std::size_t i = 0; i < n; i++) {
    pack_order[i] = i;
  }
  std::sort(pack_order.begin(), pack_order.end(),
            [&rows](std::size_t a, std::size_t b) {
              return rows[a] < rows[b];
            });

  // number of 64-bit words per chunk: 64 (4096 loci), unless the planes of
  // all individuals would exceed ~64MB; but at least 4 words. The pairs are
  // visited by tiles (below), so that the planes of the individuals visited
  // stay in cache whatever the size of the chunk; long chunks amortise the
  // update of the counts of each pair (which, for many individuals, do not
  // fit in cache)
  std::size_t chunk_words = (64 * 1024 * 1024) /
    (8 * Stat::N_PLANES * std::max<std::size_t>(n, 1));
  chunk_words =
    std::min<std::size_t>(64, std::max<std::size_t>(4, chunk_words));
  const std::size_t chunk_loci = chunk_words * 64;
  const std::size_t n_chunks = (m + chunk_loci - 1) / chunk_loci;
  // planes, for each individual: chunk_words (rounded up to a multiple of 4
  // for the AVX2 layout) words of each of the N_PLANES planes (see
  // pw_word_offset())
  const std::size_t chunk_words_pad = (chunk_words + 3) / 4 * 4;
  const std::size_t plane_words = n * chunk_words_pad * Stat::N_PLANES;
  // the weight planes of a chunk (PwIbsWeighted only), in the layout of the
  // genotype planes (with n_wbits planes)
  const std::size_t wplane_words =
    Stat::WEIGHTED ? chunk_words_pad * n_wbits : 0;

  // Two ways of running in parallel:
  // - by tiles (the default): the chunks one after the other, the genotypes
  //   of each packed by all the threads (by words and blocks of
  //   individuals), and its pairs then shared between the threads by tiles
  //   (below);
  // - by chunks: each thread packs and compares whole chunks on its own,
  //   into its own copy of the counts, and the copies are summed at the end.
  //   With few individuals, there are only one or a few tiles of pairs (a
  //   single tile for up to 85 individuals with 3 planes), so the pairs of a
  //   chunk were compared by a single thread, and all the threads waited for
  //   each other at the barriers of each chunk (5,000 chunks for the 20.8M
  //   loci of 50 individuals of SGDP). This is used with several threads
  //   and chunks, when the counts and the planes of a thread fit in 512 KB
  //   (up to ~150 individuals, or more within small groups).
  const bool by_chunks = ncores > 1 && n_chunks > 1 &&
    (counts.size() * 4 + (plane_words + wplane_words) * 8 <= 512 * 1024);
  // the number of threads that need their own planes and counts
  const std::size_t n_bufs = by_chunks ?
    std::min<std::size_t>(ncores, n_chunks) : 1;

  // The planes start at a 64-byte boundary (a cache line): the planes of an
  // individual take a multiple of 128 bytes (blocks of 4 words of each
  // plane), so that the 32-byte loads of the AVX2 kernel then never straddle
  // two cache lines. A std::vector is only aligned to 16 bytes, and where
  // its buffer fell decided the speed of KING: 11-32% of its loads were
  // split, costing up to 12% of its cycles, so that single-threaded KING
  // on AADR-DG took 83-102 s depending only on the build and the number of
  // threads (manica01, November 2026). 8 extra words leave room to align;
  // the planes of each thread (by chunks) start at multiples of 8 words
  const std::size_t pl_stride = (plane_words + 7) / 8 * 8;
  std::vector<uint64_t> planes(n_bufs * pl_stride + 8);
  uint64_t* p_planes = pw_align64(planes.data());
  const std::size_t wpl_stride = (wplane_words + 7) / 8 * 8;
  std::vector<uint64_t> wplanes(Stat::WEIGHTED ? n_bufs * wpl_stride + 8 : 0);
  uint64_t* p_wplanes = Stat::WEIGHTED ? pw_align64(wplanes.data()) : nullptr;
  // the words with missing genotypes of each individual (PwIbsWeighted
  // only, see PwWeights), for each thread (by chunks)
  std::vector<uint64_t> word_missing(Stat::WEIGHTED ? n_bufs * n : 0);
  uint64_t* p_word_missing = Stat::WEIGHTED ? word_missing.data() : nullptr;
  uint32_t* p_counts = counts.data();
  // the copies of the counts of the threads (by chunks), each starting on
  // its own cache line (16 counts)
  const std::size_t cnt_stride = (counts.size() + 15) / 16 * 16;
  std::vector<uint32_t> thread_counts(by_chunks ? n_bufs * cnt_stride : 0, 0);

  // the pairs are visited by tiles of individuals: a unit of work is the
  // pairs (i, j) with i in tile ti and j in tile tj (ti <= tj, j >= i), so
  // that the planes of the individuals of tile tj (~128KB) stay in cache
  // whilst the individuals of tile ti are compared with them; units
  // without pairs (e.g. across groups) are skipped. The threads take the
  // units of a chunk as they become free, and wait for the last ones at
  // the end of the chunk: with many threads, the tiles are halved (down to
  // 16 individuals) until each thread has at least 8 units per chunk, so
  // that the last units are short (on hybrid CPUs, a unit takes about twice
  // as long on an E-core as on a P-core); the units on the diagonal (ti ==
  // tj, half the pairs of the others) come last, for the same reason
  std::size_t tile = std::min<std::size_t>(256, std::max<std::size_t>(
    16, (128 * 1024) / (8 * chunk_words * Stat::N_PLANES)));
  std::vector<std::size_t> unit_ti, unit_tj;
  while (true) {
    const std::size_t n_tiles = (n + tile - 1) / tile;
    std::vector<std::size_t> tile_max_end(n_tiles, 0);
    for (std::size_t i = 0; i < n; i++) {
      tile_max_end[i / tile] = std::max(tile_max_end[i / tile], pair_end[i]);
    }
    unit_ti.clear();
    unit_tj.clear();
    // the units off the diagonal, then those on the diagonal
    for (std::size_t tj = 0; tj < n_tiles; tj++) {
      for (std::size_t ti = 0; ti < tj; ti++) {
        if (tile_max_end[ti] > tj * tile) {
          unit_ti.push_back(ti);
          unit_tj.push_back(tj);
        }
      }
    }
    for (std::size_t t = 0; t < n_tiles; t++) {
      unit_ti.push_back(t);
      unit_tj.push_back(t);
    }
    if (ncores <= 1 || tile <= 16 ||
        unit_ti.size() >= 8 * static_cast<std::size_t>(ncores)) {
      break;
    }
    tile = std::max<std::size_t>(16, tile / 2);
  }
  const std::size_t n_units = unit_ti.size();

  // use the hardware popcount when available
  bool use_popcnt = false;
#ifdef PW_X86_POPCNT
  use_popcnt = pw_cpu_has_popcnt();
#else
  // not used without x86 (avoids an unused-variable warning with -Wall)
  (void) use_popcnt;
#endif
  // and the AVX2 kernel (if the statistic has one); the environment
  // variable TIDYPOPGEN_NO_AVX2 turns it off (to test the scalar kernel on
  // CPUs with AVX2, and for timings)
  bool use_avx2 = false;
  // On hybrid Intel CPUs (see pw_cpu_is_hybrid()), the units of work (tiles
  // of pairs, or chunks) that start on an E-core use the scalar kernel on
  // the planes of the AVX2 kernel (pw_row_popcnt_blk4()) instead: the
  // E-cores run every AVX2 kernel more slowly than the scalar one (the
  // cycles of a call on HGDP650 on an E-core of an i9-13900, AVX2 against
  // scalar: KING 1.33x, IBS 1.17x, weighted IBS 1.17x, allele sharing
  // 1.06x, valid loci 1.17x), and the P-cores faster (0.68-0.79x).
  // by_core says whether to check the type of the core at the start of each
  // unit (on other CPUs, every unit uses the AVX2 kernel, as before; on
  // E-cores, the scalar kernel on this layout took 0.9-1.05x the cycles of
  // the scalar kernel on its own layout). For tests and timings, the
  // environment variable TIDYPOPGEN_AVX2_ALL_CORES uses the AVX2 kernel on
  // every core (the rule before), and TIDYPOPGEN_ALL_E_CORES treats every
  // core as an E-core (to test the scalar kernel of E-cores on any CPU with
  // AVX2).
  bool by_core = false;
  bool all_e_cores = false;
  // whether the threads that pack the chunks (by tiles) run on both P- and
  // E-cores (see the packing below)
  bool mixed_cores = false;
#ifdef PW_X86_AVX2
  const bool hybrid = pw_cpu_is_hybrid();
  use_avx2 = PwAvx2<Stat>::available && __builtin_cpu_supports("avx2") &&
    std::getenv("TIDYPOPGEN_NO_AVX2") == nullptr;
  if (use_avx2 && std::getenv("TIDYPOPGEN_AVX2_ALL_CORES") == nullptr) {
    all_e_cores = std::getenv("TIDYPOPGEN_ALL_E_CORES") != nullptr;
    by_core = all_e_cores || hybrid;
  }
  // each thread of a team reads the type of its core, once per call (the
  // threads of the OpenMP runtime are kept between teams; one moved to the
  // other type of core later on only changes the speed of the packing)
  if (hybrid && !by_chunks && ncores > 1) {
    int n_e = 0, n_p = 0;
    #pragma omp parallel num_threads(ncores) reduction(+:n_e, n_p)
    {
      if (pw_on_e_core()) {
        n_e++;
      } else {
        n_p++;
      }
    }
    mixed_cores = n_e > 0 && n_p > 0;
  }
#endif
  // whether the unit of work that the calling thread starts now uses the
  // AVX2 kernel (see by_core above): one CPUID instruction per unit on
  // hybrid CPUs, so that a thread moved between cores runs at most one unit
  // with the kernel of the other type
  auto unit_avx2 = [&]() {
#ifdef PW_X86_AVX2
    if (by_core) {
      return !(all_e_cores || pw_on_e_core());
    }
#endif
    return use_avx2;
  };
  // the layout of the planes (see pw_word_offset()): that of the AVX2
  // kernel whenever it is used, on any core
  const std::size_t blk = use_avx2 ? 4 : 1;

  // The work on a chunk of n_loci loci starting at locus l0, with n_words
  // words, ps words per plane (n_words rounded up to a multiple of blk) and
  // stride = ps * N_PLANES words per individual, in four steps, shared by
  // the two ways of running in parallel.

  // 1. Pack the genotypes of word w (64 loci) of the chunk, for the block of
  // 64 individuals starting at i0 (in the order of the FBM), into the planes
  // p_pl; returns whether a genotype of the block is missing in this word
  // (only tracked for PwIbsWeighted, false otherwise).
  auto pack_unit = [&](std::size_t l0, std::size_t n_loci, std::size_t stride,
                       std::size_t w, std::size_t i0, uint64_t* p_pl) {
    std::size_t n_ind = std::min<std::size_t>(64, n - i0);
    std::size_t n_bits = std::min<std::size_t>(64, n_loci - w * 64);
    // the columns of the loci of this word (the loci past the end of the
    // last word point at its first column, and are masked out)
    const unsigned char* col_ptr[64];
    for (std::size_t k = 0; k < 64; k++) {
      std::size_t l = l0 + w * 64 + (k < n_bits ? k : 0);
      col_ptr[k] = p_mat + static_cast<std::size_t>(p_col[l] - 1) *
        nrow_fbm;
    }
    uint64_t loci_mask =
      (n_bits == 64) ? ~0ull : ((1ull << n_bits) - 1);
    // prefetch the bytes of the next block of individuals (the next unit of
    // this thread, except at the end of its grabs of 4 units when the team
    // mixes P- and E-cores) in these columns: the bytes of a block are
    // fetched from memory column by column, a cache line from each of 64
    // columns, which the hardware does not prefetch well; the first and
    // last rows of the block cover it if its rows are consecutive. They
    // are prefetched into L2 (locality 1), which allows more misses in
    // flight than L1 (prefetching into L1, or two blocks ahead, was slower)
#if defined(__GNUC__)
    if (i0 + 64 < n) {
      std::size_t r_first = rows[pack_order[i0 + 64]];
      std::size_t r_last =
        rows[pack_order[std::min<std::size_t>(i0 + 127, n - 1)]];
      for (std::size_t k = 0; k < n_bits; k++) {
        __builtin_prefetch(col_ptr[k] + r_first, 0, 1);
        __builtin_prefetch(col_ptr[k] + r_last, 0, 1);
      }
    }
#endif
    // pack each individual of the block (and, for PwIbsWeighted, note
    // whether any of its genotypes is missing: the bits of the valid plane
    // of the loci of the word)
    uint64_t missing = 0;
    for (std::size_t ii = 0; ii < n_ind; ii++) {
      std::size_t idx = pack_order[i0 + ii];
      uint64_t* p_word = p_pl + idx * stride +
        pw_word_offset<Stat>(w, 0, blk);
      pw_pack_word<Stat>(col_ptr, rows[idx], spread, loci_mask, blk,
                         p_word);
      if (Stat::WEIGHTED) {
        missing |= ~p_word[0] & loci_mask;
      }
    }
    return missing != 0;
  };

  // 2. Set the padding words of the last block of individual idx to 0.
  auto zero_padding = [&](std::size_t idx, std::size_t n_words,
                          std::size_t ps, std::size_t stride,
                          uint64_t* p_pl) {
    for (std::size_t w = n_words; w < ps; w++) {
      for (int p = 0; p < Stat::N_PLANES; p++) {
        p_pl[idx * stride + pw_word_offset<Stat>(w, p, blk)] = 0;
      }
    }
  };

  // 3. The weight planes of word w (PwIbsWeighted, see PwWeights), into
  // p_wpl; padding words (w >= n_words) have no weight.
  auto weight_word = [&](std::size_t l0, std::size_t w, std::size_t n_words,
                         uint64_t* p_wpl) {
    uint64_t wk[32] = {0};
    if (w < n_words) {
      const uint32_t* wl = p_wts + l0 + w * 64;
      for (int b = 0; b < 64; b++) {
        for (int k = 0; k < n_wbits; k++) {
          wk[k] |= static_cast<uint64_t>((wl[b] >> k) & 1) << b;
        }
      }
    }
    for (int k = 0; k < n_wbits; k++) {
      p_wpl[(w / blk) * blk * n_wbits + blk * k + w % blk] = wk[k];
    }
  };

  // 3b. The words of the chunk in which a genotype of individual idx is
  // missing (PwIbsWeighted, see PwWeights): those whose valid plane does not
  // have all the loci of the word (padding words are left out).
  auto missing_words = [&](std::size_t idx, std::size_t n_loci,
                           std::size_t n_words, std::size_t stride,
                           const uint64_t* p_pl) {
    uint64_t mask = 0;
    for (std::size_t w = 0; w < n_words; w++) {
      const std::size_t n_bits = std::min<std::size_t>(64, n_loci - w * 64);
      const uint64_t all = (n_bits == 64) ? ~0ull : ((1ull << n_bits) - 1);
      if (p_pl[idx * stride + pw_word_offset<Stat>(w, 0, blk)] != all) {
        mask |= 1ull << w;
      }
    }
    return mask;
  };

  // 4. Add the counts of individual i against the individuals j with
  // start <= j < end to cnt_i (the counts of pair (i, i)), with the kernel
  // chosen above; with the layout of the AVX2 kernel, avx2 (unit_avx2() at
  // the start of the unit of work) chooses between the AVX2 kernel and the
  // scalar kernel for that layout (E-cores of hybrid CPUs).
  auto compare = [&](std::size_t i, std::size_t start, std::size_t end,
                     std::size_t n_words, std::size_t ps,
                     const uint64_t* p_pl, uint32_t* cnt_i,
                     const PwWeights& wt, bool avx2) {
#ifdef PW_X86_AVX2
    if (use_avx2) {
      if (avx2) {
        PwAvx2<Stat>::run(i, start, end, ps, p_pl, cnt_i, wt);
      } else {
        pw_row_popcnt_blk4<Stat>(i, start, end, ps, p_pl, cnt_i, wt);
      }
      return;
    }
#else
    // (always false without x86-64)
    (void) avx2;
#endif
#ifdef PW_X86_POPCNT
    if (use_popcnt) {
      pw_row_popcnt<Stat>(i, start, end, n_words, p_pl, cnt_i, wt);
    } else {
      pw_row_generic<Stat>(i, start, end, n_words, p_pl, cnt_i, wt);
    }
#else
    pw_row_generic<Stat>(i, start, end, n_words, p_pl, cnt_i, wt);
#endif
  };

  if (!by_chunks) {
    // By tiles: the chunks of loci, one after the other, each with its own
    // team of threads (rather than one team for all chunks), so that user
    // interrupts can be checked on the main thread between chunks; starting
    // a team (the threads are kept by the OpenMP runtime) costs
    // microseconds, against milliseconds for the work of a chunk
    for (std::size_t l0 = 0; l0 < m; l0 += chunk_loci) {
      const std::size_t n_loci = std::min(chunk_loci, m - l0);
      const std::size_t n_words = (n_loci + 63) / 64;
      // words per plane (a multiple of blk) and per individual
      const std::size_t ps = (n_words + blk - 1) / blk * blk;
      const std::size_t stride = ps * Stat::N_PLANES;
      // whether a genotype of the chunk is missing (only tracked for
      // PwIbsWeighted, as an int for the reduction below)
      int any_missing = 0;

      #pragma omp parallel num_threads(ncores)
      {
        // pack the genotypes of this chunk into bit planes, by words of 64
        // loci and blocks of 64 individuals (in the order of the FBM); each
        // word and block is a unit of work, and the blocks of a word follow
        // one another, so that the 64 columns of a word are read from start
        // to end (rather than jumping to other columns after 64
        // individuals). Each thread takes an equal share of consecutive
        // units (a static schedule), except when the team mixes P- and
        // E-cores (mixed_cores): the E-cores pack more slowly, and every
        // thread waited for them at the barrier below, so the units are
        // then taken 4 at a time as threads become free (a dynamic
        // schedule). On P-cores alone the dynamic schedule was slower
        // (grouped KING on HGDP650 with 8 threads: 0.053 s against 0.049
        // s; with 8 P- and 4 E-cores, 0.047 s against 0.057 s)
        std::size_t n_blocks = (n + 63) / 64;
        if (mixed_cores) {
          #pragma omp for schedule(dynamic, 4) reduction(|:any_missing)
          for (std::size_t unit = 0; unit < n_blocks * n_words; unit++) {
            any_missing |= pack_unit(l0, n_loci, stride, unit / n_blocks,
                                     (unit % n_blocks) * 64, p_planes);
          }
        } else {
          #pragma omp for schedule(static) reduction(|:any_missing)
          for (std::size_t unit = 0; unit < n_blocks * n_words; unit++) {
            any_missing |= pack_unit(l0, n_loci, stride, unit / n_blocks,
                                     (unit % n_blocks) * 64, p_planes);
          }
        }
        // (implicit barrier) the padding words of the last block are 0
        if (ps > n_words) {
          #pragma omp for schedule(static)
          for (std::size_t idx = 0; idx < n; idx++) {
            zero_padding(idx, n_words, ps, stride, p_planes);
          }
        }
        // the weight planes of the chunk (PwIbsWeighted), only if a
        // genotype of the chunk is missing (any_missing is final after the
        // barrier of the packing loop)
        // (with dynamic schedules if the team mixes P- and E-cores, as for
        // the packing, in grabs of 4 words and 64 individuals)
        if (Stat::WEIGHTED && any_missing && mixed_cores) {
          #pragma omp for schedule(dynamic, 4) nowait
          for (std::size_t w = 0; w < ps; w++) {
            weight_word(l0, w, n_words, p_wplanes);
          }
          #pragma omp for schedule(dynamic, 64)
          for (std::size_t idx = 0; idx < n; idx++) {
            p_word_missing[idx] =
              missing_words(idx, n_loci, n_words, stride, p_planes);
          }
        } else if (Stat::WEIGHTED && any_missing) {
          #pragma omp for schedule(static) nowait
          for (std::size_t w = 0; w < ps; w++) {
            weight_word(l0, w, n_words, p_wplanes);
          }
          #pragma omp for schedule(static)
          for (std::size_t idx = 0; idx < n; idx++) {
            p_word_missing[idx] =
              missing_words(idx, n_loci, n_words, stride, p_planes);
          }
        }
        // (implicit barrier: all planes are ready)
        const bool with_weights = Stat::WEIGHTED && any_missing;
        const PwWeights wt = {with_weights ? p_wplanes : nullptr, n_wbits,
                              with_weights ? p_word_missing : nullptr};

        // visit all pairs (j >= i), tile by tile; tiles on the diagonal
        // have half the pairs, so use a dynamic schedule
        #pragma omp for schedule(dynamic, 1)
        for (std::size_t u = 0; u < n_units; u++) {
          std::size_t i0 = unit_ti[u] * tile;
          std::size_t i1 = std::min(n, i0 + tile);
          std::size_t j0 = unit_tj[u] * tile;
          std::size_t j1 = std::min(n, j0 + tile);
          // the kernel of this tile (by the type of the core it starts on)
          const bool avx2 = unit_avx2();
          for (std::size_t i = i0; i < i1; i++) {
            std::size_t start = std::max(i, j0);
            std::size_t end = std::min(pair_end[i], j1);
            if (start < end) {
              compare(i, start, end, n_words, ps, p_planes,
                      p_counts + tri_start[i] * Stat::N_COUNTS, wt, avx2);
            }
          }
        }
      }
      // (end of the team: the planes can be overwritten by the next chunk)
      Rcpp::checkUserInterrupt();
    }
  } else {
    // By chunks: teams of n_bufs threads take 16 chunks each (dynamically),
    // and user interrupts are checked between teams
    const std::size_t chunks_per_team = 16 * n_bufs;
    uint32_t* p_thread_counts = thread_counts.data();
    for (std::size_t c0 = 0; c0 < n_chunks; c0 += chunks_per_team) {
      const std::size_t c1 = std::min(n_chunks, c0 + chunks_per_team);
      #pragma omp parallel num_threads(n_bufs)
      {
        // the planes and counts of this thread
        std::size_t t = 0;
#ifdef _OPENMP
        t = omp_get_thread_num();
#endif
        uint64_t* p_pl = p_planes + t * pl_stride;
        uint64_t* p_wpl = Stat::WEIGHTED ? p_wplanes + t * wpl_stride :
          nullptr;
        uint64_t* p_wmiss = Stat::WEIGHTED ? p_word_missing + t * n : nullptr;
        uint32_t* p_cnt = p_thread_counts + t * cnt_stride;
        #pragma omp for schedule(dynamic, 1)
        for (std::size_t c = c0; c < c1; c++) {
          const std::size_t l0 = c * chunk_loci;
          const std::size_t n_loci = std::min(chunk_loci, m - l0);
          const std::size_t n_words = (n_loci + 63) / 64;
          const std::size_t ps = (n_words + blk - 1) / blk * blk;
          const std::size_t stride = ps * Stat::N_PLANES;
          // pack the chunk, word by word (and block by block within a
          // word, as above)
          bool any_missing = false;
          for (std::size_t w = 0; w < n_words; w++) {
            for (std::size_t i0 = 0; i0 < n; i0 += 64) {
              any_missing |= pack_unit(l0, n_loci, stride, w, i0, p_pl);
            }
          }
          if (ps > n_words) {
            for (std::size_t idx = 0; idx < n; idx++) {
              zero_padding(idx, n_words, ps, stride, p_pl);
            }
          }
          if (Stat::WEIGHTED && any_missing) {
            for (std::size_t w = 0; w < ps; w++) {
              weight_word(l0, w, n_words, p_wpl);
            }
            for (std::size_t idx = 0; idx < n; idx++) {
              p_wmiss[idx] = missing_words(idx, n_loci, n_words, stride, p_pl);
            }
          }
          const bool with_weights = Stat::WEIGHTED && any_missing;
          const PwWeights wt = {with_weights ? p_wpl : nullptr, n_wbits,
                                with_weights ? p_wmiss : nullptr};
          // all the pairs (the planes of all individuals fit in cache),
          // with the kernel of the type of the core that runs this thread
          // now
          const bool avx2 = unit_avx2();
          for (std::size_t i = 0; i < n; i++) {
            compare(i, i, pair_end[i], n_words, ps, p_pl,
                    p_cnt + tri_start[i] * Stat::N_COUNTS, wt, avx2);
          }
        }
      }
      Rcpp::checkUserInterrupt();
    }
    // the sums of the counts of the threads (exact integers, so their order
    // does not matter)
    const std::size_t n_counts = counts.size();
    #pragma omp parallel for num_threads(n_bufs) schedule(static)
    for (std::size_t k = 0; k < n_counts; k++) {
      uint32_t sum = 0;
      for (std::size_t t = 0; t < n_bufs; t++) {
        sum += p_thread_counts[t * cnt_stride + k];
      }
      p_counts[k] = sum;
    }
  }

  return counts;
}

/**
 * @brief Visit the pairs of the packed lower triangle returned by
 *   pw_bitpacked_counts(), to fill symmetric n x n outputs.
 *
 * @details For each pair (i, j) with i <= j, calls f(c, ij, ji), with c the
 *   Stat::N_COUNTS counts of the pair, and ij = j + i * n and ji = i + j * n
 *   the positions of elements (j, i) and (i, j) of a column-major n x n
 *   matrix (the same element when i == j). The callers write the value of
 *   the pair at both positions (or, for accumulators, add it at ij and, if
 *   ij != ji, at ji). f is inlined (a lambda passed by value).
 *
 * @param counts,tri_start the counts and the start of each column of the
 *   packed lower triangle (see pw_bitpacked_counts(), without row_end)
 * @param n the number of individuals
 * @param f the function called for each pair
 */
template <class Stat, class F>
inline void pw_scatter(const std::vector<uint32_t>& counts,
                       const std::vector<std::size_t>& tri_start,
                       std::size_t n, F f) {
  for (std::size_t i = 0; i < n; i++) {
    const uint32_t* c_i = counts.data() + tri_start[i] * Stat::N_COUNTS;
    for (std::size_t j = i; j < n; j++) {
      f(c_i + (j - i) * Stat::N_COUNTS, j + i * n, i + j * n);
    }
  }
}

/**
 * @brief The row_end argument of pw_bitpacked_counts() for pairs within
 *   groups, from the groupEnd argument given from R.
 *
 * @details groupEnd gives, for each individual (in rowInd, ordered by group),
 *   the 1-based inclusive position of the last individual of its group,
 *   which is the 0-based exclusive end that pw_bitpacked_counts() takes (and
 *   checks: each end must be after the individual, and at most n; NA and
 *   negative values become huge and fail that check).
 *
 * @param groupEnd the 1-based inclusive ends of the groups
 * @param n the number of individuals
 * @return the 0-based exclusive ends
 */
inline std::vector<std::size_t> pw_row_end(const IntegerVector& groupEnd,
                                           std::size_t n) {
  if (static_cast<std::size_t>(groupEnd.size()) != n) {
    Rcpp::stop("groupEnd should have one value per individual.");
  }
  std::vector<std::size_t> row_end(n);
  for (std::size_t i = 0; i < n; i++) {
    row_end[i] = groupEnd[i];
  }
  return row_end;
}

// get a pointer to the data of a double FBM (as used for the accumulators)
inline double* pw_fbm_double_ptr(Environment BM, std::size_t n) {
  XPtr<FBM_RW> xpBM = BM["address_rw"];
  if (xpBM->matrix_type() != 8) {
    Rcpp::stop("Accumulators should be 'double' FBMs.");
  }
  if (xpBM->nrow() != n || xpBM->ncol() != n) {
    Rcpp::stop("Accumulators should be n x n FBMs.");
  }
  return static_cast<double*>(xpBM->matrix());
}

/******************************************************************************/

#endif // PAIRWISE_BITPACKED_H
