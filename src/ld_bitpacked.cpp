/******************************************************************************/

// Linkage disequilibrium (r^2) between pairs of loci with missing genotypes,
// for loci_ld_clump() (bigsnpr's clumping) and loci_ld_prune() (PLINK 1.9's
// --indep-pairwise).
//
// r^2 is the squared correlation of the allele counts (0, 1, 2) of two loci
// over the individuals genotyped at both, as in PLINK 1.9 (--r2,
// --indep-pairwise); with complete genotypes, it is the r^2 of bigsnpr's
// snp_clumping(). Each locus is packed into three bit planes over the
// individuals (64 per word): genotyped, genotype >= 1, and genotype == 2, so
// that the genotype is the sum of the last two planes and its square is the
// first of them plus 3 times the second. For a pair of loci a and b, the
// number of individuals genotyped at both, the sums of the genotypes and of
// their squares over those individuals, and the sum of the products, are
// then popcounts of the bitwise ANDs of their planes (as PLINK does).
//
// The bytes of the FBM are decoded through its code256, so that imputed
// genotypes are used if the gen_tibble is set to use them, and are missing
// otherwise; decoded values other than 0, 1 and 2 are missing.

#include <bigstatsr/BMAcc.h>
#include "fbm_geno_codes.h"
#include "popcount.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <thread>
#include <vector>
// (omp_get_thread_num(), in ld_prune_cpp())
#ifdef _OPENMP
#include <omp.h>
#endif

/******************************************************************************/

/**
 * @brief The number of bits set in a word, as a 64-bit count (the sums of
 *   r^2 are 64-bit).
 *
 * @details The loops that compute r^2 are compiled twice, and the version
 *   with POPCNT is used on x86 CPUs that have it (see popcount.h, shared
 *   with pairwise_bitpacked.h).
 */
PW_ALWAYS_INLINE int64_t ld_pop(uint64_t x) {
  return static_cast<int64_t>(pw_popcount(x));
}

/******************************************************************************/

// The loci packed as bit planes: for the locus in slot s,
// planes[s * 3 * nw + p * nw + w] is word w of plane p (0: genotyped, 1:
// genotype >= 1, 2: genotype == 2); and, over its genotyped individuals, their
// number, the sum of the genotypes and the sum of their squares. Locus k is
// in slot k when all the loci are packed (Ring = false, LdPlanes), and in
// slot k & mask in a ring buffer that holds the loci of a window of pruning,
// packed as they enter it (Ring = true, LdRing, see ld_prune_cpp()).
template <bool Ring>
struct LdPlanesT {
  std::size_t nw = 0;
  std::size_t mask = 0;
  std::vector<uint64_t> planes;
  std::vector<int64_t> n_valid, sum, ssq;
  // r^2 for pseudohaploid data (see ld_r2_body())
  bool pseudo = false;
  std::size_t slot(std::size_t k) const {
    return Ring ? (k & mask) : k;
  }
  const uint64_t* locus(std::size_t k) const {
    return planes.data() + slot(k) * 3 * nw;
  }
};
typedef LdPlanesT<false> LdPlanes;
typedef LdPlanesT<true> LdRing;

// Where the genotypes of the loci are read from, and how their bytes are
// decoded: the part of packing that uses R's API, done before any parallel
// region (see ld_source())
struct LdSource {
  const unsigned char* p_mat = nullptr;
  std::size_t nrow_fbm = 0;
  // the number of individuals, and the 0-based rows of the individuals and
  // columns of the loci in the FBM
  std::size_t n = 0;
  std::vector<std::size_t> rows, cols;
  // the bits of each raw byte of the FBM in the three planes: bit 0
  // genotyped, bit 1 genotype >= 1, bit 2 genotype == 2 (none for missing
  // genotypes)
  uint8_t planes_of_byte[256];
  // r^2 for pseudohaploid data (see ld_r2_body())
  bool pseudo = false;
};

/**
 * @brief The genotypes to pack, and how to decode them (see LdSource).
 *
 * @details Each genotype is decoded through the code256 of the FBM (see
 *   fbm_geno_classes()), and missing genotypes have no bit set in any plane.
 *
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param pseudo whether r^2 is computed for pseudohaploid data (see
 *   ld_r2_body())
 * @return the source of the genotypes, with checked 0-based rows and columns
 */
static LdSource ld_source(Environment BM, const IntegerVector& rowInd,
                          const IntegerVector& colInd, bool pseudo) {
  XPtr<FBM> xpBM = BM["address"];
  LdSource src;
  src.pseudo = pseudo;
  src.p_mat = static_cast<const unsigned char*>(xpBM->matrix());
  src.nrow_fbm = xpBM->nrow();
  src.n = rowInd.size();
  // checked 0-based rows and columns
  src.rows = fbm_offsets(rowInd, src.nrow_fbm);
  src.cols = fbm_offsets(colInd, xpBM->ncol());
  // the genotype (0, 1, 2, or missing) of each raw byte of the FBM, and its
  // bits in the three planes
  uint8_t geno_of_byte[256];
  fbm_geno_classes(BM, geno_of_byte);
  for (int b = 0; b < 256; b++) {
    const uint8_t g = geno_of_byte[b];
    src.planes_of_byte[b] = (g == FBM_GENO_MISSING) ? 0 :
      static_cast<uint8_t>(1 | ((g >= 1) << 1) | ((g == 2) << 2));
  }
  return src;
}

/**
 * @brief Pack one locus as bit planes over the individuals (see LdPlanesT).
 *
 * @details Uses no R API, so that it can run in any thread.
 *
 * @param src the source of the genotypes (see ld_source())
 * @param l the (0-based) index of the locus in src.cols
 * @param nw the number of words of a plane
 * @param valid the 3 * nw words of the planes of the locus (written)
 * @param n_valid_out,sum_out,ssq_out the number of genotyped individuals,
 *   and the sum of their genotypes and of their squares (written)
 */
PW_ALWAYS_INLINE void ld_pack_locus(const LdSource& src, std::size_t l,
                                    std::size_t nw, uint64_t* valid,
                                    int64_t& n_valid_out, int64_t& sum_out,
                                    int64_t& ssq_out) {
  const std::size_t n = src.n;
  const std::size_t* rows = src.rows.data();
  const uint8_t* planes_of_byte = src.planes_of_byte;
  // the bytes of this locus are contiguous in the column-major FBM
  const unsigned char* p_col = src.p_mat + src.cols[l] * src.nrow_fbm;
  uint64_t* ge1 = valid + nw;
  uint64_t* eq2 = valid + 2 * nw;
  // (experiment: without a branch on each genotype, which is
  // unpredictable; the words of the three planes are built in registers
  // from the table of plane bits, and written once)
  int64_t n_valid = 0, n_ge1 = 0, n_eq2 = 0;
  for (std::size_t w = 0; w < nw; w++) {
    const std::size_t i0 = w * 64;
    const std::size_t i1 = std::min(n, i0 + 64);
    uint64_t v = 0, a = 0, e = 0;
    for (std::size_t i = i0; i < i1; i++) {
      const uint64_t pb = planes_of_byte[p_col[rows[i]]];
      const unsigned shift = static_cast<unsigned>(i - i0);
      v |= (pb & 1) << shift;
      a |= ((pb >> 1) & 1) << shift;
      e |= (pb >> 2) << shift;
      n_valid += pb & 1;
      n_ge1 += (pb >> 1) & 1;
      n_eq2 += pb >> 2;
    }
    valid[w] = v;
    ge1[w] = a;
    eq2[w] = e;
  }
  // over the genotyped individuals: g = (g >= 1) + (g == 2), and
  // g^2 = (g >= 1) + 3 (g == 2)
  n_valid_out = n_valid;
  sum_out = n_ge1 + n_eq2;
  ssq_out = n_ge1 + 3 * n_eq2;
}

/**
 * @brief Pack a range of loci as bit planes over the individuals (see
 *   LdPlanesT).
 *
 * @details In parallel over loci (see ld_pack_locus()).
 *
 * @param src the source of the genotypes (see ld_source())
 * @param l0,m the (0-based) first locus in src.cols, and the number of loci
 * @param ncores the number of OpenMP threads
 * @return the packed loci (locus l0 + k in slot k), with their counts of
 *   genotyped individuals, sums and sums of squares of genotypes
 */
static LdPlanes ld_pack(const LdSource& src, std::size_t l0, std::size_t m,
                        int ncores) {
  LdPlanes lp;
  lp.pseudo = src.pseudo;
  lp.nw = (src.n + 63) / 64;
  lp.planes.assign(m * 3 * lp.nw, 0);
  lp.n_valid.assign(m, 0);
  lp.sum.assign(m, 0);
  lp.ssq.assign(m, 0);
  const std::size_t nw = lp.nw;
  #pragma omp parallel for num_threads(ncores) schedule(dynamic, 256)
  for (std::size_t l = 0; l < m; l++) {
    ld_pack_locus(src, l0 + l, nw, lp.planes.data() + l * 3 * nw,
                  lp.n_valid[l], lp.sum[l], lp.ssq[l]);
  }
  return lp;
}

// all the loci of colInd (see ld_source())
static LdPlanes ld_pack(Environment BM, const IntegerVector& rowInd,
                        const IntegerVector& colInd, int ncores,
                        bool pseudo) {
  const LdSource src = ld_source(BM, rowInd, colInd, pseudo);
  return ld_pack(src, 0, src.cols.size(), ncores);
}

// The positions of the loci (bp), from an integer or a double vector of R
// (read without a copy)
struct LdPos {
  const int* pi = nullptr;
  const double* pd = nullptr;
  double operator[](std::size_t l) const {
    return pi ? static_cast<double>(pi[l]) : pd[l];
  }
  // the positions from locus l0 on
  LdPos from(std::size_t l0) const {
    LdPos p;
    p.pi = pi ? pi + l0 : nullptr;
    p.pd = pd ? pd + l0 : nullptr;
    return p;
  }
};

/******************************************************************************/

// The r^2 of a pair of loci, with the number of individuals genotyped at
// both. r^2 is NaN when it is undefined (no variance at either locus over
// those individuals).
struct LdR2 {
  double r2;
  int64_t n_shared;
};

// The counts over the individuals genotyped at both loci (a and b point at
// their planes); when neither locus has missing genotypes, only the sum of
// the products needs popcounts.
//
// With pseudo, r^2 for pseudohaploid data (dev_notes/ld_pseudohaploid.md):
// a pseudohaploid genotype is a single allele, drawn from one of the two
// chromosomes at each locus independently, coded 0 or 2. Over two loci,
// the covariance of these genotypes estimates 2 D, as that of diploid
// genotypes does (with D the linkage disequilibrium), but their variance is
// 4 p (1 - p) rather than 2 p (1 - p), so that PLINK's r^2 (the squared
// correlation) is divided by about 4. Here the variances are those expected
// from the allele frequencies, 2 p (1 - p), with p the frequency over the
// individuals genotyped at both loci: r^2 = cov^2 / (2 p_a (1 - p_a) 2 p_b
// (1 - p_b)), capped at 1, which estimates the r^2 of diploid genotypes for
// pseudohaploid, diploid and mixed individuals alike.
PW_ALWAYS_INLINE LdR2 ld_r2_body(const uint64_t* a, const uint64_t* b,
                                 std::size_t nw, bool complete,
                                 int64_t n_a, int64_t s_a, int64_t q_a,
                                 int64_t s_b, int64_t q_b, bool pseudo) {
  const uint64_t* a1 = a + nw;
  const uint64_t* a2 = a + 2 * nw;
  const uint64_t* b1 = b + nw;
  const uint64_t* b2 = b + 2 * nw;
  int64_t nj, sx, sy, sxx, syy, sxy = 0;
  if (complete) {
    for (std::size_t w = 0; w < nw; w++) {
      sxy += ld_pop(a1[w] & b1[w]) + ld_pop(a1[w] & b2[w]) +
        ld_pop(a2[w] & b1[w]) + ld_pop(a2[w] & b2[w]);
    }
    nj = n_a;
    sx = s_a;
    sxx = q_a;
    sy = s_b;
    syy = q_b;
  } else {
    nj = 0;
    int64_t sx1 = 0, sx2 = 0, sy1 = 0, sy2 = 0;
    for (std::size_t w = 0; w < nw; w++) {
      const uint64_t va = a[w], vb = b[w];
      nj += ld_pop(va & vb);
      // (the genotype planes are 0 where a genotype is missing)
      sx1 += ld_pop(a1[w] & vb);
      sx2 += ld_pop(a2[w] & vb);
      sy1 += ld_pop(b1[w] & va);
      sy2 += ld_pop(b2[w] & va);
      sxy += ld_pop(a1[w] & b1[w]) + ld_pop(a1[w] & b2[w]) +
        ld_pop(a2[w] & b1[w]) + ld_pop(a2[w] & b2[w]);
    }
    // x = (x >= 1) + (x == 2), x^2 = (x >= 1) + 3 (x == 2)
    sx = sx1 + sx2;
    sxx = sx1 + 3 * sx2;
    sy = sy1 + sy2;
    syy = sy1 + 3 * sy2;
  }
  // (exact integer covariance and variances, times nj^2)
  const double cov = static_cast<double>(nj * sxy - sx * sy);
  LdR2 res;
  res.n_shared = nj;
  if (pseudo) {
    // the expected variances 2 p (1 - p), times nj^2: p = s / (2 nj), so
    // nj^2 2 p (1 - p) = s (2 nj - s) / 2 (0, hence an undefined r^2, when
    // the locus has no variance)
    const double var_x = 0.5 * static_cast<double>(sx * (2 * nj - sx));
    const double var_y = 0.5 * static_cast<double>(sy * (2 * nj - sy));
    res.r2 = cov * cov / (var_x * var_y);
    if (res.r2 > 1) res.r2 = 1;
    return res;
  }
  const double var_x = static_cast<double>(nj * sxx - sx * sx);
  const double var_y = static_cast<double>(nj * syy - sy * sy);
  res.r2 = cov * cov / (var_x * var_y);
  return res;
}

/**
 * @brief r^2 of loci ka and kb of the packed loci, with the number of
 *   individuals genotyped at both.
 *
 * @details When neither locus has missing genotypes (n_valid == n), only the
 *   sum of the products needs popcounts (see ld_r2_body()). This is inlined
 *   into the loops of clumping and pruning, which are compiled twice (with
 *   and without the POPCNT instruction, see ld_clump_decide_popcnt() and
 *   ld_prune_popcnt()), so that each pair costs no function call.
 *
 * @param lp the packed loci (see ld_pack(), or a ring buffer of them, see
 *   ld_prune_cpp())
 * @param ka,kb the (0-based) indices of the two loci in lp
 * @param n the number of individuals
 * @return the r^2 (NaN if undefined) and the number of individuals
 *   genotyped at both loci
 */
template <bool Ring>
PW_ALWAYS_INLINE LdR2 ld_r2(const LdPlanesT<Ring>& lp, std::size_t ka,
                            std::size_t kb, int64_t n) {
  const std::size_t sa = lp.slot(ka), sb = lp.slot(kb);
  const bool complete = lp.n_valid[sa] == n && lp.n_valid[sb] == n;
  return ld_r2_body(lp.locus(ka), lp.locus(kb), lp.nw, complete,
                    lp.n_valid[sa], lp.sum[sa], lp.ssq[sa], lp.sum[sb],
                    lp.ssq[sb], lp.pseudo);
}

/**
 * @brief Whether a pair of loci counts as linked.
 *
 * @details r^2 above thr; or, when fewer than min_shared individuals are
 *   genotyped at both loci (so that r^2 is not estimated), as chosen by
 *   remove_insufficient. An undefined r^2 (no variance over the individuals
 *   genotyped at both loci) is never above thr, as in PLINK and bigsnpr.
 */
PW_ALWAYS_INLINE bool ld_linked(const LdR2& r, double thr, int64_t min_shared,
                                bool remove_insufficient) {
  if (r.n_shared < min_shared) return remove_insufficient;
  return r.r2 > thr;
}

/******************************************************************************/

/**
 * @brief r^2 of given pairs of loci (for tests, and checks against PLINK's
 *   --r2).
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param pairs a 2 x n_pairs matrix of 1-based indices into colInd
 * @param pseudohaploid r^2 for pseudohaploid data (see ld_r2_body())
 * @return a list with the r^2 of each pair and the number of individuals
 *   genotyped at both loci
 */
// [[Rcpp::export]]
List ld_r2_pairs_cpp(Environment BM,
                     const IntegerVector& rowInd,
                     const IntegerVector& colInd,
                     const IntegerMatrix& pairs,
                     bool pseudohaploid = false) {
  LdPlanes lp = ld_pack(BM, rowInd, colInd, 1, pseudohaploid);
  const int64_t n = rowInd.size();
  const int m = colInd.size();
  const int n_pairs = pairs.ncol();
  NumericVector r2(n_pairs);
  IntegerVector n_shared(n_pairs);
  for (int p = 0; p < n_pairs; p++) {
    const int a = pairs(0, p), b = pairs(1, p);
    if (a < 1 || a > m || b < 1 || b > m) {
      Rcpp::stop("pairs out of bounds.");
    }
    // (the generic code: the counts, hence r^2, are the same with POPCNT)
    LdR2 r = ld_r2(lp, a - 1, b - 1, n);
    r2[p] = r.r2;
    n_shared[p] = static_cast<int>(r.n_shared);
  }
  return List::create(_["r2"] = r2, _["n_shared"] = n_shared);
}

/******************************************************************************/

/**
 * @brief The decision of clumping on one locus: whether it is kept.
 *
 * @details Locus j0 is compared with the loci of ind_to_check (the more
 *   important loci within its window that were not removed when they were
 *   listed, see ld_clump_locus()); it is removed as soon as one of them is
 *   kept and linked to it (see ld_linked()). Loci that are not decided yet
 *   (another thread is working on them) are waited for, and loci found to
 *   be removed are skipped, so that the result is that of the sequential
 *   algorithm (as bigsnpr's clumping_chr()). Visited entries of ind_to_check
 *   are set to -1.
 *
 * @param j0 the (0-based) locus to decide
 * @param ind_to_check,nb_check the loci to compare it with, and their number
 * @param lp,n the packed loci and the number of individuals (see ld_r2())
 * @param thr,min_shared,remove_insufficient see ld_linked()
 * @param p_keep the decisions (-1: not decided yet, 0: removed, 1: kept),
 *   read atomically
 * @return true if j0 is kept
 */
PW_ALWAYS_INLINE bool ld_clump_decide_body(int j0, int* ind_to_check,
                                           int nb_check, const LdPlanes& lp,
                                           int64_t n, double thr,
                                           int min_shared,
                                           bool remove_insufficient,
                                           int* p_keep) {
  bool keep_j0 = true;
  bool all_checked = false;
  while (!all_checked) {
    all_checked = true;
    for (int k2 = 0; k2 < nb_check; k2++) {
      const int jk = ind_to_check[k2];
      if (jk == -1) continue;
      int kj;
      #pragma omp atomic read
      kj = p_keep[jk];
      if (kj == -1) {
        // waiting for the thread deciding on locus jk
        all_checked = false;
      } else if (kj == 0) {
        // removed: no need to check it after all
        ind_to_check[k2] = -1;
      } else {
        LdR2 r = ld_r2(lp, jk, j0, n);
        if (ld_linked(r, thr, min_shared, remove_insufficient)) {
          keep_j0 = false;
          all_checked = true;
          break;
        }
        ind_to_check[k2] = -1;
      }
    }
  }
  return keep_j0;
}

// the decision on one locus, without and with POPCNT (the same code, see
// ld_clump_decide_body()), chosen once per call of ld_clump_cpp()
typedef bool (*LdClumpDecide)(int, int*, int, const LdPlanes&, int64_t,
                              double, int, bool, int*);

static bool ld_clump_decide_generic(int j0, int* ind_to_check, int nb_check,
                                    const LdPlanes& lp, int64_t n, double thr,
                                    int min_shared, bool remove_insufficient,
                                    int* p_keep) {
  return ld_clump_decide_body(j0, ind_to_check, nb_check, lp, n, thr,
                              min_shared, remove_insufficient, p_keep);
}

#ifdef PW_X86_POPCNT
__attribute__((target("popcnt")))
static bool ld_clump_decide_popcnt(int j0, int* ind_to_check, int nb_check,
                                   const LdPlanes& lp, int64_t n, double thr,
                                   int min_shared, bool remove_insufficient,
                                   int* p_keep) {
  return ld_clump_decide_body(j0, ind_to_check, nb_check, lp, n, thr,
                              min_shared, remove_insufficient, p_keep);
}
#endif

/**
 * @brief Whether the user interrupted R.
 *
 * @details R's check of interrupts, run as Rcpp::checkUserInterrupt() does
 *   (so that it can not jump out of the calling code), but without throwing
 *   an exception, which can not leave an OpenMP region. Only on R's thread
 *   (the master thread of a parallel region started from it).
 */
static void ld_interrupt_fn(void*) {
  R_CheckUserInterrupt();
}
static bool ld_interrupt_pending() {
  return R_ToplevelExec(ld_interrupt_fn, nullptr) == FALSE;
}

/**
 * @brief Called by every thread of a parallel region when it is done with
 *   its share of a loop scheduled with nowait: R's thread then keeps
 *   checking for a user interrupt, every 20 ms, until the other threads are
 *   done, and raises stop_flag on one (so that a thread still working on a
 *   long chromosome stops).
 *
 * @param on_r_thread whether this is R's thread
 * @param n_done the number of threads done (shared, counted here)
 * @param stop_flag raised on an interrupt
 */
static void ld_done_polling(bool on_r_thread, int* n_done, int* stop_flag) {
  #pragma omp atomic
  (*n_done)++;
  if (!on_r_thread) return;
#ifdef _OPENMP
  const int team = omp_get_num_threads();
#else
  const int team = 1;
#endif
  for (;;) {
    int d;
    #pragma omp atomic read
    d = *n_done;
    if (d >= team) break;
    if (ld_interrupt_pending()) {
      #pragma omp atomic write
      *stop_flag = 1;
    }
    std::this_thread::sleep_for(std::chrono::milliseconds(20));
  }
}

/**
 * @brief Adds locus j to the loci to compare with j0 if it is more
 *   important (its rank r_j below r0) and not removed.
 *
 * @details Without a branch: j is always written at ind_to_check[nb], and
 *   the count grows only if it qualifies. Whether a locus of the window is
 *   more important is random, so a branch on it would be mispredicted about
 *   half the time (this scan takes most of the time of clumping when there
 *   are few individuals, e.g. 50 SGDP genomes).
 *
 * @return the new number of loci to compare with
 */
PW_ALWAYS_INLINE int ld_clump_candidate(int j, int r0, const int* p_rank,
                                        const int* p_keep, int* ind_to_check,
                                        int nb) {
  int kj;
  #pragma omp atomic read
  kj = p_keep[j];
  ind_to_check[nb] = j;
  return nb + static_cast<int>((p_rank[j] < r0) & (kj != 0));
}

/**
 * @brief The decision of clumping on one locus of a chromosome (see
 *   ld_clump_cpp()).
 *
 * @details The more important loci within the window of j0 that are not
 *   removed (as bigsnpr's which_to_check()) are listed, nearest first and,
 *   at each distance, the following locus before the preceding one; then j0
 *   is compared with them (see ld_clump_decide_body()), and the decision is
 *   written to p_keep[j0]. All indices are within the chromosome. The
 *   extent of the window on each side is found first, so that the loop that
 *   lists the loci has no test of positions, and no branch on each locus
 *   (see ld_clump_candidate()).
 *
 * @param j0 the (0-based) locus to decide
 * @param m the number of loci of the chromosome
 * @param lp,n the packed loci of the chromosome and the number of
 *   individuals
 * @param p_rank the rank of importance of each locus (smaller is more
 *   important)
 * @param pos,size the positions of the loci (as doubles: the window scan
 *   reads many of them for each locus), and the half width of the window
 * @param thr,min_shared,remove_insufficient see ld_linked()
 * @param p_keep the decisions (-1: not decided yet, 0: removed, 1: kept)
 * @param ind_to_check a buffer for the loci to compare j0 with (at least
 *   m - 1 values)
 * @param decide the decision on a locus, compiled for this CPU
 */
PW_ALWAYS_INLINE void ld_clump_locus(int j0, int m, const LdPlanes& lp,
                                     int64_t n, const int* p_rank,
                                     const double* pos, double size,
                                     double thr, int min_shared,
                                     bool remove_insufficient, int* p_keep,
                                     int* ind_to_check,
                                     LdClumpDecide decide) {
  // the number of loci within the window after and before j0 (the loci of
  // the window are those up to the first one out of it on each side)
  const double pos_min = pos[j0] - size;
  const double pos_max = pos[j0] + size;
  int n_after = 0;
  while ((j0 + n_after + 1 < m) && (pos[j0 + n_after + 1] <= pos_max)) {
    n_after++;
  }
  int n_before = 0;
  while ((j0 - n_before - 1 >= 0) && (pos[j0 - n_before - 1] >= pos_min)) {
    n_before++;
  }
  // the more important loci within the window that are not removed (as
  // bigsnpr's which_to_check()), in its order: at each distance d, j0 + d
  // then j0 - d
  const int r0 = p_rank[j0];
  const int n_both = std::min(n_after, n_before);
  int nb = 0;
  for (int d = 1; d <= n_both; d++) {
    nb = ld_clump_candidate(j0 + d, r0, p_rank, p_keep, ind_to_check, nb);
    nb = ld_clump_candidate(j0 - d, r0, p_rank, p_keep, ind_to_check, nb);
  }
  for (int d = n_both + 1; d <= n_after; d++) {
    nb = ld_clump_candidate(j0 + d, r0, p_rank, p_keep, ind_to_check, nb);
  }
  for (int d = n_both + 1; d <= n_before; d++) {
    nb = ld_clump_candidate(j0 - d, r0, p_rank, p_keep, ind_to_check, nb);
  }
  // compare j0 with them
  const bool keep_j0 = decide(j0, ind_to_check, nb, lp, n, thr, min_shared,
                              remove_insufficient, p_keep);
  #pragma omp atomic write
  p_keep[j0] = keep_j0;
}

/**
 * @brief Clumping of each chromosome, as bigsnpr's clumping_chr()
 *   (src/clumping.cpp, GPL-3, Florian Prive), with r^2 over the individuals
 *   genotyped at both loci.
 *
 * @details Within each chromosome, the loci are visited in order of
 *   importance (ordInd); a locus is kept unless it is linked (see
 *   ld_linked()) to a more important locus that is kept, within `size` of
 *   its position (pos; the loci of each chromosome in increasing position).
 *   Privé F, Aschard H, Ziyatdinov A, Blum MGB (2018) Efficient analysis of
 *   large-scale genome-wide data with two R packages: bigstatsr and bigsnpr.
 *   Bioinformatics 34:2781-2787.
 *
 *   Large chromosomes are clumped one after the other, each with its loci
 *   packed and visited in parallel: a thread waits for the decision on a
 *   more important locus before using it, so that the result is that of the
 *   sequential algorithm (see ld_clump_decide_body()). Many small
 *   chromosomes (e.g. the contigs of RAD data) are clumped in parallel, each
 *   on one thread, with its loci packed by that thread; a chromosome is
 *   small if its packed loci take at most 4 MB (so that memory stays
 *   bounded), and they are clumped this way if there are at least 4 per
 *   thread (otherwise, as large ones). The loci kept are the same either
 *   way.
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci, chromosome after
 *   chromosome
 * @param chrom_size the number of loci of each chromosome, consecutive in
 *   colInd from the first locus to the last
 * @param ordInd the (1-based) indices into colInd, chromosome after
 *   chromosome, and within each chromosome by decreasing importance
 * @param pos the positions of the loci (integer or double)
 * @param size the half width of the window, in the unit of pos
 * @param thr,min_shared,remove_insufficient see ld_linked()
 * @param pseudohaploid r^2 for pseudohaploid data (see ld_r2_body())
 * @param ncores the number of OpenMP threads
 * @return 1 for the loci kept, 0 for the others
 */
// [[Rcpp::export]]
IntegerVector ld_clump_cpp(Environment BM,
                           const IntegerVector& rowInd,
                           const IntegerVector& colInd,
                           const IntegerVector& chrom_size,
                           const IntegerVector& ordInd,
                           SEXP pos,
                           double size,
                           double thr,
                           int min_shared,
                           bool remove_insufficient,
                           int ncores,
                           bool pseudohaploid = false) {
  const int m = colInd.size();
  if (TYPEOF(pos) != INTSXP && TYPEOF(pos) != REALSXP) {
    Rcpp::stop("pos should be a numeric vector.");
  }
  if (ordInd.size() != m || Rf_xlength(pos) != m) {
    Rcpp::stop("ordInd and pos should have one value per locus.");
  }
  // the chromosomes: consecutive ranges of loci, which cover them all
  const int n_chrom = chrom_size.size();
  std::vector<int> chrom_start(n_chrom + 1, 0);
  for (int c = 0; c < n_chrom; c++) {
    const int mc = chrom_size[c];
    if (mc == NA_INTEGER || mc < 1 || mc > m - chrom_start[c]) {
      Rcpp::stop("chrom_size should give the number of loci of each "
                 "chromosome.");
    }
    chrom_start[c + 1] = chrom_start[c] + mc;
  }
  if (chrom_start[n_chrom] != m) {
    Rcpp::stop("chrom_size should give the number of loci of each "
               "chromosome.");
  }
  // ordInd must be a permutation of 1..m that keeps each chromosome in its
  // range, and rank its inverse (rank[ordInd[k]] = k, 1-based): a locus
  // listed twice or never, or out of its chromosome, would be read outside
  // the vectors or leave threads waiting forever for a decision (NA fails
  // these tests)
  std::vector<int> rank(m, 0);
  for (int c = 0; c < n_chrom; c++) {
    for (int k = chrom_start[c]; k < chrom_start[c + 1]; k++) {
      const int o = ordInd[k];
      if (o <= chrom_start[c] || o > chrom_start[c + 1] || rank[o - 1] != 0) {
        Rcpp::stop("ordInd should be a permutation of the loci of each "
                   "chromosome.");
      }
      rank[o - 1] = k + 1;
    }
  }
  if (m == 0) return IntegerVector(0);
  if (ncores < 1) ncores = 1;
  const LdSource src = ld_source(BM, rowInd, colInd, pseudohaploid);
  const int64_t n = rowInd.size();
  const std::size_t nw = (src.n + 63) / 64;
  LdPos lpos;
  if (TYPEOF(pos) == INTSXP) {
    lpos.pi = INTEGER(pos);
  } else {
    lpos.pd = REAL(pos);
  }
  // the decision on a locus, compiled for this CPU
  LdClumpDecide decide = ld_clump_decide_generic;
#ifdef PW_X86_POPCNT
  if (pw_cpu_has_popcnt()) decide = ld_clump_decide_popcnt;
#endif
  // -1: not decided yet, 0: removed, 1: kept
  std::vector<int> keep(m, -1);
  const int* p_ord = ordInd.begin();

  // the small chromosomes (packed loci of at most 4 MB, and at most 64 MB
  // over the buffers of all the threads, each sized for the largest small
  // chromosome), clumped in parallel if there are at least 4 per thread, and
  // the others
  const double small_bytes = std::min(4.0, 64.0 / ncores) * 1024 * 1024;
  std::vector<int> small, large;
  for (int c = 0; c < n_chrom; c++) {
    const double bytes = 3.0 * nw * sizeof(uint64_t) * chrom_size[c];
    if (bytes <= small_bytes) {
      small.push_back(c);
    } else {
      large.push_back(c);
    }
  }
  if (small.size() < 4 * static_cast<std::size_t>(ncores)) {
    large.insert(large.end(), small.begin(), small.end());
    small.clear();
  }

  // nothing is allocated in the parallel regions below (an exception can not
  // leave an OpenMP region, and a thread that stopped would leave the others
  // waiting for its decisions): each thread's buffers are allocated here
  std::vector<std::vector<int>> to_check(ncores);

  // large chromosomes, one after the other, each with all the threads
  for (const int c : large) {
    const int l0 = chrom_start[c], mc = chrom_size[c];
    const LdPlanes lp = ld_pack(src, l0, mc, ncores);
    // the positions of this chromosome, as doubles
    std::vector<double> cpos(mc);
    for (int l = 0; l < mc; l++) cpos[l] = lpos[l0 + l];
    const int* c_rank = rank.data() + l0;
    int* c_keep = keep.data() + l0;
    // (a window holds fewer loci than the chromosome)
    for (int th = 0; th < ncores; th++) {
      if (to_check[th].size() < static_cast<std::size_t>(mc)) {
        to_check[th].resize(mc);
      }
    }
    #pragma omp parallel num_threads(ncores)
    {
#ifdef _OPENMP
      int* ind_to_check = to_check[omp_get_thread_num()].data();
#else
      int* ind_to_check = to_check[0].data();
#endif
      #pragma omp for schedule(dynamic, 1)
      for (int k = 0; k < mc; k++) {
        const int j0 = p_ord[l0 + k] - 1 - l0;
        ld_clump_locus(j0, mc, lp, n, c_rank, cpos.data(), size, thr,
                       min_shared, remove_insufficient, c_keep, ind_to_check,
                       decide);
      }
    }
    Rcpp::checkUserInterrupt();
  }

  // small chromosomes, in parallel, each on one thread (its loci are visited
  // in order of importance, so the decisions it needs are already taken);
  // after every 16,384 loci it decides, R's thread checks for a user
  // interrupt
  int stop_flag = 0, n_threads_done = 0;
  if (!small.empty()) {
    // each thread's packed loci, positions (as doubles) and loci to check,
    // for the largest small chromosome
    std::size_t max_small = 0;
    for (const int c : small) {
      max_small = std::max(max_small, static_cast<std::size_t>(chrom_size[c]));
    }
    std::vector<LdPlanes> small_lp(ncores);
    std::vector<std::vector<double>> small_pos(ncores);
    for (int th = 0; th < ncores; th++) {
      small_lp[th].nw = nw;
      small_lp[th].planes.resize(max_small * 3 * nw);
      small_lp[th].n_valid.resize(max_small);
      small_lp[th].sum.resize(max_small);
      small_lp[th].ssq.resize(max_small);
      small_pos[th].resize(max_small);
      if (to_check[th].size() < max_small) to_check[th].resize(max_small);
    }
    #pragma omp parallel num_threads(ncores)
    {
#ifdef _OPENMP
      const int th = omp_get_thread_num();
#else
      const int th = 0;
#endif
      const bool on_r_thread = th == 0;
      LdPlanes& lp = small_lp[th];
      std::vector<double>& cpos = small_pos[th];
      int* ind_to_check = to_check[th].data();
      std::size_t n_decided = 0;
      #pragma omp for schedule(dynamic, 1) nowait
      for (std::size_t s = 0; s < small.size(); s++) {
        int f;
        #pragma omp atomic read
        f = stop_flag;
        if (f) continue;
        const int c = small[s];
        const int l0 = chrom_start[c], mc = chrom_size[c];
        for (int l = 0; l < mc; l++) {
          ld_pack_locus(src, l0 + l, nw, lp.planes.data() + l * 3 * nw,
                        lp.n_valid[l], lp.sum[l], lp.ssq[l]);
          cpos[l] = lpos[l0 + l];
        }
        const int* c_rank = rank.data() + l0;
        int* c_keep = keep.data() + l0;
        for (int k = 0; k < mc; k++) {
          const int j0 = p_ord[l0 + k] - 1 - l0;
          ld_clump_locus(j0, mc, lp, n, c_rank, cpos.data(), size, thr,
                         min_shared, remove_insufficient, c_keep,
                         ind_to_check, decide);
        }
        n_decided += mc;
        if (on_r_thread && n_decided >= 16384) {
          n_decided = 0;
          if (ld_interrupt_pending()) {
            #pragma omp atomic write
            stop_flag = 1;
          }
        }
      }
      ld_done_polling(on_r_thread, &n_threads_done, &stop_flag);
    }
  }
  if (stop_flag) throw Rcpp::internal::InterruptedException();
  // (R's thread may have decided few loci since its last check)
  Rcpp::checkUserInterrupt();
  return IntegerVector(keep.begin(), keep.end());
}

/******************************************************************************/

/**
 * @brief The window loop of PLINK 1.9's --indep-pairwise (pairwise mode) on
 *   the loci of one chromosome: see ld_prune_cpp().
 *
 * @details Sequential; inlined into the functions that prune a chromosome
 *   (ld_prune_full_*() and ld_prune_ring_*()), so that r^2 (ld_r2()) is
 *   inlined in its loops. The loci are either all packed beforehand
 *   (LdPlanes), or packed by enter() into a ring buffer as they enter the
 *   window (LdRing).
 *
 * @param lp the packed loci (locus k of the chromosome in slot lp.slot(k))
 * @param enter called with each locus as it enters the window, and the first
 *   locus of the window, before the locus is used; returns false when the
 *   ring buffer is too small for the window (pruning then stops)
 * @param stop called once per move of the window; returns true to stop (on
 *   a user interrupt)
 * @param n the number of individuals
 * @param m the number of loci of the chromosome
 * @param pos,window_size,window_kb,step,thr,maf,min_shared,
 *   remove_insufficient see ld_prune_cpp() (pos and maf from the first locus
 *   of the chromosome)
 * @param pruned set to 1 for the loci pruned (m values, all 0 on entry)
 * @param live,start_arr the loci of the window, and the first locus that
 *   each still has to be compared with (at least m + 1 values, or one more
 *   than the slots of the ring buffer; all 0 on entry)
 * @return 0 when done, 1 if stopped by stop(), 2 if stopped by enter()
 */
template <class Planes, class Enter, class Stop>
PW_ALWAYS_INLINE int ld_prune_body(const Planes& lp, Enter& enter, Stop& stop,
                                   int64_t n, std::size_t m,
                                   const LdPos& pos, int window_size,
                                   bool window_kb, int step, double thr,
                                   const double* maf, int min_shared,
                                   bool remove_insufficient, char* pruned,
                                   std::vector<std::size_t>& live,
                                   std::vector<std::size_t>& start_arr) {
  // PLINK's SMALL_EPSILON
  const double eps = 0.00000000000005684341886080801486968994140625;
  const double prune_thr = thr * (1 + eps);
  const double kb = 1000.0 * window_size;
  // a locus with no variance over its genotyped individuals is pruned when it
  // is loaded (PLINK's ld_process_load())
  auto load = [&](std::size_t l) {
    const std::size_t s = lp.slot(l);
    // (also for pseudohaploid data: a locus whose observed genotypes are all
    // the same, e.g. all heterozygous, has no covariance with any other)
    if (lp.n_valid[s] * lp.ssq[s] - lp.sum[s] * lp.sum[s] == 0) pruned[l] = 1;
  };

  // the first window (PLINK's ld_prune_start_chrom())
  std::size_t window_start = 0;
  std::size_t window_end = 1;
  std::size_t n_window;
  if (window_kb) {
    n_window = 1;
    std::size_t l = window_end;
    while (l < m && pos[l] <= pos[window_start] + kb) {
      n_window++;
      l++;
    }
  } else {
    n_window = window_size;
  }
  // live: the loci of the window; start_arr[u]: the first locus (index on the
  // chromosome) that live[u] still has to be compared with. Each locus is
  // packed (enter()) as soon as it is in the window, before the next one is
  // added, so that a ring buffer too small for the window is found before
  // live overflows
  live[0] = window_start;
  if (!enter(window_start, window_start)) return 2;
  std::size_t cur = 1;
  for (; cur < n_window; cur++) {
    if (window_end == m) break;
    start_arr[cur - 1] = window_end;
    live[cur] = window_end;
    if (!enter(window_end, window_start)) return 2;
    window_end++;
  }
  start_arr[cur - 1] = window_end;
  if (cur > 1) {
    for (std::size_t u = 0; u < cur; u++) load(live[u]);
  }

  while (window_start < m || cur > 1) {
    if (cur > 1) {
      bool at_least_one_prune;
      do {
        at_least_one_prune = false;
        for (std::size_t u = 0; u < cur - 1; u++) {
          if (pruned[live[u]]) continue;
          std::size_t v = u + 1;
          while (live[v] < start_arr[u]) {
            if (++v == cur) break;
          }
          for (; v < cur; v++) {
            if (pruned[live[v]]) continue;
            LdR2 r = ld_r2(lp, live[u], live[v], n);
            if (ld_linked(r, prune_thr, min_shared, remove_insufficient)) {
              at_least_one_prune = true;
              // prune the locus with the lower MAF (the later one on a tie)
              if (maf[live[u]] < (1 - eps) * maf[live[v]]) {
                pruned[live[u]] = 1;
              } else {
                pruned[live[v]] = 1;
                v++;
                while (v < cur && pruned[live[v]]) v++;
                if (v < cur) start_arr[u] = live[v];
              }
              break;
            }
          }
          if (v == cur) start_arr[u] = window_end;
        }
      } while (at_least_one_prune);
    }
    // move the window by `step` loci
    for (int s = 0; s < step; s++) {
      if (window_start == m) break;
      window_start++;
    }
    if (window_start == m) break;
    if (window_end < window_start) window_end = window_start;
    // keep the loci of the window that are still in it and not pruned (with a
    // bound on v, which PLINK's loop lacks when no locus is left)
    std::size_t v = 0;
    while (v < cur && live[v] < window_start) v++;
    std::size_t u = 0;
    for (; v < cur; v++) {
      if (pruned[live[v]]) continue;
      live[u] = live[v];
      start_arr[u] = start_arr[v];
      u++;
    }
    const std::size_t prev_end = u;
    cur = u;
    // the loci entering the window
    std::size_t n_new;
    if (window_kb) {
      n_new = 0;
      std::size_t l = window_end;
      while (l < m && pos[l] <= pos[window_start] + kb) {
        n_new++;
        l++;
      }
    } else {
      n_new = step;
    }
    for (std::size_t s = 0; s < n_new; s++) {
      if (window_end == m) break;
      live[cur] = window_end;
      if (cur > prev_end) start_arr[cur - 1] = window_end;
      if (!enter(window_end, window_start)) return 2;
      load(window_end);
      cur++;
      window_end++;
    }
    if (cur > prev_end) start_arr[cur - 1] = window_end;
    if (stop()) return 1;
  }
  return 0;
}

/******************************************************************************/

// Pruning of a chromosome whose loci are all packed (lp), on R's thread and
// outside any parallel region: user interrupts are checked at each move of
// the window, as R errors (see ld_prune_body())
PW_ALWAYS_INLINE int ld_prune_full_impl(const LdPlanes& lp, int64_t n,
                                        std::size_t m, const LdPos& pos,
                                        int window_size, bool window_kb,
                                        int step, double thr,
                                        const double* maf, int min_shared,
                                        bool remove_insufficient,
                                        char* pruned) {
  std::vector<std::size_t> live(m + 1, 0), start_arr(m + 1, 0);
  // (all the loci are already packed)
  auto enter = [](std::size_t, std::size_t) { return true; };
  auto stop = []() {
    Rcpp::checkUserInterrupt();
    return false;
  };
  return ld_prune_body(lp, enter, stop, n, m, pos, window_size, window_kb,
                       step, thr, maf, min_shared, remove_insufficient,
                       pruned, live, start_arr);
}

// the same, without and with POPCNT, chosen once per call of ld_prune_cpp()
static int ld_prune_full_generic(const LdPlanes& lp, int64_t n, std::size_t m,
                                 const LdPos& pos, int window_size,
                                 bool window_kb, int step, double thr,
                                 const double* maf, int min_shared,
                                 bool remove_insufficient, char* pruned) {
  return ld_prune_full_impl(lp, n, m, pos, window_size, window_kb, step, thr,
                            maf, min_shared, remove_insufficient, pruned);
}

#ifdef PW_X86_POPCNT
__attribute__((target("popcnt")))
static int ld_prune_full_popcnt(const LdPlanes& lp, int64_t n, std::size_t m,
                                const LdPos& pos, int window_size,
                                bool window_kb, int step, double thr,
                                const double* maf, int min_shared,
                                bool remove_insufficient, char* pruned) {
  return ld_prune_full_impl(lp, n, m, pos, window_size, window_kb, step, thr,
                            maf, min_shared, remove_insufficient, pruned);
}
#endif

/******************************************************************************/

/**
 * @brief The number of slots of the ring buffer for pruning a chromosome.
 *
 * @details A power of two (so that the slot of a locus is a mask of its
 *   index) larger than the most loci a window can span: window_size loci
 *   (or step, if larger), or, with window_kb, the most loci within
 *   window_size kb of a locus (as ld_prune_body() fills its windows); or,
 *   if that power of two is not smaller than the chromosome, the number of
 *   loci of the chromosome (each locus then has its own slot, see
 *   ld_prune_ring_impl()).
 *
 * @param pos the positions of the loci of the chromosome
 * @param m the number of loci of the chromosome (at least 1)
 * @param window_size,window_kb,step see ld_prune_cpp()
 * @return the number of slots
 */
static std::size_t ld_ring_slots(const LdPos& pos, std::size_t m,
                                 int window_size, bool window_kb, int step) {
  // (a window of loci moved by a larger step holds the step's loci)
  std::size_t span = static_cast<std::size_t>(std::max(window_size, step));
  if (window_kb) {
    // (two pointers: e is the first locus beyond window_size kb of locus s)
    const double kb = 1000.0 * window_size;
    span = 1;
    std::size_t e = 0;
    for (std::size_t s = 0; s < m; s++) {
      if (e < s + 1) e = s + 1;
      while (e < m && pos[e] <= pos[s] + kb) e++;
      span = std::max(span, e - s);
    }
  }
  const std::size_t need = std::min(span + 1, m);
  std::size_t slots = 1;
  while (slots < need) slots <<= 1;
  return std::min(slots, m);
}

// Pruning of a chromosome on one thread of a parallel region, packing its
// loci into a ring buffer as they enter the window (see ld_prune_body()):
// l0 is the first locus of the chromosome in src.cols, and slots its
// number of slots (ld_prune_cpp() allocates the buffers of each thread
// before the parallel region, for the largest number of slots, so that
// nothing is allocated here: an exception can not leave an OpenMP region).
// Every 64 moves of the window (counted across the chromosomes of the
// thread, in n_moves), R's thread checks for a user interrupt and raises
// stop_flag, and every thread stops when it is raised.
PW_ALWAYS_INLINE int ld_prune_ring_impl(const LdSource& src, std::size_t l0,
                                        std::size_t m, const LdPos& pos,
                                        int window_size, bool window_kb,
                                        int step, double thr,
                                        const double* maf, int min_shared,
                                        bool remove_insufficient,
                                        char* pruned, std::size_t slots,
                                        LdRing& ring,
                                        std::vector<std::size_t>& live,
                                        std::vector<std::size_t>& start_arr,
                                        int& n_moves, bool on_r_thread,
                                        int* stop_flag) {
  // the slot of locus k: k & mask, with slots a power of two, or k itself
  // when there are as many slots as loci
  const std::size_t nw = ring.nw;
  ring.mask = (slots == m) ? ~static_cast<std::size_t>(0) : slots - 1;
  std::fill(live.begin(), live.begin() + slots + 1, 0);
  std::fill(start_arr.begin(), start_arr.begin() + slots + 1, 0);
  // pack locus l as it enters the window, unless it would overwrite a locus
  // of the window (the window starts at locus ws)
  auto enter = [&](std::size_t l, std::size_t ws) {
    if (l - ws >= slots) return false;
    const std::size_t s = l & ring.mask;
    ld_pack_locus(src, l0 + l, nw, ring.planes.data() + s * 3 * nw,
                  ring.n_valid[s], ring.sum[s], ring.ssq[s]);
    return true;
  };
  auto stop = [&]() {
    if (++n_moves < 64) return false;
    n_moves = 0;
    if (on_r_thread && ld_interrupt_pending()) {
      #pragma omp atomic write
      *stop_flag = 1;
    }
    int f;
    #pragma omp atomic read
    f = *stop_flag;
    return f != 0;
  };
  return ld_prune_body(ring, enter, stop, static_cast<int64_t>(src.n), m,
                       pos, window_size, window_kb, step, thr, maf,
                       min_shared, remove_insufficient, pruned, live,
                       start_arr);
}

// the same, without and with POPCNT, chosen once per call of ld_prune_cpp()
static int ld_prune_ring_generic(const LdSource& src, std::size_t l0,
                                 std::size_t m, const LdPos& pos,
                                 int window_size, bool window_kb, int step,
                                 double thr, const double* maf,
                                 int min_shared, bool remove_insufficient,
                                 char* pruned, std::size_t slots,
                                 LdRing& ring, std::vector<std::size_t>& live,
                                 std::vector<std::size_t>& start_arr,
                                 int& n_moves, bool on_r_thread,
                                 int* stop_flag) {
  return ld_prune_ring_impl(src, l0, m, pos, window_size, window_kb, step,
                            thr, maf, min_shared, remove_insufficient, pruned,
                            slots, ring, live, start_arr, n_moves,
                            on_r_thread, stop_flag);
}

#ifdef PW_X86_POPCNT
__attribute__((target("popcnt")))
static int ld_prune_ring_popcnt(const LdSource& src, std::size_t l0,
                                std::size_t m, const LdPos& pos,
                                int window_size, bool window_kb, int step,
                                double thr, const double* maf,
                                int min_shared, bool remove_insufficient,
                                char* pruned, std::size_t slots,
                                LdRing& ring, std::vector<std::size_t>& live,
                                std::vector<std::size_t>& start_arr,
                                int& n_moves, bool on_r_thread,
                                int* stop_flag) {
  return ld_prune_ring_impl(src, l0, m, pos, window_size, window_kb, step,
                            thr, maf, min_shared, remove_insufficient, pruned,
                            slots, ring, live, start_arr, n_moves,
                            on_r_thread, stop_flag);
}
#endif

/******************************************************************************/

/**
 * @brief Pruning of the loci of each chromosome, as PLINK 1.9's
 *   --indep-pairwise (ld_prune() in plink_ld.c, GPL-3, Christopher Chang,
 *   pairwise mode), with r^2 over the individuals genotyped at both loci.
 *
 * @details Each chromosome is pruned on its own (as in PLINK), on one
 *   thread. Within a chromosome, the loci of colInd are in increasing
 *   position (pos, in bp), all of them used (PLINK's marker_exclude is
 *   empty). The window holds `window_size` loci, or, with window_kb, the
 *   loci within window_size kb of its first locus; it moves by `step` loci.
 *   Within a window, each locus that is not pruned is compared, in order,
 *   with the following ones (skipping pairs already compared) until the
 *   first that is linked (see ld_linked(); PLINK's threshold is
 *   thr * (1 + 2^-44)); the one with the lower MAF (maf, from the genotyped
 *   individuals) is then pruned, the later one on a tie, and the comparisons
 *   move on to the next locus; the window is scanned again until no locus
 *   is pruned. Loci with no variance over their genotyped individuals are
 *   pruned when they enter a window, as in PLINK (a chromosome with a
 *   single locus keeps it). The bookkeeping of the window (live loci, the
 *   first locus that each still has to be compared with) follows PLINK's
 *   code (Chang et al. 2015, https://doi.org/10.1186/s13742-015-0047-8).
 *
 *   The chromosomes are pruned in parallel, from the largest, each on one
 *   thread that packs its loci into a ring buffer as they enter the window
 *   (so that the memory follows the size of the windows, not that of the
 *   chromosomes); unless one chromosome holds so many of the loci that it is
 *   faster to prune the chromosomes one after the other, packing all the
 *   loci of each in parallel first (e.g. a single chromosome), or the
 *   windows are so large that the buffers of all the threads would take
 *   more memory than packing the largest chromosome (with 64 MB to spare).
 *   The loci kept are the same either way.
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param chrom_start,chrom_size the (0-based) first locus in colInd and the
 *   number of loci of each chromosome (ranges that do not overlap, in
 *   increasing order); loci in no chromosome are not kept
 * @param pos the positions of the loci (bp; integer or double)
 * @param window_size the size of the window, in loci (or kb, see window_kb)
 * @param window_kb whether window_size is in kb
 * @param step the number of loci by which the window moves
 * @param thr the threshold of r^2
 * @param maf the minor allele frequency of each locus
 * @param min_shared,remove_insufficient see ld_linked()
 * @param pseudohaploid r^2 for pseudohaploid data (see ld_r2_body())
 * @param ncores the number of OpenMP threads
 * @return 1 for the loci kept, 0 for the others
 */
// [[Rcpp::export]]
IntegerVector ld_prune_cpp(Environment BM,
                           const IntegerVector& rowInd,
                           const IntegerVector& colInd,
                           const IntegerVector& chrom_start,
                           const IntegerVector& chrom_size,
                           SEXP pos,
                           int window_size,
                           bool window_kb,
                           int step,
                           double thr,
                           const NumericVector& maf,
                           int min_shared,
                           bool remove_insufficient,
                           int ncores,
                           bool pseudohaploid = false) {
  const std::size_t m = colInd.size();
  if (TYPEOF(pos) != INTSXP && TYPEOF(pos) != REALSXP) {
    Rcpp::stop("pos should be a numeric vector.");
  }
  if (static_cast<std::size_t>(Rf_xlength(pos)) != m ||
      static_cast<std::size_t>(maf.size()) != m) {
    Rcpp::stop("pos and maf should have one value per locus.");
  }
  if (window_size < 1 || step < 1) {
    Rcpp::stop("window_size and step should be positive.");
  }
  // the chromosomes: ranges of loci that do not overlap (two threads must
  // never prune the same locus)
  const std::size_t n_chrom = chrom_start.size();
  if (static_cast<std::size_t>(chrom_size.size()) != n_chrom) {
    Rcpp::stop("chrom_start and chrom_size should have the same length.");
  }
  std::size_t m_max = 0, m_all = 0;
  for (std::size_t c = 0; c < n_chrom; c++) {
    const int c0 = chrom_start[c], mc = chrom_size[c];
    const int prev_end = (c == 0) ? 0 : chrom_start[c - 1] + chrom_size[c - 1];
    if (c0 == NA_INTEGER || mc == NA_INTEGER || mc < 1 || c0 < prev_end ||
        static_cast<std::size_t>(c0) + mc > m) {
      Rcpp::stop("the chromosomes should be increasing ranges of loci that "
                 "do not overlap.");
    }
    m_max = std::max(m_max, static_cast<std::size_t>(mc));
    m_all += mc;
  }
  IntegerVector keep(m);
  if (m_all == 0) return keep;
  if (ncores < 1) ncores = 1;
  const LdSource src = ld_source(BM, rowInd, colInd, pseudohaploid);
  const int64_t n = rowInd.size();
  LdPos lpos;
  if (TYPEOF(pos) == INTSXP) {
    lpos.pi = INTEGER(pos);
  } else {
    lpos.pd = REAL(pos);
  }
  const double* p_maf = maf.begin();
  const int* p_start = chrom_start.begin();
  const int* p_size = chrom_size.begin();
  std::vector<char> pruned(m, 0);
  bool use_popcnt = false;
#ifdef PW_X86_POPCNT
  use_popcnt = pw_cpu_has_popcnt();
#endif

  // chromosomes in parallel or one after the other: packing takes about
  // twice as long as the window loop (perf, HGDP650, windows of 50 loci), so
  // with t threads the chromosomes take about 3 max(m_max, m_all / t) in
  // parallel, and m_all (1 + 2 / t) one after the other
  const double t = ncores;
  bool by_chrom = 3.0 * std::max(static_cast<double>(m_max), m_all / t)
    <= m_all * (1.0 + 2.0 / t);
  // in parallel, each thread holds a ring buffer for the largest window: if
  // the windows are so large (e.g. window_size of a whole chromosome) that
  // the buffers of all the threads would take more memory than packing the
  // largest chromosome (with 64 MB to spare), the chromosomes are pruned one
  // after the other instead
  const std::size_t nw = (src.n + 63) / 64;
  std::vector<std::size_t> slots(n_chrom, 0);
  std::size_t max_slots = 0;
  if (by_chrom) {
    for (std::size_t c = 0; c < n_chrom; c++) {
      slots[c] = ld_ring_slots(lpos.from(p_start[c]), p_size[c], window_size,
                               window_kb, step);
      max_slots = std::max(max_slots, slots[c]);
    }
    // (per slot: its planes, its counts, and two values of the window)
    const double slot_bytes = (3.0 * nw + 3.0 + 2.0) * 8.0;
    const double rings = t * (max_slots + 1.0) * slot_bytes;
    const double full = (m_max + 1.0) * slot_bytes;
    by_chrom = rings <= std::max(full, 64.0 * 1024 * 1024);
  }
  if (by_chrom) {
    // the chromosomes from the largest, so that the last ones are short
    std::vector<std::size_t> order(n_chrom);
    for (std::size_t c = 0; c < n_chrom; c++) order[c] = c;
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t a, std::size_t b) {
                       return p_size[a] > p_size[b];
                     });
    // the ring buffer and window of each thread, for the largest window,
    // allocated here so that nothing is allocated in the parallel region
    std::vector<LdRing> rings(ncores);
    std::vector<std::vector<std::size_t>> lives(ncores), starts(ncores);
    for (int th = 0; th < ncores; th++) {
      rings[th].nw = nw;
      rings[th].pseudo = src.pseudo;
      rings[th].planes.resize(max_slots * 3 * nw);
      rings[th].n_valid.resize(max_slots);
      rings[th].sum.resize(max_slots);
      rings[th].ssq.resize(max_slots);
      lives[th].resize(max_slots + 1);
      starts[th].resize(max_slots + 1);
    }
    int stop_flag = 0, overflow = 0, n_threads_done = 0;
    #pragma omp parallel num_threads(ncores)
    {
#ifdef _OPENMP
      const int th = omp_get_thread_num();
#else
      const int th = 0;
#endif
      const bool on_r_thread = th == 0;
      // this thread's buffers, and its count of moves of the window
      LdRing& ring = rings[th];
      std::vector<std::size_t>& live = lives[th];
      std::vector<std::size_t>& start_arr = starts[th];
      int n_moves = 0;
      #pragma omp for schedule(dynamic, 1) nowait
      for (std::size_t k = 0; k < n_chrom; k++) {
        int f;
        #pragma omp atomic read
        f = stop_flag;
        if (f) continue;
        const std::size_t c = order[k];
        const std::size_t l0 = p_start[c], mc = p_size[c];
        const LdPos cpos = lpos.from(l0);
        int res;
#ifdef PW_X86_POPCNT
        if (use_popcnt) {
          res = ld_prune_ring_popcnt(src, l0, mc, cpos, window_size,
                                     window_kb, step, thr, p_maf + l0,
                                     min_shared, remove_insufficient,
                                     &pruned[l0], slots[c], ring, live,
                                     start_arr, n_moves, on_r_thread,
                                     &stop_flag);
        } else {
          res = ld_prune_ring_generic(src, l0, mc, cpos, window_size,
                                      window_kb, step, thr, p_maf + l0,
                                      min_shared, remove_insufficient,
                                      &pruned[l0], slots[c], ring, live,
                                      start_arr, n_moves, on_r_thread,
                                      &stop_flag);
        }
#else
        res = ld_prune_ring_generic(src, l0, mc, cpos, window_size,
                                    window_kb, step, thr, p_maf + l0,
                                    min_shared, remove_insufficient,
                                    &pruned[l0], slots[c], ring, live,
                                    start_arr, n_moves, on_r_thread,
                                    &stop_flag);
#endif
        // (should never happen: see ld_ring_slots())
        if (res == 2) {
          #pragma omp atomic write
          overflow = 1;
          #pragma omp atomic write
          stop_flag = 1;
        }
      }
      ld_done_polling(on_r_thread, &n_threads_done, &stop_flag);
    }
    if (overflow) {
      Rcpp::stop("internal error: a window of pruning outgrew its buffer.");
    }
    if (stop_flag) throw Rcpp::internal::InterruptedException();
    // (R's thread may have had few moves of the window since its last check)
    Rcpp::checkUserInterrupt();
  } else {
    // one chromosome after the other, packing all its loci in parallel
    for (std::size_t c = 0; c < n_chrom; c++) {
      const std::size_t l0 = p_start[c], mc = p_size[c];
      const LdPlanes lp = ld_pack(src, l0, mc, ncores);
      const LdPos cpos = lpos.from(l0);
#ifdef PW_X86_POPCNT
      if (use_popcnt) {
        ld_prune_full_popcnt(lp, n, mc, cpos, window_size, window_kb, step,
                             thr, p_maf + l0, min_shared, remove_insufficient,
                             &pruned[l0]);
      } else {
        ld_prune_full_generic(lp, n, mc, cpos, window_size, window_kb, step,
                              thr, p_maf + l0, min_shared,
                              remove_insufficient, &pruned[l0]);
      }
#else
      ld_prune_full_generic(lp, n, mc, cpos, window_size, window_kb, step,
                            thr, p_maf + l0, min_shared, remove_insufficient,
                            &pruned[l0]);
#endif
    }
  }
  // the loci of the chromosomes that were not pruned
  for (std::size_t c = 0; c < n_chrom; c++) {
    const std::size_t l0 = p_start[c], mc = p_size[c];
    for (std::size_t l = l0; l < l0 + mc; l++) keep[l] = !pruned[l];
  }
  return keep;
}
