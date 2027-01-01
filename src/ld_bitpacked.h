#ifndef LD_BITPACKED_H
#define LD_BITPACKED_H

/******************************************************************************/

// Shared structures, packing helpers, and window/clumping templates for
// bit-packed linkage disequilibrium (r^2):
// - src/ld_bitpacked.cpp: standard pairwise-complete r^2 (PLINK 1.9 / bigsnpr)
//   and Hardy-Weinberg expected-variance r^2 for pseudohaploids;
// - src/ld_pca.cpp: ancestry-adjusted r^2 from genotype residuals after
//   regressing out principal components or ancestry covariates (Bercovich et
//   al. 2025), extended to missing genotypes and pseudohaploids.

#include <bigstatsr/BMAcc.h>
#include "fbm_geno_codes.h"
#include "popcount.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <thread>
#include <vector>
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
  // hemizygous LUT (0 -> 0, 1 -> missing, 2 -> 1, NA -> missing) for Y/W and MT
  uint8_t hemi_planes_of_byte[256];
  // het-masked diploid LUT (0 -> 0, 1 -> missing, 2 -> 2, NA -> missing) for
  // heterogametic X/Z (PLINK --ld-xchr 2): with 0/1, the two sexes would have
  // different mean dosages, which alone correlates unlinked loci
  uint8_t hemi_pseudo_planes_of_byte[256];
  // optional per-locus class (empty => all autosome/PAR, zero overhead)
  std::vector<uint8_t> locus_class;
  // optional per-(class, individual) mode (4 * n bytes: 0 = excluded,
  // 1 = diploid/normal, 2 = hemizygous 0/1, 3 = hemizygous 0/2)
  std::vector<uint8_t> indiv_class_mode;
  // r^2 for pseudohaploid data (see ld_r2_body())
  bool pseudo = false;
};

/**
 * @brief The genotypes to pack, and how to decode them (see LdSource).
 *
 * @details Each genotype is decoded through the code256 of the FBM (see
 *   fbm_geno_classes()), and missing genotypes have no bit set in any plane.
 *   When `locus_class` and `indiv_mode` are provided, non-autosomal loci
 *   (class 1 = X/Z, 2 = Y/W, 3 = MT) apply per-individual sex/haploid coding
 *   while autosomal/PAR loci (class 0) keep the unbranched autosomal path.
 *
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param pseudo whether r^2 is computed for pseudohaploid data
 * @param locus_class_opt optional 0-based class per locus (length colInd)
 * @param indiv_mode_opt optional (n x 4) integer matrix from .sex_class_plan()
 * @return the source of the genotypes, with checked 0-based rows and columns
 */
inline LdSource ld_source(
    Environment BM, const IntegerVector& rowInd, const IntegerVector& colInd,
    bool pseudo,
    Rcpp::Nullable<IntegerVector> locus_class_opt = R_NilValue,
    Rcpp::Nullable<IntegerMatrix> indiv_mode_opt = R_NilValue) {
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
    // hemizygous 0/1 coding: 0 -> 0 (0b001), 1 -> NA (0), 2 -> 1 (0b011)
    src.hemi_planes_of_byte[b] = (g == 0) ? 1 : ((g == 2) ? 3 : 0);
    // hemizygous 0/2 coding for X/Z: 0 -> 0, 1 -> NA, 2 -> 2
    src.hemi_pseudo_planes_of_byte[b] = (g == 0) ? 1 : ((g == 2) ? 7 : 0);
  }
  if (locus_class_opt.isNotNull() && indiv_mode_opt.isNotNull()) {
    IntegerVector lc(locus_class_opt);
    IntegerMatrix im(indiv_mode_opt);
    const std::size_t m = src.cols.size();
    if (static_cast<std::size_t>(lc.size()) != m) {
      Rcpp::stop("locus_class must have one value per locus.");
    }
    if (static_cast<std::size_t>(im.nrow()) != src.n || im.ncol() < 4) {
      Rcpp::stop("indiv_mode must have one row per individual and 4 columns.");
    }
    src.locus_class.resize(m);
    for (std::size_t l = 0; l < m; l++) {
      const int c = lc[l];
      if (c < 0 || c > 3) Rcpp::stop("locus_class values must be in 0..3.");
      src.locus_class[l] = static_cast<uint8_t>(c);
    }
    src.indiv_class_mode.assign(4 * src.n, 0);
    for (std::size_t c = 0; c < 4; c++) {
      for (std::size_t i = 0; i < src.n; i++) {
        const int mode = im(i, c);
        if (mode == NA_INTEGER) {
          Rcpp::stop("indiv_mode cannot contain missing values.");
        }
        uint8_t code = 0;
        if (mode == 0) {
          code = 0;
        } else if (mode > 0 || mode == -1) {
          code = 1;
        } else {
          code = (c == 1) ? 3 : 2;
        }
        src.indiv_class_mode[c * src.n + i] = code;
      }
    }
  }
  return src;
}

/**
 * @brief Pack one locus as bit planes over the individuals.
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
  // without a branch on each genotype, which is unpredictable; the words of
  // the three planes are built in registers from the table of plane bits, and
  // written once
  int64_t n_valid = 0, n_ge1 = 0, n_eq2 = 0;
  const uint8_t cls = src.locus_class.empty() ? 0 : src.locus_class[l];
  if (cls == 0) {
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
  } else {
    const uint8_t* mode = src.indiv_class_mode.data() + cls * n;
    const uint8_t* hemi_lut = src.hemi_planes_of_byte;
    const uint8_t* hemi_ps_lut = src.hemi_pseudo_planes_of_byte;
    for (std::size_t w = 0; w < nw; w++) {
      const std::size_t i0 = w * 64;
      const std::size_t i1 = std::min(n, i0 + 64);
      uint64_t v = 0, a = 0, e = 0;
      for (std::size_t i = i0; i < i1; i++) {
        const uint8_t mi = mode[i];
        uint64_t pb = 0;
        if (mi == 1) {
          pb = planes_of_byte[p_col[rows[i]]];
        } else if (mi == 2) {
          pb = hemi_lut[p_col[rows[i]]];
        } else if (mi == 3) {
          pb = hemi_ps_lut[p_col[rows[i]]];
        }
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
  }
  // over the genotyped individuals: g = (g >= 1) + (g == 2), and
  // g^2 = (g >= 1) + 3 (g == 2)
  n_valid_out = n_valid;
  sum_out = n_ge1 + n_eq2;
  ssq_out = n_ge1 + 3 * n_eq2;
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

// The r^2 of a pair of loci, with the number of individuals genotyped at
// both (or -1 when a locus is not estimable, e.g. fewer than q + 1
// individuals genotyped in ancestry-adjusted LD, which is always below
// min_shared >= 2). r^2 is NaN when it is undefined (no variance at either
// locus over those individuals).
struct LdR2 {
  double r2;
  int64_t n_shared;
};

/**
 * @brief Whether locus k can not be estimated (it has no r^2 with any
 *   locus).
 *
 * @details Never for unadjusted r^2; ancestry-adjusted LD overloads it for
 *   its planes (loci genotyped in too few individuals to fit the regression
 *   on the basis, see ld_pca.cpp). With remove_insufficient, such a locus is
 *   removed itself (by ld_prune_body() when it is loaded, and by
 *   ld_clump_locus()), rather than through its pairs: as these count as
 *   linked, the MAF rule of pruning, or a kept locus that can not be
 *   estimated in clumping, would otherwise remove its neighbours.
 */
template <class Planes>
PW_ALWAYS_INLINE bool ld_not_estimable(const Planes&, std::size_t) {
  return false;
}

/**
 * @brief Whether a pair of loci counts as linked.
 *
 * @details r^2 above thr; or, when fewer than min_shared individuals are
 *   genotyped at both loci (or a locus's ancestry regression is not
 *   estimable, coded as n_shared = -1), as chosen by remove_insufficient. An
 *   undefined r^2 (no variance over the individuals genotyped at both loci)
 *   is never above thr, as in PLINK and bigsnpr.
 */
PW_ALWAYS_INLINE bool ld_linked(const LdR2& r, double thr, int64_t min_shared,
                                bool remove_insufficient) {
  if (r.n_shared < min_shared) return remove_insufficient;
  return r.r2 > thr;
}

/******************************************************************************/

/**
 * @brief Whether the user interrupted R.
 *
 * @details R's check of interrupts, run as Rcpp::checkUserInterrupt() does
 *   (so that it can not jump out of the calling code), but without throwing
 *   an exception, which can not leave an OpenMP region. Only on R's thread
 *   (the master thread of a parallel region started from it).
 */
inline void ld_interrupt_fn(void*) {
  R_CheckUserInterrupt();
}
inline bool ld_interrupt_pending() {
  return R_ToplevelExec(ld_interrupt_fn, nullptr) == FALSE;
}

/**
 * @brief Called by every thread of a parallel region when it is done with
 *   its share of a loop scheduled with nowait: R's thread then keeps
 *   checking for a user interrupt, every 20 ms, until the other threads are
 *   done, and raises stop_flag on one (so that a thread still working on a
 *   long chromosome stops).
 */
inline void ld_done_polling(bool on_r_thread, int* n_done, int* stop_flag) {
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
 */
template <class Planes>
PW_ALWAYS_INLINE bool ld_clump_decide_body(int j0, int* ind_to_check,
                                           int nb_check, const Planes& lp,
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
 * @brief The rank of the next locus of a chromosome to decide on in
 *   clumping, from a counter shared by the threads.
 *
 * @details The threads take the loci of a chromosome in their order of
 *   importance, one at a time (k = 0, 1, ... until k reaches the number of
 *   loci). A locus waits only for more important loci (see
 *   ld_clump_decide_body()); with a shared counter, these were all taken
 *   before it, by threads that are deciding on them, and the most
 *   important locus not yet decided waits for none, so clumping always
 *   progresses. A loop with `omp for schedule(dynamic, 1)` instead lets the
 *   OpenMP runtime hand out its iterations in any order (OpenMP 5.0 makes
 *   `dynamic` nonmonotonic by default): all the threads could then wait
 *   for a locus that none has taken.
 */
PW_ALWAYS_INLINE int ld_clump_next(int* next_k) {
  int k;
  #pragma omp atomic capture
  k = (*next_k)++;
  return k;
}

/**
 * @brief The decision of clumping on one locus of a chromosome.
 */
template <class Planes, class Decide>
PW_ALWAYS_INLINE void ld_clump_locus(int j0, int m, const Planes& lp,
                                     int64_t n, const int* p_rank,
                                     const double* pos, double size,
                                     double thr, int min_shared,
                                     bool remove_insufficient, int* p_keep,
                                     int* ind_to_check,
                                     Decide decide) {
  // with remove_insufficient, a locus that can not be estimated is removed
  // (see ld_not_estimable())
  if (remove_insufficient && ld_not_estimable(lp, j0)) {
    #pragma omp atomic write
    p_keep[j0] = 0;
    return;
  }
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

/******************************************************************************/

/**
 * @brief The number of slots of the ring buffer for pruning a chromosome.
 *
 * @details A power of two (so that the slot of a locus is a mask of its
 *   index) larger than the most loci a window can span: window_size loci
 *   (or step, if larger), or, with window_kb, the most loci within
 *   window_size kb of a locus (as ld_prune_body() fills its windows); or,
 *   if that power of two is not smaller than the chromosome, the number of
 *   loci of the chromosome (each locus then has its own slot).
 *
 * @param pos the positions of the loci of the chromosome
 * @param m the number of loci of the chromosome (at least 1)
 * @param window_size,window_kb,step see ld_prune_cpp()
 * @return the number of slots
 */
inline std::size_t ld_ring_slots(const LdPos& pos, std::size_t m,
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

/**
 * @brief The window loop of PLINK 1.9's --indep-pairwise (pairwise mode) on
 *   the loci of one chromosome.
 *
 * @details Sequential; inlined into the functions that prune a chromosome, so
 *   that r^2 (ld_r2()) is inlined in its loops. The loci are either all
 *   packed beforehand, or packed by enter() into a ring buffer as they enter
 *   the window.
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
  // is loaded (PLINK's ld_process_load()). Also for pseudohaploid and
  // ancestry-adjusted data: only loci whose raw observed genotypes have zero
  // variance are pruned here (population-diagnostic SNPs with F_ST = 1 vary
  // in raw genotypes and have undefined 0/0 residual correlation, so they are
  // kept rather than pruned as monomorphic). With remove_insufficient, a
  // locus that can not be estimated (see ld_not_estimable()) is pruned too.
  auto load = [&](std::size_t l) {
    const std::size_t s = lp.slot(l);
    if (lp.n_valid[s] * lp.ssq[s] - lp.sum[s] * lp.sum[s] == 0 ||
        (remove_insufficient && ld_not_estimable(lp, l))) {
      pruned[l] = 1;
    }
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
  } else if (remove_insufficient && ld_not_estimable(lp, live[0])) {
    // (a locus alone in the first window is not loaded, so that it is kept
    // even with no variance, as in PLINK; but one that can not be estimated
    // is removed with remove_insufficient, as elsewhere)
    pruned[live[0]] = 1;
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

#endif // LD_BITPACKED_H
