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
#include <cmath>
#include <cstdint>
#include <vector>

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

// The loci packed as bit planes: for locus k, planes[k * 3 * nw + p * nw + w]
// is word w of plane p (0: genotyped, 1: genotype >= 1, 2: genotype == 2);
// and, over its genotyped individuals, their number, the sum of the genotypes
// and the sum of their squares.
struct LdPlanes {
  std::size_t nw = 0;
  std::vector<uint64_t> planes;
  std::vector<int64_t> n_valid, sum, ssq;
  const uint64_t* locus(std::size_t k) const {
    return &planes[k * 3 * nw];
  }
};

/**
 * @brief Pack loci as bit planes over the individuals (see LdPlanes).
 *
 * @details In parallel over loci; each genotype is decoded through the
 *   code256 of the FBM (see fbm_geno_classes()), and missing genotypes have
 *   no bit set in any plane.
 *
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param ncores the number of OpenMP threads
 * @return the packed loci, with their counts of genotyped individuals, sums
 *   and sums of squares of genotypes
 */
static LdPlanes ld_pack(Environment BM, const IntegerVector& rowInd,
                        const IntegerVector& colInd, int ncores) {
  XPtr<FBM> xpBM = BM["address"];
  const unsigned char* p_mat =
    static_cast<const unsigned char*>(xpBM->matrix());
  const std::size_t nrow_fbm = xpBM->nrow();
  const std::size_t n = rowInd.size();
  const std::size_t m = colInd.size();
  // checked 0-based rows and columns
  const std::vector<std::size_t> rows = fbm_offsets(rowInd, nrow_fbm);
  const std::vector<std::size_t> cols = fbm_offsets(colInd, xpBM->ncol());
  // the genotype (0, 1, 2, or missing) of each raw byte of the FBM, and its
  // bits in the three planes: bit 0 genotyped, bit 1 genotype >= 1, bit 2
  // genotype == 2 (none for missing genotypes)
  uint8_t geno_of_byte[256];
  fbm_geno_classes(BM, geno_of_byte);
  uint8_t planes_of_byte[256];
  for (int b = 0; b < 256; b++) {
    const uint8_t g = geno_of_byte[b];
    planes_of_byte[b] = (g == FBM_GENO_MISSING) ? 0 :
      static_cast<uint8_t>(1 | ((g >= 1) << 1) | ((g == 2) << 2));
  }

  LdPlanes lp;
  lp.nw = (n + 63) / 64;
  lp.planes.assign(m * 3 * lp.nw, 0);
  lp.n_valid.assign(m, 0);
  lp.sum.assign(m, 0);
  lp.ssq.assign(m, 0);
  const std::size_t nw = lp.nw;
  #pragma omp parallel for num_threads(ncores) schedule(dynamic, 256)
  for (std::size_t l = 0; l < m; l++) {
    // the bytes of this locus are contiguous in the column-major FBM
    const unsigned char* p_col = p_mat + cols[l] * nrow_fbm;
    uint64_t* valid = &lp.planes[l * 3 * nw];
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
    lp.n_valid[l] = n_valid;
    lp.sum[l] = n_ge1 + n_eq2;
    lp.ssq[l] = n_ge1 + 3 * n_eq2;
  }
  return lp;
}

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
// the products needs popcounts
PW_ALWAYS_INLINE LdR2 ld_r2_body(const uint64_t* a, const uint64_t* b,
                                 std::size_t nw, bool complete,
                                 int64_t n_a, int64_t s_a, int64_t q_a,
                                 int64_t s_b, int64_t q_b) {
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
  const double var_x = static_cast<double>(nj * sxx - sx * sx);
  const double var_y = static_cast<double>(nj * syy - sy * sy);
  LdR2 res;
  res.r2 = cov * cov / (var_x * var_y);
  res.n_shared = nj;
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
 * @param lp the packed loci (see ld_pack())
 * @param ka,kb the (0-based) indices of the two loci in lp
 * @param n the number of individuals
 * @return the r^2 (NaN if undefined) and the number of individuals
 *   genotyped at both loci
 */
PW_ALWAYS_INLINE LdR2 ld_r2(const LdPlanes& lp, std::size_t ka,
                            std::size_t kb, int64_t n) {
  const bool complete = lp.n_valid[ka] == n && lp.n_valid[kb] == n;
  return ld_r2_body(lp.locus(ka), lp.locus(kb), lp.nw, complete,
                    lp.n_valid[ka], lp.sum[ka], lp.ssq[ka], lp.sum[kb],
                    lp.ssq[kb]);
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
 * @return a list with the r^2 of each pair and the number of individuals
 *   genotyped at both loci
 */
// [[Rcpp::export]]
List ld_r2_pairs_cpp(Environment BM,
                     const IntegerVector& rowInd,
                     const IntegerVector& colInd,
                     const IntegerMatrix& pairs) {
  LdPlanes lp = ld_pack(BM, rowInd, colInd, 1);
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
 *   listed, see ld_clump_cpp()); it is removed as soon as one of them is
 *   kept and linked to it (see ld_linked()). Loci that are not decided yet
 *   (another thread is working on them) are waited for, and loci found to
 *   be removed are skipped, so that the result is that of the sequential
 *   algorithm (as bigsnpr's clumping_chr()). Visited entries of ind_to_check
 *   are set to -1.
 *
 * @param j0 the (0-based) locus to decide
 * @param ind_to_check the loci to compare it with
 * @param lp,n the packed loci and the number of individuals (see ld_r2())
 * @param thr,min_shared,remove_insufficient see ld_linked()
 * @param p_keep the decisions (-1: not decided yet, 0: removed, 1: kept),
 *   read atomically
 * @return true if j0 is kept
 */
PW_ALWAYS_INLINE bool ld_clump_decide_body(int j0,
                                           std::vector<int>& ind_to_check,
                                           const LdPlanes& lp, int64_t n,
                                           double thr, int min_shared,
                                           bool remove_insufficient,
                                           int* p_keep) {
  const int nb_check = ind_to_check.size();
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
typedef bool (*LdClumpDecide)(int, std::vector<int>&, const LdPlanes&,
                              int64_t, double, int, bool, int*);

static bool ld_clump_decide_generic(int j0, std::vector<int>& ind_to_check,
                                    const LdPlanes& lp, int64_t n, double thr,
                                    int min_shared, bool remove_insufficient,
                                    int* p_keep) {
  return ld_clump_decide_body(j0, ind_to_check, lp, n, thr, min_shared,
                              remove_insufficient, p_keep);
}

#ifdef PW_X86_POPCNT
__attribute__((target("popcnt")))
static bool ld_clump_decide_popcnt(int j0, std::vector<int>& ind_to_check,
                                   const LdPlanes& lp, int64_t n, double thr,
                                   int min_shared, bool remove_insufficient,
                                   int* p_keep) {
  return ld_clump_decide_body(j0, ind_to_check, lp, n, thr, min_shared,
                              remove_insufficient, p_keep);
}
#endif

/**
 * @brief Clumping of the loci of one chromosome, as bigsnpr's clumping_chr()
 *   (src/clumping.cpp, GPL-3, Florian Prive), with r^2 over the individuals
 *   genotyped at both loci.
 *
 * @details The loci are visited in order of importance (ordInd, 1-based); a
 *   locus is kept unless it is linked (see ld_linked()) to a more important
 *   locus that is kept, within `size` of its position (pos; loci of colInd in
 *   increasing position). Loci are processed in parallel: a thread waits for
 *   the decision on a more important locus before using it, so that the
 *   result is that of the sequential algorithm (see ld_clump_decide_body()).
 *   Privé F, Aschard H, Ziyatdinov A, Blum MGB (2018) Efficient analysis of
 *   large-scale genome-wide data with two R packages: bigstatsr and bigsnpr.
 *   Bioinformatics 34:2781-2787.
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci, in increasing position
 * @param ordInd the (1-based) indices into colInd, by decreasing importance
 * @param rankInd the rank of importance of each locus (1 is the most
 *   important)
 * @param pos the positions of the loci
 * @param size the half width of the window, in the unit of pos
 * @param thr,min_shared,remove_insufficient see ld_linked()
 * @param ncores the number of OpenMP threads
 * @return 1 for the loci kept, 0 for the others
 */
// [[Rcpp::export]]
IntegerVector ld_clump_cpp(Environment BM,
                           const IntegerVector& rowInd,
                           const IntegerVector& colInd,
                           const IntegerVector& ordInd,
                           const IntegerVector& rankInd,
                           const NumericVector& pos,
                           double size,
                           double thr,
                           int min_shared,
                           bool remove_insufficient,
                           int ncores) {
  const int m = colInd.size();
  if (ordInd.size() != m || rankInd.size() != m || pos.size() != m) {
    Rcpp::stop("ordInd, rankInd and pos should have one value per locus.");
  }
  // ordInd must be a permutation of 1..m, and rankInd its inverse
  // (rankInd[ordInd[k]] = k, 1-based): out of bounds values would be read
  // outside the vectors, and a locus listed twice or never, or ranks out of
  // the order of ordInd, would leave threads waiting forever for a decision
  // (NA fails both tests)
  for (int k = 0; k < m; k++) {
    const int o = ordInd[k];
    if (o < 1 || o > m || rankInd[o - 1] != k + 1) {
      Rcpp::stop("ordInd should be a permutation of the loci, and rankInd "
                 "its inverse.");
    }
  }
  LdPlanes lp = ld_pack(BM, rowInd, colInd, ncores);
  const int64_t n = rowInd.size();
  // the decision on a locus, compiled for this CPU
  LdClumpDecide decide = ld_clump_decide_generic;
#ifdef PW_X86_POPCNT
  if (pw_cpu_has_popcnt()) decide = ld_clump_decide_popcnt;
#endif
  // -1: not decided yet, 0: removed, 1: kept
  std::vector<int> keep(m, -1);
  int* p_keep = keep.data();
  const int* p_rank = rankInd.begin();
  const double* p_pos = pos.begin();
  const int* p_ord = ordInd.begin();

  #pragma omp parallel num_threads(ncores)
  {
    std::vector<int> ind_to_check;
    ind_to_check.reserve(m);

    #pragma omp for schedule(dynamic, 1)
    for (int k = 0; k < m; k++) {
      const int j0 = p_ord[k] - 1;
      // the more important loci within the window that are not removed (as
      // bigsnpr's which_to_check())
      ind_to_check.clear();
      const double pos_min = p_pos[j0] - size;
      const double pos_max = p_pos[j0] + size;
      bool not_min = true, not_max = true;
      for (int d = 1; not_max || not_min; d++) {
        if (not_max) {
          const int j = j0 + d;
          not_max = (j < m) && (p_pos[j] <= pos_max);
          if (not_max && (p_rank[j0] > p_rank[j])) {
            int kj;
            #pragma omp atomic read
            kj = p_keep[j];
            if (kj != 0) ind_to_check.push_back(j);
          }
        }
        if (not_min) {
          const int j = j0 - d;
          not_min = (j >= 0) && (p_pos[j] >= pos_min);
          if (not_min && (p_rank[j0] > p_rank[j])) {
            int kj;
            #pragma omp atomic read
            kj = p_keep[j];
            if (kj != 0) ind_to_check.push_back(j);
          }
        }
      }
      // compare j0 with them
      const bool keep_j0 = decide(j0, ind_to_check, lp, n, thr, min_shared,
                                  remove_insufficient, p_keep);
      #pragma omp atomic write
      p_keep[j0] = keep_j0;
    }
  }
  return IntegerVector(keep.begin(), keep.end());
}

/******************************************************************************/

/**
 * @brief The window loop of PLINK 1.9's --indep-pairwise (pairwise mode),
 *   once the loci are packed: see ld_prune_cpp().
 *
 * @details Sequential; inlined into ld_prune_generic() and ld_prune_popcnt(),
 *   so that r^2 (ld_r2()) is inlined in its loops.
 *
 * @param lp,n the packed loci and the number of individuals
 * @param pos,window_size,window_kb,step,thr,maf,min_shared,
 *   remove_insufficient see ld_prune_cpp()
 * @param pruned set to 1 for the loci pruned (m values, all 0 on entry)
 */
PW_ALWAYS_INLINE void ld_prune_body(const LdPlanes& lp, int64_t n,
                                    const NumericVector& pos,
                                    int window_size, bool window_kb,
                                    int step, double thr,
                                    const NumericVector& maf,
                                    int min_shared, bool remove_insufficient,
                                    std::vector<char>& pruned) {
  const std::size_t m = pruned.size();
  // PLINK's SMALL_EPSILON
  const double eps = 0.00000000000005684341886080801486968994140625;
  const double prune_thr = thr * (1 + eps);
  const double kb = 1000.0 * window_size;
  // a locus with no variance over its genotyped individuals is pruned when it
  // is loaded (PLINK's ld_process_load())
  auto load = [&](std::size_t l) {
    if (lp.n_valid[l] * lp.ssq[l] - lp.sum[l] * lp.sum[l] == 0) pruned[l] = 1;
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
  // chromosome) that live[u] still has to be compared with
  std::vector<std::size_t> live(m + 1), start_arr(m + 1);
  live[0] = window_start;
  std::size_t cur = 1;
  for (; cur < n_window; cur++) {
    if (window_end == m) break;
    start_arr[cur - 1] = window_end;
    live[cur] = window_end;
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
      load(window_end);
      cur++;
      window_end++;
    }
    if (cur > prev_end) start_arr[cur - 1] = window_end;
    Rcpp::checkUserInterrupt();
  }
}

// the window loop, without and with POPCNT (the same code, see
// ld_prune_body()), chosen once per call of ld_prune_cpp()
static void ld_prune_generic(const LdPlanes& lp, int64_t n,
                             const NumericVector& pos, int window_size,
                             bool window_kb, int step, double thr,
                             const NumericVector& maf, int min_shared,
                             bool remove_insufficient,
                             std::vector<char>& pruned) {
  ld_prune_body(lp, n, pos, window_size, window_kb, step, thr, maf,
                min_shared, remove_insufficient, pruned);
}

#ifdef PW_X86_POPCNT
__attribute__((target("popcnt")))
static void ld_prune_popcnt(const LdPlanes& lp, int64_t n,
                            const NumericVector& pos, int window_size,
                            bool window_kb, int step, double thr,
                            const NumericVector& maf, int min_shared,
                            bool remove_insufficient,
                            std::vector<char>& pruned) {
  ld_prune_body(lp, n, pos, window_size, window_kb, step, thr, maf,
                min_shared, remove_insufficient, pruned);
}
#endif

/**
 * @brief Pruning of the loci of one chromosome, as PLINK 1.9's
 *   --indep-pairwise (ld_prune() in plink_ld.c, GPL-3, Christopher Chang,
 *   pairwise mode), with r^2 over the individuals genotyped at both loci.
 *
 * @details The loci of colInd are in increasing position (pos, in bp), all
 *   of them used (PLINK's marker_exclude is empty). The window holds
 *   `window_size` loci, or, with window_kb, the loci within window_size kb
 *   of its first locus; it moves by `step` loci. Within a window, each locus
 *   that is not pruned is compared, in order, with the following ones
 *   (skipping pairs already compared) until the first that is linked (see
 *   ld_linked(); PLINK's threshold is thr * (1 + 2^-44)); the one with the
 *   lower MAF (maf, from the genotyped individuals) is then pruned, the
 *   later one on a tie, and the comparisons move on to the next locus; the
 *   window is scanned again until no locus is pruned. Loci with no variance
 *   over their genotyped individuals are pruned when they enter a window, as
 *   in PLINK (a chromosome with a single locus keeps it). The bookkeeping of
 *   the window (live loci, the first locus that each still has to be
 *   compared with) follows PLINK's code (Chang et al. 2015,
 *   https://doi.org/10.1186/s13742-015-0047-8).
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci, in increasing position
 * @param pos the positions of the loci (bp)
 * @param window_size the size of the window, in loci (or kb, see window_kb)
 * @param window_kb whether window_size is in kb
 * @param step the number of loci by which the window moves
 * @param thr the threshold of r^2
 * @param maf the minor allele frequency of each locus
 * @param min_shared,remove_insufficient see ld_linked()
 * @param ncores the number of OpenMP threads (to pack the loci)
 * @return 1 for the loci kept, 0 for the others
 */
// [[Rcpp::export]]
IntegerVector ld_prune_cpp(Environment BM,
                           const IntegerVector& rowInd,
                           const IntegerVector& colInd,
                           const NumericVector& pos,
                           int window_size,
                           bool window_kb,
                           int step,
                           double thr,
                           const NumericVector& maf,
                           int min_shared,
                           bool remove_insufficient,
                           int ncores) {
  const std::size_t m = colInd.size();
  if (static_cast<std::size_t>(pos.size()) != m ||
      static_cast<std::size_t>(maf.size()) != m) {
    Rcpp::stop("pos and maf should have one value per locus.");
  }
  if (window_size < 1 || step < 1) {
    Rcpp::stop("window_size and step should be positive.");
  }
  if (m == 0) return IntegerVector(0);
  LdPlanes lp = ld_pack(BM, rowInd, colInd, ncores);
  const int64_t n = rowInd.size();
  std::vector<char> pruned(m, 0);
  // the window loop, compiled for this CPU
#ifdef PW_X86_POPCNT
  if (pw_cpu_has_popcnt()) {
    ld_prune_popcnt(lp, n, pos, window_size, window_kb, step, thr, maf,
                    min_shared, remove_insufficient, pruned);
  } else {
    ld_prune_generic(lp, n, pos, window_size, window_kb, step, thr, maf,
                     min_shared, remove_insufficient, pruned);
  }
#else
  ld_prune_generic(lp, n, pos, window_size, window_kb, step, thr, maf,
                   min_shared, remove_insufficient, pruned);
#endif
  IntegerVector keep(m);
  for (std::size_t l = 0; l < m; l++) keep[l] = !pruned[l];
  return keep;
}
