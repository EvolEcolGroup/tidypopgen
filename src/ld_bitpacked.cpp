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
//
// Shared structures and the window/clumping templates are in ld_bitpacked.h;
// ancestry-adjusted LD (with principal components or ancestry covariates) is
// in ld_pca.cpp.

#include "ld_bitpacked.h"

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
  // non-empty only when pseudo && non-autosomal loci present: 0 = auto/PAR,
  // 1 = X/Z, 2/3 = Y/W/MT (haploid loci use exact sample variance; X/Z scales
  // the pseudohaploid variance by (nj + n_h) / nj for heterogametic 1-copy
  // genotypes coded 0/2)
  std::vector<uint8_t> locus_class;
  // bitmask of heterogametic individuals on X/Z (indiv_class_mode[n + i] == 3)
  // when pseudo && non-autosomal loci present; empty if none
  std::vector<uint64_t> hetero_mask;
  int64_t n_hetero_xz = 0;
  std::size_t slot(std::size_t k) const {
    return Ring ? (k & mask) : k;
  }
  const uint64_t* locus(std::size_t k) const {
    return planes.data() + slot(k) * 3 * nw;
  }
};
typedef LdPlanesT<false> LdPlanes;
typedef LdPlanesT<true> LdRing;

static void ld_init_xz_mask(const LdSource& src, std::size_t nw,
                            std::vector<uint64_t>& hetero_mask,
                            int64_t& n_hetero_xz) {
  hetero_mask.clear();
  n_hetero_xz = 0;
  if (!src.pseudo || src.indiv_class_mode.empty()) return;
  const uint8_t* mode_xz = src.indiv_class_mode.data() + src.n;
  std::vector<uint64_t> hm(nw, 0);
  int64_t nh = 0;
  for (std::size_t i = 0; i < src.n; i++) {
    if (mode_xz[i] == 3) {
      hm[i >> 6] |= (uint64_t(1) << (i & 63u));
      nh++;
    }
  }
  if (nh > 0) {
    hetero_mask = std::move(hm);
    n_hetero_xz = nh;
  }
}

/**
 * @brief Pack a range of loci as bit planes over the individuals (see
 *   LdPlanesT).
 *
 * @details In parallel over loci (see ld_pack_locus()).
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
  const bool track_cls = src.pseudo && !src.locus_class.empty();
  if (track_cls) {
    lp.locus_class.assign(m, 0);
    ld_init_xz_mask(src, lp.nw, lp.hetero_mask, lp.n_hetero_xz);
  }
  const std::size_t nw = lp.nw;
  #pragma omp parallel for num_threads(ncores) schedule(dynamic, 256)
  for (std::size_t l = 0; l < m; l++) {
    ld_pack_locus(src, l0 + l, nw, lp.planes.data() + l * 3 * nw,
                  lp.n_valid[l], lp.sum[l], lp.ssq[l]);
    if (track_cls) lp.locus_class[l] = src.locus_class[l0 + l];
  }
  return lp;
}

// all the loci of colInd (see ld_source())
static LdPlanes ld_pack(
    Environment BM, const IntegerVector& rowInd, const IntegerVector& colInd,
    int ncores, bool pseudo,
    Rcpp::Nullable<IntegerVector> locus_class = R_NilValue,
    Rcpp::Nullable<IntegerMatrix> indiv_mode = R_NilValue) {
  const LdSource src = ld_source(BM, rowInd, colInd, pseudo, locus_class,
                                 indiv_mode);
  return ld_pack(src, 0, src.cols.size(), ncores);
}

/******************************************************************************/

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
// pseudohaploid, diploid and mixed individuals alike. On X/Z (cls == 1),
// heterogametic individuals carry a single chromosome coded 0/2 whose
// covariance estimates 4 D and variance 4 p (1 - p), so scaling the expected
// variance by (nj + n_h) / nj accounts for the n_h shared heterogametic
// individuals exactly (and reduces to exact sample variance when n_h == nj).
PW_ALWAYS_INLINE LdR2 ld_r2_body(const uint64_t* a, const uint64_t* b,
                                 std::size_t nw, bool complete,
                                 int64_t n_a, int64_t s_a, int64_t q_a,
                                 int64_t s_b, int64_t q_b, bool pseudo,
                                 uint8_t cls_a = 0, uint8_t cls_b = 0,
                                 const uint64_t* hetero_mask = nullptr,
                                 int64_t n_hetero_xz = 0) {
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
  const bool pseudo_a = pseudo && cls_a < 2;
  const bool pseudo_b = pseudo && cls_b < 2;
  if (pseudo_a || pseudo_b) {
    double xz_scale = 1.0;
    if (((pseudo_a && cls_a == 1) || (pseudo_b && cls_b == 1)) &&
        hetero_mask != nullptr && nj > 0) {
      int64_t n_h = n_hetero_xz;
      if (!complete) {
        n_h = 0;
        for (std::size_t w = 0; w < nw; w++) {
          n_h += ld_pop(a[w] & b[w] & hetero_mask[w]);
        }
      }
      xz_scale = static_cast<double>(nj + n_h) / static_cast<double>(nj);
    }
    double var_x = pseudo_a
      ? (0.5 * static_cast<double>(sx * (2 * nj - sx)))
      : static_cast<double>(nj * sxx - sx * sx);
    if (pseudo_a && cls_a == 1) var_x *= xz_scale;
    double var_y = pseudo_b
      ? (0.5 * static_cast<double>(sy * (2 * nj - sy)))
      : static_cast<double>(nj * syy - sy * sy);
    if (pseudo_b && cls_b == 1) var_y *= xz_scale;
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
 */
template <bool Ring>
PW_ALWAYS_INLINE LdR2 ld_r2(const LdPlanesT<Ring>& lp, std::size_t ka,
                            std::size_t kb, int64_t n) {
  const std::size_t sa = lp.slot(ka), sb = lp.slot(kb);
  const bool complete = lp.n_valid[sa] == n && lp.n_valid[sb] == n;
  if (!lp.pseudo || lp.locus_class.empty()) {
    return ld_r2_body(lp.locus(ka), lp.locus(kb), lp.nw, complete,
                      lp.n_valid[sa], lp.sum[sa], lp.ssq[sa], lp.sum[sb],
                      lp.ssq[sb], lp.pseudo);
  }
  const uint8_t cls_a = lp.locus_class[sa];
  const uint8_t cls_b = lp.locus_class[sb];
  const uint64_t* hm = lp.hetero_mask.empty() ? nullptr : lp.hetero_mask.data();
  return ld_r2_body(lp.locus(ka), lp.locus(kb), lp.nw, complete,
                    lp.n_valid[sa], lp.sum[sa], lp.ssq[sa], lp.sum[sb],
                    lp.ssq[sb], true, cls_a, cls_b, hm, lp.n_hetero_xz);
}

/******************************************************************************/

/**
 * @brief r^2 of given pairs of loci (for tests, and checks against PLINK's
 *   --r2).
 */
// [[Rcpp::export]]
List ld_r2_pairs_cpp(Environment BM,
                     const IntegerVector& rowInd,
                     const IntegerVector& colInd,
                     const IntegerMatrix& pairs,
                     bool pseudohaploid = false,
                     Rcpp::Nullable<IntegerVector> locus_class = R_NilValue,
                     Rcpp::Nullable<IntegerMatrix> indiv_mode = R_NilValue) {
  if (pairs.nrow() != 2) {
    Rcpp::stop("pairs should be a 2-row matrix.");
  }
  LdPlanes lp = ld_pack(BM, rowInd, colInd, 1, pseudohaploid, locus_class,
                        indiv_mode);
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
 * @brief Clumping of each chromosome, as bigsnpr's clumping_chr()
 *   (src/clumping.cpp, GPL-3, Florian Prive), with r^2 over the individuals
 *   genotyped at both loci.
 */
// [[Rcpp::export]]
IntegerVector ld_clump_cpp(
    Environment BM,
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
    bool pseudohaploid = false,
    Rcpp::Nullable<IntegerVector> locus_class = R_NilValue,
    Rcpp::Nullable<IntegerMatrix> indiv_mode = R_NilValue) {
  const int m = colInd.size();
  if (TYPEOF(pos) != INTSXP && TYPEOF(pos) != REALSXP) {
    Rcpp::stop("pos should be a numeric vector.");
  }
  if (ordInd.size() != m || Rf_xlength(pos) != m) {
    Rcpp::stop("ordInd and pos should have one value per locus.");
  }
  if (min_shared < 2) {
    Rcpp::stop("min_shared should be at least 2.");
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
  // range, and rank its inverse (rank[ordInd[k]] = k, 1-based)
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
#ifndef _OPENMP
  ncores = 1;
#endif
  const LdSource src = ld_source(BM, rowInd, colInd, pseudohaploid,
                                 locus_class, indiv_mode);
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
  const int* p_size = chrom_size.begin();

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

  // nothing is allocated in the parallel regions below
  std::vector<std::vector<int>> to_check(ncores);

  // large chromosomes, one after the other, each with all the threads
  for (const int c : large) {
    const int l0 = chrom_start[c], mc = chrom_size[c];
    const LdPlanes lp = ld_pack(src, l0, mc, ncores);
    std::vector<double> cpos(mc);
    for (int l = 0; l < mc; l++) cpos[l] = lpos[l0 + l];
    const int* c_rank = rank.data() + l0;
    int* c_keep = keep.data() + l0;
    for (int th = 0; th < ncores; th++) {
      if (to_check[th].size() < static_cast<std::size_t>(mc)) {
        to_check[th].resize(mc);
      }
    }
    // the loci in order of importance, taken one at a time by the threads
    // (see ld_clump_next())
    int next_k = 0;
    #pragma omp parallel num_threads(ncores)
    {
#ifdef _OPENMP
      int* ind_to_check = to_check[omp_get_thread_num()].data();
#else
      int* ind_to_check = to_check[0].data();
#endif
      for (int k = ld_clump_next(&next_k); k < mc;
           k = ld_clump_next(&next_k)) {
        const int j0 = p_ord[l0 + k] - 1 - l0;
        ld_clump_locus(j0, mc, lp, n, c_rank, cpos.data(), size, thr,
                       min_shared, remove_insufficient, c_keep, ind_to_check,
                       decide);
      }
    }
    Rcpp::checkUserInterrupt();
  }

  // small chromosomes, in parallel, each on one thread
  int stop_flag = 0, n_threads_done = 0;
  if (!small.empty()) {
    std::size_t max_small = 0;
    for (const int c : small) {
      max_small = std::max(max_small, static_cast<std::size_t>(chrom_size[c]));
    }
    std::vector<LdPlanes> small_lp(ncores);
    std::vector<std::vector<double>> small_pos(ncores);
    for (int th = 0; th < ncores; th++) {
      small_lp[th].nw = nw;
      small_lp[th].pseudo = src.pseudo;
      small_lp[th].planes.resize(max_small * 3 * nw);
      small_lp[th].n_valid.resize(max_small);
      small_lp[th].sum.resize(max_small);
      small_lp[th].ssq.resize(max_small);
      if (src.pseudo && !src.locus_class.empty()) {
        small_lp[th].locus_class.resize(max_small);
        ld_init_xz_mask(src, nw, small_lp[th].hetero_mask,
                        small_lp[th].n_hetero_xz);
      }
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
        const int l0 = chrom_start[c], mc = p_size[c];
        for (int l = 0; l < mc; l++) {
          ld_pack_locus(src, l0 + l, nw, lp.planes.data() + l * 3 * nw,
                        lp.n_valid[l], lp.sum[l], lp.ssq[l]);
          if (!lp.locus_class.empty()) {
            lp.locus_class[l] = src.locus_class[l0 + l];
          }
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
  Rcpp::checkUserInterrupt();
  return IntegerVector(keep.begin(), keep.end());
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
  auto enter = [](std::size_t, std::size_t) { return true; };
  auto stop = []() {
    Rcpp::checkUserInterrupt();
    return false;
  };
  return ld_prune_body(lp, enter, stop, n, m, pos, window_size, window_kb,
                       step, thr, maf, min_shared, remove_insufficient,
                       pruned, live, start_arr);
}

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

// Pruning of a chromosome on one thread of a parallel region, packing its
// loci into a ring buffer as they enter the window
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
  const std::size_t nw = ring.nw;
  ring.mask = (slots == m) ? ~static_cast<std::size_t>(0) : slots - 1;
  std::fill(live.begin(), live.begin() + slots + 1, 0);
  std::fill(start_arr.begin(), start_arr.begin() + slots + 1, 0);
  auto enter = [&](std::size_t l, std::size_t ws) {
    if (l - ws >= slots) return false;
    const std::size_t s = l & ring.mask;
    ld_pack_locus(src, l0 + l, nw, ring.planes.data() + s * 3 * nw,
                  ring.n_valid[s], ring.sum[s], ring.ssq[s]);
    if (!ring.locus_class.empty()) {
      ring.locus_class[s] = src.locus_class[l0 + l];
    }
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
 */
// [[Rcpp::export]]
IntegerVector ld_prune_cpp(
    Environment BM,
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
    bool pseudohaploid = false,
    Rcpp::Nullable<IntegerVector> locus_class = R_NilValue,
    Rcpp::Nullable<IntegerMatrix> indiv_mode = R_NilValue) {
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
  if (min_shared < 2) {
    Rcpp::stop("min_shared should be at least 2.");
  }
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
#ifndef _OPENMP
  ncores = 1;
#endif
  const LdSource src = ld_source(BM, rowInd, colInd, pseudohaploid,
                                 locus_class, indiv_mode);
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
#ifdef PW_X86_POPCNT
  const bool use_popcnt = pw_cpu_has_popcnt();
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
    std::vector<std::size_t> order(n_chrom);
    for (std::size_t c = 0; c < n_chrom; c++) order[c] = c;
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t a, std::size_t b) {
                       return p_size[a] > p_size[b];
                     });
    std::vector<LdRing> rings(ncores);
    std::vector<std::vector<std::size_t>> lives(ncores), starts(ncores);
    for (int th = 0; th < ncores; th++) {
      rings[th].nw = nw;
      rings[th].pseudo = src.pseudo;
      rings[th].planes.resize(max_slots * 3 * nw);
      rings[th].n_valid.resize(max_slots);
      rings[th].sum.resize(max_slots);
      rings[th].ssq.resize(max_slots);
      if (src.pseudo && !src.locus_class.empty()) {
        rings[th].locus_class.resize(max_slots);
        ld_init_xz_mask(src, nw, rings[th].hetero_mask, rings[th].n_hetero_xz);
      }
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
    Rcpp::checkUserInterrupt();
  } else {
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
  for (std::size_t c = 0; c < n_chrom; c++) {
    const std::size_t l0 = p_start[c], mc = p_size[c];
    for (std::size_t l = l0; l < l0 + mc; l++) keep[l] = !pruned[l];
  }
  return keep;
}
