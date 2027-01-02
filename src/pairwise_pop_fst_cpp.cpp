/******************************************************************************/

#include "fbm_byte_acc.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <string>

/******************************************************************************/
// The functions for a single locus are always inlined, so that the loops over
// loci that call them can be vectorised (see pairwise_fst_blocks())
#if defined(__GNUC__)
#define FST_ALWAYS_INLINE inline __attribute__((always_inline))
#else
#define FST_ALWAYS_INLINE inline
#endif

// No fused multiply-adds (FMA) in the arithmetic of Fst. Where the target
// has FMA instructions (e.g. GCC 15 on Ubuntu 26.04, which targets x86-64-v3
// by default, or aarch64), compilers may fuse a product with the addition
// that uses it ("contraction"), which skips the rounding of the product.
// GCC contracts across statements by default (-ffp-contract=fast), and
// chooses the product to fuse separately in each copy of a loop: in
// fst_hudson_num_den(), GCC 15 fused fa2 * fr1 in the vectorised loop and
// fa1 * fr2 in its scalar epilogue, so the results of a locus depended on
// the block size (whether the locus fell in the vector or the scalar part),
// as did those of the paths for Nei87 and WC84 (see pairwise_fst_blocks()).
// Without contraction, every operation is rounded as written, so all the
// copies and paths give the same results, on every platform. For GCC, the
// optimize attribute sets -ffp-contract=off for pairwise_fst_blocks() only:
// the per-locus functions and the callbacks are inlined into it and
// compiled with its options (as are its OpenMP regions), while a function
// with the attribute is not inlined into callers without it, so a pragma
// for the whole file would stop, e.g., the callback of fst_block_terms()
// being inlined into block_sums(). The terms stored by fst_block_terms()
// have no product to fuse (each product is stored). Clang contracts only
// within an expression by default, and the standard pragma below turns
// that off too. (-ffp-contract=off in Makevars would not be portable.)
#if defined(__GNUC__) && !defined(__clang__)
#define FST_NO_FP_CONTRACT __attribute__((optimize("fp-contract=off")))
#else
#define FST_NO_FP_CONTRACT
#endif
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

/******************************************************************************/
// Numerator and denominator of pairwise Fst at a single locus, for each
// method. The arithmetic follows, operation by operation, the previous
// vectorised implementations (one loop over all loci per pair of
// populations), so that results are unchanged.

// Hudson's formulation (Bhatia et al 2013); h1 and h2 are the precomputed
// within population terms (freq_alt * freq_ref) / (n - 1)
FST_ALWAYS_INLINE void fst_hudson_num_den(double fa1, double fr1, double h1,
                                          double fa2, double fr2, double h2,
                                          double& num, double& den) {
  double diff = fa1 - fa2;
  num = diff * diff - h1 - h2;
  den = fa1 * fr2 + fa2 * fr1;
}

// Nei 1987 (as in hierfstat::pairwise.neifst()) and Weir and Cockerham
// 1984 (as in hierfstat::pairwise.WCfst()).
//
// Each locus of a pair needs several divisions, which dominate the cost when
// there are many pairs of populations. The terms that depend on a single
// population (e.g. 1 / n, the squared frequencies) are computed once per
// population and locus (see pairwise_fst_blocks()), and the arithmetic of
// each pair is split into the terms that depend only on the sample sizes of
// the two populations (fst_nei87_n_terms(), fst_wc84_n_terms()) and those
// that depend on the frequencies (fst_nei87_num_den(), fst_wc84_num_den()).
// Every value is computed with the same operations, in the same order and on
// the same values as in the original formulae (a loop over the two
// populations), so results are identical to the last bit. Some divisions are
// replaced by exact equivalents: a division by a constant power of two by a
// multiplication (x / 2.0 and x * 0.5 give the same double), and Nei87's
// mHo / (2 * mn * np) by half of mHo / (2 * mn), as np = 2 (scaling by a
// power of two commutes with rounding, except for subnormal numbers, which
// these ratios of counts never are). Sample sizes are counts (never NaN), so
// both populations always count as valid in the original loops (np = r = 2).

// Nei87, terms that depend only on the sample sizes: inv1 and inv2 are
// 1 / (n / 2), the inverse of the number of individuals of each population
// (n is the number of valid alleles); returns 2 * mn and mn / (mn - 1),
// where mn is the harmonic mean of the numbers of individuals
template <bool CHECK_N = true>
FST_ALWAYS_INLINE void fst_nei87_n_terms(double inv1, double inv2,
                                         double& two_mn, double& mn_ratio) {
  // the original sums 1 / n_pair over the valid populations (both, as n is
  // never NaN), starting from 0 (0 + x is x, as x > 0), and sets mn to NA if
  // the sum is not positive, which never happens (1 / n_pair is positive,
  // or infinite if n = 0)
  double inv_nsum = inv1 + inv2;
  double mn = 2.0 / inv_nsum;
  if (CHECK_N) {
    constexpr double qnan = std::numeric_limits<double>::quiet_NaN();
    double d_mn1 = (mn > 1.0) ? (mn - 1.0) : qnan;
    mn_ratio = mn / d_mn1;
  } else {
    mn_ratio = mn / (mn - 1.0);
  }
  two_mn = 2.0 * mn;
}

// Nei87, numerator and denominator from the terms of each population (ho
// the observed heterozygosity, fa and fr the alternative and reference
// allele frequencies, fa_sq and fr_sq their squares) and the sample size
// terms of the pair (see fst_nei87_n_terms())
FST_ALWAYS_INLINE void fst_nei87_num_den(double ho1, double fa1, double fr1,
                                         double fa_sq1, double fr_sq1,
                                         double ho2, double fa2, double fr2,
                                         double fa_sq2, double fr_sq2,
                                         double two_mn, double mn_ratio,
                                         double& num, double& den) {
  // mean observed heterozygosity (over the np = 2 populations)
  double mHo = (ho1 + ho2) / 2.0;
  // mean sum of squared frequencies
  double sp2a = fa_sq1 + fa_sq2;
  double sp2r = fr_sq1 + fr_sq2;
  double sp2 = sp2a + sp2r;
  double msp2 = sp2 / 2.0;
  // squared mean frequencies
  double freqAm = (fa1 + fa2) / 2.0;
  double freqRm = (fr1 + fr2) / 2.0;
  double mp2 = freqAm * freqAm + freqRm * freqRm;
  // mHo / (2 * mn), used twice: the original also divides mHo by
  // 2 * mn * np, which is this value divided by 2 (exactly)
  double ho_term = mHo / two_mn;
  double mHs = mn_ratio * (1.0 - msp2 - ho_term);
  // mn * np is 2 * mn
  double Ht = 1.0 - mp2 + mHs / two_mn - ho_term / 2.0;
  double Dst = Ht - mHs;
  // np / (np - 1) is 2
  double Dstp = 2.0 * Dst;
  double Htp = mHs + Dstp;
  num = Dstp;
  den = Htp;
}

// WC84, terms that depend only on the sample sizes: n1 and n2 are the
// numbers of individuals (n / 2, where n is the number of valid alleles),
// n_sq1 and n_sq2 their squares; returns their sum, their mean n_bar,
// n_bar / n_c, 1 / (n_bar - 1), n_bar / (n_bar - 1) and
// (2 * n_bar - 1) / (4 * n_bar)
template <bool CHECK_N = true>
FST_ALWAYS_INLINE void fst_wc84_n_terms(double n1, double n2, double n_sq1,
                                        double n_sq2, double& sum_n,
                                        double& n_bar, double& nbar_nc,
                                        double& inv_nbar1, double& nbar_nbar1,
                                        double& h_coef) {
  // the original sums over the r = 2 populations, starting from 0 (0 + x is
  // x, as x >= 0)
  sum_n = n1 + n2;
  double sum_sq = n_sq1 + n_sq2;
  n_bar = sum_n / 2.0;
  // (r - 1) is 1
  double n_c = sum_n - sum_sq / sum_n;
  nbar_nc = n_bar / n_c;
  if (CHECK_N) {
    constexpr double qnan = std::numeric_limits<double>::quiet_NaN();
    double d_nbar1 = (n_bar > 1.0) ? (n_bar - 1.0) : qnan;
    inv_nbar1 = 1.0 / d_nbar1;
    nbar_nbar1 = n_bar / d_nbar1;
  } else {
    inv_nbar1 = 1.0 / (n_bar - 1.0);
    nbar_nbar1 = n_bar / (n_bar - 1.0);
  }
  h_coef = (2.0 * n_bar - 1.0) / (4.0 * n_bar);
}

// WC84, numerator and denominator from the terms of each population (n the
// number of individuals, p the alternative allele frequency, pn = p * n and
// hn = h * n, where h is the observed heterozygosity) and the sample size
// terms of the pair (see fst_wc84_n_terms())
FST_ALWAYS_INLINE void fst_wc84_num_den(double n1, double p1, double pn1,
                                        double hn1, double n2, double p2,
                                        double pn2, double hn2, double sum_n,
                                        double n_bar, double nbar_nc,
                                        double inv_nbar1, double nbar_nbar1,
                                        double h_coef, double& num,
                                        double& den) {
  // means weighted by sample size
  double p_bar = (pn1 + pn2) / sum_n;
  double h_bar = (hn1 + hn2) / sum_n;
  double diff1 = p1 - p_bar;
  double diff2 = p2 - p_bar;
  double sum_sq_diff = diff1 * diff1 * n1 + diff2 * diff2 * n2;
  // (r - 1) is 1, and (r - 1) / r is 0.5
  double s2 = sum_sq_diff / n_bar;
  double a = nbar_nc * (s2 -
    inv_nbar1 * (p_bar * (1 - p_bar) - 0.5 * s2 - h_bar / 4.0));
  double b = nbar_nbar1 *
    (p_bar * (1 - p_bar) - 0.5 * s2 - h_coef * h_bar);
  double c = h_bar / 2.0;
  num = a;
  den = a + b + c;
}

// Nei87 and WC84 at locus jj of a pair, from the terms of its two groups
// (t1 and t2, whose terms are ts elements apart, as stored by
// pairwise_fst_blocks())
template <bool CHECK_N = true>
FST_ALWAYS_INLINE void fst_nei87_locus(const double* t1, const double* t2,
                                       size_t ts, size_t jj, double& num,
                                       double& den) {
  double two_mn, mn_ratio;
  fst_nei87_n_terms<CHECK_N>(t1[jj], t2[jj], two_mn, mn_ratio);
  fst_nei87_num_den(t1[ts + jj], t1[2 * ts + jj], t1[3 * ts + jj],
                    t1[4 * ts + jj], t1[5 * ts + jj],
                    t2[ts + jj], t2[2 * ts + jj], t2[3 * ts + jj],
                    t2[4 * ts + jj], t2[5 * ts + jj],
                    two_mn, mn_ratio, num, den);
}

template <bool CHECK_N = true>
FST_ALWAYS_INLINE void fst_wc84_locus(const double* t1, const double* t2,
                                      size_t ts, size_t jj, double& num,
                                      double& den) {
  double sum_n, n_bar, nbar_nc, inv_nbar1, nbar_nbar1, h_coef;
  fst_wc84_n_terms<CHECK_N>(t1[jj], t2[jj], t1[ts + jj], t2[ts + jj], sum_n,
                            n_bar, nbar_nc, inv_nbar1, nbar_nbar1, h_coef);
  fst_wc84_num_den(t1[jj], t1[2 * ts + jj], t1[3 * ts + jj], t1[4 * ts + jj],
                   t2[jj], t2[2 * ts + jj], t2[3 * ts + jj], t2[4 * ts + jj],
                   sum_n, n_bar, nbar_nc, inv_nbar1, nbar_nbar1, h_coef,
                   num, den);
}

/******************************************************************************/
// Helpers to check the arguments shared by the exported functions

// convert the name of the method to an integer id
inline int fst_method_id(std::string method) {
  if (method == "Hudson") {
    return 0;
  } else if (method == "Nei87") {
    return 1;
  } else if (method == "WC84") {
    return 2;
  }
  stop("method should be one of 'Hudson', 'Nei87' or 'WC84'");
  return -1; // never reached
}

// the number of terms stored for each group and locus by each method (see
// pairwise_fst_blocks())
inline size_t fst_n_group_terms(int method_id) {
  if (method_id == 0) {
    return 3; // Hudson
  } else if (method_id == 1) {
    return 6; // Nei87
  }
  return 5; // WC84
}

// convert the pairs of groups to 0-based indices, checking them
inline void fst_pairs(const IntegerMatrix& pairwise_combn, size_t ngroups,
                      std::vector<int>& pop1, std::vector<int>& pop2) {
  size_t n_combn = pairwise_combn.ncol();
  pop1.resize(n_combn);
  pop2.resize(n_combn);
  for (size_t k = 0; k < n_combn; k++) {
    pop1[k] = pairwise_combn(0, k) - 1;
    pop2[k] = pairwise_combn(1, k) - 1;
    if (pop1[k] < 0 || pop2[k] < 0 || (size_t) pop1[k] >= ngroups ||
        (size_t) pop2[k] >= ngroups) {
      stop("pairwise_combn should contain group indices between 1 and ngroups");
    }
  }
}

/******************************************************************************/
// Summarise the nb loci of a block starting at locus j0 by group (in
// parallel, with GroupedSummariesDipPseudo::block_sums()), and store the
// terms of each group that method METHOD needs (see fst_n_group_terms()) in
// b_terms (term t of group g at locus jj of the block in element
// [(g * n_terms + t) * ts + jj]).
template <int METHOD>
void fst_block_terms(const GroupedSummariesDipPseudo& summ, size_t j0,
                     size_t nb, int ncores, size_t ts, size_t n_terms,
                     double* b_terms) {
  size_t ngroups = summ.ngroups();
  summ.block_sums(j0, nb, ncores, [&]() {
    return [&](size_t jj, const double* alt_sum, const double* n_alleles,
               const double* het2) {
      for (size_t g = 0; g < ngroups; g++) {
        // the terms of group g at this locus (one every ts elements)
        double* t = b_terms + g * n_terms * ts + jj;
        double freq_alt = alt_sum[g] / n_alleles[g];
        double freq_ref = 1 - freq_alt;
        if (METHOD == 0) {
          // Hudson: the frequencies and the within population term
          // (freq_alt * freq_ref) / (n - 1)
          t[0] = freq_alt;
          t[ts] = freq_ref;
          double d_nal1 = (n_alleles[g] > 1.0) ? (n_alleles[g] - 1.0) : R_NaN;
          t[2 * ts] = (freq_alt * freq_ref) / d_nal1;
        } else if (METHOD == 1) {
          // Nei87: the inverse of the number of individuals, the observed
          // heterozygosity, the frequencies and their squares
          t[0] = 1.0 / (n_alleles[g] / 2.0);
          t[ts] = het2[g] / n_alleles[g];
          t[2 * ts] = freq_alt;
          t[3 * ts] = freq_ref;
          t[4 * ts] = freq_alt * freq_alt;
          t[5 * ts] = freq_ref * freq_ref;
        } else {
          // WC84: the number of individuals and its square, the frequency,
          // and the frequency and the observed heterozygosity multiplied by
          // the number of individuals
          double n_ind = n_alleles[g] / 2.0;
          t[0] = n_ind;
          t[ts] = n_ind * n_ind;
          t[2 * ts] = freq_alt;
          t[3 * ts] = freq_alt * n_ind;
          t[4 * ts] = (het2[g] / n_alleles[g]) * n_ind;
        }
      }
    };
  });
}

/******************************************************************************/

/**
 * @brief Numerators and denominators of pairwise Fst for all pairs of
 *   groups, in a single pass over the FBM.
 *
 * @details Loci are processed in blocks of `block_size` loci: for each
 *   block, we first summarise the genotypes of each group (in parallel over
 *   loci, with GroupedSummariesDipPseudo::block_sums()), storing the terms
 *   of each group that the method needs (see fst_n_group_terms(): e.g. the
 *   frequencies and the within-group term for Hudson; for Nei87 and WC84,
 *   also the terms derived from the sample size, such as 1 / n, so that
 *   they are computed once per group rather than once per pair), and then
 *   compute the numerator and denominator of Fst for every pair of groups
 *   (in parallel over pairs), with the method's formula (Hudson: Bhatia et
 *   al. 2013; Nei87: Nei 1987, as hierfstat::pairwise.neifst(); WC84: Weir
 *   & Cockerham 1984, as hierfstat::pairwise.WCfst()). For Nei87 and WC84,
 *   most divisions are in the terms that depend only on the sample sizes of
 *   the two groups, which are the same at most loci: these terms are
 *   computed once per pair and block for the most common sample size of
 *   each group, and again only at the loci where a sample size differs
 *   (unless there are many such loci, e.g. with much missing data). Loci
 *   are processed with SIMD instructions where possible. Every value is
 *   computed with the same operations on the same values as in the
 *   original formulae, without fused multiply-adds (see FST_NO_FP_CONTRACT),
 *   so results are identical whatever the path, the block size and the
 *   number of cores. For each pair, consume(k, j0, nb, num, den) is then
 *   called with the numerators and denominators of the nb loci of the
 *   block (starting at locus j0); as each pair is handled by a
 *   single thread, and blocks are processed in order, consume() sees the
 *   loci of each pair in order, so sums accumulated by it do not depend on
 *   the number of cores or on the block size. Memory use is limited to the
 *   block summaries, as we never store the full loci x groups summaries.
 *
 *   References: Bhatia G, Patterson N, Sankararaman S, Price AL (2013)
 *   Estimating and interpreting FST: the impact of rare variants. Genome
 *   Res 23:1514-1521. Nei M (1987) Molecular Evolutionary Genetics. Weir BS,
 *   Cockerham CC (1984) Estimating F-statistics for the analysis of
 *   population structure. Evolution 38:1358-1370.
 * @param summ the summaries of the genotypes by group
 * @param pop1,pop2 the (0-based) groups of each pair
 * @param method_id the method (see fst_method_id())
 * @param block_size the number of loci in each block
 * @param ncores the number of OpenMP threads
 * @param consume callback consume(k, j0, nb, num, den) for pair k and the
 *   nb loci of a block starting at locus j0
 */
template <class Consumer>
FST_NO_FP_CONTRACT
void pairwise_fst_blocks(const GroupedSummariesDipPseudo& summ,
                         const std::vector<int>& pop1,
                         const std::vector<int>& pop2,
                         int method_id,
                         double block_size,
                         int ncores,
                         Consumer consume) {
  size_t m = summ.ncol(); // number of loci
  size_t ngroups = summ.ngroups();
  size_t n_combn = pop1.size();
  const int n_threads = omp_n_threads(ncores);

  // per-group terms of the current block of loci (see fst_n_group_terms()):
  // the terms of each group are contiguous, and each term is stored for the
  // loci of the block (i.e. element [(g * n_terms + t) * ts + jj] is term t
  // of group g, locus jj of the block)
  size_t n_terms = fst_n_group_terms(method_id);
  size_t bs = sanitize_block_size(
    block_size, m, false,
    std::max<size_t>(1, 4000000 / std::max<size_t>(ngroups * n_terms, 1)));
  // the terms of a group are ts = bs + 8 doubles apart (one cache line more
  // than a block), so that they do not all map to the same cache sets
  size_t ts = bs + 8;
  std::unique_ptr<double[]> b_terms(new double[ngroups * n_terms * ts]);
  // for Nei87 and WC84, the reference sample size term of each group in the
  // block, its worst-case bound across the block (max 1/n for Nei87, min n
  // for WC84) to enable branchless SIMD when every locus satisfies mn > 1 /
  // n_bar > 1, and the loci where the sample size differs (see below)
  std::vector<double> ref_size(ngroups);
  std::vector<double> bound_size(ngroups);
  std::vector<std::vector<size_t> > other_loci(ngroups);
  const size_t pair_stride = pad_cache_line<double>(bs);
  std::unique_ptr<double[]> num_buf(
    new double[static_cast<size_t>(n_threads) * pair_stride]);
  std::unique_ptr<double[]> den_buf(
    new double[static_cast<size_t>(n_threads) * pair_stride]);

  for (size_t j0 = 0; j0 < m; j0 += bs) {
    // number of loci in this block
    size_t nb = std::min(bs, m - j0);

    // summarise each locus in the block by group (in parallel), and store
    // the terms of each group at locus j0 + jj from its sums (one
    // instantiation per method, so that the callback stays small enough to
    // be inlined into the loop over loci)
    if (method_id == 0) {
      fst_block_terms<0>(summ, j0, nb, n_threads, ts, n_terms, b_terms.get());
    } else if (method_id == 1) {
      fst_block_terms<1>(summ, j0, nb, n_threads, ts, n_terms, b_terms.get());
    } else {
      fst_block_terms<2>(summ, j0, nb, n_threads, ts, n_terms, b_terms.get());
    }

    // now compute fst for each pair of groups
#pragma omp parallel num_threads(n_threads)
{
    const size_t tid = omp_thread_id();
    double* p_num = num_buf.get() + tid * pair_stride;
    double* p_den = den_buf.get() + tid * pair_stride;

    if (method_id != 0) {
      // Nei87 and WC84: the terms of a pair that depend only on the sample
      // sizes take most of the divisions, and sample sizes are the same at
      // most loci (all those with no missing genotypes). For each group, we
      // find the sample size of most loci of the block (term 0 is a
      // function of the sample size; Boyer-Moore majority vote), and the
      // loci where it differs: pairs then compute the sample size terms
      // once for these reference sizes, and again only at the loci listed
      // for either group (see below)
#pragma omp for
      for (size_t g = 0; g < ngroups; g++) {
        const double* t0 = &b_terms[g * n_terms * ts];
        double cand = t0[0];
        double bnd = t0[0];
        size_t votes = 0;
        for (size_t jj = 0; jj < nb; jj++) {
          double v = t0[jj];
          if (method_id == 1) {
            if (v > bnd) bnd = v;
          } else {
            if (v < bnd) bnd = v;
          }
          if (votes == 0) {
            cand = v;
            votes = 1;
          } else if (v == cand) {
            votes++;
          } else {
            votes--;
          }
        }
        ref_size[g] = cand;
        bound_size[g] = bnd;
        other_loci[g].clear();
        for (size_t jj = 0; jj < nb; jj++) {
          if (t0[jj] != cand) other_loci[g].push_back(jj);
        }
      }
      // (implicit barrier: every group is done before the pairs start)
    }

    // each pair is handled by a single thread
#pragma omp for schedule(dynamic, 1)
    for (size_t k = 0; k < n_combn; k++) {
      // the terms of the two groups of the pair
      const double* t1 = &b_terms[pop1[k] * n_terms * ts];
      const double* t2 = &b_terms[pop2[k] * n_terms * ts];
      // loci where the sample size of either group differs from its
      // reference size
      const std::vector<size_t>& other1 = other_loci[pop1[k]];
      const std::vector<size_t>& other2 = other_loci[pop2[k]];
      // use the terms of the reference sizes unless more than an eighth of
      // the loci would need to be computed again (each locus then costs
      // about twice as much)
      bool use_ref = (other1.size() + other2.size()) <= nb / 8;
      if (method_id == 0) {
#pragma omp simd
        for (size_t jj = 0; jj < nb; jj++) {
          fst_hudson_num_den(t1[jj], t1[ts + jj], t1[2 * ts + jj],
                             t2[jj], t2[ts + jj], t2[2 * ts + jj],
                             p_num[jj], p_den[jj]);
        }
      } else if (method_id == 1 && use_ref) {
        // the sample size terms of the reference sizes, used at every locus
        // (loci are independent, so they are processed with SIMD
        // instructions, which give the same results)
        double two_mn, mn_ratio;
        fst_nei87_n_terms(ref_size[pop1[k]], ref_size[pop2[k]], two_mn,
                          mn_ratio);
#pragma omp simd
        for (size_t jj = 0; jj < nb; jj++) {
          fst_nei87_num_den(t1[ts + jj], t1[2 * ts + jj], t1[3 * ts + jj],
                            t1[4 * ts + jj], t1[5 * ts + jj],
                            t2[ts + jj], t2[2 * ts + jj], t2[3 * ts + jj],
                            t2[4 * ts + jj], t2[5 * ts + jj],
                            two_mn, mn_ratio, p_num[jj], p_den[jj]);
        }
        // then computed again where a sample size differs (a locus listed
        // for both groups is computed twice, with the same result)
        for (size_t jj : other1) {
          fst_nei87_locus(t1, t2, ts, jj, p_num[jj], p_den[jj]);
        }
        for (size_t jj : other2) {
          fst_nei87_locus(t1, t2, ts, jj, p_num[jj], p_den[jj]);
        }
      } else if (method_id == 1) {
        // the sample size terms of every locus
        if (bound_size[pop1[k]] + bound_size[pop2[k]] < 2.0) {
#pragma omp simd
          for (size_t jj = 0; jj < nb; jj++) {
            fst_nei87_locus<false>(t1, t2, ts, jj, p_num[jj], p_den[jj]);
          }
        } else {
          for (size_t jj = 0; jj < nb; jj++) {
            fst_nei87_locus<true>(t1, t2, ts, jj, p_num[jj], p_den[jj]);
          }
        }
      } else if (use_ref) {
        // WC84, as Nei87 above
        double sum_n, n_bar, nbar_nc, inv_nbar1, nbar_nbar1, h_coef;
        double n1 = ref_size[pop1[k]], n2 = ref_size[pop2[k]];
        fst_wc84_n_terms(n1, n2, n1 * n1, n2 * n2, sum_n, n_bar, nbar_nc,
                         inv_nbar1, nbar_nbar1, h_coef);
#pragma omp simd
        for (size_t jj = 0; jj < nb; jj++) {
          fst_wc84_num_den(t1[jj], t1[2 * ts + jj], t1[3 * ts + jj],
                           t1[4 * ts + jj],
                           t2[jj], t2[2 * ts + jj], t2[3 * ts + jj],
                           t2[4 * ts + jj],
                           sum_n, n_bar, nbar_nc, inv_nbar1, nbar_nbar1,
                           h_coef, p_num[jj], p_den[jj]);
        }
        for (size_t jj : other1) {
          fst_wc84_locus(t1, t2, ts, jj, p_num[jj], p_den[jj]);
        }
        for (size_t jj : other2) {
          fst_wc84_locus(t1, t2, ts, jj, p_num[jj], p_den[jj]);
        }
      } else {
        if (bound_size[pop1[k]] + bound_size[pop2[k]] > 2.0) {
#pragma omp simd
          for (size_t jj = 0; jj < nb; jj++) {
            fst_wc84_locus<false>(t1, t2, ts, jj, p_num[jj], p_den[jj]);
          }
        } else {
          for (size_t jj = 0; jj < nb; jj++) {
            fst_wc84_locus<true>(t1, t2, ts, jj, p_num[jj], p_den[jj]);
          }
        }
      }
      consume(k, j0, nb, p_num, p_den);
    }
}
  }
}

/******************************************************************************/
// Compute pairwise Fst for all pairs of groups, in a single pass over the FBM
// (see pairwise_fst_blocks()).
//
// method: one of "Hudson", "Nei87" or "WC84"
// pairwise_combn: a 2 x n_pairs matrix of (1-based) group indices
// by_locus: should Fst for each locus be returned?
// return_num_dem: should the numerator and denominator for each locus be
//   returned (instead of Fst by locus and the genome-wide estimate)?

// [[Rcpp::export]]
List pairwise_pop_fst_cpp(Environment BM,
                          const IntegerVector& rowInd,
                          const IntegerVector& colInd,
                          const IntegerVector& groupIds,
                          int ngroups,
                          const NumericVector& ploidy,
                          const IntegerMatrix& pairwise_combn,
                          std::string method,
                          bool by_locus,
                          bool return_num_dem,
                          double block_size,
                          int ncores) {
  const size_t ng = check_ngroups(ngroups);

  // lookup tables and per-individual constants
  GroupedSummariesDipPseudo summ(BM, rowInd, colInd, groupIds, ng,
                                 ploidy);
  size_t m = summ.ncol(); // number of loci
  int method_id = fst_method_id(method);
  // pairs of groups (converted to 0-based indices)
  std::vector<int> pop1, pop2;
  fst_pairs(pairwise_combn, ng, pop1, pop2);
  size_t n_combn = pop1.size();

  // genome-wide sums of numerators and denominators for each pair
  std::vector<double> sum_num(n_combn, 0.0), sum_den(n_combn, 0.0);
  // if we need to return fst by locus, we create the matrix, else make an
  // empty one
  NumericMatrix fst_locus(by_locus ? m : 0, by_locus ? n_combn : 0);
  // if we need to return numerator and denominator, we use fst_locus for the
  // numerator and fst_locus_dem for the denominator
  NumericMatrix fst_locus_dem(return_num_dem ? m : 0,
                              return_num_dem ? n_combn : 0);
  double* p_fst_locus = REAL(fst_locus);
  double* p_fst_locus_dem = REAL(fst_locus_dem);

  pairwise_fst_blocks(summ, pop1, pop2, method_id, block_size, ncores,
    [&](size_t k, size_t j0, size_t nb, const double* num,
        const double* den) {
      // position of the first locus of the block in the output matrices
      size_t out_offset = k * m + j0;
      if (by_locus && !return_num_dem) {
        // Fst by locus (the loci are independent, so they are processed
        // with SIMD instructions, which give the same results)
        double* out = p_fst_locus + out_offset;
#pragma omp simd
        for (size_t jj = 0; jj < nb; jj++) {
          out[jj] = num[jj] / den[jj];
        }
      } else if (by_locus) {
        std::copy(num, num + nb, p_fst_locus + out_offset);
        std::copy(den, den + nb, p_fst_locus_dem + out_offset);
      }
      double s_num = sum_num[k], s_den = sum_den[k];
      for (size_t jj = 0; jj < nb; jj++) {
        // only use loci for which both numerator and denominator are finite
        if (std::isfinite(num[jj]) && std::isfinite(den[jj])) {
          s_num += num[jj];
          s_den += den[jj];
        }
      }
      sum_num[k] = s_num;
      sum_den[k] = s_den;
    });

  if (!return_num_dem) {
    NumericVector fst_tot(n_combn);
    for (size_t k = 0; k < n_combn; k++) {
      fst_tot[k] = sum_num[k] / sum_den[k];
    }
    return List::create(Named("fst_locus") = fst_locus,
                        Named("fst_tot") = fst_tot);
  } else {
    return List::create(Named("Fst_by_locus_num") = fst_locus,
                        Named("Fst_by_locus_den") = fst_locus_dem);
  }
}

/******************************************************************************/
// Sums of the numerators and denominators of pairwise Fst in windows, for
// all pairs of groups, in a single pass over the FBM (see
// pairwise_fst_blocks()), without storing values by locus.
//
// For each locus (in the order of colInd), locus_first and locus_last give
// the first and last window (0-based) that include it (see
// .window_definitions(); a locus is in no window if locus_last <
// locus_first). For each window and pair, we accumulate the sum and the
// number of the non-missing numerators and denominators, in the order of the
// loci (as runner::mean_run() does when applied to each column of numerators
// and denominators). If both_valid is TRUE, a locus is only used (for both
// the numerator and the denominator) if both are non-missing, as for the
// genome-wide Fst in pairwise_pop_fst_cpp(); this is used for the blocks of
// the jackknife, where each block is a window (and n_num equals n_den).
// Returns a list of 4 matrices (windows x pairs): sum_num, n_num, sum_den and
// n_den.

// [[Rcpp::export]]
List windows_pairwise_pop_fst_cpp(Environment BM,
                                  const IntegerVector& rowInd,
                                  const IntegerVector& colInd,
                                  const IntegerVector& groupIds,
                                  int ngroups,
                                  const NumericVector& ploidy,
                                  const IntegerMatrix& pairwise_combn,
                                  std::string method,
                                  const IntegerVector& locus_first,
                                  const IntegerVector& locus_last,
                                  int n_windows,
                                  bool both_valid,
                                  double block_size,
                                  int ncores) {
  const size_t ng = check_ngroups(ngroups);
  if (n_windows < 0) {
    stop("n_windows must be non-negative");
  }

  // lookup tables and per-individual constants
  GroupedSummariesDipPseudo summ(BM, rowInd, colInd, groupIds, ng,
                                 ploidy);
  size_t m = summ.ncol(); // number of loci
  int method_id = fst_method_id(method);
  std::vector<int> pop1, pop2;
  fst_pairs(pairwise_combn, ng, pop1, pop2);
  size_t n_combn = pop1.size();
  if ((size_t) locus_first.size() != m || (size_t) locus_last.size() != m) {
    stop("locus_first and locus_last should have one value per locus");
  }
  for (size_t j = 0; j < m; j++) {
    if (locus_last[j] >= locus_first[j] &&
        (locus_first[j] < 0 || locus_last[j] >= n_windows)) {
      stop("invalid windows for a locus");
    }
  }
  const int* p_first = locus_first.begin();
  const int* p_last = locus_last.begin();

  // sums and counts for each window (rows) and pair (columns); when
  // both_valid is true, n_den is identical to n_num and is shared on return
  NumericMatrix sum_num(n_windows, n_combn), n_num(n_windows, n_combn);
  NumericMatrix sum_den(n_windows, n_combn);
  NumericMatrix n_den = both_valid ? NumericMatrix(0, 0)
                                   : NumericMatrix(n_windows, n_combn);
  double* p_sum_num = REAL(sum_num);
  double* p_n_num = REAL(n_num);
  double* p_sum_den = REAL(sum_den);
  double* p_n_den = both_valid ? nullptr : REAL(n_den);

  pairwise_fst_blocks(summ, pop1, pop2, method_id, block_size, ncores,
    [&](size_t k, size_t j0, size_t nb, const double* num,
        const double* den) {
      // the windows of this pair
      size_t offset = k * (size_t) n_windows;
      // consecutive loci are usually in the same windows: for each run of
      // loci with the same first and last window, the loci are added to
      // each window in turn, keeping its sums in registers rather than
      // reading and writing them in memory at every locus (each window
      // still gets its loci in order, so the sums are the same)
      size_t jj = 0;
      while (jj < nb) {
        // the windows of this locus (none if w_last < w_first), and the
        // end of its run
        int w_first = p_first[j0 + jj], w_last = p_last[j0 + jj];
        size_t run_end = jj + 1;
        while (run_end < nb && p_first[j0 + run_end] == w_first &&
               p_last[j0 + run_end] == w_last) {
          run_end++;
        }
        if (both_valid) {
          for (int w = w_first; w <= w_last; w++) {
            double s_num = p_sum_num[offset + w], c_num = p_n_num[offset + w];
            double s_den = p_sum_den[offset + w];
            for (size_t i = jj; i < run_end; i++) {
              if (std::isfinite(num[i]) && std::isfinite(den[i])) {
                s_num += num[i];
                s_den += den[i];
                c_num += 1.0;
              }
            }
            p_sum_num[offset + w] = s_num;
            p_n_num[offset + w] = c_num;
            p_sum_den[offset + w] = s_den;
          }
        } else {
          for (int w = w_first; w <= w_last; w++) {
            double s_num = p_sum_num[offset + w], c_num = p_n_num[offset + w];
            double s_den = p_sum_den[offset + w], c_den = p_n_den[offset + w];
            for (size_t i = jj; i < run_end; i++) {
              if (std::isfinite(num[i])) {
                s_num += num[i];
                c_num += 1.0;
              }
              if (std::isfinite(den[i])) {
                s_den += den[i];
                c_den += 1.0;
              }
            }
            p_sum_num[offset + w] = s_num;
            p_n_num[offset + w] = c_num;
            p_sum_den[offset + w] = s_den;
            p_n_den[offset + w] = c_den;
          }
        }
        jj = run_end;
      }
    });

  return List::create(_["sum_num"] = sum_num, _["n_num"] = n_num,
                      _["sum_den"] = sum_den,
                      _["n_den"] = both_valid ? n_num : n_den);
}

/******************************************************************************/
// Sex-aware (class-partitioned) Hudson pairwise Fst engine.
//
// Uses alt_valid_counts_by_class_blocks() so each locus class (autosome/PAR,
// X/Z, Y/W, MT) applies the per-individual ploidy mode (diploid, hemizygous,
// excluded). Compiled with FST_NO_FP_CONTRACT to match pairwise_fst_blocks().
template <class Consume>
FST_NO_FP_CONTRACT
void pairwise_fst_hudson_class_blocks(const FBMByteAcc& acc,
                                      const IntegerVector& locusClass,
                                      const IntegerMatrix& indivMode,
                                      const std::vector<size_t>& group_ids,
                                      size_t ngroups,
                                      const std::vector<int>& pop1,
                                      const std::vector<int>& pop2,
                                      double block_size,
                                      int ncores,
                                      Consume consume) {
  size_t m = acc.ncol();
  size_t n_combn = pop1.size();
  const int n_threads = omp_n_threads(ncores);
  constexpr size_t n_terms = 3;
  size_t bs = sanitize_block_size(
    block_size, m, false,
    std::max<size_t>(1, 4000000 / std::max<size_t>(ngroups * n_terms, 1)));
  // pad stride by one cache line (matching pairwise_fst_blocks()) to avoid
  // power-of-two L1D cache-set aliasing across group terms
  size_t ts = bs + 8;
  std::unique_ptr<double[]> b_terms(new double[ngroups * n_terms * ts]);
  const size_t pair_stride = pad_cache_line<double>(bs);
  std::unique_ptr<double[]> num_buf(
    new double[static_cast<size_t>(n_threads) * pair_stride]);
  std::unique_ptr<double[]> den_buf(
    new double[static_cast<size_t>(n_threads) * pair_stride]);

  alt_valid_counts_by_class_blocks(
    acc, locusClass, indivMode, group_ids, ngroups, n_threads, bs,
    [&](const size_t* orig_j, size_t nb, const double* b_alt,
        const double* b_valid) {
      // compute per-group Hudson terms (freq_alt, freq_ref, h) for this block
#pragma omp parallel num_threads(n_threads)
{
#pragma omp for
      for (size_t g = 0; g < ngroups; g++) {
        double* t_fa = &b_terms[(g * n_terms + 0) * ts];
        double* t_fr = &b_terms[(g * n_terms + 1) * ts];
        double* t_h  = &b_terms[(g * n_terms + 2) * ts];
        for (size_t jj = 0; jj < nb; jj++) {
          double n_al = b_valid[jj * ngroups + g];
          double freq_alt = b_alt[jj * ngroups + g] / n_al;
          double freq_ref = 1.0 - freq_alt;
          t_fa[jj] = freq_alt;
          t_fr[jj] = freq_ref;
          double d_nal1 = (n_al > 1.0) ? (n_al - 1.0) : R_NaN;
          t_h[jj] = (freq_alt * freq_ref) / d_nal1;
        }
      }

      const size_t tid = omp_thread_id();
      double* p_num = num_buf.get() + tid * pair_stride;
      double* p_den = den_buf.get() + tid * pair_stride;

#pragma omp for schedule(dynamic, 1)
      for (size_t k = 0; k < n_combn; k++) {
        const double* t1 = &b_terms[pop1[k] * n_terms * ts];
        const double* t2 = &b_terms[pop2[k] * n_terms * ts];
#pragma omp simd
        for (size_t jj = 0; jj < nb; jj++) {
          fst_hudson_num_den(t1[jj], t1[ts + jj], t1[2 * ts + jj],
                             t2[jj], t2[ts + jj], t2[2 * ts + jj],
                             p_num[jj], p_den[jj]);
        }
        consume(k, orig_j, nb, p_num, p_den);
      }
}
    });
}

// [[Rcpp::export]]
List pairwise_pop_fst_hudson_classes_cpp(Environment BM,
                                         const IntegerVector& rowInd,
                                         const IntegerVector& colInd,
                                         const IntegerVector& groupIds,
                                         int ngroups,
                                         const IntegerVector& locusClass,
                                         const IntegerMatrix& indivMode,
                                         const IntegerMatrix& pairwise_combn,
                                         bool by_locus,
                                         bool return_num_dem,
                                         double block_size,
                                         int ncores) {
  const size_t ng = check_ngroups(ngroups);
  FBMByteAcc acc(BM, rowInd, colInd);
  size_t m = acc.ncol();
  std::vector<size_t> group_ids = vec_int_to_size(groupIds, ng, 0);
  if (group_ids.size() != acc.nrow()) {
    stop("groupIds must have one value per individual (rowInd)");
  }
  std::vector<int> pop1, pop2;
  fst_pairs(pairwise_combn, ng, pop1, pop2);
  size_t n_combn = pop1.size();

  std::vector<double> sum_num(n_combn, 0.0), sum_den(n_combn, 0.0);
  NumericMatrix fst_locus(by_locus ? m : 0, by_locus ? n_combn : 0);
  NumericMatrix fst_locus_dem(return_num_dem ? m : 0,
                              return_num_dem ? n_combn : 0);
  double* p_fst_locus = REAL(fst_locus);
  double* p_fst_locus_dem = REAL(fst_locus_dem);

  pairwise_fst_hudson_class_blocks(
    acc, locusClass, indivMode, group_ids, ng, pop1, pop2,
    block_size, ncores,
    [&](size_t k, const size_t* orig_j, size_t nb, const double* num,
        const double* den) {
      size_t col_offset = k * m;
      if (by_locus && !return_num_dem) {
        double* out = p_fst_locus + col_offset;
        for (size_t jj = 0; jj < nb; jj++) {
          out[orig_j[jj]] = num[jj] / den[jj];
        }
      } else if (by_locus) {
        double* out_num = p_fst_locus + col_offset;
        double* out_den = p_fst_locus_dem + col_offset;
        for (size_t jj = 0; jj < nb; jj++) {
          out_num[orig_j[jj]] = num[jj];
          out_den[orig_j[jj]] = den[jj];
        }
      }
      double s_num = sum_num[k], s_den = sum_den[k];
      for (size_t jj = 0; jj < nb; jj++) {
        if (std::isfinite(num[jj]) && std::isfinite(den[jj])) {
          s_num += num[jj];
          s_den += den[jj];
        }
      }
      sum_num[k] = s_num;
      sum_den[k] = s_den;
    });

  if (!return_num_dem) {
    NumericVector fst_tot(n_combn);
    for (size_t k = 0; k < n_combn; k++) {
      fst_tot[k] = sum_num[k] / sum_den[k];
    }
    return List::create(Named("fst_locus") = fst_locus,
                        Named("fst_tot") = fst_tot);
  } else {
    return List::create(Named("Fst_by_locus_num") = fst_locus,
                        Named("Fst_by_locus_den") = fst_locus_dem);
  }
}

// [[Rcpp::export]]
List windows_pairwise_pop_fst_hudson_classes_cpp(
    Environment BM,
    const IntegerVector& rowInd,
    const IntegerVector& colInd,
    const IntegerVector& groupIds,
    int ngroups,
    const IntegerVector& locusClass,
    const IntegerMatrix& indivMode,
    const IntegerMatrix& pairwise_combn,
    const IntegerVector& locus_first,
    const IntegerVector& locus_last,
    int n_windows,
    bool both_valid,
    double block_size,
    int ncores) {
  const size_t ng = check_ngroups(ngroups);
  if (n_windows < 0) {
    stop("n_windows must be non-negative");
  }
  FBMByteAcc acc(BM, rowInd, colInd);
  size_t m = acc.ncol();
  std::vector<size_t> group_ids = vec_int_to_size(groupIds, ng, 0);
  if (group_ids.size() != acc.nrow()) {
    stop("groupIds must have one value per individual (rowInd)");
  }
  std::vector<int> pop1, pop2;
  fst_pairs(pairwise_combn, ng, pop1, pop2);
  size_t n_combn = pop1.size();
  if ((size_t) locus_first.size() != m || (size_t) locus_last.size() != m) {
    stop("locus_first and locus_last should have one value per locus");
  }
  for (size_t j = 0; j < m; j++) {
    if (locus_last[j] >= locus_first[j] &&
        (locus_first[j] < 0 || locus_last[j] >= n_windows)) {
      stop("invalid windows for a locus");
    }
  }
  const int* p_first = locus_first.begin();
  const int* p_last = locus_last.begin();

  NumericMatrix sum_num(n_windows, n_combn), n_num(n_windows, n_combn);
  NumericMatrix sum_den(n_windows, n_combn);
  NumericMatrix n_den = both_valid ? NumericMatrix(0, 0)
                                   : NumericMatrix(n_windows, n_combn);
  double* p_sum_num = REAL(sum_num);
  double* p_n_num = REAL(n_num);
  double* p_sum_den = REAL(sum_den);
  double* p_n_den = both_valid ? nullptr : REAL(n_den);

  pairwise_fst_hudson_class_blocks(
    acc, locusClass, indivMode, group_ids, ng, pop1, pop2,
    block_size, ncores,
    [&](size_t k, const size_t* orig_j, size_t nb, const double* num,
        const double* den) {
      size_t offset = k * (size_t) n_windows;
      size_t jj = 0;
      while (jj < nb) {
        int w_first = p_first[orig_j[jj]];
        int w_last = p_last[orig_j[jj]];
        size_t run_end = jj + 1;
        while (run_end < nb && p_first[orig_j[run_end]] == w_first &&
               p_last[orig_j[run_end]] == w_last) {
          run_end++;
        }
        if (both_valid) {
          for (int w = w_first; w <= w_last; w++) {
            double s_num = p_sum_num[offset + w], c_num = p_n_num[offset + w];
            double s_den = p_sum_den[offset + w];
            for (size_t i = jj; i < run_end; i++) {
              if (std::isfinite(num[i]) && std::isfinite(den[i])) {
                s_num += num[i];
                s_den += den[i];
                c_num += 1.0;
              }
            }
            p_sum_num[offset + w] = s_num;
            p_n_num[offset + w] = c_num;
            p_sum_den[offset + w] = s_den;
          }
        } else {
          for (int w = w_first; w <= w_last; w++) {
            double s_num = p_sum_num[offset + w], c_num = p_n_num[offset + w];
            double s_den = p_sum_den[offset + w], c_den = p_n_den[offset + w];
            for (size_t i = jj; i < run_end; i++) {
              if (std::isfinite(num[i])) {
                s_num += num[i];
                c_num += 1.0;
              }
              if (std::isfinite(den[i])) {
                s_den += den[i];
                c_den += 1.0;
              }
            }
            p_sum_num[offset + w] = s_num;
            p_n_num[offset + w] = c_num;
            p_sum_den[offset + w] = s_den;
            p_n_den[offset + w] = c_den;
          }
        }
        jj = run_end;
      }
    });

  return List::create(_["sum_num"] = sum_num, _["n_num"] = n_num,
                      _["sum_den"] = sum_den,
                      _["n_den"] = both_valid ? n_num : n_den);
}

/******************************************************************************/
