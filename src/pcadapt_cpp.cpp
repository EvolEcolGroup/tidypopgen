/******************************************************************************/

#include "fbm_byte_acc.h"
#include <algorithm>
#include <cmath>
#include <vector>
// (omp_get_thread_num(), for the buffers of the robust scales)
#ifdef _OPENMP
#include <omp.h>
#endif

/******************************************************************************/
// The t-scores of pcadapt (gt_pcadapt()).
//
// For each locus, bigsnpr's multLinReg() (which snp_pcadapt() calls) regresses
// the genotypes x of the individuals genotyped at the locus on each column k
// of the scores U, and returns the t-score of the slope:
//   num = sum(x y) - sum(x) sum(y) / n,
//   t = num sqrt((n - 2) / ((sum(x^2) - sum(x)^2 / n)
//                           (sum(y^2) - sum(y)^2 / n) - num^2)),
// with y the scores of component k and n (nona) the number of individuals
// genotyped. It sums x, x^2, x y, y and y^2 over every individual genotyped,
// i.e. 3K multiply-adds per genotype (K components). Here, each locus needs
// instead:
// - sum(x) and sum(x^2), from integer counts (exact, as bigsnpr's sums of
//   small integers in doubles are);
// - sum(x y), over the individuals with a genotype other than 0 only (the
//   others add nothing), in the order of the individuals, as bigsnpr does,
//   so that it is identical to bigsnpr's;
// - sum(y) and sum(y^2) over the individuals genotyped: the totals over all
//   individuals (computed once, in the order of the individuals), minus the
//   sums over the missing ones; for loci without missing genotypes, these
//   are bigsnpr's sums exactly, and otherwise they differ from them only by
//   rounding.
// So each genotype 1 or 2 costs K multiply-adds, each missing genotype 2K
// adds, and genotypes 0 nothing, after one pass over the bytes of the locus
// that lists the individuals of each kind. The t-scores of loci without
// missing genotypes are identical to bigsnpr's (the arithmetic of the last
// step is the same), and those of the other loci equal up to rounding.
//
// As in multLinReg(), a genotype is missing for the t-scores if its code is NA
// or 3: bigsnpr turns NA codes into 3 and tests for 3, so a dosage of 3 of a
// polyploid individual is treated as missing (kept here for parity with
// bigsnpr). The count of missing genotypes returned (for max_missing) is that
// of loci_missingness() (codes that are not > -1).
/******************************************************************************/

/**
 * @brief The sums over the individuals of one locus for the components k0 to
 *   k0 + CH - 1.
 *
 * @details CH (even, at most 8) is a compile-time constant, so that the sums
 *   stay in registers and are added two at a time. Each sum is accumulated
 *   in the order of the individuals listed.
 *
 * @param nz,xval,n_nz the individuals with a genotype other than 0 (and not
 *   missing) and their genotypes
 * @param ms,n_ms the individuals with a missing genotype
 * @param Ur the scores, row-major, KP values per individual
 * @param KP,k0 the number of values per individual in Ur, and the first
 *   component of the chunk
 * @param xy,um,uum filled (from k0) with the sums of x y over nz, and of y
 *   and y^2 over ms
 */
template <int CH>
static inline void pcadapt_chunk(const int* nz, const double* xval,
                                 std::size_t n_nz, const int* ms,
                                 std::size_t n_ms, const double* Ur,
                                 std::size_t KP, std::size_t k0, double* xy,
                                 double* um, double* uum) {
  // sum of x y (multiply then add, as bigsnpr)
  double a[CH];
  for (int c = 0; c < CH; c++) a[c] = 0;
  for (std::size_t t = 0; t < n_nz; t++) {
    const double* u = Ur + static_cast<std::size_t>(nz[t]) * KP + k0;
    const double x = xval[t];
#pragma GCC unroll 8
    for (int c = 0; c < CH; c++) a[c] += x * u[c];
  }
  for (int c = 0; c < CH; c++) xy[k0 + c] = a[c];
  // sums of y and y^2 over the missing genotypes
  double s1[CH], s2[CH];
  for (int c = 0; c < CH; c++) s1[c] = s2[c] = 0;
  for (std::size_t t = 0; t < n_ms; t++) {
    const double* u = Ur + static_cast<std::size_t>(ms[t]) * KP + k0;
#pragma GCC unroll 8
    for (int c = 0; c < CH; c++) {
      s1[c] += u[c];
      s2[c] += u[c] * u[c];
    }
  }
  for (int c = 0; c < CH; c++) {
    um[k0 + c] = s1[c];
    uum[k0 + c] = s2[c];
  }
}

/**
 * @brief The t-scores of one locus (see the top of the file).
 *
 * @tparam CONTIG whether the individuals are consecutive rows of the FBM, in
 *   order (their bytes are then read directly)
 * @tparam INT_CODES whether the codes of the genotypes are small integers
 *   (sum(x) and sum(x^2) are then counted with the lookup table; otherwise,
 *   they are summed in doubles, in the order of the individuals, as bigsnpr
 *   does)
 * @param p_col the bytes of the locus (from row 0 of the FBM)
 * @param rows the 0-based rows of the n individuals
 * @param lut the lookup table (see pcadapt_tscores_cpp())
 * @param code_x the genotype of each byte, for sum(x y)
 * @param run the most individuals whose packed counts can not overflow
 * @param Ur,KP,K the scores (row-major, KP values per individual) and the
 *   number of components
 * @param utot,uutot the sums of y and y^2 over all the individuals
 * @param max_missing the largest fraction of missing genotypes to test the
 *   locus (see gt_pcadapt())
 * @param nz,xval,ms buffers of n values
 * @param xy,um,uum buffers of KP values
 * @param t_out the K t-scores of the locus, m apart (NA if not tested)
 * @param m the number of loci
 * @return the number of missing genotypes (codes that are not > -1)
 */
template <bool CONTIG, bool INT_CODES>
static int pcadapt_locus(const unsigned char* p_col, const std::size_t* rows,
                         std::size_t n, const uint64_t* lut,
                         const double* code_x, std::size_t run,
                         const double* Ur, std::size_t KP, std::size_t K,
                         const double* utot, const double* uutot,
                         double max_missing, int* nz, double* xval, int* ms,
                         double* xy, double* um, double* uum, double* t_out,
                         std::size_t m, double na) {
  // 1. list the individuals with a genotype other than 0 (with their
  // genotype) and those with a missing genotype, and count the packed fields
  // of the lookup table (sum(x), sum(x^2) and the missing genotypes), in runs
  // short enough for the 16-bit fields not to overflow
  const unsigned char* p_first = p_col + rows[0];
  std::size_t n_nz = 0, n_ms = 0;
  uint64_t sum_x = 0, sum_xx = 0, n_na = 0;
  for (std::size_t r0 = 0; r0 < n; r0 += run) {
    const std::size_t r1 = std::min(n, r0 + run);
    uint64_t packed = 0;
    for (std::size_t i = r0; i < r1; i++) {
      const unsigned char b = CONTIG ? p_first[i] : p_col[rows[i]];
      const uint64_t e = lut[b];
      // (the index and the genotype are always written, and the count only
      // moves on for the individuals listed: no branch)
      nz[n_nz] = static_cast<int>(i);
      xval[n_nz] = code_x[b];
      n_nz += (e >> 48) & 1;
      ms[n_ms] = static_cast<int>(i);
      n_ms += (e >> 49) & 1;
      packed += e;
    }
    sum_x += packed & 0xFFFF;
    sum_xx += (packed >> 16) & 0xFFFF;
    n_na += (packed >> 32) & 0xFFFF;
  }

  // 2. loci not tested (as in gt_pcadapt(): more than a fraction max_missing
  // of missing genotypes, or fewer than 3 individuals genotyped) get NA
  const bool tested =
    static_cast<double>(n_na) / static_cast<double>(n) <= max_missing &&
    n - n_na >= 3;
  if (!tested) {
    for (std::size_t k = 0; k < K; k++) t_out[k * m] = na;
    return static_cast<int>(n_na);
  }

  // 3. sum(x) and sum(x^2) over the individuals genotyped
  double xSum, xxSum;
  if (INT_CODES) {
    xSum = static_cast<double>(sum_x);
    xxSum = static_cast<double>(sum_xx);
  } else {
    // (genotypes 0 add nothing)
    xSum = 0;
    xxSum = 0;
    for (std::size_t t = 0; t < n_nz; t++) {
      xSum += xval[t];
      xxSum += xval[t] * xval[t];
    }
  }

  // 4. sum(x y) over the genotypes other than 0, and sum(y) and sum(y^2)
  // over the missing genotypes, in chunks of at most 8 components
  for (std::size_t k0 = 0; k0 < KP; k0 += 8) {
    switch (std::min<std::size_t>(8, KP - k0)) {
    case 2:
      pcadapt_chunk<2>(nz, xval, n_nz, ms, n_ms, Ur, KP, k0, xy, um, uum);
      break;
    case 4:
      pcadapt_chunk<4>(nz, xval, n_nz, ms, n_ms, Ur, KP, k0, xy, um, uum);
      break;
    case 6:
      pcadapt_chunk<6>(nz, xval, n_nz, ms, n_ms, Ur, KP, k0, xy, um, uum);
      break;
    default:
      pcadapt_chunk<8>(nz, xval, n_nz, ms, n_ms, Ur, KP, k0, xy, um, uum);
      break;
    }
  }

  // 5. the t-scores, with the arithmetic of bigsnpr's multLinReg()
  const int nona = static_cast<int>(n - n_ms);
  double deno_x = xxSum - xSum * xSum / nona;
  for (std::size_t k = 0; k < K; k++) {
    const double ySum = utot[k] - um[k];
    const double yySum = uutot[k] - uum[k];
    double num = xy[k] - xSum * ySum / nona;
    double deno_y = yySum - ySum * ySum / nona;
    double deno = deno_x * deno_y - num * num;
    t_out[k * m] = (deno == 0 || nona < 2) ? na :
      num * ::sqrt((nona - 2) / deno);
  }
  return static_cast<int>(n_na);
}

/**
 * @brief The t-scores of pcadapt for each locus and component.
 *
 * @details The t-scores of bigsnpr's multLinReg() (see the top of the file),
 *   for the loci tested: those with at most a fraction max_missing of
 *   missing genotypes and at least 3 individuals genotyped (the others get
 *   NA), in parallel over the loci.
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd,colInd the (1-based) rows and columns of the individuals and
 *   loci
 * @param U the n x K scores of the individuals
 * @param max_missing the largest fraction of missing genotypes for a locus to
 *   be tested
 * @param ncores the number of OpenMP threads
 * @return the m x K t-scores, with the number of missing genotypes of each
 *   locus as the attribute "n_missing"
 */
// [[Rcpp::export]]
NumericMatrix pcadapt_tscores_cpp(Environment BM,
                                  const IntegerVector& rowInd,
                                  const IntegerVector& colInd,
                                  const NumericMatrix& U,
                                  double max_missing,
                                  int ncores) {
  FBMByteAcc acc(BM, rowInd, colInd);
  const std::size_t n = acc.nrow();
  const std::size_t m = acc.ncol();
  const std::size_t K = U.ncol();
  if (static_cast<std::size_t>(U.nrow()) != n) {
    Rcpp::stop("U should have one row per individual.");
  }
  if (n == 0 || K == 0) Rcpp::stop("U should have at least one value.");

  // the scores, row-major, padded with zeros to an even number of values
  // per individual (KP); and the sums of y and y^2 over all the individuals,
  // in their order (as bigsnpr sums them)
  const std::size_t KP = (K + 1) / 2 * 2;
  const double* p_U = U.begin();
  std::vector<double> Ur(n * KP, 0.0), utot(KP, 0.0), uutot(KP, 0.0);
  for (std::size_t i = 0; i < n; i++) {
    for (std::size_t k = 0; k < K; k++) {
      const double y = p_U[i + k * n];
      Ur[i * KP + k] = y;
      utot[k] += y;
      uutot[k] += y * y;
    }
  }

  // the lookup table of the bytes: 16-bit fields with the genotype x (bits
  // 0-15) and its square (16-31) if the codes are small integers, and 1 for
  // a missing genotype as loci_missingness() counts them (32-47); and flags
  // for a genotype other than 0 (bit 48) and for a missing genotype as
  // bigsnpr sees them, i.e. NA or 3 (bit 49). The flags are summed with the
  // fields, but only overflow into the bits above them, which are not read.
  // code_x holds the genotype of each byte (for sum(x y)).
  const bool int_codes = acc.has_int_codes(255);
  std::vector<uint64_t> lut(256, 0);
  double code_x[256];
  uint64_t max_field = 1;
  for (int b = 0; b < 256; b++) {
    const double code = acc.code(b);
    const bool missing_bigsnpr = ISNAN(code) || code == 3;
    const bool missing_na = !(code > -1);
    code_x[b] = missing_bigsnpr ? 0 : code;
    uint64_t e = 0;
    if (missing_na) e |= uint64_t(1) << 32;
    if (missing_bigsnpr) {
      e |= uint64_t(1) << 49;
    } else if (code != 0) {
      e |= uint64_t(1) << 48;
      if (int_codes) {
        const uint64_t xi = static_cast<uint64_t>(code);
        e |= xi | (xi * xi << 16);
        max_field = std::max(max_field, xi * xi);
      }
    }
    lut[b] = e;
  }
  // the most individuals whose packed fields can not overflow
  const std::size_t run = static_cast<std::size_t>(0xFFFF / max_field);

  // whether the individuals are consecutive rows of the FBM, in order
  const std::vector<std::size_t>& rows = acc.rows();
  bool contig = true;
  for (std::size_t i = 1; i < n; i++) {
    if (rows[i] != rows[0] + i) {
      contig = false;
      break;
    }
  }

  NumericMatrix tscores(m, K);
  double* p_t = tscores.begin();
  IntegerVector n_missing(m);
  int* p_na = n_missing.begin();
  // (NA_REAL is read once, outside the parallel loops)
  const double na = NA_REAL;
  const std::size_t* p_rows = rows.data();
  const uint64_t* p_lut = lut.data();
  const double* p_Ur = Ur.data();
  const double* p_utot = utot.data();
  const double* p_uutot = uutot.data();
#ifdef _OPENMP
  const int n_threads = std::max(ncores, 1);
#endif
  // the loci are processed in chunks, to check for user interrupts
  const std::size_t chunk = 65536;
  for (std::size_t l0 = 0; l0 < m; l0 += chunk) {
    const std::size_t l1 = std::min(m, l0 + chunk);
    #pragma omp parallel num_threads(n_threads)
    {
      // the lists of individuals and the sums of this thread
      std::vector<int> nz(n), ms(n);
      std::vector<double> xval(n), xy(KP), um(KP), uum(KP);
      #pragma omp for schedule(dynamic, 256)
      for (std::size_t l = l0; l < l1; l++) {
        const unsigned char* p_col = acc.col(l);
        int n_na;
        if (contig) {
          n_na = int_codes ?
            pcadapt_locus<true, true>(p_col, p_rows, n, p_lut, code_x, run,
                                      p_Ur, KP, K, p_utot, p_uutot,
                                      max_missing, nz.data(), xval.data(),
                                      ms.data(), xy.data(), um.data(),
                                      uum.data(), p_t + l, m, na) :
            pcadapt_locus<true, false>(p_col, p_rows, n, p_lut, code_x, run,
                                       p_Ur, KP, K, p_utot, p_uutot,
                                       max_missing, nz.data(), xval.data(),
                                       ms.data(), xy.data(), um.data(),
                                       uum.data(), p_t + l, m, na);
        } else {
          n_na = int_codes ?
            pcadapt_locus<false, true>(p_col, p_rows, n, p_lut, code_x, run,
                                       p_Ur, KP, K, p_utot, p_uutot,
                                       max_missing, nz.data(), xval.data(),
                                       ms.data(), xy.data(), um.data(),
                                       uum.data(), p_t + l, m, na) :
            pcadapt_locus<false, false>(p_col, p_rows, n, p_lut, code_x, run,
                                        p_Ur, KP, K, p_utot, p_uutot,
                                        max_missing, nz.data(), xval.data(),
                                        ms.data(), xy.data(), um.data(),
                                        uum.data(), p_t + l, m, na);
        }
        p_na[l] = n_na;
      }
    }
    Rcpp::checkUserInterrupt();
  }
  tscores.attr("n_missing") = n_missing;
  return tscores;
}

/******************************************************************************/

/******************************************************************************/
// The robust distance of pcadapt: bigutilsr's dist_ogk() (the orthogonalised
// Gnanadesikan-Kettenring estimate of Maronna and Zamar 2002, as
// rrcov::CovOgk()), which snp_pcadapt() applies to the t-scores (loci x K).
//
// Each of its two steps (bigutilsr's ogk_step_r()) computes a robust scale
// (scaleTau2) of each column, and of the sum and the difference of each pair
// of scaled columns: K^2 scales of vectors of m values, each with two
// medians. bigutilsr computes them one after the other, each median by
// std::nth_element() on a copy of the vector; on 20M loci, this takes most of
// the time of gt_pcadapt(). Here, the scales are computed in parallel (each
// is independent of the others), and each median with one pass over the
// values (see order_stats()). The medians are order statistics, which do not
// depend on how they are found, and the other sums are made in the same
// order as in bigutilsr, so the results are identical to bigutilsr's.
//
// Memory: each worker has a buffer of cap values (an eighth of the values,
// at least 131,072, see OgkWork), and the workers share one buffer of m
// values for the rare medians that need all the values; the number of
// workers is capped so that these buffers take at most max(2 m, 2^27)
// doubles (max(16 m bytes, 1 GB)). All of it is allocated before the
// parallel regions.
/******************************************************************************/

// the size of the regular sample of order_stats()
static const std::size_t OGK_N_SAMPLE = 16384;

/**
 * @brief The scratch memory of the robust scales: one buffer of cap values
 *   per worker, and one buffer of all the m values shared by the workers.
 */
struct OgkWork {
  std::size_t m, cap, n_workers;
  std::vector<double> bufs, full;
  /**
   * @param m_ the number of values of each vector
   * @param n_threads the most threads
   * @param n_tasks the number of scales computed in parallel
   */
  OgkWork(std::size_t m_, int n_threads, std::size_t n_tasks) : m(m_) {
    // small vectors fit whole in each buffer; larger ones need about 5% of
    // their values in it (see order_stats()), so an eighth leaves a margin
    cap = std::min(m, std::max(m / 8, 8 * OGK_N_SAMPLE));
    // the budget, in doubles: max(2 m, 2^27), i.e. max(16 m bytes, 1 GB)
    const std::size_t budget = std::max(2 * m, std::size_t(1) << 27);
    const std::size_t full_size = (cap < m) ? m : 0;
    std::size_t by_memory = 1;
    if (budget > full_size + cap) by_memory = (budget - full_size) / cap;
    n_workers = std::max<std::size_t>(1, std::min<std::size_t>(
      std::min<std::size_t>(std::max(n_threads, 1), n_tasks), by_memory));
#ifndef _OPENMP
    n_workers = 1;
#endif
    bufs.resize(n_workers * cap);
    full.resize(full_size);
  }
  // the buffer of worker t
  double* buf(int t) { return bufs.data() + static_cast<std::size_t>(t) * cap; }
};

// the index of the calling thread in its parallel region
static inline int ogk_thread() {
#ifdef _OPENMP
  return omp_get_thread_num();
#else
  return 0;
#endif
}

/**
 * @brief The order statistics k and k + 1 (0-based, the smallest is 0) of n
 *   values.
 *
 * @details If the n values fit in buf (cap >= n), they are copied into it and
 *   std::nth_element() finds the order statistic, as bigutilsr does.
 *   Otherwise, in the manner of the Floyd-Rivest selection: two values lo <=
 *   hi chosen from a regular sample of the values bracket the k-th smallest
 *   with high probability; one pass over the values then counts those below
 *   lo, equal to lo and equal to hi, keeps the smallest above hi, and copies
 *   those strictly between lo and hi (a few % of them) into buf, where
 *   std::nth_element() finds the order statistic. Values tied with lo or hi
 *   (e.g. identical t-scores of many loci) are only counted. If the order
 *   statistic is not in the bracket, or more than cap values are strictly
 *   inside it (both unlikely), all the values are copied into the shared
 *   buffer full, one worker at a time. The order statistics are the same
 *   whatever the method.
 *
 * @param x a function returning the i-th value (no NaN)
 * @param n the number of values
 * @param k the order statistic (k < n; k + 1 < n if both)
 * @param both whether the order statistic k + 1 is also needed
 * @param buf a buffer of cap values (at least n, or at least OGK_N_SAMPLE)
 * @param cap the size of buf
 * @param full a buffer of n values (shared by the workers), if cap < n
 * @param v1,v2 the order statistics k and (if both) k + 1
 */
template <class X>
static void order_stats(const X& x, std::size_t n, std::size_t k, bool both,
                        double* buf, std::size_t cap, double* full,
                        double& v1, double& v2) {
  if (cap >= n) {
    // all the values fit in buf
    for (std::size_t i = 0; i < n; i++) buf[i] = x(i);
    std::nth_element(buf, buf + k, buf + n);
    v1 = buf[k];
    if (both) v2 = *std::min_element(buf + k + 1, buf + n);
    return;
  }
  // a regular sample of the values, and the bracket of the order statistic:
  // about 6 standard deviations of its rank in the sample on each side
  const std::size_t n_sample = OGK_N_SAMPLE;
  const std::size_t step = n / n_sample;
  for (std::size_t s = 0; s < n_sample; s++) buf[s] = x(s * step);
  const double q = static_cast<double>(k) / static_cast<double>(n);
  const double half = 6 * std::sqrt(static_cast<double>(n_sample) * 0.25);
  const double r = q * static_cast<double>(n_sample);
  const std::size_t r_lo =
    (r - half > 0) ? static_cast<std::size_t>(r - half) : 0;
  const std::size_t r_hi = std::min(
    n_sample - 1, static_cast<std::size_t>(r + half) + 1);
  std::nth_element(buf, buf + r_lo, buf + n_sample);
  const double lo = buf[r_lo];
  std::nth_element(buf + r_lo, buf + r_hi, buf + n_sample);
  const double hi = buf[r_hi];
  const bool same = !(lo < hi);
  // one pass (without branches; the values strictly inside the bracket are
  // copied into buf as long as they fit, the others are only counted)
  std::size_t n_below = 0, n_lo = 0, n_hi = 0, n_in = 0;
  double min_above = R_PosInf;
  for (std::size_t i = 0; i < n; i++) {
    const double v = x(i);
    n_below += (v < lo);
    n_lo += (v == lo);
    n_hi += (v == hi) & !same;
    buf[(n_in < cap) ? n_in : cap - 1] = v;
    n_in += (v > lo) & (v < hi);
    min_above = std::min(min_above, (v > hi) ? v : R_PosInf);
  }
  // the order statistics, if they are in the bracket and the values inside
  // it fit in buf
  const std::size_t e_lo = n_below + n_lo, e_in = e_lo + n_in,
    e_hi = e_in + n_hi;
  if (n_in <= cap && k >= n_below && k < e_hi) {
    // (the smallest value from rank j on, for j in the bracket or just
    // above it; for the ranks in buf, nth_element() has been called)
    auto from_rank = [&](std::size_t j, std::size_t r_buf) -> double {
      if (j < e_lo) return lo;
      if (j < e_in) {
        return (j - e_lo == r_buf) ? buf[r_buf] :
          *std::min_element(buf + (j - e_lo), buf + n_in);
      }
      if (j < e_hi) return hi;
      return min_above;
    };
    std::size_t r_buf = n_in;
    if (k >= e_lo && k < e_in) {
      r_buf = k - e_lo;
      std::nth_element(buf, buf + r_buf, buf + n_in);
    }
    v1 = from_rank(k, r_buf);
    // (the values after rank r_buf in buf are not smaller than buf[r_buf])
    if (both) v2 = from_rank(k + 1, r_buf);
    return;
  }
  // otherwise all the values, in the shared buffer (one worker at a time)
  #pragma omp critical(tidypopgen_ogk_full)
  {
    for (std::size_t i = 0; i < n; i++) full[i] = x(i);
    std::nth_element(full, full + k, full + n);
    v1 = full[k];
    if (both) v2 = *std::min_element(full + k + 1, full + n);
  }
}

/**
 * @brief The median of n values, as bigutilsr's median_cpp() (the mean of
 *   the two middle values for an even n).
 */
template <class X>
static double ogk_median(const X& x, std::size_t n, double* buf,
                         std::size_t cap, double* full) {
  const bool is_even = (n % 2) == 0;
  const std::size_t ind_mid = n / 2 - is_even;
  double v1, v2 = 0;
  order_stats(x, n, ind_mid, is_even, buf, cap, full, v1, v2);
  if (!is_even) return v1;
  return (v1 + v2) / 2;
}

/**
 * @brief The robust location and scale (tau-scale) of n values, as
 *   bigutilsr's scaleTau2_vector_rcpp() (with the same arithmetic).
 *
 * @param x a function returning the i-th value
 * @param n the number of values
 * @param buf,cap,full the buffers of order_stats()
 * @param mu,sigma0 the location and scale
 */
template <class X>
static void scale_tau2(const X& x, std::size_t n, double* buf,
                       std::size_t cap, double* full, double& mu,
                       double& sigma0) {
  const double c1 = 4.5;
  const double c2 = 3.0;
  const double c3 = 0.92471539217613152;
  const double c4 = c2 * c2;
  // the median of the values, and that of their absolute deviations from it
  const double medx = ogk_median(x, n, buf, cap, full);
  sigma0 = ogk_median(
    [&](std::size_t i) { return std::abs(x(i) - medx); }, n, buf, cap, full
  );
  // the weighted mean
  const double sigma0_c1 = sigma0 * c1;
  mu = 0;
  double w_tot = 0;
  for (std::size_t i = 0; i < n; i++) {
    const double dev = std::abs(x(i) - medx) / sigma0_c1;
    double w_i = 1 - dev * dev;
    if (w_i > 0) {
      w_i *= w_i;
      mu += x(i) * w_i;
      w_tot += w_i;
    }
  }
  mu /= w_tot;
  // the scale
  double sum_rho = 0;
  for (std::size_t i = 0; i < n; i++) {
    const double x_i_scaled = (x(i) - mu) / sigma0;
    sum_rho += std::min(x_i_scaled * x_i_scaled, c4);
  }
  sigma0 *= ::sqrt(sum_rho / (static_cast<double>(n) * c3));
}

/**
 * @brief The tau-scales (and locations) of the columns of an m x p matrix,
 *   in parallel (see OgkWork for the memory).
 */
static void ogk_column_scales(const double* p_X, std::size_t m, std::size_t p,
                              int n_threads, std::vector<double>& mu,
                              std::vector<double>& sigma) {
  OgkWork work(m, n_threads, p);
  double* full = work.full.data();
  #pragma omp parallel num_threads(work.n_workers)
  {
    double* buf = work.buf(ogk_thread());
    #pragma omp for schedule(dynamic, 1)
    for (std::size_t j = 0; j < p; j++) {
      const double* col = p_X + j * m;
      scale_tau2([&](std::size_t i) { return col[i]; }, m, buf, work.cap,
                 full, mu[j], sigma[j]);
    }
  }
}

/**
 * @brief One step of the OGK estimate (bigutilsr's ogk_step_r(), up to its
 *   last product, made in R).
 *
 * @details Scales each column of X by its tau-scale, then computes the
 *   tau-scales of the sum and of the difference of each pair of scaled
 *   columns j > k (column j plus or minus column k), and from them the
 *   robust covariance S[j, k] = (scale(sum)^2 - scale(difference)^2) / 4
 *   (S[j, j] = 1). The scales are computed in parallel.
 *
 * @param X the m x p matrix (no missing values)
 * @param ncores the number of OpenMP threads
 * @return a list of the scaled columns (an m x p matrix) and S (p x p)
 */
// [[Rcpp::export]]
List ogk_step_cpp(const NumericMatrix& X, int ncores) {
  const std::size_t m = X.nrow();
  const std::size_t p = X.ncol();
  const double* p_X = X.begin();
  NumericMatrix scaled(m, p);
  double* p_sc = scaled.begin();
  NumericMatrix S(p, p);
  std::fill(S.begin(), S.end(), 1.0);
  double* p_S = S.begin();
  const int n_threads = std::max(ncores, 1);
  // 1. the scale of each column, and the scaled columns
  std::vector<double> mu(p), sigma(p);
  ogk_column_scales(p_X, m, p, n_threads, mu, sigma);
  #pragma omp parallel for num_threads(n_threads) schedule(static)
  for (std::size_t i = 0; i < m; i++) {
    for (std::size_t j = 0; j < p; j++) {
      p_sc[i + j * m] = p_X[i + j * m] / sigma[j];
    }
  }
  // 2. the scales of the sums and differences of the pairs of scaled
  // columns (two tasks per pair j > k)
  std::vector<std::size_t> task_j, task_k;
  for (std::size_t j = 0; j < p; j++) {
    for (std::size_t k = 0; k < j; k++) {
      task_j.push_back(j);
      task_k.push_back(k);
    }
  }
  const std::size_t n_pairs = task_j.size();
  std::vector<double> sig_sum(n_pairs), sig_diff(n_pairs);
  if (n_pairs > 0) {
    OgkWork work(m, n_threads, 2 * n_pairs);
    double* full = work.full.data();
    #pragma omp parallel num_threads(work.n_workers)
    {
      double* buf = work.buf(ogk_thread());
      #pragma omp for schedule(dynamic, 1)
      for (std::size_t t = 0; t < 2 * n_pairs; t++) {
        const std::size_t pr = t / 2;
        const double* col_j = p_sc + task_j[pr] * m;
        const double* col_k = p_sc + task_k[pr] * m;
        double mu_t;
        if (t % 2 == 0) {
          scale_tau2([&](std::size_t i) { return col_j[i] + col_k[i]; }, m,
                     buf, work.cap, full, mu_t, sig_sum[pr]);
        } else {
          scale_tau2([&](std::size_t i) { return col_j[i] - col_k[i]; }, m,
                     buf, work.cap, full, mu_t, sig_diff[pr]);
        }
      }
    }
  }
  for (std::size_t pr = 0; pr < n_pairs; pr++) {
    const double s = (sig_sum[pr] * sig_sum[pr] -
                      sig_diff[pr] * sig_diff[pr]) / 4;
    p_S[task_j[pr] + task_k[pr] * p] = s;
    p_S[task_k[pr] + task_j[pr] * p] = s;
  }
  return List::create(_["scaled"] = scaled, _["S"] = S);
}

/**
 * @brief The squared distances of the rows of Z from their robust location,
 *   in units of the robust scale of each column (bigutilsr's
 *   dist_scaleTau2_matrix_rcpp()), with the scales of the columns computed
 *   in parallel.
 *
 * @param Z the m x p matrix
 * @param ncores the number of OpenMP threads
 * @return the m distances
 */
// [[Rcpp::export]]
NumericVector ogk_dist_cpp(const NumericMatrix& Z, int ncores) {
  const std::size_t m = Z.nrow();
  const std::size_t p = Z.ncol();
  const double* p_Z = Z.begin();
  const int n_threads = std::max(ncores, 1);
  std::vector<double> mu(p), sigma(p);
  ogk_column_scales(p_Z, m, p, n_threads, mu, sigma);
  // (summed over the columns in their order, as bigutilsr)
  NumericVector d(m);
  double* p_d = d.begin();
  #pragma omp parallel for num_threads(n_threads) schedule(static)
  for (std::size_t i = 0; i < m; i++) {
    double di = 0;
    for (std::size_t j = 0; j < p; j++) {
      const double z = (p_Z[i + j * m] - mu[j]) / sigma[j];
      di += z * z;
    }
    p_d[i] = di;
  }
  return d;
}

/******************************************************************************/
