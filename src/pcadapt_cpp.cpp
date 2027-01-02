/******************************************************************************/

#include "fbm_byte_acc.h"
#include <algorithm>
#include <cmath>
#include <cstring>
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
                         int* obs, double* xy, double* um, double* uum,
                         double* t_out, std::size_t m, double na) {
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
  // over either the missing genotypes (subtracted from totals) or, when more
  // than half the individuals are missing, directly over the observed
  // genotypes (avoiding catastrophic cancellation in uutot - uum and doing
  // fewer additions), in chunks of at most 8 components
  const bool use_obs = (n_ms > n / 2);
  const int* u_idx = ms;
  std::size_t n_u = n_ms;
  if (use_obs) {
    std::size_t n_obs = 0, m_pos = 0;
    for (std::size_t i = 0; i < n; i++) {
      if (m_pos < n_ms && static_cast<std::size_t>(ms[m_pos]) == i) {
        m_pos++;
      } else {
        obs[n_obs++] = static_cast<int>(i);
      }
    }
    u_idx = obs;
    n_u = n_obs;
  }
  for (std::size_t k0 = 0; k0 < KP; k0 += 8) {
    switch (std::min<std::size_t>(8, KP - k0)) {
    case 2:
      pcadapt_chunk<2>(nz, xval, n_nz, u_idx, n_u, Ur, KP, k0, xy, um, uum);
      break;
    case 4:
      pcadapt_chunk<4>(nz, xval, n_nz, u_idx, n_u, Ur, KP, k0, xy, um, uum);
      break;
    case 6:
      pcadapt_chunk<6>(nz, xval, n_nz, u_idx, n_u, Ur, KP, k0, xy, um, uum);
      break;
    default:
      pcadapt_chunk<8>(nz, xval, n_nz, u_idx, n_u, Ur, KP, k0, xy, um, uum);
      break;
    }
  }

  // 5. the t-scores, with the arithmetic of bigsnpr's multLinReg()
  const int nona = static_cast<int>(n - n_ms);
  double deno_x = xxSum - xSum * xSum / nona;
  for (std::size_t k = 0; k < K; k++) {
    const double ySum = use_obs ? um[k] : (utot[k] - um[k]);
    const double yySum = use_obs ? uum[k] : (uutot[k] - uum[k]);
    double num = xy[k] - xSum * ySum / nona;
    double deno_y = yySum - ySum * ySum / nona;
    double deno = deno_x * deno_y - num * num;
    t_out[k * m] = (deno <= 0 || nona < 3) ? na :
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

  NumericMatrix tscores(no_init(m, K));
  double* p_t = tscores.begin();
  IntegerVector n_missing(no_init(m));
  int* p_na = n_missing.begin();
  // (NA_REAL is read once, outside the parallel loops)
  const double na = NA_REAL;
  const std::size_t* p_rows = rows.data();
  const uint64_t* p_lut = lut.data();
  const double* p_Ur = Ur.data();
  const double* p_utot = utot.data();
  const double* p_uutot = uutot.data();
  const int n_threads = omp_n_threads(ncores);
  const std::size_t n_int_stride = pad_cache_line<int>(n);
  const std::size_t n_dbl_stride = pad_cache_line<double>(n);
  const std::size_t kp_stride = pad_cache_line<double>(KP);
  std::vector<int> nz_buf(static_cast<std::size_t>(n_threads) * n_int_stride);
  std::vector<int> ms_buf(static_cast<std::size_t>(n_threads) * n_int_stride);
  std::vector<int> obs_buf(static_cast<std::size_t>(n_threads) * n_int_stride);
  std::vector<double> xval_buf(static_cast<std::size_t>(n_threads) * n_dbl_stride);
  std::vector<double> xy_buf(static_cast<std::size_t>(n_threads) * kp_stride);
  std::vector<double> um_buf(static_cast<std::size_t>(n_threads) * kp_stride);
  std::vector<double> uum_buf(static_cast<std::size_t>(n_threads) * kp_stride);
  // the loci are processed in chunks, to check for user interrupts
  const std::size_t chunk = 65536;
  for (std::size_t l0 = 0; l0 < m; l0 += chunk) {
    const std::size_t l1 = std::min(m, l0 + chunk);
    #pragma omp parallel num_threads(n_threads)
    {
      const std::size_t tid = omp_thread_id();
      int* nz = nz_buf.data() + tid * n_int_stride;
      int* ms = ms_buf.data() + tid * n_int_stride;
      int* obs = obs_buf.data() + tid * n_int_stride;
      double* xval = xval_buf.data() + tid * n_dbl_stride;
      double* xy = xy_buf.data() + tid * kp_stride;
      double* um = um_buf.data() + tid * kp_stride;
      double* uum = uum_buf.data() + tid * kp_stride;
      #pragma omp for schedule(dynamic, 256)
      for (std::size_t l = l0; l < l1; l++) {
        const unsigned char* p_col = acc.col(l);
        int n_na;
        if (contig) {
          n_na = int_codes ?
            pcadapt_locus<true, true>(p_col, p_rows, n, p_lut, code_x, run,
                                      p_Ur, KP, K, p_utot, p_uutot,
                                      max_missing, nz, xval, ms, obs,
                                      xy, um, uum, p_t + l, m, na) :
            pcadapt_locus<true, false>(p_col, p_rows, n, p_lut, code_x, run,
                                       p_Ur, KP, K, p_utot, p_uutot,
                                       max_missing, nz, xval, ms, obs,
                                       xy, um, uum, p_t + l, m, na);
        } else {
          n_na = int_codes ?
            pcadapt_locus<false, true>(p_col, p_rows, n, p_lut, code_x, run,
                                       p_Ur, KP, K, p_utot, p_uutot,
                                       max_missing, nz, xval, ms, obs,
                                       xy, um, uum, p_t + l, m, na) :
            pcadapt_locus<false, false>(p_col, p_rows, n, p_lut, code_x, run,
                                        p_Ur, KP, K, p_utot, p_uutot,
                                        max_missing, nz, xval, ms, obs,
                                        xy, um, uum, p_t + l, m, na);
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
// L1-resident tile size for streaming passes over columns
static const std::size_t OGK_TILE = 256;

/**
 * @brief The scratch memory of the robust scales: bufs_per_worker buffers of
 *   cap values per worker, and one buffer of all the m values shared by the
 *   workers.
 */
struct OgkWork {
  std::size_t m, cap, n_workers, bufs_per_worker;
  std::vector<double> bufs, full;
  /**
   * @param m_ the number of values of each vector
   * @param n_threads the most threads
   * @param n_tasks the number of scales computed in parallel
   * @param bufs_per_worker_ number of bracket buffers per worker (1 for single
   *   columns, 2 for fused sum/difference pairs)
   */
  OgkWork(std::size_t m_, int n_threads, std::size_t n_tasks,
          std::size_t bufs_per_worker_ = 1)
      : m(m_), bufs_per_worker(bufs_per_worker_) {
    // small vectors fit whole in each buffer; larger ones need ~4.3% of
    // their values in it (5.5-sigma bracket), so m / 8 (single) or m / 16
    // per buffer (pair, 2 buffers = m / 8 per worker) leaves ample margin
    const std::size_t div = (bufs_per_worker == 1) ? 8 : 16;
    cap = std::min(m, std::max(m / div, 8 * OGK_N_SAMPLE));
    const std::size_t worker_cap = bufs_per_worker * cap;
    // the budget, in doubles: max(2 m, 2^27), i.e. max(16 m bytes, 1 GB)
    const std::size_t budget = std::max(2 * m, std::size_t(1) << 27);
    const std::size_t full_size = (cap < m) ? m : 0;
    std::size_t by_memory = 1;
    if (worker_cap > 0 && budget > full_size + worker_cap) {
      by_memory = (budget - full_size) / worker_cap;
    }
    n_workers = std::max<std::size_t>(1, std::min<std::size_t>(
      std::min<std::size_t>(std::max(n_threads, 1), n_tasks), by_memory));
#ifndef _OPENMP
    n_workers = 1;
#endif
    bufs.resize(n_workers * worker_cap);
    full.resize(full_size);
  }
  // the buffer slot of worker t
  double* buf(int t, std::size_t slot = 0) {
    return bufs.data() +
      (static_cast<std::size_t>(t) * bufs_per_worker + slot) * cap;
  }
};

// the index of the calling thread in its parallel region
static inline int ogk_thread() {
#ifdef _OPENMP
  return omp_get_thread_num();
#else
  return 0;
#endif
}

// Compute bracket endpoints (lo, hi) from a sample of n_sample values in buf,
// targeting rank k out of n with a 5.5-sigma margin on each side.
static inline void ogk_sample_bracket(double* buf, std::size_t n_sample,
                                      std::size_t n, std::size_t k,
                                      double& lo, double& hi, bool& any_nan) {
  any_nan = false;
  for (std::size_t s = 0; s < n_sample; s++) {
    if (std::isnan(buf[s])) {
      any_nan = true;
      lo = hi = NA_REAL;
      return;
    }
  }
  const double q = static_cast<double>(k) / static_cast<double>(n);
  const double half = 5.5 * std::sqrt(static_cast<double>(n_sample) * 0.25);
  const double r = q * static_cast<double>(n_sample);
  const std::size_t r_lo =
    (r - half > 0) ? static_cast<std::size_t>(r - half) : 0;
  const std::size_t r_hi = std::min(
    n_sample - 1, static_cast<std::size_t>(r + half) + 1);
  std::nth_element(buf, buf + r_lo, buf + n_sample);
  lo = buf[r_lo];
  std::nth_element(buf + r_lo, buf + r_hi, buf + n_sample);
  hi = buf[r_hi];
}

// Scan one L1-resident tile of cnt values against bracket [lo, hi],
// counting values below lo, equal to lo, equal to hi, and extracting only
// values strictly inside (lo, hi) into buf (up to cap). Tracks any NaN.
static inline void ogk_scan_tile(const double* tmp, std::size_t cnt,
                                 double lo, double hi, bool same,
                                 double* buf, std::size_t cap,
                                 std::size_t& n_below, std::size_t& n_lo,
                                 std::size_t& n_hi, std::size_t& n_in,
                                 bool& any_nan) {
  if (same) {
    std::size_t b = 0, l = 0;
    unsigned char nan_flag = 0;
    for (std::size_t t = 0; t < cnt; t++) {
      const double v = tmp[t];
      b += (v < lo);
      l += (v == lo);
      nan_flag |= static_cast<unsigned char>(v != v);
    }
    n_below += b;
    n_lo += l;
    if (nan_flag) any_nan = true;
    return;
  }
  unsigned char mask[OGK_TILE];
  std::size_t b = 0, l = 0, h = 0, blk_in = 0;
  unsigned char nan_flag = 0;
  for (std::size_t t = 0; t < cnt; t++) {
    const double v = tmp[t];
    b += (v < lo);
    l += (v == lo);
    h += (v == hi);
    const unsigned char is_in =
      static_cast<unsigned char>((v > lo) & (v < hi));
    mask[t] = is_in;
    blk_in += is_in;
    nan_flag |= static_cast<unsigned char>(v != v);
  }
  n_below += b;
  n_lo += l;
  n_hi += h;
  if (nan_flag) any_nan = true;
  if (blk_in == 0) return;
  if (n_in + blk_in > cap) {
    // Still count n_in accurately so the caller knows it overflowed cap
    n_in += blk_in;
    return;
  }
  // Skip 8 zero mask bytes at a time via memcpy (endian-safe, no UB)
  std::size_t t0 = 0;
  for (; t0 + 8 <= cnt; t0 += 8) {
    uint64_t w;
    std::memcpy(&w, mask + t0, 8);
    if (w != 0) {
      for (std::size_t u = 0; u < 8; u++) {
        if (mask[t0 + u]) buf[n_in++] = tmp[t0 + u];
      }
    }
  }
  for (; t0 < cnt; t0++) {
    if (mask[t0]) buf[n_in++] = tmp[t0];
  }
}

// Resolve order statistics k (and k + 1 if both) from bracket counts and buf;
// returns true if resolved inside the bracket, false if full fallback needed.
static inline bool ogk_resolve_bracket(double lo, double hi,
                                       std::size_t n_below, std::size_t n_lo,
                                       std::size_t n_hi, std::size_t n_in,
                                       std::size_t cap, std::size_t k,
                                       bool both, double* buf,
                                       double& v1, double& v2) {
  const std::size_t e_lo = n_below + n_lo;
  const std::size_t e_in = e_lo + n_in;
  const std::size_t e_hi = e_in + n_hi;
  // Require both k and (when both) k + 1 to lie within [n_below, e_hi) so we
  // never need to track min_above across the whole vector.
  if (n_in > cap || k < n_below || k + (both ? 1 : 0) >= e_hi) {
    return false;
  }
  auto from_rank = [&](std::size_t j, std::size_t r_buf) -> double {
    if (j < e_lo) return lo;
    if (j < e_in) {
      return (j - e_lo == r_buf) ? buf[r_buf] :
        *std::min_element(buf + (j - e_lo), buf + n_in);
    }
    return hi;
  };
  std::size_t r_buf = n_in;
  if (k >= e_lo && k < e_in) {
    r_buf = k - e_lo;
    std::nth_element(buf, buf + r_buf, buf + n_in);
  }
  v1 = from_rank(k, r_buf);
  if (both) v2 = from_rank(k + 1, r_buf);
  return true;
}

// Exact fallback on a contiguous buffer of n values (checks for NaN).
static inline void ogk_nth_exact(double* arr, std::size_t n, std::size_t k,
                                 bool both, double& v1, double& v2) {
  for (std::size_t i = 0; i < n; i++) {
    if (std::isnan(arr[i])) {
      v1 = v2 = NA_REAL;
      return;
    }
  }
  std::nth_element(arr, arr + k, arr + n);
  v1 = arr[k];
  if (both) v2 = *std::min_element(arr + k + 1, arr + n);
}

/**
 * @brief The order statistics k and k + 1 (0-based, the smallest is 0) of n
 *   values.
 *
 * @details If the n values fit in buf (cap >= n), they are copied into it and
 *   std::nth_element() finds the order statistic, as bigutilsr does.
 *   Otherwise, in the manner of Floyd-Rivest selection: two values lo <= hi
 *   chosen from a regular sample of the values bracket the k-th smallest with
 *   high probability; one tiled pass over the values counts those below lo,
 *   equal to lo and equal to hi, and extracts only those strictly inside
 *   (lo, hi) (~4.3% of them) into buf for std::nth_element(). If any NaN is
 *   present, NA_REAL is returned. If the order statistic falls outside the
 *   bracket or more than cap values fall inside it, all values are copied into
 *   the shared buffer full, one worker at a time.
 */
template <class X>
static void order_stats(const X& x, std::size_t n, std::size_t k, bool both,
                        double* buf, std::size_t cap, double* full,
                        double& v1, double& v2) {
  if (cap >= n) {
    for (std::size_t i = 0; i < n; i++) buf[i] = x(i);
    ogk_nth_exact(buf, n, k, both, v1, v2);
    return;
  }
  const std::size_t n_sample = OGK_N_SAMPLE;
  const std::size_t step = n / n_sample;
  for (std::size_t s = 0; s < n_sample; s++) buf[s] = x(s * step);
  double lo, hi;
  bool any_nan = false;
  ogk_sample_bracket(buf, n_sample, n, k, lo, hi, any_nan);
  if (any_nan) {
    v1 = v2 = NA_REAL;
    return;
  }
  const bool same = !(lo < hi);
  std::size_t n_below = 0, n_lo = 0, n_hi = 0, n_in = 0;
  double tmp[OGK_TILE];
  for (std::size_t i0 = 0; i0 < n; i0 += OGK_TILE) {
    const std::size_t cnt = std::min<std::size_t>(OGK_TILE, n - i0);
    for (std::size_t t = 0; t < cnt; t++) tmp[t] = x(i0 + t);
    ogk_scan_tile(tmp, cnt, lo, hi, same, buf, cap,
                  n_below, n_lo, n_hi, n_in, any_nan);
  }
  if (any_nan) {
    v1 = v2 = NA_REAL;
    return;
  }
  if (ogk_resolve_bracket(lo, hi, n_below, n_lo, n_hi, n_in, cap, k, both,
                          buf, v1, v2)) {
    return;
  }
  #pragma omp critical(tidypopgen_ogk_full)
  {
    for (std::size_t i = 0; i < n; i++) full[i] = x(i);
    ogk_nth_exact(full, n, k, both, v1, v2);
  }
}

/**
 * @brief Fused order statistics of (col_j + col_k) and (col_j - col_k) (or
 *   their absolute deviations from med_p and med_m when IS_ABS is true),
 *   reading col_j and col_k once per pass.
 */
template <bool IS_ABS>
static void order_stats_pair(const double* col_j, const double* col_k,
                             std::size_t n, std::size_t k, bool both,
                             double med_p, double med_m,
                             double* buf_p, double* buf_m, std::size_t cap,
                             double* full,
                             double& v1_p, double& v2_p,
                             double& v1_m, double& v2_m) {
  auto eval_p = [&](std::size_t i) -> double {
    const double v = col_j[i] + col_k[i];
    return IS_ABS ? std::abs(v - med_p) : v;
  };
  auto eval_m = [&](std::size_t i) -> double {
    const double v = col_j[i] - col_k[i];
    return IS_ABS ? std::abs(v - med_m) : v;
  };
  if (cap >= n) {
    for (std::size_t i = 0; i < n; i++) {
      const double a = col_j[i], b = col_k[i];
      const double vp = a + b, vm = a - b;
      buf_p[i] = IS_ABS ? std::abs(vp - med_p) : vp;
      buf_m[i] = IS_ABS ? std::abs(vm - med_m) : vm;
    }
    ogk_nth_exact(buf_p, n, k, both, v1_p, v2_p);
    ogk_nth_exact(buf_m, n, k, both, v1_m, v2_m);
    return;
  }
  const std::size_t n_sample = OGK_N_SAMPLE;
  const std::size_t step = n / n_sample;
  for (std::size_t s = 0; s < n_sample; s++) {
    const std::size_t idx = s * step;
    const double a = col_j[idx], b = col_k[idx];
    const double vp = a + b, vm = a - b;
    buf_p[s] = IS_ABS ? std::abs(vp - med_p) : vp;
    buf_m[s] = IS_ABS ? std::abs(vm - med_m) : vm;
  }
  double lo_p, hi_p, lo_m, hi_m;
  bool nan_p = false, nan_m = false;
  ogk_sample_bracket(buf_p, n_sample, n, k, lo_p, hi_p, nan_p);
  ogk_sample_bracket(buf_m, n_sample, n, k, lo_m, hi_m, nan_m);
  const bool same_p = !(lo_p < hi_p);
  const bool same_m = !(lo_m < hi_m);
  std::size_t n_below_p = 0, n_lo_p = 0, n_hi_p = 0, n_in_p = 0;
  std::size_t n_below_m = 0, n_lo_m = 0, n_hi_m = 0, n_in_m = 0;
  double tmp_p[OGK_TILE], tmp_m[OGK_TILE];
  for (std::size_t i0 = 0; i0 < n; i0 += OGK_TILE) {
    const std::size_t cnt = std::min<std::size_t>(OGK_TILE, n - i0);
    const double* pj = col_j + i0;
    const double* pk = col_k + i0;
    for (std::size_t t = 0; t < cnt; t++) {
      const double a = pj[t], b = pk[t];
      const double vp = a + b, vm = a - b;
      tmp_p[t] = IS_ABS ? std::abs(vp - med_p) : vp;
      tmp_m[t] = IS_ABS ? std::abs(vm - med_m) : vm;
    }
    if (!nan_p) {
      ogk_scan_tile(tmp_p, cnt, lo_p, hi_p, same_p, buf_p, cap,
                    n_below_p, n_lo_p, n_hi_p, n_in_p, nan_p);
    }
    if (!nan_m) {
      ogk_scan_tile(tmp_m, cnt, lo_m, hi_m, same_m, buf_m, cap,
                    n_below_m, n_lo_m, n_hi_m, n_in_m, nan_m);
    }
  }
  if (nan_p) {
    v1_p = v2_p = NA_REAL;
  } else if (!ogk_resolve_bracket(lo_p, hi_p, n_below_p, n_lo_p, n_hi_p,
                                  n_in_p, cap, k, both, buf_p, v1_p, v2_p)) {
    #pragma omp critical(tidypopgen_ogk_full)
    {
      for (std::size_t i = 0; i < n; i++) full[i] = eval_p(i);
      ogk_nth_exact(full, n, k, both, v1_p, v2_p);
    }
  }
  if (nan_m) {
    v1_m = v2_m = NA_REAL;
  } else if (!ogk_resolve_bracket(lo_m, hi_m, n_below_m, n_lo_m, n_hi_m,
                                  n_in_m, cap, k, both, buf_m, v1_m, v2_m)) {
    #pragma omp critical(tidypopgen_ogk_full)
    {
      for (std::size_t i = 0; i < n; i++) full[i] = eval_m(i);
      ogk_nth_exact(full, n, k, both, v1_m, v2_m);
    }
  }
}

/**
 * @brief The median of n values, as bigutilsr's median_cpp() (the mean of
 *   the two middle values for an even n).
 */
template <class X>
static double ogk_median(const X& x, std::size_t n, double* buf,
                         std::size_t cap, double* full) {
  if (n == 0) return NA_REAL;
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
    const double xi = x(i);
    const double dev = std::abs(xi - medx) / sigma0_c1;
    double w_i = 1 - dev * dev;
    if (w_i > 0) {
      w_i *= w_i;
      mu += xi * w_i;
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
  if (m == 0 || p == 0) {
    std::fill(mu.begin(), mu.end(), NA_REAL);
    std::fill(sigma.begin(), sigma.end(), NA_REAL);
    return;
  }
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
 *   (S[j, j] = 1). The sum and difference of each pair are fused into the
 *   same passes over col_j and col_k, and passes 3-4 are tiled across groups
 *   of pairs sharing columns, keeping bigutilsr's exact summation order.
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
  NumericMatrix scaled(no_init(m, p));
  double* p_sc = scaled.begin();
  NumericMatrix S(p, p);
  std::fill(S.begin(), S.end(), 1.0);
  double* p_S = S.begin();
  if (m == 0 || p == 0) {
    if (p > 1) {
      std::fill(S.begin(), S.end(), NA_REAL);
      for (std::size_t j = 0; j < p; j++) p_S[j + j * p] = 1.0;
    }
    return List::create(_["scaled"] = scaled, _["S"] = S);
  }
  const int n_threads = std::max(ncores, 1);
  // 1. the scale of each column, and the scaled columns (contiguous by column)
  std::vector<double> mu(p), sigma(p);
  ogk_column_scales(p_X, m, p, n_threads, mu, sigma);
  #pragma omp parallel num_threads(n_threads)
  {
    for (std::size_t j = 0; j < p; j++) {
      const double* col_in = p_X + j * m;
      double* col_out = p_sc + j * m;
      const double sig = sigma[j];
      #pragma omp for schedule(static) nowait
      for (std::size_t i = 0; i < m; i++) {
        col_out[i] = col_in[i] / sig;
      }
    }
  }
  // 2. the scales of the sums and differences of the pairs of scaled columns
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
    const bool is_even = (m % 2) == 0;
    const std::size_t ind_mid = m / 2 - is_even;
    std::vector<double> med_sum(n_pairs), mad_sum(n_pairs);
    std::vector<double> med_diff(n_pairs), mad_diff(n_pairs);

    if (n_pairs == 1 && n_threads >= 2) {
      // Single pair on 2+ threads: keep sum and diff as 2 parallel tasks
      OgkWork work(m, n_threads, 2);
      double* full = work.full.data();
      #pragma omp parallel num_threads(work.n_workers)
      {
        double* buf = work.buf(ogk_thread());
        #pragma omp for schedule(dynamic, 1)
        for (std::size_t t = 0; t < 2; t++) {
          const double* col_j = p_sc + task_j[0] * m;
          const double* col_k = p_sc + task_k[0] * m;
          double mu_t;
          if (t == 0) {
            scale_tau2([&](std::size_t i) { return col_j[i] + col_k[i]; }, m,
                       buf, work.cap, full, mu_t, sig_sum[0]);
          } else {
            scale_tau2([&](std::size_t i) { return col_j[i] - col_k[i]; }, m,
                       buf, work.cap, full, mu_t, sig_diff[0]);
          }
        }
      }
    } else {
      // Passes 1 & 2: fused sum + diff median and MAD per pair (halves DRAM reads)
      OgkWork work(m, n_threads, n_pairs, 2);
      double* full = work.full.data();
      #pragma omp parallel num_threads(work.n_workers)
      {
        const int tid = ogk_thread();
        double* buf_p = work.buf(tid, 0);
        double* buf_m = work.buf(tid, 1);
        #pragma omp for schedule(dynamic, 1)
        for (std::size_t pr = 0; pr < n_pairs; pr++) {
          const double* col_j = p_sc + task_j[pr] * m;
          const double* col_k = p_sc + task_k[pr] * m;
          double v1_p, v2_p = 0, v1_m, v2_m = 0;
          order_stats_pair<false>(col_j, col_k, m, ind_mid, is_even, 0.0, 0.0,
                                  buf_p, buf_m, work.cap, full,
                                  v1_p, v2_p, v1_m, v2_m);
          const double mp = is_even ? (v1_p + v2_p) / 2 : v1_p;
          const double mm = is_even ? (v1_m + v2_m) / 2 : v1_m;
          med_sum[pr] = mp;
          med_diff[pr] = mm;
          order_stats_pair<true>(col_j, col_k, m, ind_mid, is_even, mp, mm,
                                 buf_p, buf_m, work.cap, full,
                                 v1_p, v2_p, v1_m, v2_m);
          mad_sum[pr] = is_even ? (v1_p + v2_p) / 2 : v1_p;
          mad_diff[pr] = is_even ? (v1_m + v2_m) / 2 : v1_m;
        }
      }
      // Passes 3 & 4: tiled across groups of pairs sharing columns, keeping
      // exact i = 0..m-1 summation order for bit-for-bit parity with bigutilsr
      const double c1 = 4.5;
      const double c2 = 3.0;
      const double c3 = 0.92471539217613152;
      const double c4 = c2 * c2;
      const std::size_t n_grp =
        std::min<std::size_t>(static_cast<std::size_t>(n_threads), n_pairs);
      #pragma omp parallel for num_threads(n_grp) schedule(static)
      for (std::size_t g = 0; g < n_grp; g++) {
        const std::size_t p0 = (g * n_pairs) / n_grp;
        const std::size_t p1 = ((g + 1) * n_pairs) / n_grp;
        const std::size_t cnt_p = p1 - p0;
        std::vector<double> mu_s(cnt_p, 0.0), w_s(cnt_p, 0.0);
        std::vector<double> mu_d(cnt_p, 0.0), w_d(cnt_p, 0.0);
        std::vector<double> s1_s(cnt_p), s1_d(cnt_p);
        for (std::size_t q = 0; q < cnt_p; q++) {
          s1_s[q] = mad_sum[p0 + q] * c1;
          s1_d[q] = mad_diff[p0 + q] * c1;
        }
        // Pass 3: weighted means (sum and diff fused, L1-tiled across group)
        const std::size_t tile = 512;
        for (std::size_t i0 = 0; i0 < m; i0 += tile) {
          const std::size_t cnt = std::min<std::size_t>(tile, m - i0);
          for (std::size_t q = 0; q < cnt_p; q++) {
            const std::size_t pr = p0 + q;
            const double* cj = p_sc + task_j[pr] * m + i0;
            const double* ck = p_sc + task_k[pr] * m + i0;
            const double mp = med_sum[pr], mm = med_diff[pr];
            const double sc1_p = s1_s[q], sc1_m = s1_d[q];
            double ms = mu_s[q], ws = w_s[q];
            double md = mu_d[q], wd = w_d[q];
            for (std::size_t t = 0; t < cnt; t++) {
              const double a = cj[t], b = ck[t];
              const double vp = a + b;
              const double dev_p = std::abs(vp - mp) / sc1_p;
              double wp = 1 - dev_p * dev_p;
              if (wp > 0) {
                wp *= wp;
                ms += vp * wp;
                ws += wp;
              }
              const double vm = a - b;
              const double dev_m = std::abs(vm - mm) / sc1_m;
              double wm = 1 - dev_m * dev_m;
              if (wm > 0) {
                wm *= wm;
                md += vm * wm;
                wd += wm;
              }
            }
            mu_s[q] = ms; w_s[q] = ws;
            mu_d[q] = md; w_d[q] = wd;
          }
        }
        for (std::size_t q = 0; q < cnt_p; q++) {
          mu_s[q] /= w_s[q];
          mu_d[q] /= w_d[q];
        }
        // Pass 4: tau-scales (sum and diff fused, L1-tiled across group)
        std::vector<double> rho_s(cnt_p, 0.0), rho_d(cnt_p, 0.0);
        for (std::size_t i0 = 0; i0 < m; i0 += tile) {
          const std::size_t cnt = std::min<std::size_t>(tile, m - i0);
          for (std::size_t q = 0; q < cnt_p; q++) {
            const std::size_t pr = p0 + q;
            const double* cj = p_sc + task_j[pr] * m + i0;
            const double* ck = p_sc + task_k[pr] * m + i0;
            const double ms = mu_s[q], md = mu_d[q];
            const double ss = mad_sum[pr], sd = mad_diff[pr];
            double rs = rho_s[q], rd = rho_d[q];
            for (std::size_t t = 0; t < cnt; t++) {
              const double a = cj[t], b = ck[t];
              const double xp = ((a + b) - ms) / ss;
              rs += std::min(xp * xp, c4);
              const double xm = ((a - b) - md) / sd;
              rd += std::min(xm * xm, c4);
            }
            rho_s[q] = rs;
            rho_d[q] = rd;
          }
        }
        const double denom = static_cast<double>(m) * c3;
        for (std::size_t q = 0; q < cnt_p; q++) {
          const std::size_t pr = p0 + q;
          sig_sum[pr] = mad_sum[pr] * ::sqrt(rho_s[q] / denom);
          sig_diff[pr] = mad_diff[pr] * ::sqrt(rho_d[q] / denom);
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
 *   in parallel and the distance loop tiled for contiguous SIMD access.
 *
 * @param Z the m x p matrix
 * @param ncores the number of OpenMP threads
 * @return the m distances
 */
// [[Rcpp::export]]
NumericVector ogk_dist_cpp(const NumericMatrix& Z, int ncores) {
  const std::size_t m = Z.nrow();
  const std::size_t p = Z.ncol();
  if (m == 0 || p == 0) {
    return NumericVector(m, 0.0);
  }
  const double* p_Z = Z.begin();
  const int n_threads = std::max(ncores, 1);
  std::vector<double> mu(p), sigma(p);
  ogk_column_scales(p_Z, m, p, n_threads, mu, sigma);
  // (summed over the columns in their order, as bigutilsr, tiled for SIMD)
  NumericVector d(m);
  double* p_d = d.begin();
  const std::size_t tile = 1024;
  const std::size_t n_tiles = (m + tile - 1) / tile;
  #pragma omp parallel for num_threads(n_threads) schedule(static)
  for (std::size_t ti = 0; ti < n_tiles; ti++) {
    const std::size_t i0 = ti * tile;
    const std::size_t cnt = std::min<std::size_t>(tile, m - i0);
    double acc[1024];
    for (std::size_t t = 0; t < cnt; t++) acc[t] = 0.0;
    for (std::size_t j = 0; j < p; j++) {
      const double* col = p_Z + j * m + i0;
      const double muj = mu[j];
      const double sigj = sigma[j];
      for (std::size_t t = 0; t < cnt; t++) {
        const double z = (col[t] - muj) / sigj;
        acc[t] += z * z;
      }
    }
    for (std::size_t t = 0; t < cnt; t++) p_d[i0 + t] = acc[t];
  }
  return d;
}

/**
 * @brief Exact median and range (min, max) of a numeric vector in one pass,
 *   using bracketed Floyd-Rivest selection (identical to stats::median() and
 *   range()).
 *
 * @param x numeric vector (possibly containing NA/NaN or Inf)
 * @param na_rm if true, skip NA/NaN values; if false, return NA if any NA/NaN
 * @return named numeric vector with elements "median", "min", "max", "n"
 */
// [[Rcpp::export]]
NumericVector ogk_median_range_cpp(const NumericVector& x, bool na_rm = true) {
  const std::size_t n = x.size();
  const double* px = x.begin();
  NumericVector out = NumericVector::create(
    _["median"] = NA_REAL,
    _["min"] = R_PosInf,
    _["max"] = R_NegInf,
    _["n"] = 0.0
  );
  if (n == 0) return out;

  const std::size_t cap = std::min(n, std::max(n / 8, 8 * OGK_N_SAMPLE));
  if (cap >= n) {
    // Small vector: collect values directly and compute exact median + range
    std::vector<double> buf;
    buf.reserve(n);
    double mn = R_PosInf, mx = R_NegInf;
    for (std::size_t i = 0; i < n; i++) {
      const double v = px[i];
      if (std::isnan(v)) {
        if (!na_rm) {
          out["min"] = NA_REAL;
          out["max"] = NA_REAL;
          return out;
        }
        continue;
      }
      if (v < mn) mn = v;
      if (v > mx) mx = v;
      buf.push_back(v);
    }
    const std::size_t nv = buf.size();
    out["n"] = static_cast<double>(nv);
    if (nv == 0) return out;
    out["min"] = mn;
    out["max"] = mx;
    const bool is_even = (nv % 2) == 0;
    const std::size_t ind_mid = nv / 2 - is_even;
    std::nth_element(buf.begin(), buf.begin() + ind_mid, buf.end());
    const double v1 = buf[ind_mid];
    if (!is_even) {
      out["median"] = v1;
    } else {
      const double v2 = *std::min_element(buf.begin() + ind_mid + 1, buf.end());
      out["median"] = (v1 + v2) / 2;
    }
    return out;
  }

  // Large vector: draw a regular sample of non-NaN values to form a bracket
  std::vector<double> buf(cap);
  const std::size_t n_sample = OGK_N_SAMPLE;
  const std::size_t step = n / n_sample;
  std::size_t m_s = 0;
  for (std::size_t s = 0; s < n_sample; s++) {
    const double v = px[s * step];
    if (std::isnan(v)) {
      if (!na_rm) {
        out["min"] = NA_REAL;
        out["max"] = NA_REAL;
        return out;
      }
    } else {
      buf[m_s++] = v;
    }
  }

  bool use_bracket = (m_s >= 1024);
  double lo = 0.0, hi = 0.0;
  bool same = false;
  if (use_bracket) {
    const double half = 5.5 * std::sqrt(static_cast<double>(m_s) * 0.25);
    const double r = 0.5 * static_cast<double>(m_s);
    const std::size_t r_lo =
      (r - half > 0) ? static_cast<std::size_t>(r - half) : 0;
    const std::size_t r_hi = std::min(
      m_s - 1, static_cast<std::size_t>(r + half) + 1);
    std::nth_element(buf.begin(), buf.begin() + r_lo, buf.begin() + m_s);
    lo = buf[r_lo];
    std::nth_element(buf.begin() + r_lo, buf.begin() + r_hi,
                     buf.begin() + m_s);
    hi = buf[r_hi];
    same = !(lo < hi);
  }

  if (use_bracket) {
    std::size_t n_valid = 0, n_below = 0, n_lo = 0, n_hi = 0, n_in = 0;
    double mn = R_PosInf, mx = R_NegInf;
    unsigned char mask[OGK_TILE];
    for (std::size_t i0 = 0; i0 < n; i0 += OGK_TILE) {
      const std::size_t cnt = std::min<std::size_t>(OGK_TILE, n - i0);
      const double* p = px + i0;
      std::size_t blk_in = 0;
      bool saw_nan = false;
      for (std::size_t t = 0; t < cnt; t++) {
        const double v = p[t];
        if (v != v) {
          saw_nan = true;
          mask[t] = 0;
          continue;
        }
        n_valid++;
        if (v < mn) mn = v;
        if (v > mx) mx = v;
        n_below += (v < lo);
        n_lo += (v == lo);
        n_hi += (!same) & (v == hi);
        const unsigned char is_in =
          static_cast<unsigned char>((!same) & (v > lo) & (v < hi));
        mask[t] = is_in;
        blk_in += is_in;
      }
      if (saw_nan && !na_rm) {
        out["min"] = NA_REAL;
        out["max"] = NA_REAL;
        return out;
      }
      if (blk_in > 0) {
        if (n_in + blk_in > cap) {
          n_in += blk_in;
        } else {
          std::size_t t0 = 0;
          for (; t0 + 8 <= cnt; t0 += 8) {
            uint64_t w;
            std::memcpy(&w, mask + t0, 8);
            if (w != 0) {
              for (std::size_t u = 0; u < 8; u++) {
                if (mask[t0 + u]) buf[n_in++] = p[t0 + u];
              }
            }
          }
          for (; t0 < cnt; t0++) {
            if (mask[t0]) buf[n_in++] = p[t0];
          }
        }
      }
    }
    out["n"] = static_cast<double>(n_valid);
    if (n_valid == 0) return out;
    out["min"] = mn;
    out["max"] = mx;
    const bool is_even = (n_valid % 2) == 0;
    const std::size_t ind_mid = n_valid / 2 - is_even;
    double v1 = 0, v2 = 0;
    if (ogk_resolve_bracket(lo, hi, n_below, n_lo, n_hi, n_in, cap, ind_mid,
                            is_even, buf.data(), v1, v2)) {
      out["median"] = is_even ? (v1 + v2) / 2 : v1;
      return out;
    }
  }

  // Fallback: collect all non-NaN values and run std::nth_element()
  buf.clear();
  buf.shrink_to_fit();
  std::vector<double> full;
  full.reserve(n);
  double mn = R_PosInf, mx = R_NegInf;
  for (std::size_t i = 0; i < n; i++) {
    const double v = px[i];
    if (std::isnan(v)) {
      if (!na_rm) {
        out["min"] = NA_REAL;
        out["max"] = NA_REAL;
        return out;
      }
      continue;
    }
    if (v < mn) mn = v;
    if (v > mx) mx = v;
    full.push_back(v);
  }
  const std::size_t nv = full.size();
  out["n"] = static_cast<double>(nv);
  if (nv == 0) return out;
  out["min"] = mn;
  out["max"] = mx;
  const bool is_even = (nv % 2) == 0;
  const std::size_t ind_mid = nv / 2 - is_even;
  std::nth_element(full.begin(), full.begin() + ind_mid, full.end());
  const double v1 = full[ind_mid];
  if (!is_even) {
    out["median"] = v1;
  } else {
    const double v2 = *std::min_element(full.begin() + ind_mid + 1, full.end());
    out["median"] = (v1 + v2) / 2;
  }
  return out;
}

/**
 * @brief Reweighted mean (wcenter) and covariance (wcov) of the rows of X
 *   with d[i] < thr, without copying U.in or sweep(U.in, ...).
 *
 * @details Uses fixed-size row blocks (65,536 rows) reduced in deterministic
 *   block order with long double accumulators, so the results are bit-for-bit
 *   identical across any thread count and match colMeans() / crossprod() to
 *   ~1e-15.
 *
 * @param X m x p matrix of t-scores
 * @param d length-m vector of OGK distances
 * @param thr distance cutoff (quantile * cdelta)
 * @param ncores number of OpenMP threads
 * @return list(n_in, center, cov)
 */
// [[Rcpp::export]]
List ogk_reweight_cov_cpp(const NumericMatrix& X, const NumericVector& d,
                          double thr, int ncores) {
  const std::size_t m = X.nrow();
  const std::size_t p = X.ncol();
  if (static_cast<std::size_t>(d.size()) != m) {
    Rcpp::stop("d must have length nrow(X).");
  }
  const double* p_X = X.begin();
  const double* p_d = d.begin();
  const int n_threads = std::max(ncores, 1);

  const std::size_t block = 65536;
  const std::size_t n_blocks = (m + block - 1) / block;
  std::vector<std::size_t> blk_n(n_blocks, 0);
  std::vector<long double> blk_sum(n_blocks * p, 0.0L);

  // Pass 1: count inliers (d[i] < thr) and sum columns per fixed block
  #pragma omp parallel for num_threads(n_threads) schedule(static)
  for (std::size_t b = 0; b < n_blocks; b++) {
    const std::size_t i0 = b * block;
    const std::size_t i1 = std::min(m, i0 + block);
    std::size_t cnt_in = 0;
    for (std::size_t i = i0; i < i1; i++) {
      cnt_in += (p_d[i] < thr);
    }
    blk_n[b] = cnt_in;
    if (cnt_in == 0) continue;
    long double* bs = blk_sum.data() + b * p;
    for (std::size_t j = 0; j < p; j++) {
      const double* col = p_X + j * m;
      long double s = 0.0L;
      for (std::size_t i = i0; i < i1; i++) {
        if (p_d[i] < thr) s += static_cast<long double>(col[i]);
      }
      bs[j] = s;
    }
  }

  std::size_t n_in = 0;
  std::vector<long double> tot_sum(p, 0.0L);
  for (std::size_t b = 0; b < n_blocks; b++) {
    n_in += blk_n[b];
    const long double* bs = blk_sum.data() + b * p;
    for (std::size_t j = 0; j < p; j++) tot_sum[j] += bs[j];
  }

  NumericVector center(p);
  NumericMatrix cov(p, p);
  if (n_in <= 1) {
    return List::create(
      _["n_in"] = static_cast<double>(n_in),
      _["center"] = center,
      _["cov"] = cov
    );
  }
  for (std::size_t j = 0; j < p; j++) {
    center[j] = static_cast<double>(tot_sum[j] / static_cast<long double>(n_in));
  }
  const double* p_c = center.begin();

  // Pass 2: upper-triangle cross-product of centered inliers per fixed block,
  // tiled into L1-resident column buffers for SIMD dot products
  const std::size_t n_tri = p * (p + 1) / 2;
  std::vector<long double> blk_cov(n_blocks * n_tri, 0.0L);
  const std::size_t sub_tile =
    std::max<std::size_t>(64, std::min<std::size_t>(512, 4096 / std::max<std::size_t>(1, p)));

  #pragma omp parallel num_threads(n_threads)
  {
    std::vector<double> tile_dx(p * sub_tile);
    std::vector<std::size_t> idx_in(sub_tile);
    std::vector<long double> local_cov(n_tri);
    #pragma omp for schedule(static)
    for (std::size_t b = 0; b < n_blocks; b++) {
      if (blk_n[b] == 0) continue;
      std::fill(local_cov.begin(), local_cov.end(), 0.0L);
      const std::size_t i0 = b * block;
      const std::size_t i1 = std::min(m, i0 + block);
      for (std::size_t s0 = i0; s0 < i1; s0 += sub_tile) {
        const std::size_t s1 = std::min(i1, s0 + sub_tile);
        std::size_t cnt = 0;
        for (std::size_t i = s0; i < s1; i++) {
          if (p_d[i] < thr) idx_in[cnt++] = i;
        }
        if (cnt == 0) continue;
        for (std::size_t j = 0; j < p; j++) {
          const double* col = p_X + j * m;
          const double cj = p_c[j];
          double* dst = tile_dx.data() + j * sub_tile;
          for (std::size_t t = 0; t < cnt; t++) {
            dst[t] = col[idx_in[t]] - cj;
          }
        }
        std::size_t idx = 0;
        for (std::size_t j = 0; j < p; j++) {
          const double* dj = tile_dx.data() + j * sub_tile;
          for (std::size_t l = j; l < p; l++) {
            const double* dl = tile_dx.data() + l * sub_tile;
            double acc = 0.0;
            for (std::size_t t = 0; t < cnt; t++) {
              acc += dj[t] * dl[t];
            }
            local_cov[idx++] += static_cast<long double>(acc);
          }
        }
      }
      long double* bc = blk_cov.data() + b * n_tri;
      for (std::size_t idx = 0; idx < n_tri; idx++) bc[idx] = local_cov[idx];
    }
  }

  std::vector<long double> tot_cov(n_tri, 0.0L);
  for (std::size_t b = 0; b < n_blocks; b++) {
    const long double* bc = blk_cov.data() + b * n_tri;
    for (std::size_t idx = 0; idx < n_tri; idx++) tot_cov[idx] += bc[idx];
  }
  double* p_cov = cov.begin();
  const long double inv_n = 1.0L / static_cast<long double>(n_in);
  std::size_t idx = 0;
  for (std::size_t j = 0; j < p; j++) {
    for (std::size_t l = j; l < p; l++) {
      const double v = static_cast<double>(tot_cov[idx++] * inv_n);
      p_cov[j + l * p] = v;
      p_cov[l + j * p] = v;
    }
  }
  return List::create(
    _["n_in"] = static_cast<double>(n_in),
    _["center"] = center,
    _["cov"] = cov
  );
}

/**
 * @brief Squared Mahalanobis distances of the rows of X given center and
 *   inverted covariance inv_cov, in one L1-tiled parallel pass (no copies).
 *
 * @param X m x p matrix
 * @param center length-p centre vector
 * @param inv_cov p x p inverse covariance matrix (from R's solve(wcov))
 * @param ncores number of OpenMP threads
 * @return length-m vector of squared Mahalanobis distances
 */
// [[Rcpp::export]]
NumericVector ogk_mahalanobis_cpp(const NumericMatrix& X,
                                  const NumericVector& center,
                                  const NumericMatrix& inv_cov,
                                  int ncores) {
  const std::size_t m = X.nrow();
  const std::size_t p = X.ncol();
  if (static_cast<std::size_t>(center.size()) != p ||
      static_cast<std::size_t>(inv_cov.nrow()) != p ||
      static_cast<std::size_t>(inv_cov.ncol()) != p) {
    Rcpp::stop("center and inv_cov dimensions must match ncol(X).");
  }
  const double* p_X = X.begin();
  const double* p_c = center.begin();
  const double* p_ic = inv_cov.begin();
  const int n_threads = std::max(ncores, 1);

  NumericVector dist(m);
  double* p_dist = dist.begin();
  if (m == 0) return dist;

  // Precompute diagonal entries and symmetrized off-diagonal sums
  std::vector<double> diag_ic(p);
  std::vector<double> off_ic(p * p, 0.0);
  for (std::size_t j = 0; j < p; j++) {
    diag_ic[j] = p_ic[j + j * p];
    for (std::size_t l = j + 1; l < p; l++) {
      off_ic[j * p + l] = p_ic[j + l * p] + p_ic[l + j * p];
    }
  }

  const std::size_t tile =
    std::max<std::size_t>(64, std::min<std::size_t>(512, 4096 / std::max<std::size_t>(1, p)));
  const std::size_t n_tiles = (m + tile - 1) / tile;

  #pragma omp parallel num_threads(n_threads)
  {
    std::vector<double> dx(p * tile);
    std::vector<double> acc(tile);
    #pragma omp for schedule(static)
    for (std::size_t ti = 0; ti < n_tiles; ti++) {
      const std::size_t i0 = ti * tile;
      const std::size_t cnt = std::min<std::size_t>(tile, m - i0);
      for (std::size_t j = 0; j < p; j++) {
        const double* col = p_X + j * m + i0;
        const double cj = p_c[j];
        double* dj = dx.data() + j * tile;
        for (std::size_t t = 0; t < cnt; t++) {
          dj[t] = col[t] - cj;
        }
      }
      std::fill(acc.begin(), acc.begin() + cnt, 0.0);
      for (std::size_t j = 0; j < p; j++) {
        const double* dj = dx.data() + j * tile;
        const double djj = diag_ic[j];
        for (std::size_t t = 0; t < cnt; t++) {
          acc[t] += djj * dj[t] * dj[t];
        }
        for (std::size_t l = j + 1; l < p; l++) {
          const double* dl = dx.data() + l * tile;
          const double c2 = off_ic[j * p + l];
          for (std::size_t t = 0; t < cnt; t++) {
            acc[t] += c2 * dj[t] * dl[t];
          }
        }
      }
      double* dst = p_dist + i0;
      for (std::size_t t = 0; t < cnt; t++) dst[t] = acc[t];
    }
  }
  return dist;
}

/**
 * @brief Subset rows of an m x p matrix by a logical mask (parallel over
 *   columns), for filtering untested loci in gt_pcadapt().
 */
// [[Rcpp::export]]
NumericMatrix pcadapt_subset_rows_cpp(const NumericMatrix& X,
                                      const LogicalVector& keep,
                                      int ncores) {
  const std::size_t m = X.nrow();
  const std::size_t p = X.ncol();
  if (static_cast<std::size_t>(keep.size()) != m) {
    Rcpp::stop("keep must have length nrow(X).");
  }
  const int* pk = keep.begin();
  std::size_t n_keep = 0;
  for (std::size_t i = 0; i < m; i++) n_keep += (pk[i] == 1);
  NumericMatrix out(n_keep, p);
  const double* p_X = X.begin();
  double* p_out = out.begin();
  const int n_threads = std::max(ncores, 1);
  #pragma omp parallel for num_threads(n_threads) schedule(static)
  for (std::size_t j = 0; j < p; j++) {
    const double* src = p_X + j * m;
    double* dst = p_out + j * n_keep;
    std::size_t r = 0;
    for (std::size_t i = 0; i < m; i++) {
      if (pk[i] == 1) dst[r++] = src[i];
    }
  }
  return out;
}

/******************************************************************************/
