/******************************************************************************/

#include "fbm_byte_acc.h"
#include <algorithm>
#include <cmath>
#include <vector>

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
