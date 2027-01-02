/******************************************************************************/

#include "pairwise_bitpacked.h"
#include <cmath>

/******************************************************************************/

/**
 * @brief Add the IBS counts of the loci colInd to two n x n FBMs.
 *
 * @details For each pair of individuals, the number of alleles identical by
 *   state, sum over the loci valid in both of 2 - |g_i - g_j|, and the
 *   number of alleles compared, twice the number of loci valid in both (as
 *   PLINK 1.9's --distance ibs). Genotypes are compared with the bit-packed
 *   kernel of pairwise_bitpacked.h, over all the loci in a single call (the
 *   counts are exact integers). The FBMs are made (with zeros) by snp_ibs().
 *
 * @param k the FBM (n x n, double) of the counts of alleles identical by
 *   state
 * @param k2 the FBM (n x n, double) of the number of alleles compared
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd the (1-based) rows of the n individuals
 * @param colInd the (1-based) columns of the loci
 * @param ncores the number of OpenMP threads
 */

// [[Rcpp::export]]
void increment_ibs_counts(Environment k,
                          Environment k2,
                          Environment BM,
                          const IntegerVector& rowInd,
                          const IntegerVector& colInd,
                          int ncores) {

  std::size_t n = rowInd.size();
  double* K = pw_fbm_double_ptr(k, n);
  double* K2 = pw_fbm_double_ptr(k2, n);

  // counts for the packed lower triangle: (n both valid, sum |g_i - g_j|)
  std::vector<std::size_t> tri_start;
  std::vector<uint32_t> counts =
    pw_bitpacked_counts<PwIbs>(BM, rowInd, colInd, tri_start, ncores);

  // add them to both triangles of the (symmetric) accumulators
  pw_scatter<PwIbs>(counts, tri_start, n,
                    [K, K2](const uint32_t* c, std::size_t ij,
                            std::size_t ji) {
    double n_valid = c[0];
    double ibs = 2 * n_valid - c[1];
    K[ij] += ibs;
    K2[ij] += 2 * n_valid;
    if (ji != ij) {
      K[ji] += ibs;
      K2[ji] += 2 * n_valid;
    }
  });
}

/******************************************************************************/

/**
 * @brief The proportion of alleles identical by state of all pairs of
 *   individuals, as a matrix.
 *
 * @details For each pair, the counts of increment_ibs_counts() (the number of
 *   alleles identical by state over the loci valid in both, and twice the
 *   number of those loci), divided: the same division as the FBMs of the
 *   counts divided in R, so the values are identical (NaN for pairs without
 *   loci valid in both, 0 / 0). The matrix is filled directly, rather than
 *   through two FBMs of counts (files in a temporary directory) divided in R
 *   (see snp_ibs()).
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd the (1-based) rows of the n individuals
 * @param colInd the (1-based) columns of the loci
 * @param ncores the number of OpenMP threads
 * @return the symmetric n x n matrix of the proportions
 */

// [[Rcpp::export]]
NumericMatrix ibs_prop_cpp(Environment BM,
                           const IntegerVector& rowInd,
                           const IntegerVector& colInd,
                           int ncores) {

  std::size_t n = rowInd.size();

  // counts for the packed lower triangle: (n both valid, sum |g_i - g_j|)
  std::vector<std::size_t> tri_start;
  std::vector<uint32_t> counts =
    pw_bitpacked_counts<PwIbs>(BM, rowInd, colInd, tri_start, ncores);

  // both triangles of the (symmetric) matrix
  NumericMatrix ibs_prop(n, n);
  double* K = ibs_prop.begin();
  pw_scatter<PwIbs>(counts, tri_start, n,
                    [K](const uint32_t* c, std::size_t ij, std::size_t ji) {
    double n_valid = c[0];
    double ibs = 2 * n_valid - c[1];
    double prop = ibs / (2 * n_valid);
    K[ij] = prop;
    K[ji] = prop;
  });
  return ibs_prop;
}

/******************************************************************************/

// [[Rcpp::export]]
List ibs_dist_counts_cpp(Environment BM,
                         const IntegerVector& rowInd,
                         const IntegerVector& colInd,
                         int ncores) {
  std::size_t n = rowInd.size();

  std::vector<std::size_t> tri_start;
  std::vector<uint32_t> counts =
    pw_bitpacked_counts<PwIbs>(BM, rowInd, colInd, tri_start, ncores);

  NumericMatrix dist(no_init(n, n));
  NumericMatrix n_loci(no_init(n, n));
  double* D = dist.begin();
  double* N = n_loci.begin();
  const double na = NA_REAL;
  pw_scatter<PwIbs>(counts, tri_start, n,
                    [D, N, na](const uint32_t* c, std::size_t ij,
                               std::size_t ji) {
    double n_valid = c[0];
    double d_val = (n_valid > 0.0)
      ? (1.0 - (2.0 * n_valid - c[1]) / (2.0 * n_valid))
      : na;
    D[ij] = d_val;
    D[ji] = d_val;
    N[ij] = n_valid;
    N[ji] = n_valid;
  });
  return List::create(_["d"] = dist, _["n_loci"] = n_loci);
}

/******************************************************************************/

/**
 * @brief The allele count distance of all pairs of individuals with PLINK
 *   1.9's weighted correction for missing genotypes, as a matrix.
 *
 * @details For each pair, the number of alleles that differ (over the loci
 *   valid in both), scaled up by the total weight of all loci over the
 *   total weight of the loci valid in both, (w_total / w_valid) * n_differ,
 *   as calc_distance() in plink_calc.c of PLINK 1.9 (Chang et al. 2015,
 *   https://doi.org/10.1186/s13742-015-0047-8). The weight of the loci
 *   valid in both is w_total minus the weights of the loci missing in each
 *   individual plus that of the loci missing in both (all integers below
 *   2^33, so exact in double precision). These are the operations, in the
 *   same order, that snp_ibs() did in R on the FBMs of the counts, so the
 *   values are identical. See snp_ibs() and plink_missing_weights() (R).
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd the (1-based) rows of the n individuals
 * @param colInd the (1-based) columns of the loci
 * @param wts the integer weights of the loci in colInd (stored as doubles, as
 *   they can be larger than the largest R integer); their sum must be less
 *   than 2^32, so that the 32-bit counts of each pair can not overflow (the
 *   weights of plink_missing_weights() sum to less than 2^32 over all loci)
 * @param w_total the sum of wts (computed in R, sum(wts))
 * @param ncores the number of OpenMP threads
 * @return the symmetric n x n matrix of the distances
 */

// [[Rcpp::export]]
NumericMatrix ibs_dist_weighted_cpp(Environment BM,
                                    const IntegerVector& rowInd,
                                    const IntegerVector& colInd,
                                    const NumericVector& wts,
                                    double w_total,
                                    int ncores) {

  std::size_t n = rowInd.size();

  if (wts.size() != colInd.size()) {
    Rcpp::stop("wts should have one value per locus.");
  }
  // the weights as unsigned 32 bit integers
  std::vector<uint32_t> locus_wts(wts.size());
  double wts_sum = 0;
  for (R_xlen_t l = 0; l < wts.size(); l++) {
    if (!std::isfinite(wts[l]) || !(wts[l] >= 0) ||
        wts[l] != std::floor(wts[l])) {
      Rcpp::stop("wts should be non-negative integers.");
    }
    if (wts[l] >= 4294967296.0) {
      Rcpp::stop("The sum of wts should be less than 2^32.");
    }
    wts_sum += wts[l];
    locus_wts[l] = static_cast<uint32_t>(wts[l]);
  }
  if (wts_sum >= 4294967296.0) {
    Rcpp::stop("The sum of wts should be less than 2^32.");
  }

  // counts for the packed lower triangle: (n both valid, sum |g_i - g_j|,
  // sum of the weights of the loci missing in both)
  std::vector<std::size_t> tri_start;
  std::vector<uint32_t> counts = pw_bitpacked_counts<PwIbsWeighted>(
    BM, rowInd, colInd, tri_start, ncores, std::vector<std::size_t>(),
    locus_wts);

  // the weight of the loci missing in each individual (that of its pair
  // with itself)
  std::vector<double> w_missing_ind(n);
  for (std::size_t i = 0; i < n; i++) {
    w_missing_ind[i] =
      counts[tri_start[i] * PwIbsWeighted::N_COUNTS + 2];
  }
  // both triangles of the (symmetric) matrix
  NumericMatrix ibs_dist(n, n);
  double* K = ibs_dist.begin();
  pw_scatter<PwIbsWeighted>(counts, tri_start, n,
                            [K, w_total, &w_missing_ind, n](
                                const uint32_t* c, std::size_t ij,
                                std::size_t ji) {
    // the individuals of the pair (ij = j + i * n)
    std::size_t i = ij / n;
    std::size_t j = ij % n;
    // the number of alleles that differ (2 n_valid - ibs)
    double n_differ = c[1];
    // the weight of the loci valid in both individuals: all - missing in
    // j - missing in i + missing in both (as w_total - outer(w, w, "+") +
    // w_missing in R)
    double w_valid = w_total - (w_missing_ind[j] + w_missing_ind[i]) +
      static_cast<double>(c[2]);
    double dist = (w_total / w_valid) * n_differ;
    K[ij] = dist;
    K[ji] = dist;
  });
  return ibs_dist;
}

/**
 * @brief The frequency of the alternate allele at each locus.
 *
 * @details From the genotypes decoded through the code256 of the FBM, with
 *   values other than 0, 1 and 2 treated as missing (see fbm_geno_classes(),
 *   as in the pairwise kernels): (n_1 + 2 n_2) / (2 n_valid), from exact
 *   integer counts, the same division as snp_alt_freq() did in R from the
 *   counts of bigstatsr::big_counts() (single-threaded), so the values are
 *   identical (NaN for loci without genotypes). For the weights of PLINK
 *   1.9's correction for missing genotypes (see snp_ibs()). Each byte adds
 *   its alternate alleles (low 32 bits) and 1 if it is valid (high 32 bits)
 *   to a 64-bit counter, through a table of the 256 bytes; the loci are
 *   shared between the threads.
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param ncores the number of OpenMP threads
 * @return the frequency of the alternate allele at each locus of colInd
 */

// [[Rcpp::export]]
NumericVector alt_freq_cpp(Environment BM,
                           const IntegerVector& rowInd,
                           const IntegerVector& colInd,
                           int ncores) {
  XPtr<FBM> xpBM = BM["address"];
  // raw (undecoded) bytes of the FBM, stored column-major
  const unsigned char* p_mat =
    static_cast<const unsigned char*>(xpBM->matrix());
  std::size_t nrow_fbm = xpBM->nrow();
  // checked 0-based rows of the individuals, and checked columns of the loci
  std::vector<std::size_t> rows = fbm_offsets(rowInd, nrow_fbm);
  fbm_check_indices(colInd, xpBM->ncol());
  const int* p_col = colInd.begin();
  const std::size_t n = rows.size();
  const std::size_t m = colInd.size();
  // (the alternate alleles of n individuals, at most 2 n, must fit in 32 bits)
  if (n >= 2147483648.0) {
    Rcpp::stop("Too many individuals.");
  }
  // the alternate alleles (low 32 bits) and validity (high 32 bits) of each
  // raw byte, decoded through the code256
  uint8_t geno_of_byte[256];
  fbm_geno_classes(BM, geno_of_byte);
  uint64_t lut[256];
  for (int b = 0; b < 256; b++) {
    lut[b] = (geno_of_byte[b] == FBM_GENO_MISSING) ? 0 :
      (geno_of_byte[b] | (1ull << 32));
  }
  // whether the rows are consecutive (then read without the offsets)
  bool consecutive = true;
  for (std::size_t i = 1; i < n; i++) {
    if (rows[i] != rows[0] + i) {
      consecutive = false;
      break;
    }
  }
  const std::size_t row0 = (n > 0) ? rows[0] : 0;
  const std::size_t* p_rows = rows.data();

  NumericVector freq(m);
  double* p_freq = freq.begin();
  const int n_threads = std::max(ncores, 1);
  #pragma omp parallel for num_threads(n_threads) schedule(static)
  for (std::size_t j = 0; j < m; j++) {
    const unsigned char* col = p_mat +
      static_cast<std::size_t>(p_col[j] - 1) * nrow_fbm;
    uint64_t acc = 0;
    if (consecutive) {
      const unsigned char* p = col + row0;
      for (std::size_t i = 0; i < n; i++) {
        acc += lut[p[i]];
      }
    } else {
      for (std::size_t i = 0; i < n; i++) {
        acc += lut[col[p_rows[i]]];
      }
    }
    double n_alt = static_cast<double>(acc & 0xFFFFFFFFull);
    double n_valid = static_cast<double>(acc >> 32);
    p_freq[j] = n_alt / (2 * n_valid);
  }
  return freq;
}

/******************************************************************************/
