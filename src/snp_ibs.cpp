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
  for (std::size_t i = 0; i < n; i++) {
    for (std::size_t j = i; j < n; j++) {
      const uint32_t* c = &counts[(tri_start[i] + j - i) * PwIbs::N_COUNTS];
      double n_valid = c[0];
      double ibs = 2 * n_valid - c[1];
      K[j + i * n] += ibs;
      K2[j + i * n] += 2 * n_valid;
      if (j != i) {
        K[i + j * n] += ibs;
        K2[i + j * n] += 2 * n_valid;
      }
    }
  }
}

/******************************************************************************/

/**
 * @brief As increment_ibs_counts(), with the sums of the weights of the loci
 *   missing in both individuals, for PLINK 1.9's weighted correction for
 *   missing genotypes.
 *
 * @details See snp_ibs() and plink_missing_weights() (R), and
 *   calc_distance() in plink_calc.c of PLINK 1.9 (Chang et al. 2015,
 *   https://doi.org/10.1186/s13742-015-0047-8).
 *
 * @param k,k2 as for increment_ibs_counts()
 * @param k3 the FBM (n x n, double) of the sum of the weights of the loci
 *   missing in both individuals (the diagonal holds the sum of the weights of
 *   the loci missing in each individual)
 * @param BM,rowInd,colInd,ncores as for increment_ibs_counts()
 * @param wts the integer weights of the loci in colInd (stored as doubles, as
 *   they can be larger than the largest R integer); their sum must be less
 *   than 2^32, so that the 32-bit counts of each pair can not overflow (the
 *   weights of plink_missing_weights() sum to less than 2^32 over all loci)
 */

// [[Rcpp::export]]
void increment_ibs_counts_weighted(Environment k,
                                   Environment k2,
                                   Environment k3,
                                   Environment BM,
                                   const IntegerVector& rowInd,
                                   const IntegerVector& colInd,
                                   const NumericVector& wts,
                                   int ncores) {

  std::size_t n = rowInd.size();
  double* K = pw_fbm_double_ptr(k, n);
  double* K2 = pw_fbm_double_ptr(k2, n);
  double* K3 = pw_fbm_double_ptr(k3, n);

  if (wts.size() != colInd.size()) {
    Rcpp::stop("wts should have one value per locus.");
  }
  // the weights as unsigned 32 bit integers
  std::vector<uint32_t> locus_wts(wts.size());
  double wts_sum = 0;
  for (R_xlen_t l = 0; l < wts.size(); l++) {
    if (!(wts[l] >= 0) || wts[l] != std::floor(wts[l])) {
      Rcpp::stop("wts should be non-negative integers.");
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

  // add them to both triangles of the (symmetric) accumulators
  for (std::size_t i = 0; i < n; i++) {
    for (std::size_t j = i; j < n; j++) {
      const uint32_t* c =
        &counts[(tri_start[i] + j - i) * PwIbsWeighted::N_COUNTS];
      double n_valid = c[0];
      double ibs = 2 * n_valid - c[1];
      double w_missing = c[2];
      K[j + i * n] += ibs;
      K2[j + i * n] += 2 * n_valid;
      K3[j + i * n] += w_missing;
      if (j != i) {
        K[i + j * n] += ibs;
        K2[i + j * n] += 2 * n_valid;
        K3[i + j * n] += w_missing;
      }
    }
  }
}

/******************************************************************************/
