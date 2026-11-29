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

/******************************************************************************/
