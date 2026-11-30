/******************************************************************************/

#include "pairwise_bitpacked.h"

/******************************************************************************/

/**
 * @brief The sums from which the allele sharing of all pairs of individuals
 *   is computed.
 *
 * @details For individuals i and j, over the loci valid in both: num, the
 *   sum of the products of their centred dosages, sum (g_i - 1) (g_j - 1),
 *   i.e. the number of loci at which they are the same homozygote minus the
 *   number at which they are opposite homozygotes; and denom, the number of
 *   loci valid in both. Allele sharing (matching in hierfstat; Weir BS,
 *   Goudet J (2017) A unified characterization of population structure and
 *   relatedness. Genetics 206:2085) is
 *   0.5 * (1 + num / denom), i.e. tcrossprod(dos - 1) / tcrossprod(na) for
 *   the dosages dos (missing replaced by 1) and the indicators na of valid
 *   genotypes. The counts are exact integers, from the bit-packed kernel of
 *   pairwise_bitpacked.h over all the loci at once.
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd the (1-based) rows of the n individuals
 * @param colInd the (1-based) columns of the loci
 * @param ncores the number of OpenMP threads
 * @return a list of two symmetric n x n matrices, num and denom
 */
// [[Rcpp::export]]
List as_counts_cpp(Environment BM,
                   const IntegerVector& rowInd,
                   const IntegerVector& colInd,
                   int ncores) {

  std::size_t n = rowInd.size();

  // counts for the packed lower triangle: (same homozygote, opposite
  // homozygotes, both valid)
  std::vector<std::size_t> tri_start;
  std::vector<uint32_t> counts = pw_bitpacked_counts<PwAlleleSharing>(
    BM, rowInd, colInd, tri_start, ncores);

  // both triangles of the (symmetric) matrices
  NumericMatrix num(n, n), denom(n, n);
  double* K = num.begin();
  double* K2 = denom.begin();
  pw_scatter<PwAlleleSharing>(counts, tri_start, n,
                              [K, K2](const uint32_t* c, std::size_t ij,
                                      std::size_t ji) {
    double dos_cross = static_cast<double>(c[0]) - c[1];
    double n_valid = c[2];
    K[ij] = dos_cross;
    K2[ij] = n_valid;
    K[ji] = dos_cross;
    K2[ji] = n_valid;
  });
  return List::create(_["num"] = num, _["denom"] = denom);
}

/******************************************************************************/

/**
 * @brief The allele sharing of all pairs of individuals, as a matrix.
 *
 * @details 0.5 * (1 + num / denom), with num and denom as in as_counts_cpp()
 *   (NA for pairs without loci valid in both, denom = 0): the operations, in
 *   the same order, that snp_allele_sharing() did in R on the matrices of
 *   as_counts_cpp(), so the values are identical, without the two matrices
 *   of counts.
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param ncores the number of OpenMP threads
 * @return the symmetric n x n matrix of allele sharing
 */
// [[Rcpp::export]]
NumericMatrix allele_sharing_cpp(Environment BM,
                                 const IntegerVector& rowInd,
                                 const IntegerVector& colInd,
                                 int ncores) {

  std::size_t n = rowInd.size();

  // counts for the packed lower triangle: (same homozygote, opposite
  // homozygotes, both valid)
  std::vector<std::size_t> tri_start;
  std::vector<uint32_t> counts = pw_bitpacked_counts<PwAlleleSharing>(
    BM, rowInd, colInd, tri_start, ncores);

  // both triangles of the (symmetric) matrix
  NumericMatrix ashare(n, n);
  double* K = ashare.begin();
  pw_scatter<PwAlleleSharing>(counts, tri_start, n,
                              [K](const uint32_t* c, std::size_t ij,
                                  std::size_t ji) {
    double num = static_cast<double>(c[0]) - c[1];
    double denom = c[2];
    double value = (denom == 0) ? NA_REAL : 0.5 * (1 + num / denom);
    K[ij] = value;
    K[ji] = value;
  });
  return ashare;
}

/******************************************************************************/

/**
 * @brief Counts for allele sharing within groups of individuals (for the
 *   WG17 inbreeding of each group, .indiv_inbreeding_by_group()).
 *
 * @details Only the pairs within each group are visited, packing the
 *   genotypes of all individuals once (rather than once for each group).
 *   Allele sharing is 0.5 * (1 + row 1 / row 2), as in as_counts_cpp().
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd the (1-based) rows of the individuals, ordered by group
 * @param colInd the (1-based) columns of the loci
 * @param groupEnd for each individual, the (1-based, inclusive) position in
 *   rowInd of the last individual of its group
 * @param ncores the number of OpenMP threads
 * @return a matrix with a column for each pair (i, j), with i <= j in the
 *   same group (in the order of the packed triangle of each group, one group
 *   after the other), and 2 rows: the number of loci at which the two
 *   individuals are the same homozygote minus the number at which they are
 *   opposite homozygotes (the sum of the products of their centred
 *   dosages), and the number of loci valid in both
 */
// [[Rcpp::export]]
NumericMatrix as_counts_within_groups(Environment BM,
                                      const IntegerVector& rowInd,
                                      const IntegerVector& colInd,
                                      const IntegerVector& groupEnd,
                                      int ncores) {
  std::vector<std::size_t> tri_start;
  std::vector<uint32_t> counts = pw_bitpacked_counts<PwAlleleSharing>(
    BM, rowInd, colInd, tri_start, ncores,
    pw_row_end(groupEnd, rowInd.size()));
  std::size_t n_pairs = counts.size() / PwAlleleSharing::N_COUNTS;
  NumericMatrix res(2, n_pairs);
  for (std::size_t p = 0; p < n_pairs; p++) {
    const uint32_t* c = &counts[p * PwAlleleSharing::N_COUNTS];
    res(0, p) = static_cast<double>(c[0]) - c[1];
    res(1, p) = c[2];
  }
  return res;
}

/******************************************************************************/
