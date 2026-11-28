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
  for (std::size_t i = 0; i < n; i++) {
    for (std::size_t j = i; j < n; j++) {
      const uint32_t* c =
        &counts[(tri_start[i] + j - i) * PwAlleleSharing::N_COUNTS];
      double dos_cross = static_cast<double>(c[0]) - c[1];
      double n_valid = c[2];
      K[j + i * n] = dos_cross;
      K2[j + i * n] = n_valid;
      K[i + j * n] = dos_cross;
      K2[i + j * n] = n_valid;
    }
  }
  return List::create(_["num"] = num, _["denom"] = denom);
}

/******************************************************************************/

// Counts for allele sharing within groups of individuals: rowInd lists the
// individuals ordered by group, and groupEnd gives, for each of them, the
// (1-based, inclusive) position in rowInd of the last individual of its
// group (as in king_counts_within_groups()). Only the pairs within each group
// are visited, packing the genotypes of all individuals once (rather than
// once for each group).
// Returns a matrix with a column for each pair (i, j), with i <= j in the
// same group (in the order of the packed triangle of each group, one group
// after the other), and 2 rows: the number of loci at which the two
// individuals are the same homozygote minus the number at which they are
// opposite homozygotes (the sum of the products of their centred dosages),
// and the number of loci valid in both. Allele sharing is
// 0.5 * (1 + row 1 / row 2).

// [[Rcpp::export]]
NumericMatrix as_counts_within_groups(Environment BM,
                                      const IntegerVector& rowInd,
                                      const IntegerVector& colInd,
                                      const IntegerVector& groupEnd,
                                      int ncores) {
  std::size_t n = rowInd.size();
  if ((std::size_t) groupEnd.size() != n) {
    Rcpp::stop("groupEnd should have one value per individual.");
  }
  std::vector<std::size_t> row_end(n);
  for (std::size_t i = 0; i < n; i++) {
    row_end[i] = groupEnd[i]; // the exclusive 0-based end
  }
  std::vector<std::size_t> tri_start;
  std::vector<uint32_t> counts = pw_bitpacked_counts<PwAlleleSharing>(
    BM, rowInd, colInd, tri_start, ncores, row_end);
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
