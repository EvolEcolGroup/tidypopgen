/******************************************************************************/

#include "pairwise_bitpacked.h"

/******************************************************************************/

/**
 * @brief KING-robust kinship coefficients of all pairs of individuals.
 *
 * @details The robust (between-family) estimator of Manichaikul et al.
 *   (2010): for individuals i and j, over the loci valid in both,
 *   phi_ij = (N_AaAa - 2 N_AA,aa) / (2 min(N_Aa_i, N_Aa_j)) + 1/2 -
 *     (N_Aa_i + N_Aa_j) / (4 min(N_Aa_i, N_Aa_j)),
 *   where N_AaAa is the number of loci at which both are heterozygous,
 *   N_AA,aa the number at which they are opposite homozygotes, and N_Aa_i
 *   (N_Aa_j) the number at which i (j) is heterozygous and the other valid.
 *   The counts are integers, from the bit-packed kernel of
 *   pairwise_bitpacked.h over all the loci at once; the coefficients are
 *   computed with the same floating point operations, in the same order, as
 *   in .pairwise_king_by_group() (R), so both give identical values. Pairs
 *   without heterozygous loci give NaN (0 / 0) or -Inf.
 *
 *   Manichaikul A, Mychaleckyj JC, Rich SS, Daly K, Sale M, Chen WM (2010)
 *   Robust relationship inference in genome-wide association studies.
 *   Bioinformatics 26:2867-2873. https://doi.org/10.1093/bioinformatics/btq559
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param ncores the number of OpenMP threads
 * @return the symmetric n x n matrix of kinship coefficients
 */
// [[Rcpp::export]]
NumericMatrix king_matrix_cpp(Environment BM,
                              const IntegerVector& rowInd,
                              const IntegerVector& colInd,
                              int ncores) {

  std::size_t n = rowInd.size();

  // counts for the packed lower triangle: (het-het, opposite homozygotes,
  // i het & j valid, j het & i valid)
  std::vector<std::size_t> tri_start;
  std::vector<uint32_t> counts =
    pw_bitpacked_counts<PwKing>(BM, rowInd, colInd, tri_start, ncores);

  NumericMatrix king(n, n);
  double* K = king.begin();
  pw_scatter<PwKing>(counts, tri_start, n,
                     [K](const uint32_t* c, std::size_t ij, std::size_t ji) {
    // the numerator, and the heterozygous loci of i (with j valid) and of j
    // (with i valid)
    double numerator = static_cast<double>(c[0]) - 2.0 * c[1];
    double n_aa_i = c[2];
    double n_aa_j = c[3];
    double n_min = std::min(n_aa_i, n_aa_j);
    // (as in R: K / (2 * pmin(Ni, Nj)) + 0.5 - 0.25 * (Ni + Nj) /
    // pmin(Ni, Nj); it is symmetric, as the sum of two doubles does not
    // depend on their order)
    double phi = numerator / (2 * n_min) + 0.5 -
      0.25 * (n_aa_i + n_aa_j) / n_min;
    K[ij] = phi;
    K[ji] = phi;
  });
  return king;
}

/******************************************************************************/

/**
 * @brief Counts for KING-robust within groups of individuals.
 *
 * @details Only the pairs within each group are visited, packing the
 *   genotypes of all individuals once (rather than once for each group); the
 *   kinship of each pair is computed from its counts in R
 *   (.pairwise_king_by_group(), with the formula of king_matrix_cpp()).
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd the (1-based) rows of the individuals, ordered by group
 * @param colInd the (1-based) columns of the loci
 * @param groupEnd for each individual, the (1-based, inclusive) position in
 *   rowInd of the last individual of its group
 * @param ncores the number of OpenMP threads
 * @return a matrix with a column for each pair (i, j), with i <= j in the
 *   same group (in the order of the packed triangle of each group, one group
 *   after the other), and 4 rows: the number of loci where both are
 *   heterozygous, where they are opposite homozygotes, where i is
 *   heterozygous and j has a valid genotype, and where j is heterozygous and
 *   i has a valid genotype
 */
// [[Rcpp::export]]
NumericMatrix king_counts_within_groups(Environment BM,
                                        const IntegerVector& rowInd,
                                        const IntegerVector& colInd,
                                        const IntegerVector& groupEnd,
                                        int ncores) {
  std::vector<std::size_t> tri_start;
  std::vector<uint32_t> counts =
    pw_bitpacked_counts<PwKing>(BM, rowInd, colInd, tri_start, ncores,
                                pw_row_end(groupEnd, rowInd.size()));
  // (a local copy, as the constructor takes a reference)
  const int n_counts = PwKing::N_COUNTS;
  std::size_t n_pairs = counts.size() / n_counts;
  NumericMatrix res(n_counts, n_pairs);
  for (std::size_t k = 0; k < counts.size(); k++) {
    res[k] = counts[k];
  }
  return res;
}

/******************************************************************************/

// Direct within-group KING-robust matrices: computes the bit-packed counts
// once across all groups and scatters each group's k x k matrix directly in
// C++ using the exact formula of king_matrix_cpp().
// [[Rcpp::export]]
List king_matrices_within_groups_cpp(Environment BM,
                                     const IntegerVector& rowInd,
                                     const IntegerVector& colInd,
                                     const IntegerVector& groupSizes,
                                     int ncores) {
  const std::size_t n_total = rowInd.size();
  const R_xlen_t n_grp = groupSizes.size();
  std::vector<std::size_t> row_end(n_total);
  std::size_t offset = 0;
  for (R_xlen_t g = 0; g < n_grp; g++) {
    int k = groupSizes[g];
    if (k < 0) Rcpp::stop("groupSizes must be non-negative.");
    std::size_t end_g = offset + static_cast<std::size_t>(k);
    if (end_g > n_total) {
      Rcpp::stop("sum(groupSizes) must equal length(rowInd).");
    }
    for (std::size_t i = offset; i < end_g; i++) row_end[i] = end_g;
    offset = end_g;
  }
  if (offset != n_total) {
    Rcpp::stop("sum(groupSizes) must equal length(rowInd).");
  }

  std::vector<std::size_t> tri_start;
  std::vector<uint32_t> counts =
    pw_bitpacked_counts<PwKing>(BM, rowInd, colInd, tri_start, ncores, row_end);

  List out(n_grp);
  offset = 0;
  for (R_xlen_t g = 0; g < n_grp; g++) {
    const std::size_t k = static_cast<std::size_t>(groupSizes[g]);
    if (k == 0) {
      out[g] = NumericMatrix(0, 0);
      continue;
    }
    NumericMatrix mat(no_init(k, k));
    double* K = mat.begin();
    for (std::size_t i = 0; i < k; i++) {
      const std::size_t base = tri_start[offset + i];
      for (std::size_t j = i; j < k; j++) {
        const uint32_t* c = &counts[(base + (j - i)) * PwKing::N_COUNTS];
        double numerator = static_cast<double>(c[0]) - 2.0 * c[1];
        double n_aa_i = c[2];
        double n_aa_j = c[3];
        double n_min = std::min(n_aa_i, n_aa_j);
        double phi = numerator / (2 * n_min) + 0.5 -
          0.25 * (n_aa_i + n_aa_j) / n_min;
        K[i + j * k] = phi;
        K[j + i * k] = phi;
      }
    }
    out[g] = mat;
    offset += k;
  }
  return out;
}

/******************************************************************************/
