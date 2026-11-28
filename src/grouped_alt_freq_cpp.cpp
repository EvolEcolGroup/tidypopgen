/******************************************************************************/

#include "fbm_byte_acc.h"

/******************************************************************************/

/**
 * @brief Alternate allele frequencies (or counts) at each locus, by group.
 *
 * @details The frequency of the alternate allele is the number of alternate
 *   allele copies divided by the number of valid allele copies, over the
 *   individuals with a non-missing genotype: each individual contributes as
 *   many allele copies as its ploidy, and pseudohaploids (individuals of
 *   ploidy 1 in a dataset flagged as pseudohaploid, whose single allele is
 *   stored as a 0/2 dosage) half their dosage (see allele_weights()). The
 *   counts are made by alt_valid_counts(). Frequencies are NA for groups
 *   with no valid alleles at a locus. Ungrouped data are a single group (all
 *   groupIds 0, ngroups 1), for which the output has the layout of
 *   loci_alt_freq(): with freq_only = TRUE, a single column of frequencies,
 *   or, with as_counts = TRUE, the columns of alternate and valid allele
 *   counts. Loci are processed in blocks of block_size, checking for user
 *   interrupts between blocks.
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param groupIds the (0-based) group of each individual
 * @param ngroups the number of groups
 * @param ploidy the ploidy of each individual
 * @param is_pseudohaploid whether the dataset is flagged as pseudohaploid
 * @param ncores the number of OpenMP threads
 * @param as_counts if TRUE, the first ngroups columns are the counts of
 *   alternate alleles rather than the frequencies
 * @param block_size the number of loci in each block
 * @param freq_only if TRUE (and as_counts = FALSE), only the ngroups
 *   columns of frequencies are returned, to avoid allocating the valid
 *   allele counts when they are not needed
 * @return a loci x (2 * ngroups) matrix, with the frequencies (or the
 *   alternate allele counts) of each group in the first ngroups columns and
 *   the valid allele counts in the next ngroups columns, or a loci x ngroups
 *   matrix of frequencies if freq_only = TRUE and as_counts = FALSE
 */
// [[Rcpp::export]]
NumericMatrix grouped_alt_freq_cpp(Environment BM,
                                   const IntegerVector& rowInd,
                                   const IntegerVector& colInd,
                                   const IntegerVector& groupIds,
                                   int ngroups,
                                   const NumericVector& ploidy,
                                   bool is_pseudohaploid,
                                   int ncores,
                                   bool as_counts,
                                   int block_size = 100000,
                                   bool freq_only = false) {

  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow(); // number of individuals
  size_t m = acc.ncol(); // number of loci

  if (static_cast<size_t>(ploidy.size()) != n) {
    stop("ploidy must have one entry per individual (rowInd)");
  }
  std::vector<size_t> group_ids = check_group_ids(groupIds, n, ngroups);

  // weight of the dosages (halved for pseudohaploids) and number of valid
  // alleles contributed by each individual
  std::vector<double> weight, copies;
  allele_weights(ploidy, is_pseudohaploid, weight, copies);

  // We use a single large matrix, the first ngroup columns are frequencies
  // and the next ngroups columns are valid alleles (unless freq_only). If
  // as_counts = TRUE, then we return the counts instead of the frequencies
  bool with_valid = as_counts || !freq_only;
  NumericMatrix freq_mat(m, with_valid ? ngroups * 2 : ngroups);
  double* out = freq_mat.begin();

  // The layout of the output is chosen here, once, with one call of
  // alt_valid_counts() per layout, so that the callback run at each locus
  // and group has no tests of as_counts and freq_only. A single callback
  // testing them ran 11-13 more instructions per locus (50 individuals),
  // which, with the loop over the groups (see alt_valid_counts()), made
  // loci_alt_freq() 6-11% slower at 1-2 threads than dev's dedicated
  // ungrouped kernel on data with many loci and few individuals (SGDP, RAD;
  // benchmark of November 2026).
  if (as_counts) {
    // counts of alternate alleles, then counts of valid alleles
    alt_valid_counts(acc, group_ids, ngroups, weight, copies, ncores,
                     block_size,
                     [&](size_t j, size_t g, double alt, double valid) {
                       out[j + g * m] = alt;
                       out[j + (ngroups + g) * m] = valid;
                     });
  } else if (freq_only) {
    // frequencies only: alt count / valid count (NA if no valid alleles)
    alt_valid_counts(acc, group_ids, ngroups, weight, copies, ncores,
                     block_size,
                     [&](size_t j, size_t g, double alt, double valid) {
                       out[j + g * m] = (valid > 0) ? alt / valid : NA_REAL;
                     });
  } else {
    // frequencies, then counts of valid alleles
    alt_valid_counts(acc, group_ids, ngroups, weight, copies, ncores,
                     block_size,
                     [&](size_t j, size_t g, double alt, double valid) {
                       out[j + g * m] = (valid > 0) ? alt / valid : NA_REAL;
                       out[j + (ngroups + g) * m] = valid;
                     });
  }

  return freq_mat;
}

/******************************************************************************/
