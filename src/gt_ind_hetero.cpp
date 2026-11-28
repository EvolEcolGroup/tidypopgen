/******************************************************************************/

#include "gt_ind_counts.h"

/******************************************************************************/

/**
 * @brief Count heterozygous and missing genotypes of each individual.
 *
 * @details For any ploidy, including mixed ploidy: a genotype is
 *   heterozygous whenever its dosage is an integer strictly between 0 and the
 *   individual's own ploidy (see is_het_dosage(); e.g. dosage 1 for a
 *   diploid, and non-integer dosages are never heterozygous), and missing
 *   unless its decoded value is > -1. The counts are made by the
 *   lookup-table kernel gt_ind_het_na_counts() (see gt_ind_counts.h), with
 *   one table per distinct ploidy, so the comparison with the ploidy is done
 *   once per (ploidy, byte) rather than once per genotype. When all
 *   individuals have the same ploidy (e.g. diploid data), there is a single
 *   table, and the kernel uses its fastest path (no per-individual table
 *   lookup). indiv_missingness() only uses the counts of missing genotypes,
 *   which do not depend on the ploidy, and passes a single ploidy for all
 *   individuals to keep that path.
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param ploidy the ploidy of each individual (one value per rowInd)
 * @param ncores the number of OpenMP threads
 * @return a 2 x n integer matrix: the number of heterozygous (row 1) and of
 *   missing (row 2) genotypes of each individual
 */
// [[Rcpp::export]]
IntegerMatrix gt_ind_hetero(Environment BM,
                            const IntegerVector& rowInd,
                            const IntegerVector& colInd,
                            const NumericVector& ploidy,
                            int ncores) {

  if (ploidy.size() != rowInd.size()) {
    Rcpp::stop("ploidy should have one value per individual");
  }
  NumericVector code256 = BM["code256"];

  // assign each distinct ploidy value to a lookup table ("class"), whose
  // first individual is first[c], and record for each individual the offset
  // of its table
  std::size_t n = ploidy.size();
  std::vector<std::size_t> first;
  std::vector<std::size_t> row_class = class_ids(n, [&](size_t i, size_t k) {
    return same_value(ploidy[i], ploidy[k]);
  }, first);
  for (std::size_t i = 0; i < n; i++) row_class[i] *= 256;
  // the table of each class, of 256 entries: (het, na) increments for each
  // byte, built with the same rules as decoding each genotype
  std::vector<uint64_t> lut(256 * first.size());
  for (std::size_t c = 0; c < first.size(); c++) {
    double this_ploidy = ploidy[first[c]];
    for (int b = 0; b < 256; b++) {
      double x = code256[b];
      bool valid = x > -1; // false for NA (as NaN)
      lut[256 * c + b] =
        gt_pack_het_na(valid && is_het_dosage(x, this_ploidy), !valid);
    }
  }

  return gt_ind_het_na_counts(BM, rowInd, colInd, lut, row_class, ncores);
}

/******************************************************************************/
