/******************************************************************************/

#include "gt_ind_counts.h"

/******************************************************************************/

// Function to count heterozygotes and na alleles in a matrix of genotypes
// by individual, generalised to arbitrary and mixed ploidy: a genotype is
// heterozygous whenever its dosage is an integer strictly between 0 and the
// individual's own ploidy (see is_het_dosage(); non-integer dosages, e.g.
// from imputation, are never heterozygous).
// It shares the lookup-table kernel of gt_ind_hetero() (see
// gt_ind_counts.h), with one table per distinct ploidy value, so the
// ploidy comparison is done once per (ploidy, byte) rather than once per
// genotype.


// [[Rcpp::export]]
IntegerMatrix gt_ind_hetero_polyploid(Environment BM,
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
  // the table of each class, of 256 entries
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
