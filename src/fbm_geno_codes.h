#ifndef FBM_GENO_CODES_H
#define FBM_GENO_CODES_H

/******************************************************************************/

/**
 * @file fbm_geno_codes.h
 * @brief Shared helpers for the kernels that read the raw bytes of an
 *   FBM.code256 directly (pairwise_bitpacked.h, ld_bitpacked.cpp,
 *   gt_grm_plink.cpp, gt_pca_project.cpp, gt_copy_fbm.cpp).
 *
 * @details Two things were repeated in each of them:
 *   - checking the 1-based row and column indices given from R against the
 *     dimensions of the FBM, and converting them to 0-based offsets
 *     (fbm_check_indices(), fbm_offsets());
 *   - the genotype class of each of the 256 raw bytes, decoded through the
 *     code256 of the FBM: 0, 1 or 2 alternate alleles, or missing for any
 *     other decoded value (NA, or fractional dosages of imputed genotypes);
 *     see fbm_geno_classes(). The code256 decodes imputed genotypes (bytes 4
 *     to 6) only if the gen_tibble is set to use them (CODE_IMPUTE_PRED, see
 *     gt_set_imputed()), and as missing otherwise (CODE_012).
 */

/******************************************************************************/

#include <bigstatsr/BMAcc.h>
#include <cstdint>
#include <vector>

/******************************************************************************/

/** @brief The genotype class of the raw bytes that do not decode to 0, 1 or
 *   2 (see fbm_geno_classes()). */
const uint8_t FBM_GENO_MISSING = 3;

/**
 * @brief Check that 1-based indices (from R) are within 1 and limit.
 *
 * @details NA (NA_INTEGER, the smallest int) is below 1, so it is out of
 *   bounds too; nothing is subtracted before the check.
 *
 * @param ind the 1-based indices
 * @param limit the largest valid index (the number of rows or columns)
 * @param msg the error message if an index is out of bounds
 */
inline void fbm_check_indices(const IntegerVector& ind, std::size_t limit,
                              const char* msg = "Subscript out of bounds.") {
  const int* p_ind = ind.begin();
  const std::size_t len = ind.size();
  for (std::size_t k = 0; k < len; k++) {
    if (p_ind[k] < 1 || static_cast<std::size_t>(p_ind[k]) > limit) {
      Rcpp::stop(msg);
    }
  }
}

/**
 * @brief Checked 0-based offsets of 1-based indices (from R).
 *
 * @param ind the 1-based indices
 * @param limit the largest valid index (the number of rows or columns)
 * @param msg the error message if an index is out of bounds (see
 *   fbm_check_indices())
 * @return the 0-based offsets, ind - 1
 */
inline std::vector<std::size_t> fbm_offsets(
    const IntegerVector& ind, std::size_t limit,
    const char* msg = "Subscript out of bounds.") {
  fbm_check_indices(ind, limit, msg);
  const int* p_ind = ind.begin();
  std::vector<std::size_t> offsets(ind.size());
  for (std::size_t k = 0; k < offsets.size(); k++) {
    offsets[k] = static_cast<std::size_t>(p_ind[k] - 1);
  }
  return offsets;
}

/**
 * @brief The genotype class of each raw byte of an FBM.code256.
 *
 * @details Each byte is decoded through the code256 of the FBM: 0, 1 and 2
 *   (alternate alleles of a diploid genotype) are their own class, and any
 *   other decoded value (NA, fractional or larger dosages) is
 *   FBM_GENO_MISSING.
 *
 * @param BM the FBM.code256 (an R environment with a `code256` field)
 * @param geno_of_byte filled with the class of each of the 256 raw bytes
 */
inline void fbm_geno_classes(Environment BM, uint8_t* geno_of_byte) {
  NumericVector code256 = BM["code256"];
  if (code256.size() != 256) {
    Rcpp::stop("The FBM should have a code256 of 256 values.");
  }
  for (int b = 0; b < 256; b++) {
    const double g = code256[b];
    geno_of_byte[b] = (g == 0 || g == 1 || g == 2) ?
      static_cast<uint8_t>(g) : FBM_GENO_MISSING;
  }
}

/******************************************************************************/

#endif // FBM_GENO_CODES_H
