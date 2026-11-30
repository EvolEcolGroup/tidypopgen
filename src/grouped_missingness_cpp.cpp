/******************************************************************************/

#include "fbm_byte_acc.h"

/******************************************************************************/

// lookup table flagging the bytes that decode to a missing genotype
static std::vector<uint64_t> missing_lut(const FBMByteAcc& acc) {
  std::vector<uint64_t> lut(256);
  for (int b = 0; b < 256; b++) {
    lut[b] = (acc.code(b) > -1) ? 0 : 1;
  }
  return lut;
}

/******************************************************************************/

/**
 * @brief Missing genotypes at each locus, for each group.
 *
 * @details Counts the missing genotypes (those whose decoded value is not
 *   > -1) at each locus for each group, with a single lookup table, or, if
 *   as_counts = FALSE, computes the proportion of missing genotypes
 *   (dividing by the number of individuals in the group; NaN for empty
 *   groups). Ungrouped data are a single group (all groupIds 0, ngroups 1):
 *   loci_missingness(), gt_pcadapt() and any_missing_genotypes() use it so,
 *   through .loci_n_missing(), with int_counts = TRUE, so that the counts
 *   are returned as integers without a copy (as the grouped counts of
 *   loci_missingness() are doubles, int_counts is FALSE by default). Loci
 *   are processed in blocks of block_size, checking for user interrupts
 *   between blocks.
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param groupIds the (0-based) group of each individual
 * @param ngroups the number of groups
 * @param ncores the number of OpenMP threads
 * @param as_counts should counts (rather than proportions) be returned?
 * @param block_size the number of loci in each block
 * @param int_counts if TRUE (and as_counts = TRUE), the counts are returned
 *   as an integer matrix rather than as doubles
 * @param by_locus if TRUE (not with int_counts), the counts or proportions
 *   are returned as a plain vector (without dimensions) with the groups of
 *   each locus next to each other (element j * ngroups + g), the order of
 *   the rows of the tidy output of grouped loci_missingness(), which can
 *   then use it as its value column directly, rather than transposing a
 *   copy of the matrix
 * @return a loci x groups matrix of counts (as doubles, or integers if
 *   int_counts) or proportions (or, if by_locus, a vector in the order of
 *   the tidy output)
 */
// [[Rcpp::export]]
SEXP grouped_missingness_cpp(Environment BM,
                             const IntegerVector& rowInd,
                             const IntegerVector& colInd,
                             const IntegerVector& groupIds,
                             int ngroups,
                             int ncores,
                             bool as_counts = true,
                             int block_size = 100000,
                             bool int_counts = false,
                             bool by_locus = false) {

  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow(); // number of individuals
  size_t m = acc.ncol(); // number of loci

  std::vector<size_t> group_ids = check_group_ids(groupIds, n, ngroups);
  // number of individuals in each group (to compute proportions)
  std::vector<double> group_sizes(ngroups, 0);
  for (size_t i = 0; i < n; i++) group_sizes[group_ids[i]] += 1;

  std::vector<uint64_t> lut = missing_lut(acc);
  // all individuals use the same lookup table
  GroupedRows grouped(acc.rows(), group_ids, std::vector<size_t>(n, 0),
                      max_run_length<1>(lut));

  if (by_locus && as_counts && int_counts) {
    stop("by_locus is not available with integer counts");
  }
  if (as_counts && int_counts) {
    // integer counts (the number of individuals is below 2^31)
    IntegerMatrix na_counts(m, ngroups);
    int* out = na_counts.begin();
    if (ngroups == 1) {
      // A single group (ungrouped data, the use of int_counts): one count
      // per locus, without the loop over the groups. In the general loop
      // below, out (int *) may alias ngroups (an int captured by reference),
      // so the compiler reloads the bound after every store: it ran 20 more
      // instructions per locus, which made loci_missingness() 9% slower than
      // dev's dedicated ungrouped kernel (benchmark of November 2026).
      lut_sums<1>(acc, grouped, lut, 1, ncores, block_size,
                  [&](size_t j, const uint64_t* tot) {
                    out[j] = static_cast<int>(tot[0]);
                  });
    } else {
      lut_sums<1>(acc, grouped, lut, ngroups, ncores, block_size,
                  [&](size_t j, const uint64_t* tot) {
                    for (int g = 0; g < ngroups; g++) {
                      out[j + g * m] = static_cast<int>(tot[g]);
                    }
                  });
    }
    return na_counts;
  }

  // a loci x groups matrix or, with by_locus, a plain vector (in the order
  // of the tidy output: the groups of each locus next to each other)
  NumericVector na_counts = by_locus ? NumericVector(m * ngroups) :
    NumericVector(NumericMatrix(m, ngroups));
  double* out = na_counts.begin();

  if (by_locus) {
    // a separate call, so that the code of the matrix layout does not change
    size_t n_grp = ngroups;
    lut_sums<1>(acc, grouped, lut, ngroups, ncores, block_size,
                [&](size_t j, const uint64_t* tot) {
                  for (size_t g = 0; g < n_grp; g++) {
                    double n_na = static_cast<double>(tot[g]);
                    out[j * n_grp + g] =
                      as_counts ? n_na : n_na / group_sizes[g];
                  }
                });
    return na_counts;
  }

  lut_sums<1>(acc, grouped, lut, ngroups, ncores, block_size,
              [&](size_t j, const uint64_t* tot) {
                for (int g = 0; g < ngroups; g++) {
                  double n_na = static_cast<double>(tot[g]);
                  out[j + g * m] = as_counts ? n_na : n_na / group_sizes[g];
                }
              });
  return na_counts;
}

/******************************************************************************/
