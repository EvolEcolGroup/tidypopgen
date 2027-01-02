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
 * @param by_locus if TRUE (with freq_only = TRUE or as_counts = TRUE), the
 *   values are returned as plain vectors (without dimensions) with the
 *   groups of each locus next to each other (element j * ngroups + g), the
 *   order of the rows of the tidy output of grouped loci_alt_freq() and
 *   loci_maf(), which can then use them as their columns directly, rather
 *   than transposing copies of the matrix: a vector of frequencies or, with
 *   as_counts = TRUE, a list of two vectors, n_alt and n_valid
 * @return a loci x (2 * ngroups) matrix, with the frequencies (or the
 *   alternate allele counts) of each group in the first ngroups columns and
 *   the valid allele counts in the next ngroups columns, or a loci x ngroups
 *   matrix of frequencies if freq_only = TRUE and as_counts = FALSE (or, if
 *   by_locus, the vectors in the order of the tidy output, see above)
 */
// [[Rcpp::export]]
SEXP grouped_alt_freq_cpp(Environment BM,
                                   const IntegerVector& rowInd,
                                   const IntegerVector& colInd,
                                   const IntegerVector& groupIds,
                                   int ngroups,
                                   const NumericVector& ploidy,
                                   bool is_pseudohaploid,
                                   int ncores,
                                   bool as_counts,
                                   double block_size = 100000,
                                   bool freq_only = false,
                                   bool by_locus = false,
                                   bool as_maf = false) {

  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow(); // number of individuals
  size_t m = acc.ncol(); // number of loci
  size_t n_grp = check_ngroups(ngroups);
  size_t bs = sanitize_block_size(block_size, m);

  if (static_cast<size_t>(ploidy.size()) != n) {
    stop("ploidy must have one entry per individual (rowInd)");
  }
  std::vector<size_t> group_ids = check_group_ids(groupIds, n, n_grp);

  // weight of the dosages (halved for pseudohaploids) and number of valid
  // alleles contributed by each individual
  std::vector<double> weight, copies;
  allele_weights(ploidy, is_pseudohaploid, weight, copies);

  // We use a single large matrix, the first ngroup columns are frequencies
  // and the next ngroups columns are valid alleles (unless freq_only). If
  // as_counts = TRUE, then we return the counts instead of the frequencies
  bool with_valid = as_counts || !freq_only;
  if (by_locus && !as_counts && !freq_only) {
    stop("by_locus needs freq_only = TRUE or as_counts = TRUE");
  }
  if (by_locus && as_counts) {
    // the counts of alternate and valid alleles, each in the order of the
    // tidy output (a separate call, so that the code of the matrix layout
    // does not change)
    NumericVector n_alt(m * n_grp), n_valid(m * n_grp);
    double* p_alt = n_alt.begin();
    double* p_valid = n_valid.begin();
    alt_valid_counts(acc, group_ids, n_grp, weight, copies, ncores, bs,
                     [&](size_t j, size_t g, double alt, double valid) {
                       p_alt[j * n_grp + g] = alt;
                       p_valid[j * n_grp + g] = valid;
                     });
    return List::create(_["n_alt"] = n_alt, _["n_valid"] = n_valid);
  }
  // a loci x groups matrix or, with by_locus, a plain vector (in the order
  // of the tidy output: the groups of each locus next to each other)
  NumericVector freq_mat = by_locus ?
    NumericVector(m * n_grp) :
    NumericVector(NumericMatrix(m, with_valid ? n_grp * 2 : n_grp));
  double* out = freq_mat.begin();

  // The layout of the output is chosen here, once, with one call of
  // alt_valid_counts() per layout, so that the callback run at each locus
  // and group has no tests of as_counts, freq_only, or as_maf. A single
  // callback testing them ran 11-13 more instructions per locus (50
  // individuals), which, with the loop over the groups (see
  // alt_valid_counts()), made loci_alt_freq() 6-11% slower at 1-2 threads than
  // a dedicated ungrouped kernel on data with many loci and few individuals
  // (SGDP, RAD; benchmark of November 2026).
  if (as_counts) {
    // counts of alternate alleles, then counts of valid alleles
    alt_valid_counts(acc, group_ids, n_grp, weight, copies, ncores, bs,
                     [&](size_t j, size_t g, double alt, double valid) {
                       out[j + g * m] = alt;
                       out[j + (n_grp + g) * m] = valid;
                     });
  } else if (by_locus) {
    if (as_maf) {
      alt_valid_counts(acc, group_ids, n_grp, weight, copies, ncores, bs,
                       [&](size_t j, size_t g, double alt, double valid) {
                         double f = (valid > 0) ? alt / valid : NA_REAL;
                         if (f > 0.5) f = 1.0 - f;
                         out[j * n_grp + g] = f;
                       });
    } else {
      alt_valid_counts(acc, group_ids, n_grp, weight, copies, ncores, bs,
                       [&](size_t j, size_t g, double alt, double valid) {
                         out[j * n_grp + g] =
                           (valid > 0) ? alt / valid : NA_REAL;
                       });
    }
  } else if (freq_only) {
    if (as_maf) {
      alt_valid_counts(acc, group_ids, n_grp, weight, copies, ncores, bs,
                       [&](size_t j, size_t g, double alt, double valid) {
                         double f = (valid > 0) ? alt / valid : NA_REAL;
                         if (f > 0.5) f = 1.0 - f;
                         out[j + g * m] = f;
                       });
    } else {
      // frequencies only: alt count / valid count (NA if no valid alleles)
      alt_valid_counts(acc, group_ids, n_grp, weight, copies, ncores, bs,
                       [&](size_t j, size_t g, double alt, double valid) {
                         out[j + g * m] = (valid > 0) ? alt / valid : NA_REAL;
                       });
    }
  } else {
    // frequencies, then counts of valid alleles
    alt_valid_counts(acc, group_ids, n_grp, weight, copies, ncores, bs,
                     [&](size_t j, size_t g, double alt, double valid) {
                       double f = (valid > 0) ? alt / valid : NA_REAL;
                       if (as_maf && f > 0.5) f = 1.0 - f;
                       out[j + g * m] = f;
                       out[j + (n_grp + g) * m] = valid;
                     });
  }

  return freq_mat;
}

/******************************************************************************/

/**
 * @brief Alternate allele frequencies (or counts) by group, with per-
 *   (individual, locus class) ploidy rules (sex chromosomes and mtDNA).
 *
 * @details Uses alt_valid_counts_by_class() to handle autosomes/PAR, X/Z,
 *   Y/W, and MT in a single call with the same output layouts as
 *   grouped_alt_freq_cpp(). Purely autosomal datasets keep calling
 *   grouped_alt_freq_cpp() directly with zero overhead.
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param groupIds the (0-based) group of each individual
 * @param ngroups the number of groups
 * @param locusClass the (0-based) class of each locus (length colInd)
 * @param indivMode an individuals x classes integer matrix encoding each
 *   individual's ploidy mode per class (see alt_valid_counts_by_class())
 * @param ncores the number of OpenMP threads
 * @param as_counts if TRUE, return alternate and valid allele counts
 * @param block_size the number of loci in each block
 * @param freq_only if TRUE (and as_counts = FALSE), return only frequencies
 * @param by_locus if TRUE (with freq_only = TRUE or as_counts = TRUE), return
 *   plain vectors in tidy row order (j * ngroups + g)
 * @param as_maf if TRUE (and as_counts = FALSE), fold frequencies > 0.5 to
 *   1 - f directly in C++
 * @return same layout as grouped_alt_freq_cpp()
 */
// [[Rcpp::export]]
SEXP grouped_alt_freq_classes_cpp(Environment BM,
                                  const IntegerVector& rowInd,
                                  const IntegerVector& colInd,
                                  const IntegerVector& groupIds,
                                  int ngroups,
                                  const IntegerVector& locusClass,
                                  const IntegerMatrix& indivMode,
                                  int ncores,
                                  bool as_counts,
                                  double block_size = 100000,
                                  bool freq_only = false,
                                  bool by_locus = false,
                                  bool as_maf = false) {

  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow();
  size_t m = acc.ncol();
  size_t n_grp = check_ngroups(ngroups);
  size_t bs = sanitize_block_size(block_size, m);

  std::vector<size_t> group_ids = check_group_ids(groupIds, n, n_grp);

  bool with_valid = as_counts || !freq_only;
  if (by_locus && !as_counts && !freq_only) {
    stop("by_locus needs freq_only = TRUE or as_counts = TRUE");
  }
  if (by_locus && as_counts) {
    NumericVector n_alt(m * n_grp), n_valid(m * n_grp);
    double* p_alt = n_alt.begin();
    double* p_valid = n_valid.begin();
    alt_valid_counts_by_class(acc, locusClass, indivMode, group_ids, n_grp,
                              ncores, bs,
                              [&](size_t j, size_t g, double alt,
                                  double valid) {
                                p_alt[j * n_grp + g] = alt;
                                p_valid[j * n_grp + g] = valid;
                              });
    return List::create(_["n_alt"] = n_alt, _["n_valid"] = n_valid);
  }
  NumericVector freq_mat = by_locus ?
    NumericVector(m * n_grp) :
    NumericVector(NumericMatrix(m, with_valid ? n_grp * 2 : n_grp));
  double* out = freq_mat.begin();

  if (as_counts) {
    alt_valid_counts_by_class(acc, locusClass, indivMode, group_ids, n_grp,
                              ncores, bs,
                              [&](size_t j, size_t g, double alt,
                                  double valid) {
                                out[j + g * m] = alt;
                                out[j + (n_grp + g) * m] = valid;
                              });
  } else if (by_locus) {
    if (as_maf) {
      alt_valid_counts_by_class(acc, locusClass, indivMode, group_ids, n_grp,
                                ncores, bs,
                                [&](size_t j, size_t g, double alt,
                                    double valid) {
                                  double f =
                                    (valid > 0) ? alt / valid : NA_REAL;
                                  if (f > 0.5) f = 1.0 - f;
                                  out[j * n_grp + g] = f;
                                });
    } else {
      alt_valid_counts_by_class(acc, locusClass, indivMode, group_ids, n_grp,
                                ncores, bs,
                                [&](size_t j, size_t g, double alt,
                                    double valid) {
                                  out[j * n_grp + g] =
                                    (valid > 0) ? alt / valid : NA_REAL;
                                });
    }
  } else if (freq_only) {
    if (as_maf) {
      alt_valid_counts_by_class(acc, locusClass, indivMode, group_ids, n_grp,
                                ncores, bs,
                                [&](size_t j, size_t g, double alt,
                                    double valid) {
                                  double f =
                                    (valid > 0) ? alt / valid : NA_REAL;
                                  if (f > 0.5) f = 1.0 - f;
                                  out[j + g * m] = f;
                                });
    } else {
      alt_valid_counts_by_class(acc, locusClass, indivMode, group_ids, n_grp,
                                ncores, bs,
                                [&](size_t j, size_t g, double alt,
                                    double valid) {
                                  out[j + g * m] =
                                    (valid > 0) ? alt / valid : NA_REAL;
                                });
    }
  } else {
    alt_valid_counts_by_class(acc, locusClass, indivMode, group_ids, n_grp,
                              ncores, bs,
                              [&](size_t j, size_t g, double alt,
                                  double valid) {
                                double f = (valid > 0) ? alt / valid : NA_REAL;
                                if (as_maf && f > 0.5) f = 1.0 - f;
                                out[j + g * m] = f;
                                out[j + (n_grp + g) * m] = valid;
                              });
  }

  return freq_mat;
}

/******************************************************************************/
