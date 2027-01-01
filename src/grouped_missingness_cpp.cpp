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
                             double block_size = 100000,
                             bool int_counts = false,
                             bool by_locus = false) {

  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow(); // number of individuals
  size_t m = acc.ncol(); // number of loci
  size_t n_grp = check_ngroups(ngroups);
  size_t bs = sanitize_block_size(block_size, m);

  std::vector<size_t> group_ids = check_group_ids(groupIds, n, n_grp);
  // number of individuals in each group (to compute proportions)
  std::vector<double> group_sizes(n_grp, 0);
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
    IntegerMatrix na_counts(m, n_grp);
    int* out = na_counts.begin();
    if (n_grp == 1) {
      // A single group (ungrouped data, the use of int_counts): one count
      // per locus, without the loop over the groups. In the general loop
      // below, out (int *) may alias ngroups (an int captured by reference),
      // so the compiler reloads the bound after every store: it ran 20 more
      // instructions per locus, which made loci_missingness() 9% slower than
      // dev's dedicated ungrouped kernel (benchmark of November 2026).
      lut_sums<1>(acc, grouped, lut, 1, ncores, bs,
                  [&](size_t j, const uint64_t* tot) {
                    out[j] = static_cast<int>(tot[0]);
                  });
    } else {
      lut_sums<1>(acc, grouped, lut, n_grp, ncores, bs,
                  [&](size_t j, const uint64_t* tot) {
                    for (size_t g = 0; g < n_grp; g++) {
                      out[j + g * m] = static_cast<int>(tot[g]);
                    }
                  });
    }
    return na_counts;
  }

  // a loci x groups matrix or, with by_locus, a plain vector (in the order
  // of the tidy output: the groups of each locus next to each other)
  NumericVector na_counts = by_locus ? NumericVector(m * n_grp) :
    NumericVector(NumericMatrix(m, n_grp));
  double* out = na_counts.begin();

  if (by_locus) {
    // a separate call, so that the code of the matrix layout does not change
    lut_sums<1>(acc, grouped, lut, n_grp, ncores, bs,
                [&](size_t j, const uint64_t* tot) {
                  for (size_t g = 0; g < n_grp; g++) {
                    double n_na = static_cast<double>(tot[g]);
                    out[j * n_grp + g] =
                      as_counts ? n_na : n_na / group_sizes[g];
                  }
                });
    return na_counts;
  }

  lut_sums<1>(acc, grouped, lut, n_grp, ncores, bs,
              [&](size_t j, const uint64_t* tot) {
                for (size_t g = 0; g < n_grp; g++) {
                  double n_na = static_cast<double>(tot[g]);
                  out[j + g * m] = as_counts ? n_na : n_na / group_sizes[g];
                }
              });
  return na_counts;
}

/******************************************************************************/

/**
 * @brief Missing genotypes at each locus by group, with per-(individual,
 *   locus class) ploidy rules (sex chromosomes and mtDNA).
 *
 * @details For each locus class `c` in `0 .. nclasses - 1`, `indivMode(i, c)`
 *   encodes how individual `i` is treated (see alt_valid_counts_by_class()):
 *   - `0`: excluded from both the missing count and the eligible denominator
 *     (e.g. females or unknown sex on Y/W);
 *   - `mode > 0` or `mode == -1`: normal/pseudohaploid (eligible; missing
 *     when `!(code(b) > -1)`);
 *   - `mode <= -2`: hemizygous coded as `0 / (-mode)` (eligible; with
 *     integer codes, both `NA` and heterozygous haploid calls `0 < x < -mode`
 *     are counted as missing, matching PLINK; with continuous dosages, only
 *     missing dosages are counted as missing).
 *   When a group has 0 eligible individuals for a class (e.g. an all-female
 *   group on Y), counts are `0` and rates are `NaN` (`0.0 / 0.0`), matching
 *   empty groups in grouped_missingness_cpp().
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param groupIds the (0-based) group of each individual
 * @param ngroups the number of groups
 * @param locusClass the (0-based) class of each locus (length colInd)
 * @param indivMode an individuals x classes integer matrix encoding each
 *   individual's ploidy mode per class
 * @param ncores the number of OpenMP threads
 * @param as_counts should counts (rather than proportions) be returned?
 * @param block_size the number of loci in each block
 * @param int_counts if TRUE (and as_counts = TRUE), return an integer matrix
 * @param by_locus if TRUE (not with int_counts), return a plain vector in
 *   tidy row order (j * ngroups + g)
 * @return same layout as grouped_missingness_cpp()
 */
// [[Rcpp::export]]
SEXP grouped_missingness_classes_cpp(Environment BM,
                                     const IntegerVector& rowInd,
                                     const IntegerVector& colInd,
                                     const IntegerVector& groupIds,
                                     int ngroups,
                                     const IntegerVector& locusClass,
                                     const IntegerMatrix& indivMode,
                                     int ncores,
                                     bool as_counts = true,
                                     double block_size = 100000,
                                     bool int_counts = false,
                                     bool by_locus = false) {

  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow();
  size_t m = acc.ncol();
  size_t nclasses = static_cast<size_t>(indivMode.ncol());
  if (static_cast<size_t>(indivMode.nrow()) != n) {
    stop("indivMode must have one row per individual (rowInd)");
  }
  if (by_locus && as_counts && int_counts) {
    stop("by_locus is not available with integer counts");
  }

  const size_t n_grp = check_ngroups(ngroups);
  const size_t bs = sanitize_block_size(block_size, m);
  std::vector<size_t> group_ids = check_group_ids(groupIds, n, n_grp);
  std::vector<std::vector<size_t>> class_loci =
    partition_loci_by_class(locusClass, m, nclasses);
  const std::vector<size_t>& all_rows = acc.rows();
  const bool int_codes = acc.has_int_codes(255);

  // preallocate the output in the requested layout
  IntegerMatrix int_out;
  NumericVector num_out;
  int* p_int = nullptr;
  double* p_num = nullptr;
  if (as_counts && int_counts) {
    int_out = IntegerMatrix(m, n_grp);
    p_int = int_out.begin();
  } else {
    num_out = by_locus ? NumericVector(m * n_grp) :
      NumericVector(NumericMatrix(m, n_grp));
    p_num = num_out.begin();
  }

  for (size_t c = 0; c < nclasses; c++) {
    const std::vector<size_t>& loci = class_loci[c];
    if (loci.empty()) continue;

    // collect non-excluded individuals and eligible counts per group
    std::vector<size_t> sub_rows;
    std::vector<size_t> sub_groups;
    std::vector<int> sub_key;
    std::vector<double> group_eligible(n_grp, 0.0);
    sub_rows.reserve(n);
    sub_groups.reserve(n);
    sub_key.reserve(n);
    for (size_t i = 0; i < n; i++) {
      int mode = indivMode(i, c);
      if (mode == NA_INTEGER) stop("indivMode must not contain NA");
      if (mode == 0) continue;
      sub_rows.push_back(all_rows[i]);
      sub_groups.push_back(group_ids[i]);
      group_eligible[group_ids[i]] += 1.0;
      // key 0 for standard missingness; mode (<= -2) for hemizygous calls
      // where hard-called heterozygotes also count as missing
      int key = (mode <= -2) ? mode : 0;
      sub_key.push_back(key);
    }

    const size_t sub_n = sub_rows.size();
    if (sub_n == 0) {
      // no eligible individuals for this class (e.g. all-female data on Y)
      if (as_counts && int_counts) {
        for (size_t idx = 0; idx < loci.size(); idx++) {
          size_t j = loci[idx];
          for (size_t g = 0; g < n_grp; g++) {
            p_int[j + g * m] = 0;
          }
        }
      } else {
        double val = as_counts ? 0.0 : R_NaN;
        if (by_locus) {
          for (size_t idx = 0; idx < loci.size(); idx++) {
            size_t j = loci[idx];
            for (size_t g = 0; g < n_grp; g++) {
              p_num[j * n_grp + g] = val;
            }
          }
        } else {
          for (size_t idx = 0; idx < loci.size(); idx++) {
            size_t j = loci[idx];
            for (size_t g = 0; g < n_grp; g++) {
              p_num[j + g * m] = val;
            }
          }
        }
      }
      continue;
    }

    // build one 256-entry missingness lookup table per distinct key
    std::vector<size_t> first;
    std::vector<size_t> lut_ids = class_ids(sub_n, [&](size_t i, size_t k) {
      return sub_key[i] == sub_key[k];
    }, first);
    std::vector<uint64_t> luts(256 * first.size(), 0);
    for (size_t cls = 0; cls < first.size(); cls++) {
      int key = sub_key[first[cls]];
      if (key == 0) {
        for (int b = 0; b < 256; b++) {
          luts[256 * cls + b] = (acc.code(b) > -1) ? 0 : 1;
        }
      } else {
        int stored_max = -key;
        for (int b = 0; b < 256; b++) {
          double x = acc.code(b);
          bool miss = !(x > -1) ||
            is_hemizygous_het_byte(acc, b, stored_max, int_codes);
          luts[256 * cls + b] = miss ? 1 : 0;
        }
      }
    }

    GroupedRows grouped(sub_rows, sub_groups, lut_ids,
                        max_run_length<1>(luts));

    if (as_counts && int_counts) {
      if (n_grp == 1) {
        lut_sums_indexed<1>(acc, loci, grouped, luts, 1, ncores, bs,
                            [&](size_t j, const uint64_t* tot) {
                              p_int[j] = static_cast<int>(tot[0]);
                            });
      } else {
        lut_sums_indexed<1>(acc, loci, grouped, luts, n_grp, ncores, bs,
                            [&](size_t j, const uint64_t* tot) {
                              for (size_t g = 0; g < n_grp; g++) {
                                p_int[j + g * m] = static_cast<int>(tot[g]);
                              }
                            });
      }
    } else if (by_locus) {
      lut_sums_indexed<1>(acc, loci, grouped, luts, n_grp, ncores, bs,
                          [&](size_t j, const uint64_t* tot) {
                            for (size_t g = 0; g < n_grp; g++) {
                              double n_na = static_cast<double>(tot[g]);
                              p_num[j * n_grp + g] =
                                as_counts ? n_na : n_na / group_eligible[g];
                            }
                          });
    } else {
      lut_sums_indexed<1>(acc, loci, grouped, luts, n_grp, ncores, bs,
                          [&](size_t j, const uint64_t* tot) {
                            for (size_t g = 0; g < n_grp; g++) {
                              double n_na = static_cast<double>(tot[g]);
                              p_num[j + g * m] =
                                as_counts ? n_na : n_na / group_eligible[g];
                            }
                          });
    }
  }

  if (as_counts && int_counts) {
    return int_out;
  }
  return num_out;
}

/******************************************************************************/
