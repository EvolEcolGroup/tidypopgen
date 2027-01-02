/******************************************************************************/

#include "fbm_byte_acc.h"

/******************************************************************************/

/**
 * @brief Observed heterozygosity at each locus, for each group, for any
 *   ploidy.
 *
 * @details Observed heterozygosity is defined simply as the proportion of
 *   heterozygous individuals (integer dosage strictly between 0 and the
 *   individual's own ploidy, see is_het_dosage()) among the non-missing
 *   individuals in that group. Unlike the allele-frequency-based statistics
 *   (gene diversity, Fis, Fst, ...), this definition is ploidy-agnostic and
 *   requires no weighting decision, so it is valid even for groups that mix
 *   individuals of different ploidy. Individuals of each ploidy use their
 *   own lookup table (see class_ids() and build_luts()), which packs the
 *   valid and heterozygous indicators into two 32-bit counters summed by
 *   lut_sums<2>(). Used by pop_het_obs() for polyploid and mixed-ploidy
 *   data. Loci are processed in blocks of block_size, checking for user
 *   interrupts between blocks.
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param groupIds the (0-based) group of each individual
 * @param ngroups the number of groups
 * @param ploidy the ploidy of each individual
 * @param ncores the number of OpenMP threads
 * @param block_size the number of loci in each block
 * @return a list of two loci x groups matrices: het_obs, the observed
 *   heterozygosity (NaN for groups without valid genotypes), and n, the
 *   number of individuals with a valid genotype
 */
// [[Rcpp::export]]
ListOf<NumericMatrix> grouped_het_obs_polyploid(Environment BM,
                                   const IntegerVector& rowInd,
                                   const IntegerVector& colInd,
                                   const IntegerVector& groupIds,
                                   int ngroups,
                                   const NumericVector& ploidy,
                                   int ncores,
                                   double block_size = 100000) {

  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow(); // number of individuals
  size_t m = acc.ncol(); // number of loci
  size_t n_grp = check_ngroups(ngroups);
  size_t bs = sanitize_block_size(block_size, m);

  if (static_cast<size_t>(ploidy.size()) != n) {
    stop("ploidy must have one entry per individual (rowInd)");
  }
  std::vector<size_t> group_ids = check_group_ids(groupIds, n, n_grp);

  // one lookup table per distinct ploidy (class), whose first individual
  // is first[c]: the low 32 bits count valid genotypes and the high 32 bits
  // heterozygous ones
  std::vector<size_t> first;
  std::vector<size_t> lut_ids = class_ids(n, [&](size_t i, size_t k) {
    return same_value(ploidy[i], ploidy[k]);
  }, first);
  std::vector<uint64_t> luts = build_luts(acc, first.size(),
                                          [&](size_t c, double x) {
    uint64_t het = is_het_dosage(x, ploidy[first[c]]) ? 1 : 0;
    return uint64_t(1) | (het << 32);
  });
  GroupedRows grouped(acc.rows(), group_ids, lut_ids,
                      max_run_length<2>(luts));

  NumericMatrix het_obs(no_init(m, n_grp));
  NumericMatrix n_valid(no_init(m, n_grp));
  double* p_het = het_obs.begin();
  double* p_valid = n_valid.begin();

  lut_sums<2>(acc, grouped, luts, n_grp, ncores, bs,
              [&](size_t j, const uint64_t* tot) {
                for (size_t g = 0; g < n_grp; g++) {
                  double this_valid = static_cast<double>(tot[2 * g]);
                  p_het[j + g * m] =
                    static_cast<double>(tot[2 * g + 1]) / this_valid;
                  p_valid[j + g * m] = this_valid;
                }
              });

  return List::create(_["het_obs"] = het_obs,
                      _["n"] = n_valid);
}

/******************************************************************************/

// Streaming / direct observed heterozygosity for polyploid and mixed-ploidy
// populations. When by_locus is false, accumulates per-group (and optional
// global) means in exact locus order across blocks without allocating any
// loci x groups matrix. When by_locus is true, fills het_obs (with optional
// global column) directly without allocating unused n_valid counts or a second
// cbind copy.
// [[Rcpp::export]]
RObject pop_het_obs_polyploid_cpp(Environment BM,
                                  const IntegerVector& rowInd,
                                  const IntegerVector& colInd,
                                  const IntegerVector& groupIds,
                                  int ngroups,
                                  const NumericVector& ploidy,
                                  bool by_locus,
                                  bool include_global,
                                  int ncores,
                                  double block_size = 100000) {
  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow();
  size_t m = acc.ncol();
  size_t n_grp = check_ngroups(ngroups);

  if (static_cast<size_t>(ploidy.size()) != n) {
    stop("ploidy must have one entry per individual (rowInd)");
  }
  std::vector<size_t> group_ids = check_group_ids(groupIds, n, n_grp);

  std::vector<size_t> first;
  std::vector<size_t> lut_ids = class_ids(n, [&](size_t i, size_t k) {
    return same_value(ploidy[i], ploidy[k]);
  }, first);
  std::vector<uint64_t> luts = build_luts(acc, first.size(),
                                          [&](size_t c, double x) {
    uint64_t het = is_het_dosage(x, ploidy[first[c]]) ? 1 : 0;
    return uint64_t(1) | (het << 32);
  });
  GroupedRows grouped(acc.rows(), group_ids, lut_ids,
                      max_run_length<2>(luts));

  const size_t n_out = n_grp + (include_global ? 1 : 0);

  if (by_locus) {
    size_t bs = sanitize_block_size(block_size, m);
    NumericMatrix het_obs(no_init(m, n_out));
    double* p_het = het_obs.begin();
    lut_sums<2>(acc, grouped, luts, n_grp, ncores, bs,
                [&](size_t j, const uint64_t* tot) {
                  double g_sum = 0.0;
                  size_t g_cnt = 0;
                  for (size_t g = 0; g < n_grp; g++) {
                    double this_valid = static_cast<double>(tot[2 * g]);
                    double h = static_cast<double>(tot[2 * g + 1]) / this_valid;
                    p_het[j + g * m] = h;
                    if (include_global && this_valid > 0.0) {
                      g_sum += h;
                      g_cnt++;
                    }
                  }
                  if (include_global) {
                    p_het[j + n_grp * m] = (g_cnt > 0)
                      ? (g_sum / static_cast<double>(g_cnt))
                      : R_NaN;
                  }
                });
    return het_obs;
  }

  // Streaming mode: cap block scratch buffer to ~32 MB regardless of n_grp
  size_t bs = sanitize_block_size(
    block_size, m, false,
    std::max<size_t>(1, 4000000 / std::max<size_t>(n_out, 1)));
  std::vector<double> blk_ho(bs * n_out);
  std::vector<long double> sum_ho(n_out, 0.0);
  std::vector<size_t> cnt_ho(n_out, 0);
  size_t cur_j0 = 0;

  lut_sums<2>(acc, grouped, luts, n_grp, ncores, bs,
              [&](size_t j, const uint64_t* tot) {
                double* row = blk_ho.data() + (j - cur_j0) * n_out;
                double g_sum = 0.0;
                size_t g_cnt = 0;
                for (size_t g = 0; g < n_grp; g++) {
                  double this_valid = static_cast<double>(tot[2 * g]);
                  double h = static_cast<double>(tot[2 * g + 1]) / this_valid;
                  row[g] = h;
                  if (include_global && this_valid > 0.0) {
                    g_sum += h;
                    g_cnt++;
                  }
                }
                if (include_global) {
                  row[n_grp] = (g_cnt > 0)
                    ? (g_sum / static_cast<double>(g_cnt))
                    : R_NaN;
                }
              },
              [&](size_t j0, size_t j1) {
                const size_t nb = j1 - j0;
                for (size_t jj = 0; jj < nb; jj++) {
                  const double* row = blk_ho.data() + jj * n_out;
                  for (size_t c = 0; c < n_out; c++) {
                    double v = row[c];
                    if (std::isfinite(v)) {
                      sum_ho[c] += v;
                      cnt_ho[c]++;
                    }
                  }
                }
                cur_j0 = j1;
              });

  NumericVector mean_ho(no_init(n_out));
  for (size_t c = 0; c < n_out; c++) {
    mean_ho[c] = (cnt_ho[c] > 0)
      ? static_cast<double>(sum_ho[c] / static_cast<long double>(cnt_ho[c]))
      : R_NaN;
  }
  return mean_ho;
}

/******************************************************************************/
