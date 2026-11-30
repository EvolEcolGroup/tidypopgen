/******************************************************************************/

#include "fbm_byte_acc.h"

/******************************************************************************/

// Add the loci of a block to the sums of a group, when all loci are in a
// single window (see tajimas_d_window_sums_cpp()). pi and valid point to the
// first locus of the group in the block, with the next locus `stride` values
// later. The sums are copied into local variables, so that they stay in
// registers during the loop (an x87 addition to a long double in memory
// needs a load and a store of 10 bytes, and the next locus waits for them),
// and the loci are added in order, so the sums are the same as adding them
// one by one. Loci with no valid allele copies are ignored: their pi is 0,
// and so are their seg, theta_w and n, and adding +0 leaves these sums of
// non-negative values (which start at +0) unchanged, so only n_loci needs
// the test, and the loop has no branch on missing data.
inline void add_block_single_window(const double* pi, const double* valid,
                                    size_t stride, size_t n_loci_block,
                                    const double* inv_a1,
                                    long double& k_hat, double& seg,
                                    long double& theta_w, double& n_sum,
                                    double& n_loci) {
  long double s_k_hat = k_hat, s_theta_w = theta_w;
  double s_seg = seg, s_n_sum = n_sum, s_n_loci = n_loci;
  for (size_t jj = 0; jj < n_loci_block; jj++) {
    double this_pi = pi[jj * stride];
    double n_x = valid[jj * stride];
    // a segregating site (pi > 0) has at least two valid allele copies
    bool is_seg = this_pi > 0;
    s_k_hat += this_pi;
    s_seg += is_seg ? 1.0 : 0.0;
    s_theta_w += is_seg ? inv_a1[(size_t) n_x] : 0.0;
    s_n_sum += n_x;
    s_n_loci += (n_x > 0) ? 1.0 : 0.0;
  }
  k_hat = s_k_hat;
  seg = s_seg;
  theta_w = s_theta_w;
  n_sum = s_n_sum;
  n_loci = s_n_loci;
}

/******************************************************************************/

/**
 * @brief Sums, in windows, of the quantities used to estimate Tajima's D, for
 *   each group.
 *
 * @details The sums are made in a single pass over the FBM, without storing
 *   pi or the number of valid allele copies by locus. Windows can overlap
 *   (windows_pop_tajimas_d()), be the blocks of a jackknife
 *   (jackknife_pop_tajimas_d()), or be a single window with all the loci
 *   (pop_tajimas_d()).
 *
 *   Following Bailey et al. (2025), each locus x has its own sample size n_x,
 *   the number of valid allele copies of the group at that locus. The
 *   quantities summed are those of tajimas_d_locus_terms() (in
 *   R/pop_tajimas_d.R):
 *   - k_hat: pi at the locus (0 if n_x < 2);
 *   - seg: 1 if pi > 0 (a segregating site), 0 otherwise;
 *   - theta_w: 1 / a1(n_x) for a segregating site, 0 otherwise, where
 *     a1(n) = sum_{i=1}^{n-1} 1/i;
 *   - n: n_x;
 *   - n_loci: 1.
 *   Loci with no valid allele copies (n_x = 0) are ignored. Pi and n_x are
 *   computed as in gt_grouped_pi() (pseudohaploids contribute half their 0/2
 *   dosage, and every individual as many allele copies as its ploidy).
 *
 *   For each locus j (in the order of colInd), locus_first[j] and
 *   locus_last[j] give the first and last window (0-based) that include it (see
 *   .window_definitions(); a locus is in no window if locus_last <
 *   locus_first). If both are empty, all loci are in window 0 (so that
 *   genome-wide sums do not need any vector with one value per locus).
 *
 *   Each block of loci is summarised in parallel (keeping pi and n_x of the
 *   block for each group), and its loci are then added to their windows in the
 *   order of the loci, so the sums do not depend on the number of cores or on
 *   the block size. The sums of pi and theta_w are accumulated in long
 *   double, as R's sum() and colSums() do, so that they are identical to
 *   summing the values of tajimas_d_locus_terms() with colSums() (or
 *   window_sums_cpp() with long_double = TRUE). seg, n and n_loci are sums of
 *   integers (the number of allele copies of an individual is its ploidy),
 *   which double holds exactly (up to 2^53), so they are accumulated in
 *   double, with the same results.
 *
 *   The sums of different groups are independent, so after each block the
 *   groups are added in parallel (one task per group, each adding its loci in
 *   order). With a single window (pop_tajimas_d()), the sums of a group stay
 *   in registers during the block: x87 additions to long double values in
 *   memory, a load and a store of 10 bytes each, made this serial loop the
 *   slowest part of the kernel on data with millions of loci.
 *
 *   Returns a list of 5 matrices (windows x groups): k_hat, seg, theta_w, n and
 *   n_loci.
 *
 *   References: Tajima F (1989) Statistical method for testing the neutral
 *   mutation hypothesis by DNA polymorphism. Genetics 123:585-595.
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param groupIds the (0-based) group of each individual
 * @param ngroups the number of groups
 * @param ploidy the ploidy of each individual
 * @param is_pseudohaploid whether the dataset is flagged as pseudohaploid
 * @param locus_first,locus_last the first and last window of each locus, or
 *   both empty for a single window
 * @param n_windows the number of windows
 * @param ncores the number of OpenMP threads
 * @param block_size the number of loci in each block
 * @return a list of 5 matrices (windows x groups): k_hat, seg, theta_w, n and
 *   n_loci
 */
// [[Rcpp::export]]
List tajimas_d_window_sums_cpp(Environment BM,
                               const IntegerVector& rowInd,
                               const IntegerVector& colInd,
                               const IntegerVector& groupIds,
                               int ngroups,
                               const NumericVector& ploidy,
                               bool is_pseudohaploid,
                               const IntegerVector& locus_first,
                               const IntegerVector& locus_last,
                               int n_windows,
                               int ncores,
                               int block_size) {

  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow(); // number of individuals
  size_t m = acc.ncol(); // number of loci

  if (static_cast<size_t>(ploidy.size()) != n) {
    stop("ploidy must have one entry per individual (rowInd)");
  }
  std::vector<size_t> group_ids = check_group_ids(groupIds, n, ngroups);
  if (block_size < 1) stop("block_size should be a positive integer");
  if (n_windows < 1) stop("n_windows should be a positive integer");

  // the windows of each locus (or a single window for all loci)
  bool single_window = (locus_first.size() == 0 && locus_last.size() == 0);
  if (!single_window) {
    if ((size_t) locus_first.size() != m || (size_t) locus_last.size() != m) {
      stop("locus_first and locus_last should have one value per locus");
    }
    for (size_t j = 0; j < m; j++) {
      if (locus_last[j] >= locus_first[j] &&
          (locus_first[j] < 0 || locus_last[j] >= n_windows)) {
        stop("invalid windows for a locus");
      }
    }
  }
  const int* p_first = locus_first.begin();
  const int* p_last = locus_last.begin();

  // pseudohaploid individuals contribute half their (0/2) dosage, and every
  // individual contributes as many valid alleles as its ploidy
  std::vector<double> weight, copies;
  allele_weights(ploidy, is_pseudohaploid, weight, copies);
  // the largest number of allele copies in a group
  std::vector<double> group_copies(ngroups, 0);
  for (size_t i = 0; i < n; i++) {
    group_copies[group_ids[i]] += copies[i];
  }
  size_t n_max = 0;
  for (size_t g = 0; g < (size_t) ngroups; g++) {
    n_max = std::max(n_max, (size_t) group_copies[g]);
  }
  // 1 / a1(n) for n = 0, ..., n_max (only used for n >= 2), with a1(n)
  // computed as in harmonic_sum() (i.e. R's cumsum(), which accumulates in
  // long double)
  std::vector<double> inv_a1(n_max + 1, 0.0);
  long double a1 = 0.0;
  for (size_t k = 2; k <= n_max; k++) {
    a1 += 1 / (double) (k - 1);
    inv_a1[k] = 1 / (double) a1;
  }

  // sums for each window and group (element [g * n_windows + w]): pi and
  // theta_w in long double, and the sums of integers (seg, n and n_loci) in
  // double, which holds them exactly
  size_t n_cells = (size_t) n_windows * ngroups;
  std::vector<long double> k_hat(n_cells, 0.0), theta_w(n_cells, 0.0);
  std::vector<double> seg(n_cells, 0.0), n_sum(n_cells, 0.0),
    n_loci(n_cells, 0.0);

  // pi and number of valid allele copies of the loci of the current block,
  // for each group (element [(j - j0) * ngroups + g]; blocks start at
  // multiples of bs, so j - j0 = j % bs)
  size_t bs = std::min((size_t) block_size, std::max(m, (size_t) 1));
  std::vector<double> b_pi(bs * ngroups), b_valid(bs * ngroups);

  alt_valid_counts(acc, group_ids, ngroups, weight, copies, ncores, bs,
                   [&](size_t j, size_t g, double alt,
                       double this_valid_alleles) {
                     size_t k = (j % bs) * ngroups + g;
                     // pi is not defined with fewer than 2 valid allele
                     // copies, where the locus contributes 0 (as in pixy)
                     b_pi[k] = pi_from_counts(alt, this_valid_alleles, 0);
                     b_valid[k] = this_valid_alleles;
                   },
                   [&](size_t j0, size_t j1) {
                     // add the loci of the block to their windows: one task
                     // per group (the groups have their own sums), each
                     // adding its loci in order
#pragma omp parallel for num_threads(ncores) schedule(dynamic, 1) \
                     if (ngroups > 1)
                     for (int g = 0; g < ngroups; g++) {
                       if (single_window) {
                         size_t cell = g * (size_t) n_windows;
                         add_block_single_window(
                           &b_pi[g], &b_valid[g], ngroups, j1 - j0,
                           inv_a1.data(), k_hat[cell], seg[cell],
                           theta_w[cell], n_sum[cell], n_loci[cell]);
                         continue;
                       }
                       for (size_t j = j0; j < j1; j++) {
                         size_t k = (j - j0) * ngroups + g;
                         double n_x = b_valid[k];
                         // loci with no valid allele copies are ignored
                         if (!(n_x > 0)) continue;
                         double pi = b_pi[k];
                         double is_seg = (pi > 0) ? 1 : 0;
                         double theta = (pi > 0) ? inv_a1[(size_t) n_x] : 0;
                         for (int w = p_first[j]; w <= p_last[j]; w++) {
                           size_t cell = g * (size_t) n_windows + w;
                           k_hat[cell] += pi;
                           seg[cell] += is_seg;
                           theta_w[cell] += theta;
                           n_sum[cell] += n_x;
                           n_loci[cell] += 1;
                         }
                       }
                     }
                   });

  // copy the sums into matrices
  NumericMatrix k_hat_mat(n_windows, ngroups), seg_mat(n_windows, ngroups),
    theta_w_mat(n_windows, ngroups), n_mat(n_windows, ngroups),
    n_loci_mat(n_windows, ngroups);
  for (size_t cell = 0; cell < n_cells; cell++) {
    k_hat_mat[cell] = (double) k_hat[cell];
    seg_mat[cell] = (double) seg[cell];
    theta_w_mat[cell] = (double) theta_w[cell];
    n_mat[cell] = (double) n_sum[cell];
    n_loci_mat[cell] = (double) n_loci[cell];
  }
  return List::create(_["k_hat"] = k_hat_mat, _["seg"] = seg_mat,
                      _["theta_w"] = theta_w_mat, _["n"] = n_mat,
                      _["n_loci"] = n_loci_mat);
}

/******************************************************************************/
