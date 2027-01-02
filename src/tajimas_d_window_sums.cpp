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
                               double block_size) {
  const size_t ng = check_ngroups(ngroups);
  const int n_threads = omp_n_threads(ncores);

  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow(); // number of individuals
  size_t m = acc.ncol(); // number of loci

  if (static_cast<size_t>(ploidy.size()) != n) {
    stop("ploidy must have one entry per individual (rowInd)");
  }
  std::vector<size_t> group_ids = check_group_ids(groupIds, n, ng);
  const size_t bs = sanitize_block_size(
    block_size, m, false,
    std::max<size_t>(1, 4000000 / std::max<size_t>(ng, 1)));
  if (n_windows < 0) stop("n_windows must be non-negative");

  // the windows of each locus (or a single window for all loci)
  bool single_window = (n_windows == 1 &&
                        locus_first.size() == 0 && locus_last.size() == 0);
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
  std::vector<double> group_copies(ng, 0);
  for (size_t i = 0; i < n; i++) {
    group_copies[group_ids[i]] += copies[i];
  }
  size_t n_max = 0;
  for (size_t g = 0; g < ng; g++) {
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
  // theta_w in long double, and the sums of integers (seg, n and n_loci)
  // directly in the output double matrices, which hold them exactly (saving
  // 3 * n_cells * 8 bytes of peak memory and copies on millions of windows)
  size_t n_cells = (size_t) n_windows * ng;
  std::vector<long double> k_hat(n_cells, 0.0), theta_w(n_cells, 0.0);
  NumericMatrix seg_mat(n_windows, ng), n_mat(n_windows, ng),
    n_loci_mat(n_windows, ng);
  double* p_seg = seg_mat.begin();
  double* p_n = n_mat.begin();
  double* p_nloci = n_loci_mat.begin();

  // pi and number of valid allele copies of the loci of the current block,
  // for each group (element [(j - j0) * ng + g]; blocks start at
  // multiples of bs, so j - j0 = j % bs)
  std::vector<double> b_pi(bs * ng), b_valid(bs * ng);

  if (m > 0 && n_windows > 0 && ng > 0) {
  alt_valid_counts(acc, group_ids, ng, weight, copies, n_threads, bs,
                   [&](size_t j, size_t g, double alt,
                       double this_valid_alleles) {
                     size_t k = (j % bs) * ng + g;
                     // pi is not defined with fewer than 2 valid allele
                     // copies, where the locus contributes 0 (as in pixy)
                     b_pi[k] = pi_from_counts(alt, this_valid_alleles, 0);
                     b_valid[k] = this_valid_alleles;
                   },
                   [&](size_t j0, size_t j1) {
                     // add the loci of the block to their windows: one task
                     // per group (the groups have their own sums), each
                     // adding its loci in order
#pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1) \
                     if (ngroups > 1)
                     for (int g = 0; g < ngroups; g++) {
                       if (single_window) {
                         size_t cell = g * (size_t) n_windows;
                         add_block_single_window(
                           &b_pi[g], &b_valid[g], ngroups, j1 - j0,
                           inv_a1.data(), k_hat[cell], p_seg[cell],
                           theta_w[cell], p_n[cell], p_nloci[cell]);
                         continue;
                       }
                       const size_t g_off = (size_t) g * (size_t) n_windows;
                       // Group consecutive loci sharing the same window range
                       // [w_first, w_last] so that multi-locus runs keep x87
                       // long double sums in registers, while single-locus
                       // contigs skip missing loci without touching memory.
                       size_t jj = j0;
                       while (jj < j1) {
                         int w_first = p_first[jj], w_last = p_last[jj];
                         size_t run_end = jj + 1;
                         while (run_end < j1 && p_first[run_end] == w_first &&
                                p_last[run_end] == w_last) {
                           run_end++;
                         }
                         if (w_last >= w_first) {
                           if (run_end == jj + 1) {
                             size_t k = (jj - j0) * ngroups + g;
                             double n_x = b_valid[k];
                             if (n_x > 0) {
                               double pi = b_pi[k];
                               double is_seg = (pi > 0) ? 1.0 : 0.0;
                               double theta = (pi > 0) ? inv_a1[(size_t) n_x] : 0.0;
                               for (int w = w_first; w <= w_last; w++) {
                                 size_t cell = g_off + w;
                                 k_hat[cell] += pi;
                                 p_seg[cell] += is_seg;
                                 theta_w[cell] += theta;
                                 p_n[cell] += n_x;
                                 p_nloci[cell] += 1.0;
                               }
                             }
                           } else {
                             for (int w = w_first; w <= w_last; w++) {
                               size_t cell = g_off + w;
                               long double s_k = k_hat[cell];
                               long double s_tw = theta_w[cell];
                               double s_seg = p_seg[cell];
                               double s_n = p_n[cell];
                               double s_nl = p_nloci[cell];
                               for (size_t j = jj; j < run_end; j++) {
                                 size_t k = (j - j0) * ngroups + g;
                                 double n_x = b_valid[k];
                                 if (!(n_x > 0)) continue;
                                 double pi = b_pi[k];
                                 s_k += pi;
                                 if (pi > 0) {
                                   s_seg += 1.0;
                                   s_tw += inv_a1[(size_t) n_x];
                                 }
                                 s_n += n_x;
                                 s_nl += 1.0;
                               }
                               k_hat[cell] = s_k;
                               theta_w[cell] = s_tw;
                               p_seg[cell] = s_seg;
                               p_n[cell] = s_n;
                               p_nloci[cell] = s_nl;
                             }
                           }
                         }
                         jj = run_end;
                       }
                     }
                   });
  }

  // copy the long double sums into double matrices
  NumericMatrix k_hat_mat(n_windows, ng), theta_w_mat(n_windows, ng);
  double* p_k_hat = k_hat_mat.begin();
  double* p_theta_w = theta_w_mat.begin();
  for (size_t cell = 0; cell < n_cells; cell++) {
    p_k_hat[cell] = (double) k_hat[cell];
    p_theta_w[cell] = (double) theta_w[cell];
  }
  return List::create(_["k_hat"] = k_hat_mat, _["seg"] = seg_mat,
                      _["theta_w"] = theta_w_mat, _["n"] = n_mat,
                      _["n_loci"] = n_loci_mat);
}

/******************************************************************************/

/**
 * @brief Class-aware sums, in windows, of the quantities used to estimate
 *   Tajima's D for each group, reusing alt_valid_counts_by_class_blocks().
 */
// [[Rcpp::export]]
List tajimas_d_window_sums_classes_cpp(Environment BM,
                                       const IntegerVector& rowInd,
                                       const IntegerVector& colInd,
                                       const IntegerVector& groupIds,
                                       int ngroups,
                                       const IntegerVector& locusClass,
                                       const IntegerMatrix& indivMode,
                                       const IntegerVector& locus_first,
                                       const IntegerVector& locus_last,
                                       int n_windows,
                                       int ncores,
                                       double block_size) {
  const size_t ng = check_ngroups(ngroups);
  const int n_threads = omp_n_threads(ncores);

  FBMByteAcc acc(BM, rowInd, colInd);
  const size_t n = acc.nrow();
  const size_t m = acc.ncol();
  if (static_cast<size_t>(indivMode.nrow()) != n || indivMode.ncol() < 4) {
    stop("indivMode must have nrow == length(rowInd) and 4 columns");
  }
  std::vector<size_t> group_ids = check_group_ids(groupIds, n, ng);
  const size_t bs = sanitize_block_size(
    block_size, m, false,
    std::max<size_t>(1, 4000000 / std::max<size_t>(ng, 1)));
  if (n_windows < 0) stop("n_windows must be non-negative");

  bool single_window = (n_windows == 1 &&
                        locus_first.size() == 0 && locus_last.size() == 0);
  if (!single_window) {
    if (static_cast<size_t>(locus_first.size()) != m ||
        static_cast<size_t>(locus_last.size()) != m) {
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

  // largest possible allele copy count across all groups and classes
  size_t n_max = 0;
  for (int c = 0; c < indivMode.ncol(); c++) {
    std::vector<size_t> gc(ng, 0);
    for (size_t i = 0; i < n; i++) {
      int mode = indivMode(i, c);
      if (mode > 0) gc[group_ids[i]] += static_cast<size_t>(mode);
      else if (mode < 0) gc[group_ids[i]] += 1;
    }
    for (size_t g = 0; g < ng; g++) n_max = std::max(n_max, gc[g]);
  }
  std::vector<double> inv_a1(n_max + 1, 0.0);
  long double a1 = 0.0;
  for (size_t k = 2; k <= n_max; k++) {
    a1 += 1.0 / static_cast<double>(k - 1);
    inv_a1[k] = 1.0 / static_cast<double>(a1);
  }

  size_t n_cells = static_cast<size_t>(n_windows) * ng;
  std::vector<long double> k_hat(n_cells, 0.0), theta_w(n_cells, 0.0);
  NumericMatrix seg_mat(n_windows, ng), n_mat(n_windows, ng),
    n_loci_mat(n_windows, ng);
  double* p_seg = seg_mat.begin();
  double* p_n = n_mat.begin();
  double* p_nloci = n_loci_mat.begin();

  if (m > 0 && n_windows > 0 && ng > 0) {
  alt_valid_counts_by_class_blocks(
    acc, locusClass, indivMode, group_ids, ng, n_threads, bs,
    [&](const size_t* orig_j, size_t nb, const double* b_alt,
        const double* b_valid) {
#pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1) \
      if (ngroups > 1)
      for (int g = 0; g < ngroups; g++) {
        const size_t g_off = static_cast<size_t>(g) * static_cast<size_t>(n_windows);
        if (single_window) {
          long double s_k = k_hat[g_off], s_tw = theta_w[g_off];
          double s_seg = p_seg[g_off], s_n = p_n[g_off], s_nl = p_nloci[g_off];
          for (size_t jj = 0; jj < nb; jj++) {
            size_t slot = jj * ng + g;
            double n_x = b_valid[slot];
            if (!(n_x > 0.0)) continue;
            double pi = pi_from_counts(b_alt[slot], n_x, 0.0);
            s_k += pi;
            if (pi > 0.0) {
              s_seg += 1.0;
              s_tw += inv_a1[static_cast<size_t>(n_x)];
            }
            s_n += n_x;
            s_nl += 1.0;
          }
          k_hat[g_off] = s_k;
          theta_w[g_off] = s_tw;
          p_seg[g_off] = s_seg;
          p_n[g_off] = s_n;
          p_nloci[g_off] = s_nl;
          continue;
        }
        size_t jj = 0;
        while (jj < nb) {
          size_t j = orig_j[jj];
          int w_first = p_first[j], w_last = p_last[j];
          size_t run_end = jj + 1;
          while (run_end < nb && p_first[orig_j[run_end]] == w_first &&
                 p_last[orig_j[run_end]] == w_last) {
            run_end++;
          }
          if (w_last >= w_first) {
            if (run_end == jj + 1) {
              size_t slot = jj * ng + g;
              double n_x = b_valid[slot];
              if (n_x > 0.0) {
                double pi = pi_from_counts(b_alt[slot], n_x, 0.0);
                double is_seg = (pi > 0.0) ? 1.0 : 0.0;
                double tw = (pi > 0.0) ? inv_a1[static_cast<size_t>(n_x)] : 0.0;
                for (int w = w_first; w <= w_last; w++) {
                  size_t cell = g_off + w;
                  k_hat[cell] += pi;
                  p_seg[cell] += is_seg;
                  theta_w[cell] += tw;
                  p_n[cell] += n_x;
                  p_nloci[cell] += 1.0;
                }
              }
            } else {
              for (int w = w_first; w <= w_last; w++) {
                size_t cell = g_off + w;
                long double s_k = k_hat[cell];
                long double s_tw = theta_w[cell];
                double s_seg = p_seg[cell];
                double s_n = p_n[cell];
                double s_nl = p_nloci[cell];
                for (size_t idx = jj; idx < run_end; idx++) {
                  size_t slot = idx * ng + g;
                  double n_x = b_valid[slot];
                  if (!(n_x > 0.0)) continue;
                  double pi = pi_from_counts(b_alt[slot], n_x, 0.0);
                  s_k += pi;
                  if (pi > 0.0) {
                    s_seg += 1.0;
                    s_tw += inv_a1[static_cast<size_t>(n_x)];
                  }
                  s_n += n_x;
                  s_nl += 1.0;
                }
                k_hat[cell] = s_k;
                theta_w[cell] = s_tw;
                p_seg[cell] = s_seg;
                p_n[cell] = s_n;
                p_nloci[cell] = s_nl;
              }
            }
          }
          jj = run_end;
        }
      }
    });
  }

  NumericMatrix k_hat_mat(n_windows, ng), theta_w_mat(n_windows, ng);
  double* p_k_hat = k_hat_mat.begin();
  double* p_theta_w = theta_w_mat.begin();
  for (size_t cell = 0; cell < n_cells; cell++) {
    p_k_hat[cell] = static_cast<double>(k_hat[cell]);
    p_theta_w[cell] = static_cast<double>(theta_w[cell]);
  }
  return List::create(_["k_hat"] = k_hat_mat, _["seg"] = seg_mat,
                      _["theta_w"] = theta_w_mat, _["n"] = n_mat,
                      _["n_loci"] = n_loci_mat);
}

/******************************************************************************/
// Precompute Tajima (1989) variance coefficients e1(n) and e2(n) = e2_num /
// e2_den for integer sample sizes n = 4 .. n_max (variance is identically 0
// for n < 4), accumulating a1 and a2 in long double to match R's
// harmonic_sum() (which uses cumsum()).
static void tajimas_d_var_lut(size_t n_max,
                              std::vector<double>& e1_lut,
                              std::vector<double>& e2_lut) {
  e1_lut.assign(n_max + 1, NA_REAL);
  e2_lut.assign(n_max + 1, NA_REAL);
  long double s1 = 0.0;
  long double s2 = 0.0;
  for (size_t k = 2; k <= n_max; k++) {
    double km1 = static_cast<double>(k - 1);
    s1 += 1.0 / km1;
    s2 += 1.0 / (km1 * km1);
    if (k < 4) continue;
    double a1 = static_cast<double>(s1);
    double a2 = static_cast<double>(s2);
    double nd = static_cast<double>(k);
    double e1 = ((nd + 1.0) / (3.0 * (nd - 1.0)) - 1.0 / a1) / a1;
    double e2_num = 2.0 * (nd * nd + nd + 3.0) / (9.0 * nd * (nd - 1.0)) -
                    (nd + 2.0) / (nd * a1) + a2 / (a1 * a1);
    double e2_den = a1 * a1 + a2;
    e1_lut[k] = e1;
    e2_lut[k] = e2_num / e2_den;
  }
}

/******************************************************************************/

/**
 * @brief Compute windowed Tajima's D from per-window term sums for all groups.
 *
 * @details Replaces the R per-group matrix copy and elementwise harmonic-sum
 *   computation in `windows_pop_tajimas_d()`. Variance coefficients e1(n) and
 *   e2(n) are precomputed once up to the largest rounded mean sample size, so
 *   each window needs only a table lookup and one square root.
 *
 * @param k_hat,seg,theta_w,n_sum,n_loci numeric matrices (n_windows x ngroups)
 *   as returned by `tajimas_d_window_sums_cpp()`
 * @param lo,hi window locus bounds (empty when `lo[w] == hi[w]`)
 * @param win_complete logical vector indicating complete windows
 * @param complete_only if TRUE, set incomplete windows to NA
 * @param min_loci minimum number of loci with data required in a window
 * @param return_group_n_loci if TRUE, also return per-group masked `n_loci`
 *   vectors (needed for ungrouped, tidy, and list outputs; skipped for matrix)
 * @param ncores number of OpenMP threads
 * @return a list with `stat` (list of numeric vectors, one per group) and
 *   optionally `n_loci` (list of numeric vectors, one per group)
 */
// [[Rcpp::export]]
List tajimas_d_windows_stat_cpp(const NumericMatrix& k_hat,
                                const NumericMatrix& seg,
                                const NumericMatrix& theta_w,
                                const NumericMatrix& n_sum,
                                const NumericMatrix& n_loci,
                                const IntegerVector& lo,
                                const IntegerVector& hi,
                                const LogicalVector& win_complete,
                                bool complete_only,
                                double min_loci,
                                bool return_group_n_loci,
                                int ncores) {
  const int n_threads = omp_n_threads(ncores);
  const size_t n_win = k_hat.nrow();
  const int ngroups = k_hat.ncol();
  if ((size_t) lo.size() != n_win || (size_t) hi.size() != n_win ||
      (size_t) win_complete.size() != n_win) {
    stop("window vectors must have length nrow(k_hat)");
  }

  const double* p_k = k_hat.begin();
  const double* p_seg = seg.begin();
  const double* p_tw = theta_w.begin();
  const double* p_n = n_sum.begin();
  const double* p_nl = n_loci.begin();
  const int* p_lo = lo.begin();
  const int* p_hi = hi.begin();
  const int* p_comp = win_complete.begin();

  // Find the largest rounded mean sample size across all valid windows
  size_t n_max = 3;
  const size_t n_cells = n_win * static_cast<size_t>(ngroups);
  for (size_t cell = 0; cell < n_cells; cell++) {
    double nl = p_nl[cell];
    if (nl > 0.0 && p_seg[cell] > 0.0) {
      double nd = std::nearbyint(p_n[cell] / nl);
      if (nd >= 4.0 && static_cast<size_t>(nd) > n_max) {
        n_max = static_cast<size_t>(nd);
      }
    }
  }
  std::vector<double> e1_lut, e2_lut;
  tajimas_d_var_lut(n_max, e1_lut, e2_lut);
  const double* p_e1 = e1_lut.data();
  const double* p_e2 = e2_lut.data();

  // Pre-allocate all R output vectors on the main thread before OpenMP
  List stat_list(ngroups);
  std::vector<double*> stat_ptrs(ngroups);
  List nloci_list;
  std::vector<double*> nloci_ptrs;
  if (return_group_n_loci) {
    nloci_list = List(ngroups);
    nloci_ptrs.resize(ngroups);
  }
  for (int g = 0; g < ngroups; g++) {
    NumericVector sv(no_init(n_win));
    stat_ptrs[g] = sv.begin();
    stat_list[g] = sv;
    if (return_group_n_loci) {
      NumericVector nv(no_init(n_win));
      nloci_ptrs[g] = nv.begin();
      nloci_list[g] = nv;
    }
  }

  auto compute_cell = [&](size_t g_off, size_t w,
                          double* out_stat, double* out_nl) {
    if (p_lo[w] == p_hi[w] || (complete_only && !p_comp[w])) {
      out_stat[w] = NA_REAL;
      if (out_nl) out_nl[w] = NA_REAL;
      return;
    }
    const size_t cell = g_off + w;
    const double nl = p_nl[cell];
    if (out_nl) out_nl[w] = nl;
    if (!(nl > 0.0) || nl < min_loci) {
      out_stat[w] = NA_REAL;
      return;
    }
    const double s = p_seg[cell];
    if (s == 0.0) {
      out_stat[w] = NA_REAL;
      return;
    }
    const double nd = std::nearbyint(p_n[cell] / nl);
    if (!(nd >= 4.0)) {
      out_stat[w] = NA_REAL;
      return;
    }
    const size_t ni = static_cast<size_t>(nd);
    const double vd = p_e1[ni] * s + p_e2[ni] * s * (s - 1.0);
    if (!(vd > 0.0)) {
      out_stat[w] = NA_REAL;
      return;
    }
    out_stat[w] = (p_k[cell] - p_tw[cell]) / std::sqrt(vd);
  };

  if (ngroups > 1) {
#pragma omp parallel for num_threads(n_threads) schedule(static)
    for (int g = 0; g < ngroups; g++) {
      const size_t g_off = static_cast<size_t>(g) * n_win;
      double* out_stat = stat_ptrs[g];
      double* out_nl = return_group_n_loci ? nloci_ptrs[g] : nullptr;
      for (size_t w = 0; w < n_win; w++) {
        compute_cell(g_off, w, out_stat, out_nl);
      }
    }
  } else if (ngroups == 1) {
    double* out_stat = stat_ptrs[0];
    double* out_nl = return_group_n_loci ? nloci_ptrs[0] : nullptr;
#pragma omp parallel for num_threads(n_threads) schedule(static) \
    if (n_win > 100000 && n_threads > 1)
    for (size_t w = 0; w < n_win; w++) {
      compute_cell(0, w, out_stat, out_nl);
    }
  }

  if (return_group_n_loci) {
    return List::create(_["stat"] = stat_list, _["n_loci"] = nloci_list);
  }
  return List::create(_["stat"] = stat_list);
}

/******************************************************************************/

/**
 * @brief Weighted block jackknife of Tajima's D from per-block term sums.
 *
 * @details Computes genome-wide Tajima's D, the bias-corrected weighted
 *   delete-m jackknife estimate (Busing et al. 1999), standard error, z-score
 *   and number of non-empty blocks for every group directly from the five
 *   block-sum matrices, without allocating leave-one-out matrices or
 *   per-block temporary vectors. Sums are accumulated in long double to match
 *   R's colSums() and sum().
 *
 * @param k_hat,seg,theta_w,n_sum,n_loci numeric matrices (n_blocks x ngroups)
 * @param ncores number of OpenMP threads
 * @return a list with vectors `estimate`, `jack_estimate`, `se`, `z`,
 *   `n_blocks` (one entry per group)
 */
// [[Rcpp::export]]
List jackknife_tajimas_d_cpp(const NumericMatrix& k_hat,
                             const NumericMatrix& seg,
                             const NumericMatrix& theta_w,
                             const NumericMatrix& n_sum,
                             const NumericMatrix& n_loci,
                             int ncores) {
  const int n_threads = omp_n_threads(ncores);
  const size_t n_blocks = k_hat.nrow();
  const int ngroups = k_hat.ncol();

  const double* p_k = k_hat.begin();
  const double* p_seg = seg.begin();
  const double* p_tw = theta_w.begin();
  const double* p_n = n_sum.begin();
  const double* p_nl = n_loci.begin();

  NumericVector estimate(ngroups, NA_REAL), jack_estimate(ngroups, NA_REAL),
    se(ngroups, NA_REAL), z(ngroups, NA_REAL);
  IntegerVector n_blocks_used(ngroups, 0);

  double* p_est = estimate.begin();
  double* p_je = jack_estimate.begin();
  double* p_se = se.begin();
  double* p_z = z.begin();
  int* p_nb = n_blocks_used.begin();

#pragma omp parallel for num_threads(n_threads) schedule(static) \
  if (ngroups > 1 && n_threads > 1)
  for (int grp = 0; grp < ngroups; grp++) {
    const size_t off = static_cast<size_t>(grp) * n_blocks;
    const double* kc = p_k + off;
    const double* sc = p_seg + off;
    const double* tc = p_tw + off;
    const double* nc = p_n + off;
    const double* nlc = p_nl + off;

    // Total sums across all blocks (long double, matching R's colSums())
    long double lk = 0.0, ls = 0.0, lt = 0.0, ln = 0.0, lnl = 0.0;
    for (size_t b = 0; b < n_blocks; b++) {
      lk += kc[b];
      ls += sc[b];
      lt += tc[b];
      ln += nc[b];
      lnl += nlc[b];
    }
    const double tot_k = static_cast<double>(lk);
    const double tot_s = static_cast<double>(ls);
    const double tot_t = static_cast<double>(lt);
    const double tot_n = static_cast<double>(ln);
    const double tot_nl = static_cast<double>(lnl);

    // Sample size for the variance of Tajima (1989), from all loci
    const double n_var = std::nearbyint(tot_n / tot_nl);
    double e1 = NA_REAL, e2 = NA_REAL;
    bool valid_n = std::isfinite(n_var) && (n_var >= 4.0);
    if (valid_n) {
      const size_t n_int = static_cast<size_t>(n_var);
      long double s1 = 0.0, s2 = 0.0;
      for (size_t k = 2; k <= n_int; k++) {
        double km1 = static_cast<double>(k - 1);
        s1 += 1.0 / km1;
        s2 += 1.0 / (km1 * km1);
      }
      double a1 = static_cast<double>(s1);
      double a2 = static_cast<double>(s2);
      e1 = ((n_var + 1.0) / (3.0 * (n_var - 1.0)) - 1.0 / a1) / a1;
      double e2_num = 2.0 * (n_var * n_var + n_var + 3.0) /
                      (9.0 * n_var * (n_var - 1.0)) -
                      (n_var + 2.0) / (n_var * a1) + a2 / (a1 * a1);
      double e2_den = a1 * a1 + a2;
      e2 = e2_num / e2_den;
    }

    auto taj_from_sums = [&](double k_val, double s_val, double t_val) -> double {
      if (s_val == 0.0) return NA_REAL;
      if (!valid_n) return NA_REAL;
      double vd = e1 * s_val + e2 * s_val * (s_val - 1.0);
      if (!(vd > 0.0)) return NA_REAL;
      return (k_val - t_val) / std::sqrt(vd);
    };

    const double theta_full = taj_from_sums(tot_k, tot_s, tot_t);
    p_est[grp] = theta_full;

    // Pass 1: count non-empty blocks, sum their weights, compute & cache LOO
    int g = 0;
    long double m_sum = 0.0;
    bool all_finite = true;
    std::vector<double> theta_loo(n_blocks);
    for (size_t b = 0; b < n_blocks; b++) {
      const double mb = nlc[b];
      if (mb > 0.0) {
        g++;
        m_sum += mb;
        const double tb = taj_from_sums(tot_k - kc[b], tot_s - sc[b],
                                        tot_t - tc[b]);
        theta_loo[b] = tb;
        if (!std::isfinite(tb)) all_finite = false;
      }
    }
    p_nb[grp] = g;
    if (g < 2 || !std::isfinite(theta_full) || !all_finite) {
      continue;
    }

    // Pass 2: weighted jackknife estimate (Busing et al. 1999, eq. 8)
    const double n_m = static_cast<double>(m_sum);
    long double w_sum = 0.0;
    for (size_t b = 0; b < n_blocks; b++) {
      const double mb = nlc[b];
      if (mb > 0.0) {
        w_sum += (1.0 - mb / n_m) * theta_loo[b];
      }
    }
    const double je = static_cast<double>(g) * theta_full -
                      static_cast<double>(w_sum);

    // Pass 3: pseudovalues and standard error (Busing et al. 1999, eqs. 9-10)
    long double var_sum = 0.0;
    for (size_t b = 0; b < n_blocks; b++) {
      const double mb = nlc[b];
      if (mb > 0.0) {
        const double h = n_m / mb;
        const double tau = h * theta_full - (h - 1.0) * theta_loo[b];
        const double diff = tau - je;
        var_sum += (diff * diff) / (h - 1.0);
      }
    }
    const double se_g = std::sqrt(static_cast<double>(var_sum) /
                                  static_cast<double>(g));
    p_je[grp] = je;
    p_se[grp] = se_g;
    p_z[grp] = je / se_g;
  }

  return List::create(
    _["estimate"] = estimate,
    _["jack_estimate"] = jack_estimate,
    _["se"] = se,
    _["z"] = z,
    _["n_blocks"] = n_blocks_used
  );
}

/******************************************************************************/
