/******************************************************************************/

#include "fbm_byte_acc.h"
#include <cmath>
#include <limits>

/******************************************************************************/
// Population statistics for diploid (and pseudohaploid) data, following
// Nei 1987 (as in hierfstat::basic.stats()), computed in a single pass over
// the FBM.
//
// This is used by pop_global_stats(), pop_het_exp(), pop_het_obs() and
// pop_fis(). Loci are processed in blocks: for each block, we summarise the
// genotypes of each group, and compute (in parallel over loci) the
// statistics for each group (Ho, Hs, Fis) and the global statistics (Ho, Hs,
// Ht, Dst, Htp, Dstp, Fst, Fstp, Fis, Dest). Statistics by locus are only
// stored if requested; genome-wide means are accumulated locus by locus, in
// the order of the loci (in parallel across statistics, see RunningSum).
//
// The arithmetic follows, operation by operation, the R code that used to
// compute these statistics from loci x groups matrices, so results are
// identical: in particular, means across groups (rowMeans) and across loci
// (colMeans) are accumulated in long double, as R does.

// number of global statistics
const int n_global = 10;

// mean of the non-NaN values of x (length n), accumulated in long double as
// in R's rowMeans(x, na.rm = TRUE)
inline double mean_na_rm(const double* x, size_t n) {
  long double sum = 0.0;
  int cnt = 0;
  for (size_t i = 0; i < n; i++) {
    if (!std::isnan(x[i])) {
      sum += x[i];
      cnt++;
    }
  }
  sum /= cnt;
  return (double) sum;
}

// The running sum of a statistic across loci, for its mean (as R's
// colMeans(x, na.rm = TRUE)). With SKIP_INF, infinite values are also
// ignored (as done by pop_global_stats(), which sets them to NA before
// taking the means).
//
// The values of each statistic are added in the order of the loci, in long
// double (as R does), so the means do not depend on the block size or on the
// number of cores. The sums of different statistics are independent: after
// each block of loci, they are updated in parallel (see the kernel), each
// from the contiguous values of its statistic, with the sum in a register,
// and a few sums are updated in the same loop, so that their additions
// overlap (an x87 addition has a latency of several cycles).
//
// Infinite values are not added to the sums: x87 arithmetic (long double) on
// an infinite or NaN operand takes a microcode assist, more than 100 cycles
// instead of 1, and once a sum is infinite every later addition has an
// infinite operand. With missing genotypes (e.g. RAD loci), loci where a
// single population has data give infinite global statistics (e.g. Dstp,
// Htp), so most of the time of the kernel (11 s on 17M RAD loci) went into
// these assists, in a serial loop. Instead, whether a statistic had positive
// or negative infinite values is recorded, and the infinities are added
// once, at the end: as a sum stays infinite once an infinity is added (and
// becomes NaN, the "real indefinite" of x87, when infinities of both signs
// are added), the means are identical, bit for bit, to those of the sums in
// order.
struct RunningSum {
  long double sum = 0.0;
  R_xlen_t cnt = 0;
  int pos_inf = 0;
  int neg_inf = 0;

  // add the value v of the next locus
  template <bool SKIP_INF>
  inline void add(double v) {
    bool finite = std::isfinite(v);
    bool inf = std::isinf(v);
    // values counted in the mean: all but NaN (and infinite values, if they
    // are skipped)
    cnt += (SKIP_INF ? finite : !std::isnan(v));
    // infinite values are recorded, not added
    if (!SKIP_INF) {
      pos_inf |= (inf && v > 0);
      neg_inf |= (inf && v < 0);
    }
    // the other values add 0 (the sum starts at +0 and can never be -0, so
    // adding +0 leaves it unchanged); this is branchless, as missing values
    // come in no predictable order
    sum += finite ? v : 0.0;
  }

  // the mean of the values added so far
  double mean() const {
    long double res = sum;
    // the infinite values, added once (giving the same infinity, or the
    // same NaN, as adding them in order)
    if (pos_inf) res += std::numeric_limits<long double>::infinity();
    if (neg_inf) res += -std::numeric_limits<long double>::infinity();
    res /= cnt;
    return (double) res;
  }
};

/******************************************************************************/

/**
 * @brief Population statistics of Nei (1987), by group and globally, in a
 *   single pass over the genotypes.
 *
 * @details See the comment at the top of the file. The genotypes of each
 *   block of loci are summarised by group with
 *   GroupedSummariesDipPseudo::block_sums(), and the statistics of each
 *   locus are computed in parallel from the sums of its groups: for each
 *   group, the observed heterozygosity Ho, the gene diversity Hs (Nei 1987,
 *   eqn 7.39) and Fis; and the global statistics Ho, Hs, Ht, Dst, Htp, Dstp,
 *   Fst, Fstp, Fis and Dest (as hierfstat::basic.stats()). The genome-wide
 *   means are then accumulated locus by locus, in order (after each block,
 *   in parallel across statistics, see RunningSum), so they do not depend
 *   on the number of cores or on the block size.
 *
 *   References: Nei M (1987) Molecular Evolutionary Genetics. Columbia
 *   University Press. Goudet J (2005) hierfstat, a package for R to compute
 *   and test hierarchical F-statistics. Mol Ecol Notes 5:184-186.
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param groupIds the (0-based) group of each individual
 * @param ngroups the number of groups
 * @param ploidy the ploidy of each individual (diploid data only: the R
 *   callers use stopifnot_diploid() or stopifnot_no_pseudohaploid())
 * @param by_locus_ho,by_locus_hs,by_locus_fis,by_locus_global should the
 *   statistics by locus (loci x groups matrices, or loci x 10 for the
 *   global ones) be returned? (empty matrices otherwise)
 * @param block_size the number of loci in each block
 * @param ncores the number of OpenMP threads
 * @return a list with the statistics by locus (ho, hs, fis, global), the
 *   genome-wide means of each group (mean_ho, mean_hs, mean_fis), and the
 *   genome-wide means of the global statistics, keeping (mean_global) or
 *   dropping (mean_global_finite) infinite values
 */
// [[Rcpp::export]]
List pop_stats_dip_pseudo_cpp(Environment BM,
                              const IntegerVector& rowInd,
                              const IntegerVector& colInd,
                              const IntegerVector& groupIds,
                              size_t ngroups,
                              const NumericVector& ploidy,
                              bool by_locus_ho,
                              bool by_locus_hs,
                              bool by_locus_fis,
                              bool by_locus_global,
                              int block_size,
                              int ncores) {

  // lookup tables and per-individual constants
  GroupedSummariesDipPseudo summ(BM, rowInd, colInd, groupIds, ngroups,
                                 ploidy);
  size_t m = summ.ncol(); // number of loci
  if (block_size < 1) stop("block_size should be a positive integer");

  // statistics by locus (empty matrices if not requested)
  NumericMatrix ho_locus(by_locus_ho ? m : 0, by_locus_ho ? ngroups : 0);
  NumericMatrix hs_locus(by_locus_hs ? m : 0, by_locus_hs ? ngroups : 0);
  NumericMatrix fis_locus(by_locus_fis ? m : 0, by_locus_fis ? ngroups : 0);
  NumericMatrix global_locus(by_locus_global ? m : 0,
                             by_locus_global ? n_global : 0);
  double* p_ho_locus = REAL(ho_locus);
  double* p_hs_locus = REAL(hs_locus);
  double* p_fis_locus = REAL(fis_locus);
  double* p_global_locus = REAL(global_locus);

  // running sums for the genome-wide means of the group statistics (Ho, Hs
  // and Fis of each group, in this order)
  std::vector<RunningSum> group_sums(3 * ngroups);
  // running sums for the genome-wide means of the global statistics
  // (keeping infinite values, as when taking colMeans() of the statistics by
  // locus, and dropping them, as in pop_global_stats())
  std::vector<RunningSum> global_sums(n_global), global_sums_finite(n_global);

  // statistics for the current block of loci, one column of bs values for
  // each statistic: Ho, Hs and Fis of each group (columns g, ngroups + g and
  // 2 * ngroups + g), then the global statistics (column 3 * ngroups + k);
  // element [c * bs + jj] is column c, locus jj of the block, so that the
  // values of each statistic are contiguous for its running mean
  size_t bs = std::min((size_t) block_size, std::max(m, (size_t) 1));
  const size_t n_cols = 3 * ngroups + n_global;
  std::vector<double> b_stats(bs * n_cols);
  double* p_ho = b_stats.data();
  double* p_hs = p_ho + ngroups * bs;
  double* p_fis = p_hs + ngroups * bs;
  double* p_glob = p_fis + ngroups * bs;
  // the running sums are updated after each block by tasks: one for each
  // group (its Ho, Hs and Fis), and one for each global statistic (keeping
  // and dropping infinite values)
  const int n_tasks = (int)(ngroups + n_global);

  for (size_t j0 = 0; j0 < m; j0 += bs) {
    // number of loci in this block
    size_t nb = std::min(bs, m - j0);

    // summarise the loci of the block by group (in parallel), and compute
    // the statistics of each locus from the sums of its groups; each thread
    // has its own buffers for the statistics of the groups
    summ.block_sums(j0, nb, ncores, [&]() {
      return [&, freq_alt = std::vector<double>(ngroups),
              freq_ref = std::vector<double>(ngroups),
              n_ind = std::vector<double>(ngroups),
              sp2 = std::vector<double>(ngroups),
              ho = std::vector<double>(ngroups),
              hs = std::vector<double>(ngroups),
              fis = std::vector<double>(ngroups)](
                size_t jj, const double* alt_sum, const double* n_alleles,
                const double* het2) mutable {
        size_t j = j0 + jj;
        // statistics for each group
        for (size_t g = 0; g < ngroups; g++) {
          freq_alt[g] = alt_sum[g] / n_alleles[g];
          freq_ref[g] = 1 - freq_alt[g];
          ho[g] = het2[g] / n_alleles[g];
          // number of individuals
          n_ind[g] = n_alleles[g] / 2;
          // sum of squared frequencies
          sp2[g] = freq_alt[g] * freq_alt[g] + freq_ref[g] * freq_ref[g];
          // gene diversity (Nei 1987 eqn 7.39)
          hs[g] = (n_ind[g] / (n_ind[g] - 1)) *
            ((1 - sp2[g]) - ((ho[g] / 2) / n_ind[g]));
          fis[g] = 1 - ho[g] / hs[g];
        }
        // global statistics; means across groups are computed in long double
        // (as rowMeans() in R)
        double mHo = mean_na_rm(ho.data(), ngroups);
        // number of groups with data (np) and harmonic mean of sample sizes
        // (mn); groups with no valid genotypes at this locus are treated as
        // missing (as hierfstat::ind.count returns NA for them)
        double np = 0.0, denom = 0.0;
        for (size_t g = 0; g < ngroups; g++) {
          if (!std::isnan(n_ind[g]) && n_ind[g] > 0.0) {
            np += 1.0;
            denom += 1.0 / n_ind[g];
          }
        }
        double mn = (denom > 0.0) ? np / denom : NA_REAL;
        // mean sum of squared frequencies, and sum of squared mean frequencies
        double msp2 = mean_na_rm(sp2.data(), ngroups);
        double mfreq_alt = mean_na_rm(freq_alt.data(), ngroups);
        double mfreq_ref = mean_na_rm(freq_ref.data(), ngroups);
        double mp2 = mfreq_alt * mfreq_alt + mfreq_ref * mfreq_ref;
        double mHs = (mn / (mn - 1)) * ((1 - msp2) - ((mHo / 2) / mn));
        double Ht = ((1 - mp2) + ((mHs / mn) / np)) - (((mHo / 2) / mn) / np);
        double mFis = 1 - mHo / mHs;
        double Dst = Ht - mHs;
        double Dstp = (np / (np - 1)) * Dst;
        double Htp = mHs + Dstp;
        double glob[n_global];
        glob[0] = mHo;
        glob[1] = mHs;
        glob[2] = Ht;
        glob[3] = Dst;
        glob[4] = Htp;
        glob[5] = Dstp;
        glob[6] = Dst / Ht; // Fst
        glob[7] = Dstp / Htp; // Fstp
        glob[8] = mFis;
        glob[9] = Dstp / (1 - mHs); // Dest
        // keep the statistics of the locus for the running means
        for (size_t g = 0; g < ngroups; g++) {
          p_ho[g * bs + jj] = ho[g];
          p_hs[g * bs + jj] = hs[g];
          p_fis[g * bs + jj] = fis[g];
        }
        for (int k = 0; k < n_global; k++) {
          p_glob[k * bs + jj] = glob[k];
        }
        // store the statistics by locus, if requested
        for (size_t g = 0; g < ngroups; g++) {
          if (by_locus_ho) p_ho_locus[j + g * m] = ho[g];
          if (by_locus_hs) p_hs_locus[j + g * m] = hs[g];
          if (by_locus_fis) p_fis_locus[j + g * m] = fis[g];
        }
        if (by_locus_global) {
          for (int k = 0; k < n_global; k++) {
            p_global_locus[j + k * m] = glob[k];
          }
        }
      };
    });

    // update the running sums with the loci of the block: each sum adds its
    // values in the order of the loci, and the sums are independent, so they
    // are updated in parallel; each task updates the sums of a group (or of
    // a global statistic) in the same loop, so that their additions overlap
#pragma omp parallel for num_threads(ncores) schedule(dynamic, 1)
    for (int t = 0; t < n_tasks; t++) {
      if ((size_t) t < ngroups) {
        // Ho, Hs and Fis of group g
        size_t g = (size_t) t;
        RunningSum s_ho = group_sums[g];
        RunningSum s_hs = group_sums[ngroups + g];
        RunningSum s_fis = group_sums[2 * ngroups + g];
        const double* x_ho = p_ho + g * bs;
        const double* x_hs = p_hs + g * bs;
        const double* x_fis = p_fis + g * bs;
        for (size_t jj = 0; jj < nb; jj++) {
          s_ho.add<false>(x_ho[jj]);
          s_hs.add<false>(x_hs[jj]);
          s_fis.add<false>(x_fis[jj]);
        }
        group_sums[g] = s_ho;
        group_sums[ngroups + g] = s_hs;
        group_sums[2 * ngroups + g] = s_fis;
      } else {
        // the global statistic k, keeping and dropping infinite values
        size_t k = (size_t) t - ngroups;
        RunningSum s_all = global_sums[k];
        RunningSum s_finite = global_sums_finite[k];
        const double* x = p_glob + k * bs;
        for (size_t jj = 0; jj < nb; jj++) {
          s_all.add<false>(x[jj]);
          s_finite.add<true>(x[jj]);
        }
        global_sums[k] = s_all;
        global_sums_finite[k] = s_finite;
      }
    }
  }

  // the genome-wide means of the group statistics
  NumericVector mean_ho(ngroups), mean_hs(ngroups), mean_fis(ngroups);
  for (size_t g = 0; g < ngroups; g++) {
    mean_ho[g] = group_sums[g].mean();
    mean_hs[g] = group_sums[ngroups + g].mean();
    mean_fis[g] = group_sums[2 * ngroups + g].mean();
  }
  // and of the global statistics
  NumericVector mean_global(n_global), mean_global_finite(n_global);
  for (int k = 0; k < n_global; k++) {
    mean_global[k] = global_sums[k].mean();
    mean_global_finite[k] = global_sums_finite[k].mean();
  }

  return List::create(_["ho"] = ho_locus,
                      _["hs"] = hs_locus,
                      _["fis"] = fis_locus,
                      _["global"] = global_locus,
                      _["mean_ho"] = mean_ho,
                      _["mean_hs"] = mean_hs,
                      _["mean_fis"] = mean_fis,
                      _["mean_global"] = mean_global,
                      _["mean_global_finite"] = mean_global_finite);
}

/******************************************************************************/
