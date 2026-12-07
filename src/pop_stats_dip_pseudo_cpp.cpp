/******************************************************************************/

#include "fbm_byte_acc.h"
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

/******************************************************************************/
// Population statistics for diploid (and pseudohaploid) data, following
// Nei 1987 (as in hierfstat::basic.stats()), computed in a single pass over
// the FBM.
//
// This is used by pop_global_stats(), pop_het_exp(), pop_het_obs() and
// pop_fis(). Loci are processed in blocks: for each block, we summarise the
// genotypes of each group, and compute (in parallel over loci) the requested
// statistics for each group (Ho, Hs, Fis) and/or the global statistics (Ho,
// Hs, Ht, Dst, Htp, Dstp, Fst, Fstp, Fis, Dest). Statistics by locus are
// allocated without zero-filling (no_init) and only stored if requested; when
// genome-wide means are requested, they are accumulated locus by locus in the
// order of the loci (in parallel across statistics, see RunningSum).
//
// The arithmetic follows, operation by operation, the R code that used to
// compute these statistics from loci x groups matrices, so results are
// identical: in particular, means across groups (rowMeans) and across loci
// (colMeans) are accumulated in long double, as R does.

// number of global statistics
const int n_global = 10;

// Which subset of statistics to compute (passed via stat_mode):
//   STAT_ALL:    all group stats (Ho, Hs, Fis) and all 10 global stats
//   STAT_HO:     Ho per group (+ global Ho if include_global)
//   STAT_HS:     Hs per group (+ global Hs if include_global)
//   STAT_FIS:    Fis per group (+ global Fis when by_locus, or global Ho and
//                Hs when compute_means, if include_global)
//   STAT_GLOBAL: global stats (all 10 when by_locus_global, first 6 when
//                compute_means only)
enum PopStatMode {
  STAT_ALL = 0,
  STAT_HO = 1,
  STAT_HS = 2,
  STAT_FIS = 3,
  STAT_GLOBAL = 4
};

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
// infinite operand. Instead, whether a statistic had positive or negative
// infinite values is recorded, and the infinities are added once, at the end:
// as a sum stays infinite once an infinity is added (and becomes NaN, the
// "real indefinite" of x87, when infinities of both signs are added), the
// means are identical, bit for bit, to those of the sums in order.
//
// The check and masking of non-finite values use the IEEE-754 bit pattern of
// the double so the loop is branchless (missing genotypes come in no
// predictable order on RAD data).
struct RunningSum {
  long double sum = 0.0;
  R_xlen_t cnt = 0;
  int pos_inf = 0;
  int neg_inf = 0;

  // add the value v of the next locus
  template <bool SKIP_INF>
  inline void add(double v) {
    static_assert(sizeof(double) == sizeof(uint64_t),
                  "IEEE-754 64-bit double expected");
    uint64_t u;
    std::memcpy(&u, &v, sizeof(u));
    const uint64_t exp_mask = 0x7ff0000000000000ULL;
    const uint64_t abs_u = u & 0x7fffffffffffffffULL;
    const bool finite = (abs_u < exp_mask);
    // values counted in the mean: all but NaN (and infinite values, if they
    // are skipped)
    cnt += (SKIP_INF ? finite : (abs_u <= exp_mask));
    // infinite values are recorded, not added
    if (!SKIP_INF) {
      pos_inf |= (u == 0x7ff0000000000000ULL);
      neg_inf |= (u == 0xfff0000000000000ULL);
    }
    // non-finite values add +0.0 (the sum starts at +0 and can never be -0,
    // so adding +0 leaves it unchanged); integer bit masking is branchless
    const uint64_t mask = uint64_t(0) - static_cast<uint64_t>(finite);
    const uint64_t masked_u = u & mask;
    double addend;
    std::memcpy(&addend, &masked_u, sizeof(addend));
    sum += addend;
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

// Descriptor for copying one contiguous column slice from the per-block
// buffer to the by-locus output matrix or data.frame column.
struct CopyCol {
  double* dst;
  const double* src;
};

// Core block loop templated on PopStatMode so unused divisions, group means
// and RunningSum updates are eliminated at compile time.
template <int MODE>
static void run_pop_stats_mode(
    const GroupedSummariesDipPseudo& summ,
    size_t m,
    size_t ngroups,
    size_t bs,
    int ncores,
    bool by_locus_ho,
    bool by_locus_hs,
    bool by_locus_fis,
    bool by_locus_global,
    bool include_global,
    bool compute_means,
    double* p_ho_locus,
    double* p_hs_locus,
    double* p_fis_locus,
    double* const* p_global_cols,
    std::vector<RunningSum>& group_sums,
    std::vector<RunningSum>& global_sums,
    std::vector<RunningSum>& global_sums_finite) {

  // Determine how many columns the block buffer needs in this mode and where
  // each requested statistic sits inside b_stats.
  const bool need_ho_buf = (MODE == STAT_ALL) || (MODE == STAT_HO);
  const bool need_hs_buf = (MODE == STAT_ALL) || (MODE == STAT_HS);
  const bool need_fis_buf = (MODE == STAT_ALL) || (MODE == STAT_FIS);
  const bool need_glob_ho = (MODE == STAT_ALL) || (MODE == STAT_GLOBAL) ||
    (include_global && (MODE == STAT_HO ||
                        (MODE == STAT_FIS && compute_means)));
  const bool need_glob_hs = (MODE == STAT_ALL) || (MODE == STAT_GLOBAL) ||
    (include_global && (MODE == STAT_HS ||
                        (MODE == STAT_FIS && compute_means)));
  const bool need_glob_fis = (MODE == STAT_ALL) ||
    (MODE == STAT_GLOBAL && by_locus_global) ||
    (include_global && MODE == STAT_FIS && by_locus_fis);
  const bool need_glob_all = (MODE == STAT_ALL) ||
    (MODE == STAT_GLOBAL && by_locus_global);
  const bool need_glob_first6 = (MODE == STAT_GLOBAL && !by_locus_global);

  // Number of output columns written by locus in this call.
  const size_t n_out_cols =
    (by_locus_ho ? (ngroups + (include_global ? 1 : 0)) : 0) +
    (by_locus_hs ? (ngroups + (include_global ? 1 : 0)) : 0) +
    (by_locus_fis ? (ngroups + (include_global ? 1 : 0)) : 0) +
    (by_locus_global ? (size_t) n_global : 0);

  // When only by-locus outputs are needed (no running means) and the number
  // of output columns is small (<= 16, e.g. pop_global_stats with 10 cols or
  // few groups), writing directly into the column-major output inside
  // block_sums() avoids both the intermediate b_stats copy and a second
  // OpenMP parallel region per block; with > 16 columns (e.g. 51 groups in
  // HGDP), buffering through L2/L3-hot b_stats and memcpy-ing per column
  // avoids TLB thrashing across dozens of distant streams.
  const bool direct_write = (!compute_means && n_out_cols <= 16);

  // Allocate b_stats only when needed (for running means or buffered copy).
  size_t n_buf_cols = 0;
  size_t off_ho = 0, off_hs = 0, off_fis = 0, off_glob = 0;
  size_t off_g_ho = 0, off_g_hs = 0, off_g_fis = 0;
  if (!direct_write) {
    if (need_ho_buf) { off_ho = n_buf_cols; n_buf_cols += ngroups; }
    if (need_hs_buf) { off_hs = n_buf_cols; n_buf_cols += ngroups; }
    if (need_fis_buf) { off_fis = n_buf_cols; n_buf_cols += ngroups; }
    if (need_glob_all) {
      off_glob = n_buf_cols;
      off_g_ho = off_glob + 0;
      off_g_hs = off_glob + 1;
      off_g_fis = off_glob + 8;
      n_buf_cols += n_global;
    } else if (need_glob_first6) {
      off_glob = n_buf_cols;
      off_g_ho = off_glob + 0;
      off_g_hs = off_glob + 1;
      n_buf_cols += 6;
    } else {
      if (need_glob_ho) { off_g_ho = n_buf_cols; n_buf_cols += 1; }
      if (need_glob_hs) { off_g_hs = n_buf_cols; n_buf_cols += 1; }
      if (need_glob_fis) { off_g_fis = n_buf_cols; n_buf_cols += 1; }
    }
  }

  std::vector<double> b_stats(n_buf_cols * bs);
  double* p_base = b_stats.data();
  double* p_ho = p_base + off_ho * bs;
  double* p_hs = p_base + off_hs * bs;
  double* p_fis = p_base + off_fis * bs;
  double* p_glob = p_base + off_glob * bs;
  double* p_g_ho = p_base + off_g_ho * bs;
  double* p_g_hs = p_base + off_g_hs * bs;
  double* p_g_fis = p_base + off_g_fis * bs;

  // Build the list of (dst_col, src_buf_col) pairs to copy after each block
  // when using buffered writes. Every allocated no_init output column is
  // registered here (or written directly when direct_write is true).
  std::vector<CopyCol> copy_cols;
  if (!direct_write && n_out_cols > 0) {
    copy_cols.reserve(n_out_cols);
    if (by_locus_ho) {
      for (size_t g = 0; g < ngroups; g++) {
        copy_cols.push_back({p_ho_locus + g * m, p_ho + g * bs});
      }
      if (include_global) {
        copy_cols.push_back({p_ho_locus + ngroups * m, p_g_ho});
      }
    }
    if (by_locus_hs) {
      for (size_t g = 0; g < ngroups; g++) {
        copy_cols.push_back({p_hs_locus + g * m, p_hs + g * bs});
      }
      if (include_global) {
        copy_cols.push_back({p_hs_locus + ngroups * m, p_g_hs});
      }
    }
    if (by_locus_fis) {
      for (size_t g = 0; g < ngroups; g++) {
        copy_cols.push_back({p_fis_locus + g * m, p_fis + g * bs});
      }
      if (include_global) {
        copy_cols.push_back({p_fis_locus + ngroups * m, p_g_fis});
      }
    }
    if (by_locus_global) {
      for (int k = 0; k < n_global; k++) {
        copy_cols.push_back({p_global_cols[k], p_glob + k * bs});
      }
    }
  }

  // Number of independent RunningSum tasks in this mode (when compute_means).
  int n_sum_tasks = 0;
  if (compute_means) {
    if (MODE == STAT_ALL) {
      n_sum_tasks = (int)(ngroups + n_global);
    } else if (MODE == STAT_HO || MODE == STAT_HS) {
      n_sum_tasks = (int) ngroups + (include_global ? 1 : 0);
    } else if (MODE == STAT_FIS) {
      n_sum_tasks = (int) ngroups + (include_global ? 2 : 0);
    } else if (MODE == STAT_GLOBAL) {
      n_sum_tasks = by_locus_global ? n_global : 6;
    }
  }

  for (size_t j0 = 0; j0 < m; j0 += bs) {
    size_t nb = std::min(bs, m - j0);

    // Summarise the loci of the block by group (in parallel), and compute
    // only the statistics required by MODE.
    summ.block_sums(j0, nb, ncores, [&]() {
      return [&,
              freq_alt = std::vector<double>(MODE == STAT_HO ? 0 : ngroups),
              freq_ref = std::vector<double>(MODE == STAT_HO ? 0 : ngroups),
              n_ind = std::vector<double>(MODE == STAT_HO ? 0 : ngroups),
              sp2 = std::vector<double>(MODE == STAT_HO ? 0 : ngroups),
              ho = std::vector<double>(ngroups),
              hs = std::vector<double>(
                (MODE == STAT_ALL || MODE == STAT_HS || MODE == STAT_FIS)
                  ? ngroups : 0),
              fis = std::vector<double>(
                (MODE == STAT_ALL || MODE == STAT_FIS) ? ngroups : 0)](
                size_t jj, const double* alt_sum, const double* n_alleles,
                const double* het2) mutable {
        size_t j = j0 + jj;

        // Per-group statistics (exact same operation order as original).
        for (size_t g = 0; g < ngroups; g++) {
          if (MODE != STAT_HO) {
            freq_alt[g] = alt_sum[g] / n_alleles[g];
            freq_ref[g] = 1 - freq_alt[g];
          }
          ho[g] = het2[g] / n_alleles[g];
          if (MODE != STAT_HO) {
            n_ind[g] = n_alleles[g] / 2;
            sp2[g] = freq_alt[g] * freq_alt[g] + freq_ref[g] * freq_ref[g];
          }
          if (MODE == STAT_ALL || MODE == STAT_HS || MODE == STAT_FIS) {
            hs[g] = (n_ind[g] / (n_ind[g] - 1)) *
              ((1 - sp2[g]) - ((ho[g] / 2) / n_ind[g]));
          }
          if (MODE == STAT_ALL || MODE == STAT_FIS) {
            fis[g] = 1 - ho[g] / hs[g];
          }
        }

        // Global statistics (only the subset needed by MODE).
        double mHo = 0.0, mHs = 0.0, mFis = 0.0;
        double glob[n_global];
        const bool need_any_global =
          (MODE == STAT_ALL) || (MODE == STAT_GLOBAL) || include_global;

        if (need_any_global) {
          mHo = mean_na_rm(ho.data(), ngroups);
          if (MODE != STAT_HO) {
            double np = 0.0, denom = 0.0;
            for (size_t g = 0; g < ngroups; g++) {
              if (!std::isnan(n_ind[g]) && n_ind[g] > 0.0) {
                np += 1.0;
                denom += 1.0 / n_ind[g];
              }
            }
            if (denom > 0.0) {
              double mn = np / denom;
              double msp2 = mean_na_rm(sp2.data(), ngroups);
              mHs = (mn / (mn - 1)) * ((1 - msp2) - ((mHo / 2) / mn));
              if (MODE == STAT_FIS && by_locus_fis) {
                mFis = 1 - mHo / mHs;
              }
              if (MODE == STAT_ALL || MODE == STAT_GLOBAL) {
                double mfreq_alt = mean_na_rm(freq_alt.data(), ngroups);
                double mfreq_ref = mean_na_rm(freq_ref.data(), ngroups);
                double mp2 = mfreq_alt * mfreq_alt + mfreq_ref * mfreq_ref;
                double Ht = ((1 - mp2) + ((mHs / mn) / np)) -
                  (((mHo / 2) / mn) / np);
                double Dst = Ht - mHs;
                double Dstp = (np / (np - 1)) * Dst;
                double Htp = mHs + Dstp;
                glob[0] = mHo;
                glob[1] = mHs;
                glob[2] = Ht;
                glob[3] = Dst;
                glob[4] = Htp;
                glob[5] = Dstp;
                if (MODE == STAT_ALL || by_locus_global) {
                  mFis = 1 - mHo / mHs;
                  glob[6] = Dst / Ht; // Fst
                  glob[7] = Dstp / Htp; // Fstp
                  glob[8] = mFis;
                  glob[9] = Dstp / (1 - mHs); // Dest
                }
              }
            } else {
              // All genotypes missing at this locus: mHo is NaN (0.0 / 0
              // from mean_na_rm), while Hs and Htp inherit R's quieted
              // NA_REAL payload (0x7ff80000000007a2) from mn = NA_REAL as
              // in the original formula, independent of register allocation.
              const double q_na = NA_REAL + 0.0;
              mHs = q_na;
              mFis = mHo;
              glob[0] = mHo;
              glob[1] = q_na;
              glob[2] = mHo;
              glob[3] = mHo;
              glob[4] = q_na;
              glob[5] = mHo;
              glob[6] = mHo;
              glob[7] = mHo;
              glob[8] = mHo;
              glob[9] = mHo;
            }
          }
        }

        if (direct_write) {
          // Direct column-major write into the output matrices/vectors.
          if (by_locus_ho) {
            for (size_t g = 0; g < ngroups; g++) p_ho_locus[j + g * m] = ho[g];
            if (include_global) p_ho_locus[j + ngroups * m] = mHo;
          }
          if (by_locus_hs) {
            for (size_t g = 0; g < ngroups; g++) p_hs_locus[j + g * m] = hs[g];
            if (include_global) p_hs_locus[j + ngroups * m] = mHs;
          }
          if (by_locus_fis) {
            for (size_t g = 0; g < ngroups; g++) {
              p_fis_locus[j + g * m] = fis[g];
            }
            if (include_global) p_fis_locus[j + ngroups * m] = mFis;
          }
          if (by_locus_global) {
            for (int k = 0; k < n_global; k++) p_global_cols[k][j] = glob[k];
          }
        } else {
          // Store into the contiguous per-block buffer for running means
          // and/or column-major memcpy after the block.
          if (need_ho_buf) {
            for (size_t g = 0; g < ngroups; g++) p_ho[g * bs + jj] = ho[g];
          }
          if (need_hs_buf) {
            for (size_t g = 0; g < ngroups; g++) p_hs[g * bs + jj] = hs[g];
          }
          if (need_fis_buf) {
            for (size_t g = 0; g < ngroups; g++) p_fis[g * bs + jj] = fis[g];
          }
          if (need_glob_all) {
            for (int k = 0; k < n_global; k++) p_glob[k * bs + jj] = glob[k];
          } else if (need_glob_first6) {
            for (int k = 0; k < 6; k++) p_glob[k * bs + jj] = glob[k];
          } else {
            if (need_glob_ho) p_g_ho[jj] = mHo;
            if (need_glob_hs) p_g_hs[jj] = mHs;
            if (need_glob_fis) p_g_fis[jj] = mFis;
          }
        }
      };
    });

    // Post-block pass: copy buffered columns to output (when buffered) and
    // update the running means (when requested), inside a single OpenMP
    // parallel region.
    if (!copy_cols.empty() || compute_means) {
      const size_t chunk = 4096;
      const size_t n_chunks = (nb + chunk - 1) / chunk;
      const size_t n_copy = copy_cols.size() * n_chunks;
#pragma omp parallel num_threads(ncores)
{
      if (n_copy > 0) {
#pragma omp for schedule(static)
        for (size_t idx = 0; idx < n_copy; idx++) {
          size_t c = idx / n_chunks;
          size_t ch = idx % n_chunks;
          size_t off = ch * chunk;
          size_t len = std::min(chunk, nb - off);
          std::memcpy(copy_cols[c].dst + j0 + off,
                      copy_cols[c].src + off,
                      len * sizeof(double));
        }
      }

      if (compute_means) {
#pragma omp for schedule(dynamic, 1)
        for (int t = 0; t < n_sum_tasks; t++) {
          if (MODE == STAT_ALL) {
            if ((size_t) t < ngroups) {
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
          } else if (MODE == STAT_HO) {
            if ((size_t) t < ngroups) {
              size_t g = (size_t) t;
              RunningSum s_ho = group_sums[g];
              const double* x_ho = p_ho + g * bs;
              for (size_t jj = 0; jj < nb; jj++) s_ho.add<false>(x_ho[jj]);
              group_sums[g] = s_ho;
            } else {
              RunningSum s_g = global_sums[0];
              for (size_t jj = 0; jj < nb; jj++) s_g.add<false>(p_g_ho[jj]);
              global_sums[0] = s_g;
            }
          } else if (MODE == STAT_HS) {
            if ((size_t) t < ngroups) {
              size_t g = (size_t) t;
              RunningSum s_hs = group_sums[ngroups + g];
              const double* x_hs = p_hs + g * bs;
              for (size_t jj = 0; jj < nb; jj++) s_hs.add<false>(x_hs[jj]);
              group_sums[ngroups + g] = s_hs;
            } else {
              RunningSum s_g = global_sums[1];
              for (size_t jj = 0; jj < nb; jj++) s_g.add<false>(p_g_hs[jj]);
              global_sums[1] = s_g;
            }
          } else if (MODE == STAT_FIS) {
            if ((size_t) t < ngroups) {
              size_t g = (size_t) t;
              RunningSum s_fis = group_sums[2 * ngroups + g];
              const double* x_fis = p_fis + g * bs;
              for (size_t jj = 0; jj < nb; jj++) s_fis.add<false>(x_fis[jj]);
              group_sums[2 * ngroups + g] = s_fis;
            } else if ((size_t) t == ngroups) {
              RunningSum s_g = global_sums_finite[0];
              for (size_t jj = 0; jj < nb; jj++) s_g.add<true>(p_g_ho[jj]);
              global_sums_finite[0] = s_g;
            } else {
              RunningSum s_g = global_sums_finite[1];
              for (size_t jj = 0; jj < nb; jj++) s_g.add<true>(p_g_hs[jj]);
              global_sums_finite[1] = s_g;
            }
          } else if (MODE == STAT_GLOBAL) {
            size_t k = (size_t) t;
            RunningSum s_finite = global_sums_finite[k];
            const double* x = p_glob + k * bs;
            for (size_t jj = 0; jj < nb; jj++) s_finite.add<true>(x[jj]);
            global_sums_finite[k] = s_finite;
          }
        }
      }
}
    }
  }
}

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
 *   means are accumulated locus by locus, in order (after each block, in
 *   parallel across statistics, see RunningSum), so they do not depend on
 *   the number of cores or on the block size.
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
 * @param include_global if true, append the corresponding global statistic
 *   as an extra column of any requested ho/hs/fis by-locus matrix (avoiding
 *   a 10-column global matrix allocation and cbind() in R), and compute the
 *   needed global statistic(s) when stat_mode restricts the computation
 * @param global_as_df if true and by_locus_global is true, return global as
 *   a list of 10 numeric vectors (ready to be wrapped as a data.frame in R
 *   without copying) instead of a matrix
 * @param compute_means if false, skip the RunningSum updates (for callers
 *   that only use the by-locus outputs)
 * @param stat_mode integer selecting which statistics to compute: 0 = all
 *   (default, backwards compatible), 1 = Ho, 2 = Hs, 3 = Fis, 4 = global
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
                              int ncores,
                              bool include_global = false,
                              bool global_as_df = false,
                              bool compute_means = true,
                              int stat_mode = 0) {

  // lookup tables and per-individual constants
  GroupedSummariesDipPseudo summ(BM, rowInd, colInd, groupIds, ngroups,
                                 ploidy);
  size_t m = summ.ncol(); // number of loci
  if (block_size < 1) stop("block_size should be a positive integer");

  // Fall back to STAT_ALL if stat_mode does not match the requested outputs
  // (guarantees every allocated no_init output column is always filled).
  if ((stat_mode == STAT_HO &&
       (by_locus_hs || by_locus_fis || by_locus_global)) ||
      (stat_mode == STAT_HS &&
       (by_locus_ho || by_locus_fis || by_locus_global)) ||
      (stat_mode == STAT_FIS &&
       (by_locus_ho || by_locus_hs || by_locus_global)) ||
      (stat_mode == STAT_GLOBAL &&
       (by_locus_ho || by_locus_hs || by_locus_fis)) ||
      stat_mode < STAT_ALL || stat_mode > STAT_GLOBAL) {
    stat_mode = STAT_ALL;
  }

  // Statistics by locus, allocated without zero-filling (every element of
  // every allocated matrix/vector is unconditionally overwritten below).
  const size_t ho_cols = by_locus_ho ? (ngroups + (include_global ? 1 : 0)) : 0;
  const size_t hs_cols = by_locus_hs ? (ngroups + (include_global ? 1 : 0)) : 0;
  const size_t fis_cols =
    by_locus_fis ? (ngroups + (include_global ? 1 : 0)) : 0;
  NumericMatrix ho_locus = by_locus_ho
    ? NumericMatrix(no_init(m, ho_cols)) : NumericMatrix(0, 0);
  NumericMatrix hs_locus = by_locus_hs
    ? NumericMatrix(no_init(m, hs_cols)) : NumericMatrix(0, 0);
  NumericMatrix fis_locus = by_locus_fis
    ? NumericMatrix(no_init(m, fis_cols)) : NumericMatrix(0, 0);

  double* p_ho_locus = by_locus_ho ? REAL(ho_locus) : nullptr;
  double* p_hs_locus = by_locus_hs ? REAL(hs_locus) : nullptr;
  double* p_fis_locus = by_locus_fis ? REAL(fis_locus) : nullptr;

  // Global by-locus output: either a list of 10 no_init NumericVectors (for
  // zero-copy data.frame construction in pop_global_stats()), a no_init
  // m x 10 matrix (legacy callers), or an empty matrix if not requested.
  RObject global_out;
  double* p_global_cols[n_global];
  for (int k = 0; k < n_global; k++) p_global_cols[k] = nullptr;
  if (by_locus_global && global_as_df) {
    List global_list(n_global);
    for (int k = 0; k < n_global; k++) {
      NumericVector col(no_init(m));
      p_global_cols[k] = REAL(col);
      global_list[k] = col;
    }
    global_out = global_list;
  } else if (by_locus_global) {
    NumericMatrix global_mat(no_init(m, n_global));
    double* p_gm = REAL(global_mat);
    for (int k = 0; k < n_global; k++) p_global_cols[k] = p_gm + k * m;
    global_out = global_mat;
  } else {
    global_out = NumericMatrix(0, 0);
  }

  // running sums for the genome-wide means of the group and global statistics
  std::vector<RunningSum> group_sums(3 * ngroups);
  std::vector<RunningSum> global_sums(n_global), global_sums_finite(n_global);

  size_t bs = std::min((size_t) block_size, std::max(m, (size_t) 1));

  switch (stat_mode) {
    case STAT_HO:
      run_pop_stats_mode<STAT_HO>(
        summ, m, ngroups, bs, ncores, by_locus_ho, by_locus_hs, by_locus_fis,
        by_locus_global, include_global, compute_means, p_ho_locus, p_hs_locus,
        p_fis_locus, p_global_cols, group_sums, global_sums,
        global_sums_finite);
      break;
    case STAT_HS:
      run_pop_stats_mode<STAT_HS>(
        summ, m, ngroups, bs, ncores, by_locus_ho, by_locus_hs, by_locus_fis,
        by_locus_global, include_global, compute_means, p_ho_locus, p_hs_locus,
        p_fis_locus, p_global_cols, group_sums, global_sums,
        global_sums_finite);
      break;
    case STAT_FIS:
      run_pop_stats_mode<STAT_FIS>(
        summ, m, ngroups, bs, ncores, by_locus_ho, by_locus_hs, by_locus_fis,
        by_locus_global, include_global, compute_means, p_ho_locus, p_hs_locus,
        p_fis_locus, p_global_cols, group_sums, global_sums,
        global_sums_finite);
      break;
    case STAT_GLOBAL:
      run_pop_stats_mode<STAT_GLOBAL>(
        summ, m, ngroups, bs, ncores, by_locus_ho, by_locus_hs, by_locus_fis,
        by_locus_global, include_global, compute_means, p_ho_locus, p_hs_locus,
        p_fis_locus, p_global_cols, group_sums, global_sums,
        global_sums_finite);
      break;
    default:
      run_pop_stats_mode<STAT_ALL>(
        summ, m, ngroups, bs, ncores, by_locus_ho, by_locus_hs, by_locus_fis,
        by_locus_global, include_global, compute_means, p_ho_locus, p_hs_locus,
        p_fis_locus, p_global_cols, group_sums, global_sums,
        global_sums_finite);
      break;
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
                      _["global"] = global_out,
                      _["mean_ho"] = mean_ho,
                      _["mean_hs"] = mean_hs,
                      _["mean_fis"] = mean_fis,
                      _["mean_global"] = mean_global,
                      _["mean_global_finite"] = mean_global_finite);
}

/******************************************************************************/
