/******************************************************************************/
// Fast, OpenMP-parallel C++ kernels for sex-chromosome and mtDNA operations:
// - impute_sex_loci_simple_cpp(): in-place raw-byte simple imputation for
//   sex-chromosome, mtDNA, and pseudohaploid loci
// - sex_check_scan_x_cpp(): PLINK 1.9 X/Z inbreeding F & coherence scan
// - sex_check_scan_y_mt_cpp(): Y/W call & het counts and MT het counts
// - find_suspicious_x_loci_cpp(): locus-level heterogametic X/Z het scan
// - scan_incoherent_sex_cpp(): single-pass incoherent genotype scan
// - erase_incoherent_sex_cpp(): in-place erasure and haploid re-imputation
// - clear_stale_imputed_bytes_cpp(): in-place reset of imputed bytes (>= 4)
/******************************************************************************/

#include <bigstatsr/BMCodeAcc.h>
#include "fbm_geno_codes.h"
#include "fbm_byte_acc.h"

#include <algorithm>
#include <cstdint>
#include <string>
#include <vector>

using namespace Rcpp;

namespace {

inline size_t omp_active_threads() {
#ifdef _OPENMP
  return static_cast<size_t>(omp_get_num_threads());
#else
  return 1;
#endif
}

// Exact IEEE 754 round-half-to-even for x = 2 * p_alt in [0, 2], matching R's
// round(2 * p_alt) without calling into the R runtime inside OpenMP regions.
inline int round_half_to_even_012(double x) {
  if (x <= 0.5) return 0;
  if (x < 1.5) return 1;
  return 2;
}

// Check if all 1-based column indices at loci_idx are distinct so OpenMP
// column-parallel writes cannot race on the same FBM column.
inline bool selected_cols_unique(const IntegerVector& colInd,
                                 const std::vector<size_t>& loci_idx,
                                 size_t ncol_fbm) {
  const size_t k = loci_idx.size();
  if (k <= 1) return true;
  bool strictly_inc = true;
  int prev = colInd[loci_idx[0]];
  for (size_t idx = 1; idx < k; ++idx) {
    int cur = colInd[loci_idx[idx]];
    if (cur <= prev) {
      strictly_inc = false;
      break;
    }
    prev = cur;
  }
  if (strictly_inc) return true;
  std::vector<uint8_t> seen(ncol_fbm, 0);
  for (size_t idx = 0; idx < k; ++idx) {
    size_t c0 = static_cast<size_t>(colInd[loci_idx[idx]] - 1);
    if (seen[c0]) return false;
    seen[c0] = 1;
  }
  return true;
}

inline bool col_vec_unique(const IntegerVector& colInd, size_t ncol_fbm) {
  const size_t k = static_cast<size_t>(colInd.size());
  if (k <= 1) return true;
  bool strictly_inc = true;
  int prev = colInd[0];
  for (size_t idx = 1; idx < k; ++idx) {
    int cur = colInd[idx];
    if (cur <= prev) {
      strictly_inc = false;
      break;
    }
    prev = cur;
  }
  if (strictly_inc) return true;
  std::vector<uint8_t> seen(ncol_fbm, 0);
  for (size_t idx = 0; idx < k; ++idx) {
    size_t c0 = static_cast<size_t>(colInd[idx] - 1);
    if (seen[c0]) return false;
    seen[c0] = 1;
  }
  return true;
}

// Check if row offsets are contiguous: rows[i] == rows[0] + i.
inline bool rows_are_contiguous(const std::vector<size_t>& rows) {
  if (rows.empty()) return true;
  const size_t base = rows[0];
  for (size_t i = 1; i < rows.size(); ++i) {
    if (rows[i] != base + i) return false;
  }
  return true;
}

enum ImputeMethod {
  IMP_NONE = 0,
  IMP_MODE = 1,
  IMP_MEAN0 = 2,
  IMP_RANDOM = 3
};

inline ImputeMethod parse_impute_method(const std::string& method,
                                        bool allow_none) {
  if (method == "mode") return IMP_MODE;
  if (method == "mean0") return IMP_MEAN0;
  if (method == "random") return IMP_RANDOM;
  if (allow_none && method == "none") return IMP_NONE;
  stop("unknown imputation method: '" + method + "'");
  return IMP_NONE;
}

// Impute missing/masked haploid cells in `col` at `rows_to_fill` to {4, 6}
// (or `na_b` if n_ref + n_alt <= 0). Caller must ensure IMP_RANDOM runs
// single-threaded on the main R thread.
inline bool fill_haploid_cells(unsigned char* col,
                               const std::vector<size_t>& rows_to_fill,
                               double n_ref,
                               double n_alt,
                               ImputeMethod method,
                               unsigned char na_b) {
  const double n_tot = n_ref + n_alt;
  if (n_tot <= 0.0) {
    for (size_t r : rows_to_fill) {
      col[r] = na_b;
    }
    return false;
  }
  if (method == IMP_MODE) {
    const unsigned char b = (n_alt > n_ref) ? 6 : 4;
    for (size_t r : rows_to_fill) {
      col[r] = b;
    }
    return (b != na_b);
  }
  const double p_alt = n_alt / n_tot;
  if (method == IMP_MEAN0) {
    const unsigned char b = (p_alt >= 0.5) ? 6 : 4;
    for (size_t r : rows_to_fill) {
      col[r] = b;
    }
    return (b != na_b);
  }
  // IMP_RANDOM: single-threaded R RNG
  bool any_non_na = false;
  for (size_t r : rows_to_fill) {
    const unsigned char b = (R::runif(0.0, 1.0) < p_alt) ? 6 : 4;
    col[r] = b;
    if (b != na_b) any_non_na = true;
  }
  return any_non_na;
}

// Build observed-genotype lookup tables from code256 (or CODE_012 when
// wasImputed is true, so imputed bytes 4..6 are treated as missing).
inline void build_obs_luts(Environment BM,
                           bool use_code012,
                           uint8_t obs_called[256],
                           uint8_t obs_het[256],
                           double obs_val[256]) {
  if (use_code012) {
    for (int b = 0; b < 256; ++b) {
      if (b <= 2) {
        obs_called[b] = 1;
        obs_het[b] = (b == 1) ? 1 : 0;
        obs_val[b] = static_cast<double>(b);
      } else {
        obs_called[b] = 0;
        obs_het[b] = 0;
        obs_val[b] = 0.0;
      }
    }
    return;
  }
  NumericVector code256 = BM["code256"];
  if (code256.size() != 256) {
    stop("'code256' must have 256 elements");
  }
  for (int b = 0; b < 256; ++b) {
    const double v = code256[b];
    if (ISNAN(v)) {
      obs_called[b] = 0;
      obs_het[b] = 0;
      obs_val[b] = 0.0;
    } else {
      obs_called[b] = 1;
      obs_het[b] = (v == 1.0) ? 1 : 0;
      obs_val[b] = v;
    }
  }
}

}  // namespace

/******************************************************************************/
// 1. In-place simple imputation for sex-chromosome / mtDNA / pseudohaploid loci
/******************************************************************************/

// [[Rcpp::export]]
int impute_sex_loci_simple_cpp(Environment BM,
                               const IntegerVector& rowInd,
                               const IntegerVector& colInd,
                               const IntegerVector& locusClass,
                               const IntegerMatrix& indivMode,
                               const std::string& method,
                               const IntegerVector& classes,
                               const LogicalVector& reportMask,
                               int ncores) {
  XPtr<FBM_RW> xp = BM["address_rw"];
  unsigned char* ptr = static_cast<unsigned char*>(xp->matrix());
  const size_t n_fbm = xp->nrow();
  const size_t m_fbm = xp->ncol();

  const size_t n = static_cast<size_t>(rowInd.size());
  const size_t m = static_cast<size_t>(colInd.size());
  if (n == 0 || m == 0 || classes.size() == 0) {
    return 0;
  }
  if (static_cast<size_t>(locusClass.size()) != m) {
    stop("'locusClass' must have the same length as 'colInd'");
  }
  if (static_cast<size_t>(indivMode.nrow()) != n) {
    stop("'indivMode' must have one row per individual");
  }
  const bool has_report_mask = (reportMask.size() > 0);
  if (has_report_mask && static_cast<size_t>(reportMask.size()) != m) {
    stop("'reportMask' must be empty or have the same length as 'colInd'");
  }

  const ImputeMethod meth = parse_impute_method(method, false);
  const std::vector<size_t> rows =
    fbm_offsets(rowInd, n_fbm, "'rowInd' is out of the bounds of the FBM");
  fbm_check_indices(colInd, m_fbm, "'colInd' is out of the bounds of the FBM");

  const unsigned char na_b = 3;
  int total_filled = 0;

  for (R_xlen_t ci = 0; ci < classes.size(); ++ci) {
    const int cls = classes[ci];
    if (cls < 0 || cls >= indivMode.ncol()) {
      continue;
    }

    std::vector<size_t> loci_idx;
    loci_idx.reserve(m);
    for (size_t j = 0; j < m; ++j) {
      if (locusClass[j] == cls) {
        loci_idx.push_back(j);
      }
    }
    const size_t m_cls = loci_idx.size();
    if (m_cls == 0) {
      continue;
    }

    // Partition individual FBM row offsets by ploidy/sex mode for this class
    std::vector<size_t> excl_rows;
    std::vector<size_t> hemi_rows;
    std::vector<size_t> homo_dip_rows;
    std::vector<size_t> homo_pseudo_rows;
    for (size_t i = 0; i < n; ++i) {
      const int md = indivMode(i, cls);
      if (md == 0) {
        excl_rows.push_back(rows[i]);
      } else if (md <= -2) {
        hemi_rows.push_back(rows[i]);
      } else if (md == 2) {
        homo_dip_rows.push_back(rows[i]);
      } else if (md == -1) {
        homo_pseudo_rows.push_back(rows[i]);
      }
    }
    // Haploid imputation order matches R's c(hemi_idx, homo_pseudo_idx)
    std::vector<size_t> haploid_rows;
    haploid_rows.reserve(hemi_rows.size() + homo_pseudo_rows.size());
    haploid_rows.insert(haploid_rows.end(), hemi_rows.begin(), hemi_rows.end());
    haploid_rows.insert(
      haploid_rows.end(), homo_pseudo_rows.begin(), homo_pseudo_rows.end()
    );

    const bool can_parallel = (meth != IMP_RANDOM) && (m_cls >= 4) &&
      (omp_n_threads(ncores) > 1) &&
      selected_cols_unique(colInd, loci_idx, m_fbm);
    const int n_threads = can_parallel
      ? std::min<int>(omp_n_threads(ncores),
                      static_cast<int>(std::max<size_t>(1, m_cls / 4)))
      : 1;

    // Extract raw integer pointer to colInd and reportMask before OMP region
    const int* col_ptr = INTEGER(colInd);
    const int* mask_ptr = has_report_mask ? LOGICAL(reportMask) : nullptr;
    int cls_filled = 0;

#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads) if (n_threads > 1) reduction(+:cls_filled)
#endif
    {
      std::vector<size_t> hap_miss;
      std::vector<size_t> dip_miss;
      hap_miss.reserve(haploid_rows.size());
      dip_miss.reserve(homo_dip_rows.size());

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (size_t k = 0; k < m_cls; ++k) {
        const size_t idx = loci_idx[k];
        const size_t c0 = static_cast<size_t>(col_ptr[idx] - 1);
        unsigned char* col = ptr + c0 * n_fbm;

        // 1. Reset excluded individuals (homogametic Y/W, unknown sex X/Y/Z/W)
        for (size_t r : excl_rows) {
          if (col[r] >= 3) {
            col[r] = na_b;
          }
        }

        // 2. Scan eligible rows: collect missing offsets and observed counts
        hap_miss.clear();
        dip_miss.clear();
        double n_ref = 0.0;
        double n_alt = 0.0;
        size_t cnt0 = 0;
        size_t cnt1 = 0;
        size_t cnt2 = 0;

        for (size_t r : hemi_rows) {
          const unsigned char b = col[r];
          if (b >= 3) {
            hap_miss.push_back(r);
          } else if (b == 0) {
            n_ref += 1.0;
          } else if (b == 2) {
            n_alt += 1.0;
          }
        }
        for (size_t r : homo_pseudo_rows) {
          const unsigned char b = col[r];
          if (b >= 3) {
            hap_miss.push_back(r);
          } else if (b == 0) {
            n_ref += 1.0;
          } else if (b == 1) {
            n_ref += 0.5;
            n_alt += 0.5;
          } else if (b == 2) {
            n_alt += 1.0;
          }
        }
        for (size_t r : homo_dip_rows) {
          const unsigned char b = col[r];
          if (b >= 3) {
            dip_miss.push_back(r);
          } else if (b == 0) {
            n_ref += 2.0;
            cnt0 += 1;
          } else if (b == 1) {
            n_ref += 1.0;
            n_alt += 1.0;
            cnt1 += 1;
          } else if (b == 2) {
            n_alt += 2.0;
            cnt2 += 1;
          }
        }

        if (hap_miss.empty() && dip_miss.empty()) {
          continue;
        }

        bool filled = false;

        // 3. Haploid (hemizygous & pseudohaploid) rows: strictly {4, 6}
        if (!hap_miss.empty()) {
          if (fill_haploid_cells(col, hap_miss, n_ref, n_alt, meth, na_b)) {
            filled = true;
          }
        }

        // 4. Homogametic diploid rows: {4, 5, 6}
        if (!dip_miss.empty()) {
          const double n_tot = n_ref + n_alt;
          if (n_tot <= 0.0) {
            for (size_t r : dip_miss) {
              col[r] = na_b;
            }
          } else {
            const double p_alt = n_alt / n_tot;
            if (meth == IMP_MODE) {
              unsigned char b;
              if (cnt0 + cnt1 + cnt2 > 0) {
                int best = 0;
                size_t best_c = cnt0;
                if (cnt1 > best_c) {
                  best = 1;
                  best_c = cnt1;
                }
                if (cnt2 > best_c) {
                  best = 2;
                }
                b = static_cast<unsigned char>(4 + best);
              } else {
                b = (p_alt > 0.5) ? 6 : 4;
              }
              for (size_t r : dip_miss) {
                col[r] = b;
              }
            } else if (meth == IMP_MEAN0) {
              const unsigned char b = static_cast<unsigned char>(
                4 + round_half_to_even_012(2.0 * p_alt)
              );
              for (size_t r : dip_miss) {
                col[r] = b;
              }
            } else {
              // IMP_RANDOM: single-threaded R RNG
              for (size_t r : dip_miss) {
                const int draw = static_cast<int>(R::rbinom(2.0, p_alt));
                col[r] = static_cast<unsigned char>(4 + draw);
              }
            }
            filled = true;
          }
        }

        if (filled && (!has_report_mask || mask_ptr[idx] == TRUE)) {
          cls_filled += 1;
        }
      }
    }
    total_filled += cls_filled;
  }

  return total_filled;
}

/******************************************************************************/
// 2. PLINK 1.9 X/Z inbreeding F & coherence scan (deterministic across ncores)
/******************************************************************************/

// [[Rcpp::export]]
List sex_check_scan_x_cpp(Environment BM,
                          const IntegerVector& rowInd,
                          const IntegerVector& colInd,
                          const LogicalVector& hemiFounder,
                          const LogicalVector& dipFounder,
                          int ncores) {
  XPtr<FBM> xp = BM["address"];
  const unsigned char* ptr = static_cast<const unsigned char*>(xp->matrix());
  const size_t n_fbm = xp->nrow();
  const size_t m_fbm = xp->ncol();

  const size_t n = static_cast<size_t>(rowInd.size());
  const size_t m = static_cast<size_t>(colInd.size());
  if (static_cast<size_t>(hemiFounder.size()) != n ||
      static_cast<size_t>(dipFounder.size()) != n) {
    stop("'hemiFounder' and 'dipFounder' must match length of 'rowInd'");
  }

  IntegerVector n_x_called(n, 0);
  IntegerVector n_x_het(n, 0);
  NumericVector n_genotyped(n, 0.0);
  NumericVector n_het_poly(n, 0.0);
  NumericVector exp_hom(n, 0.0);
  int n_x_used = 0;

  if (n == 0 || m == 0) {
    return List::create(
      _["n_x_called"] = n_x_called,
      _["n_x_het"] = n_x_het,
      _["n_genotyped"] = n_genotyped,
      _["n_het_poly"] = n_het_poly,
      _["exp_hom"] = exp_hom,
      _["n_x_used"] = n_x_used
    );
  }

  const std::vector<size_t> rows =
    fbm_offsets(rowInd, n_fbm, "'rowInd' is out of the bounds of the FBM");
  fbm_check_indices(colInd, m_fbm, "'colInd' is out of the bounds of the FBM");
  const bool contig = rows_are_contiguous(rows);
  const size_t row_base = rows[0];

  // Build 256-entry decode LUTs from BM["code256"]
  uint8_t is_called[256];
  uint8_t is_het[256];
  double obs_val[256];
  build_obs_luts(BM, false, is_called, is_het, obs_val);

  double hemi_val[256];
  uint8_t hemi_nal[256];
  for (int b = 0; b < 256; ++b) {
    if (is_called[b] && !is_het[b]) {
      hemi_val[b] = obs_val[b];
      hemi_nal[b] = 1;
    } else {
      hemi_val[b] = 0.0;
      hemi_nal[b] = 0;
    }
  }

  std::vector<size_t> hemi_rows;
  std::vector<size_t> dip_rows;
  hemi_rows.reserve(n);
  dip_rows.reserve(n);
  for (size_t i = 0; i < n; ++i) {
    if (hemiFounder[i] == TRUE) hemi_rows.push_back(rows[i]);
    if (dipFounder[i] == TRUE) dip_rows.push_back(rows[i]);
  }

  const int* col_ptr = INTEGER(colInd);
  int* xc_ptr = INTEGER(n_x_called);
  int* xh_ptr = INTEGER(n_x_het);
  double* ng_ptr = REAL(n_genotyped);
  double* nh_ptr = REAL(n_het_poly);
  double* eh_ptr = REAL(exp_hom);

  const int max_t = omp_n_threads(ncores);
  // Adaptive locus block size (~4 MB in L3 cache) so Sub-pass B hits L3
  const size_t B = std::max<size_t>(
    64,
    std::min<size_t>(
      std::min<size_t>(m, 4096),
      (4ULL * 1024 * 1024) / std::max<size_t>(n_fbm, 1)
    )
  );
  std::vector<uint8_t> used_flag(B);
  std::vector<double> nei_val(B);

  const size_t row_chunks = (n + 15) / 16;
  const int n_threads_row = (m >= 64 && n >= 64)
    ? std::min<int>(max_t, static_cast<int>(std::max<size_t>(1, row_chunks / 2)))
    : 1;

  for (size_t j0 = 0; j0 < m; j0 += B) {
    const size_t len = std::min<size_t>(B, m - j0);
    const int n_threads_col = (len >= 64)
      ? std::min<int>(max_t, static_cast<int>(std::max<size_t>(1, len / 32)))
      : 1;

    // Sub-pass A: founder allele frequencies & Nei expected homozygosity
#ifdef _OPENMP
#pragma omp parallel for num_threads(n_threads_col) if (n_threads_col > 1) schedule(static)
#endif
    for (size_t k = 0; k < len; ++k) {
      const size_t c0 = static_cast<size_t>(col_ptr[j0 + k] - 1);
      const unsigned char* col = ptr + c0 * n_fbm;
      double hemi_sum = 0.0;
      size_t hemi_n = 0;
      for (size_t r : hemi_rows) {
        const unsigned char b = col[r];
        hemi_sum += hemi_val[b];
        hemi_n += hemi_nal[b];
      }
      double dip_sum = 0.0;
      size_t dip_n = 0;
      for (size_t r : dip_rows) {
        const unsigned char b = col[r];
        if (is_called[b]) {
          dip_sum += obs_val[b];
          dip_n += 2;
        }
      }
      const size_t n_alleles = hemi_n + dip_n;
      if (n_alleles == 0) {
        used_flag[k] = 0;
        nei_val[k] = 0.0;
      } else {
        const double alt = hemi_sum * 0.5 + dip_sum;
        const double freq = alt / static_cast<double>(n_alleles);
        if (freq >= 1e-8 && freq <= 1.0 - 1e-8) {
          used_flag[k] = 1;
          nei_val[k] = 1.0 - 2.0 * freq * (1.0 - freq);
        } else {
          used_flag[k] = 0;
          nei_val[k] = 0.0;
        }
      }
    }

    for (size_t k = 0; k < len; ++k) {
      n_x_used += static_cast<int>(used_flag[k]);
    }

    // Sub-pass B: per-individual accumulation in strict ascending locus order,
    // parallelized over 16-element-aligned individual partitions (zero false
    // sharing, bit-identical across n_cores).
#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads_row) if (n_threads_row > 1)
#endif
    {
      const size_t tid = omp_thread_id();
      const size_t nt_act = omp_active_threads();
      const size_t i0 = std::min<size_t>(
        n, ((tid * row_chunks) / nt_act) * 16
      );
      const size_t i1 = std::min<size_t>(
        n, (((tid + 1) * row_chunks) / nt_act) * 16
      );

      for (size_t k = 0; k < len; ++k) {
        const size_t c0 = static_cast<size_t>(col_ptr[j0 + k] - 1);
        const unsigned char* col = ptr + c0 * n_fbm;
        if (used_flag[k]) {
          const double nei = nei_val[k];
          if (contig) {
            const unsigned char* cbase = col + row_base;
            for (size_t i = i0; i < i1; ++i) {
              const unsigned char b = cbase[i];
              if (is_called[b]) {
                xc_ptr[i] += 1;
                ng_ptr[i] += 1.0;
                eh_ptr[i] += nei;
                if (is_het[b]) {
                  xh_ptr[i] += 1;
                  nh_ptr[i] += 1.0;
                }
              }
            }
          } else {
            for (size_t i = i0; i < i1; ++i) {
              const unsigned char b = col[rows[i]];
              if (is_called[b]) {
                xc_ptr[i] += 1;
                ng_ptr[i] += 1.0;
                eh_ptr[i] += nei;
                if (is_het[b]) {
                  xh_ptr[i] += 1;
                  nh_ptr[i] += 1.0;
                }
              }
            }
          }
        } else {
          if (contig) {
            const unsigned char* cbase = col + row_base;
            for (size_t i = i0; i < i1; ++i) {
              const unsigned char b = cbase[i];
              if (is_called[b]) {
                xc_ptr[i] += 1;
                if (is_het[b]) {
                  xh_ptr[i] += 1;
                }
              }
            }
          } else {
            for (size_t i = i0; i < i1; ++i) {
              const unsigned char b = col[rows[i]];
              if (is_called[b]) {
                xc_ptr[i] += 1;
                if (is_het[b]) {
                  xh_ptr[i] += 1;
                }
              }
            }
          }
        }
      }
    }
  }

  return List::create(
    _["n_x_called"] = n_x_called,
    _["n_x_het"] = n_x_het,
    _["n_genotyped"] = n_genotyped,
    _["n_het_poly"] = n_het_poly,
    _["exp_hom"] = exp_hom,
    _["n_x_used"] = n_x_used
  );
}

/******************************************************************************/
// 3. Y/W call & het counts and MT het counts
/******************************************************************************/

// [[Rcpp::export]]
List sex_check_scan_y_mt_cpp(Environment BM,
                             const IntegerVector& rowInd,
                             const IntegerVector& yColInd,
                             const IntegerVector& mtColInd,
                             int ncores) {
  XPtr<FBM> xp = BM["address"];
  const unsigned char* ptr = static_cast<const unsigned char*>(xp->matrix());
  const size_t n_fbm = xp->nrow();
  const size_t m_fbm = xp->ncol();

  const size_t n = static_cast<size_t>(rowInd.size());
  const size_t my = static_cast<size_t>(yColInd.size());
  const size_t mm = static_cast<size_t>(mtColInd.size());

  IntegerVector n_y_called(n, 0);
  IntegerVector n_y_het(n, 0);
  IntegerVector n_mt_het(n, 0);

  if (n == 0 || (my == 0 && mm == 0)) {
    return List::create(
      _["n_y_called"] = n_y_called,
      _["n_y_het"] = n_y_het,
      _["n_mt_het"] = n_mt_het
    );
  }

  const std::vector<size_t> rows =
    fbm_offsets(rowInd, n_fbm, "'rowInd' is out of the bounds of the FBM");
  if (my > 0) {
    fbm_check_indices(yColInd, m_fbm, "'yColInd' is out of the bounds of the FBM");
  }
  if (mm > 0) {
    fbm_check_indices(mtColInd, m_fbm, "'mtColInd' is out of the bounds of the FBM");
  }
  const bool contig = rows_are_contiguous(rows);
  const size_t row_base = rows[0];

  uint8_t is_called[256];
  uint8_t is_het[256];
  double obs_val[256];
  build_obs_luts(BM, false, is_called, is_het, obs_val);

  const int max_t = omp_n_threads(ncores);
  const size_t row_chunks = (n + 15) / 16;

  if (my > 0) {
    const int* y_ptr = INTEGER(yColInd);
    int* yc_ptr = INTEGER(n_y_called);
    int* yh_ptr = INTEGER(n_y_het);
    const int n_threads = (my >= 64 && n >= 64)
      ? std::min<int>(max_t, static_cast<int>(std::max<size_t>(1, row_chunks / 2)))
      : 1;

#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads) if (n_threads > 1)
#endif
    {
      const size_t tid = omp_thread_id();
      const size_t nt_act = omp_active_threads();
      const size_t i0 = std::min<size_t>(
        n, ((tid * row_chunks) / nt_act) * 16
      );
      const size_t i1 = std::min<size_t>(
        n, (((tid + 1) * row_chunks) / nt_act) * 16
      );
      for (size_t j = 0; j < my; ++j) {
        const size_t c0 = static_cast<size_t>(y_ptr[j] - 1);
        const unsigned char* col = ptr + c0 * n_fbm;
        if (contig) {
          const unsigned char* cbase = col + row_base;
          for (size_t i = i0; i < i1; ++i) {
            const unsigned char b = cbase[i];
            yc_ptr[i] += is_called[b];
            yh_ptr[i] += is_het[b];
          }
        } else {
          for (size_t i = i0; i < i1; ++i) {
            const unsigned char b = col[rows[i]];
            yc_ptr[i] += is_called[b];
            yh_ptr[i] += is_het[b];
          }
        }
      }
    }
  }

  if (mm > 0) {
    const int* mt_ptr = INTEGER(mtColInd);
    int* mth_ptr = INTEGER(n_mt_het);
    const int n_threads = (mm >= 64 && n >= 64)
      ? std::min<int>(max_t, static_cast<int>(std::max<size_t>(1, row_chunks / 2)))
      : 1;

#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads) if (n_threads > 1)
#endif
    {
      const size_t tid = omp_thread_id();
      const size_t nt_act = omp_active_threads();
      const size_t i0 = std::min<size_t>(
        n, ((tid * row_chunks) / nt_act) * 16
      );
      const size_t i1 = std::min<size_t>(
        n, (((tid + 1) * row_chunks) / nt_act) * 16
      );
      for (size_t j = 0; j < mm; ++j) {
        const size_t c0 = static_cast<size_t>(mt_ptr[j] - 1);
        const unsigned char* col = ptr + c0 * n_fbm;
        if (contig) {
          const unsigned char* cbase = col + row_base;
          for (size_t i = i0; i < i1; ++i) {
            mth_ptr[i] += is_het[cbase[i]];
          }
        } else {
          for (size_t i = i0; i < i1; ++i) {
            mth_ptr[i] += is_het[col[rows[i]]];
          }
        }
      }
    }
  }

  return List::create(
    _["n_y_called"] = n_y_called,
    _["n_y_het"] = n_y_het,
    _["n_mt_het"] = n_mt_het
  );
}

/******************************************************************************/
// 4. Locus-level suspicious X/Z heterozygosity scan in heterogametic rows
/******************************************************************************/

// [[Rcpp::export]]
List find_suspicious_x_loci_cpp(Environment BM,
                                const IntegerVector& rowInd,
                                const IntegerVector& colInd,
                                int ncores) {
  XPtr<FBM> xp = BM["address"];
  const unsigned char* ptr = static_cast<const unsigned char*>(xp->matrix());
  const size_t n_fbm = xp->nrow();
  const size_t m_fbm = xp->ncol();

  const size_t n = static_cast<size_t>(rowInd.size());
  const size_t m = static_cast<size_t>(colInd.size());
  if (n < 2 || m == 0) {
    return List::create(
      _["hit"] = IntegerVector(0),
      _["n_het"] = IntegerVector(0),
      _["n_called"] = IntegerVector(0)
    );
  }

  const std::vector<size_t> rows =
    fbm_offsets(rowInd, n_fbm, "'rowInd' is out of the bounds of the FBM");
  fbm_check_indices(colInd, m_fbm, "'colInd' is out of the bounds of the FBM");

  uint8_t is_called[256];
  uint8_t is_het[256];
  double obs_val[256];
  build_obs_luts(BM, false, is_called, is_het, obs_val);

  std::vector<int> loc_called(m, 0);
  std::vector<int> loc_het(m, 0);
  const int* col_ptr = INTEGER(colInd);
  const int n_threads = (m >= 64)
    ? std::min<int>(omp_n_threads(ncores),
                    static_cast<int>(std::max<size_t>(1, m / 32)))
    : 1;

#ifdef _OPENMP
#pragma omp parallel for num_threads(n_threads) if (n_threads > 1) schedule(static)
#endif
  for (size_t j = 0; j < m; ++j) {
    const size_t c0 = static_cast<size_t>(col_ptr[j] - 1);
    const unsigned char* col = ptr + c0 * n_fbm;
    int called = 0;
    int het = 0;
    for (size_t r : rows) {
      const unsigned char b = col[r];
      called += is_called[b];
      het += is_het[b];
    }
    loc_called[j] = called;
    loc_het[j] = het;
  }

  std::vector<int> hit_idx;
  std::vector<int> hit_het;
  std::vector<int> hit_called;
  for (size_t j = 0; j < m; ++j) {
    const int c = loc_called[j];
    const int h = loc_het[j];
    if (c > 0 && h >= 2 &&
        (static_cast<double>(h) / static_cast<double>(c)) > 0.05) {
      hit_idx.push_back(static_cast<int>(j + 1));
      hit_het.push_back(h);
      hit_called.push_back(c);
    }
  }

  return List::create(
    _["hit"] = wrap(hit_idx),
    _["n_het"] = wrap(hit_het),
    _["n_called"] = wrap(hit_called)
  );
}

/******************************************************************************/
// 5. Pass 1 of gt_fix_sex_genotypes(): single-pass incoherent scan
/******************************************************************************/

// [[Rcpp::export]]
List scan_incoherent_sex_cpp(Environment BM,
                             const IntegerVector& rowInd,
                             const IntegerVector& xColInd,
                             const IntegerVector& yColInd,
                             const IntegerVector& mtColInd,
                             const LogicalVector& isHetero,
                             const LogicalVector& isHomo,
                             bool wasImputed,
                             int ncores) {
  XPtr<FBM> xp = BM["address"];
  const unsigned char* ptr = static_cast<const unsigned char*>(xp->matrix());
  const size_t n_fbm = xp->nrow();
  const size_t m_fbm = xp->ncol();

  const size_t n = static_cast<size_t>(rowInd.size());
  const size_t mx = static_cast<size_t>(xColInd.size());
  const size_t my = static_cast<size_t>(yColInd.size());
  const size_t mm = static_cast<size_t>(mtColInd.size());
  if (static_cast<size_t>(isHetero.size()) != n ||
      static_cast<size_t>(isHomo.size()) != n) {
    stop("'isHetero' and 'isHomo' must match length of 'rowInd'");
  }

  IntegerVector n_x_called(n, 0);
  IntegerVector n_x_het(n, 0);
  IntegerVector n_y_called(n, 0);
  IntegerVector n_y_het(n, 0);
  IntegerVector n_mt_het(n, 0);
  double n_imp_x_het = 0.0;
  double n_imp_y_homo = 0.0;
  double n_imp_y_het = 0.0;
  double n_imp_mt_het = 0.0;
  std::vector<int> susp_x_hit;

  if (n == 0 || (mx == 0 && my == 0 && mm == 0)) {
    return List::create(
      _["n_x_called"] = n_x_called,
      _["n_x_het"] = n_x_het,
      _["n_y_called"] = n_y_called,
      _["n_y_het"] = n_y_het,
      _["n_mt_het"] = n_mt_het,
      _["n_imp_x_het"] = n_imp_x_het,
      _["n_imp_y_homo"] = n_imp_y_homo,
      _["n_imp_y_het"] = n_imp_y_het,
      _["n_imp_mt_het"] = n_imp_mt_het,
      _["susp_x_hit"] = IntegerVector(0)
    );
  }

  const std::vector<size_t> rows =
    fbm_offsets(rowInd, n_fbm, "'rowInd' is out of the bounds of the FBM");
  if (mx > 0) {
    fbm_check_indices(xColInd, m_fbm, "'xColInd' is out of the bounds of the FBM");
  }
  if (my > 0) {
    fbm_check_indices(yColInd, m_fbm, "'yColInd' is out of the bounds of the FBM");
  }
  if (mm > 0) {
    fbm_check_indices(mtColInd, m_fbm, "'mtColInd' is out of the bounds of the FBM");
  }

  uint8_t obs_called[256];
  uint8_t obs_het[256];
  double obs_val[256];
  build_obs_luts(BM, wasImputed, obs_called, obs_het, obs_val);

  std::vector<size_t> hetero_idx;
  std::vector<size_t> hetero_rows;
  std::vector<size_t> homo_idx;
  std::vector<size_t> homo_rows;
  hetero_idx.reserve(n);
  hetero_rows.reserve(n);
  homo_idx.reserve(n);
  homo_rows.reserve(n);
  for (size_t i = 0; i < n; ++i) {
    if (isHetero[i] == TRUE) {
      hetero_idx.push_back(i);
      hetero_rows.push_back(rows[i]);
    }
    if (isHomo[i] == TRUE) {
      homo_idx.push_back(i);
      homo_rows.push_back(rows[i]);
    }
  }

  const int max_t = omp_n_threads(ncores);

  // 1. X/Z scan on heterogametic individuals (both per-indiv and per-locus)
  if (mx > 0 && !hetero_rows.empty()) {
    const size_t nh = hetero_rows.size();
    const int* x_ptr = INTEGER(xColInd);
    int* xc_ptr = INTEGER(n_x_called);
    int* xh_ptr = INTEGER(n_x_het);
    std::vector<uint8_t> is_susp(mx, 0);

    const int n_threads = (mx >= 32)
      ? std::min<int>(max_t, static_cast<int>(std::max<size_t>(1, mx / 16)))
      : 1;
    const size_t stride = pad_cache_line<int>(nh);
    std::vector<int> thr_xc(static_cast<size_t>(n_threads) * stride, 0);
    std::vector<int> thr_xh(static_cast<size_t>(n_threads) * stride, 0);
    double imp_x = 0.0;

#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads) if (n_threads > 1) reduction(+:imp_x)
#endif
    {
      const size_t tid = omp_thread_id();
      int* l_xc = thr_xc.data() + tid * stride;
      int* l_xh = thr_xh.data() + tid * stride;

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (size_t j = 0; j < mx; ++j) {
        const size_t c0 = static_cast<size_t>(x_ptr[j] - 1);
        const unsigned char* col = ptr + c0 * n_fbm;
        int loc_c = 0;
        int loc_h = 0;
        if (wasImputed) {
          for (size_t k = 0; k < nh; ++k) {
            const unsigned char b = col[hetero_rows[k]];
            const uint8_t c = obs_called[b];
            const uint8_t h = obs_het[b];
            l_xc[k] += c;
            l_xh[k] += h;
            loc_c += c;
            loc_h += h;
            if (b == 5) imp_x += 1.0;
          }
        } else {
          for (size_t k = 0; k < nh; ++k) {
            const unsigned char b = col[hetero_rows[k]];
            const uint8_t c = obs_called[b];
            const uint8_t h = obs_het[b];
            l_xc[k] += c;
            l_xh[k] += h;
            loc_c += c;
            loc_h += h;
          }
        }
        if (loc_c > 0 && loc_h >= 2 &&
            (static_cast<double>(loc_h) / static_cast<double>(loc_c)) > 0.05) {
          is_susp[j] = 1;
        }
      }
    }

    n_imp_x_het = imp_x;
    for (int t = 0; t < n_threads; ++t) {
      const int* l_xc = thr_xc.data() + static_cast<size_t>(t) * stride;
      const int* l_xh = thr_xh.data() + static_cast<size_t>(t) * stride;
      for (size_t k = 0; k < nh; ++k) {
        xc_ptr[hetero_idx[k]] += l_xc[k];
        xh_ptr[hetero_idx[k]] += l_xh[k];
      }
    }
    for (size_t j = 0; j < mx; ++j) {
      if (is_susp[j]) {
        susp_x_hit.push_back(static_cast<int>(j + 1));
      }
    }
  }

  // 2. Y/W scan on known-sex individuals (hetero + homo)
  if (my > 0 && (!hetero_rows.empty() || !homo_rows.empty())) {
    const size_t nh = hetero_rows.size();
    const size_t nm = homo_rows.size();
    const int* y_ptr = INTEGER(yColInd);
    int* yc_ptr = INTEGER(n_y_called);
    int* yh_ptr = INTEGER(n_y_het);

    const int n_threads = (my >= 32)
      ? std::min<int>(max_t, static_cast<int>(std::max<size_t>(1, my / 16)))
      : 1;
    const size_t stride_h = pad_cache_line<int>(nh);
    const size_t stride_m = pad_cache_line<int>(nm);
    std::vector<int> thr_h_yc(static_cast<size_t>(n_threads) * stride_h, 0);
    std::vector<int> thr_h_yh(static_cast<size_t>(n_threads) * stride_h, 0);
    std::vector<int> thr_m_yc(static_cast<size_t>(n_threads) * stride_m, 0);
    std::vector<int> thr_m_yh(static_cast<size_t>(n_threads) * stride_m, 0);
    double imp_yhomo = 0.0;
    double imp_yhet = 0.0;

#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads) if (n_threads > 1) reduction(+:imp_yhomo,imp_yhet)
#endif
    {
      const size_t tid = omp_thread_id();
      int* l_h_yc = thr_h_yc.data() + tid * stride_h;
      int* l_h_yh = thr_h_yh.data() + tid * stride_h;
      int* l_m_yc = thr_m_yc.data() + tid * stride_m;
      int* l_m_yh = thr_m_yh.data() + tid * stride_m;

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (size_t j = 0; j < my; ++j) {
        const size_t c0 = static_cast<size_t>(y_ptr[j] - 1);
        const unsigned char* col = ptr + c0 * n_fbm;
        if (wasImputed) {
          for (size_t k = 0; k < nh; ++k) {
            const unsigned char b = col[hetero_rows[k]];
            l_h_yc[k] += obs_called[b];
            l_h_yh[k] += obs_het[b];
            if (b == 5) imp_yhet += 1.0;
          }
          for (size_t k = 0; k < nm; ++k) {
            const unsigned char b = col[homo_rows[k]];
            l_m_yc[k] += obs_called[b];
            l_m_yh[k] += obs_het[b];
            if (b >= 4 && b <= 6) imp_yhomo += 1.0;
          }
        } else {
          for (size_t k = 0; k < nh; ++k) {
            const unsigned char b = col[hetero_rows[k]];
            l_h_yc[k] += obs_called[b];
            l_h_yh[k] += obs_het[b];
          }
          for (size_t k = 0; k < nm; ++k) {
            const unsigned char b = col[homo_rows[k]];
            l_m_yc[k] += obs_called[b];
            l_m_yh[k] += obs_het[b];
          }
        }
      }
    }

    n_imp_y_homo = imp_yhomo;
    n_imp_y_het = imp_yhet;
    for (int t = 0; t < n_threads; ++t) {
      const int* l_h_yc = thr_h_yc.data() + static_cast<size_t>(t) * stride_h;
      const int* l_h_yh = thr_h_yh.data() + static_cast<size_t>(t) * stride_h;
      for (size_t k = 0; k < nh; ++k) {
        yc_ptr[hetero_idx[k]] += l_h_yc[k];
        yh_ptr[hetero_idx[k]] += l_h_yh[k];
      }
      const int* l_m_yc = thr_m_yc.data() + static_cast<size_t>(t) * stride_m;
      const int* l_m_yh = thr_m_yh.data() + static_cast<size_t>(t) * stride_m;
      for (size_t k = 0; k < nm; ++k) {
        yc_ptr[homo_idx[k]] += l_m_yc[k];
        yh_ptr[homo_idx[k]] += l_m_yh[k];
      }
    }
  }

  // 3. MT scan on all individuals
  if (mm > 0) {
    const int* mt_ptr = INTEGER(mtColInd);
    int* mth_ptr = INTEGER(n_mt_het);
    const int n_threads = (mm >= 32)
      ? std::min<int>(max_t, static_cast<int>(std::max<size_t>(1, mm / 16)))
      : 1;
    const size_t stride = pad_cache_line<int>(n);
    std::vector<int> thr_mt(static_cast<size_t>(n_threads) * stride, 0);
    double imp_mt = 0.0;

#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads) if (n_threads > 1) reduction(+:imp_mt)
#endif
    {
      const size_t tid = omp_thread_id();
      int* l_mt = thr_mt.data() + tid * stride;

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (size_t j = 0; j < mm; ++j) {
        const size_t c0 = static_cast<size_t>(mt_ptr[j] - 1);
        const unsigned char* col = ptr + c0 * n_fbm;
        if (wasImputed) {
          for (size_t i = 0; i < n; ++i) {
            const unsigned char b = col[rows[i]];
            l_mt[i] += obs_het[b];
            if (b == 5) imp_mt += 1.0;
          }
        } else {
          for (size_t i = 0; i < n; ++i) {
            l_mt[i] += obs_het[col[rows[i]]];
          }
        }
      }
    }

    n_imp_mt_het = imp_mt;
    for (int t = 0; t < n_threads; ++t) {
      const int* l_mt = thr_mt.data() + static_cast<size_t>(t) * stride;
      for (size_t i = 0; i < n; ++i) {
        mth_ptr[i] += l_mt[i];
      }
    }
  }

  return List::create(
    _["n_x_called"] = n_x_called,
    _["n_x_het"] = n_x_het,
    _["n_y_called"] = n_y_called,
    _["n_y_het"] = n_y_het,
    _["n_mt_het"] = n_mt_het,
    _["n_imp_x_het"] = n_imp_x_het,
    _["n_imp_y_homo"] = n_imp_y_homo,
    _["n_imp_y_het"] = n_imp_y_het,
    _["n_imp_mt_het"] = n_imp_mt_het,
    _["susp_x_hit"] = wrap(susp_x_hit)
  );
}

/******************************************************************************/
// 6. Pass 2 of gt_fix_sex_genotypes(): in-place erase & haploid re-imputation
/******************************************************************************/

// [[Rcpp::export]]
void erase_incoherent_sex_cpp(Environment BM,
                              const IntegerVector& rowInd,
                              const IntegerVector& xColInd,
                              const IntegerVector& yColInd,
                              const IntegerVector& mtColInd,
                              const LogicalVector& isHetero,
                              const LogicalVector& isHomo,
                              const LogicalVector& isPseudo,
                              bool doX,
                              bool doYHomo,
                              bool doYHet,
                              bool doMT,
                              bool wasImputed,
                              const std::string& reimputeMethod,
                              int naByte,
                              int ncores) {
  XPtr<FBM_RW> xp = BM["address_rw"];
  unsigned char* ptr = static_cast<unsigned char*>(xp->matrix());
  const size_t n_fbm = xp->nrow();
  const size_t m_fbm = xp->ncol();

  const size_t n = static_cast<size_t>(rowInd.size());
  if (n == 0) return;
  if (static_cast<size_t>(isHetero.size()) != n ||
      static_cast<size_t>(isHomo.size()) != n ||
      static_cast<size_t>(isPseudo.size()) != n) {
    stop("'isHetero', 'isHomo', and 'isPseudo' must match length of 'rowInd'");
  }
  if (naByte < 0 || naByte > 255) {
    stop("'naByte' must be in [0, 255]");
  }
  const unsigned char na_b = static_cast<unsigned char>(naByte);
  const ImputeMethod meth = parse_impute_method(reimputeMethod, true);
  const bool do_reimpute = wasImputed && (meth != IMP_NONE);

  const std::vector<size_t> rows =
    fbm_offsets(rowInd, n_fbm, "'rowInd' is out of the bounds of the FBM");
  if (doX && xColInd.size() > 0) {
    fbm_check_indices(xColInd, m_fbm, "'xColInd' is out of the bounds of the FBM");
  }
  if ((doYHomo || doYHet) && yColInd.size() > 0) {
    fbm_check_indices(yColInd, m_fbm, "'yColInd' is out of the bounds of the FBM");
  }
  if (doMT && mtColInd.size() > 0) {
    fbm_check_indices(mtColInd, m_fbm, "'mtColInd' is out of the bounds of the FBM");
  }

  uint8_t obs_called[256];
  uint8_t obs_het[256];
  double obs_val[256];
  build_obs_luts(BM, wasImputed, obs_called, obs_het, obs_val);

  std::vector<size_t> hetero_rows;
  std::vector<size_t> homo_rows;
  std::vector<size_t> homo_dip_rows;
  std::vector<size_t> homo_ph_rows;
  hetero_rows.reserve(n);
  homo_rows.reserve(n);
  for (size_t i = 0; i < n; ++i) {
    const bool het = (isHetero[i] == TRUE);
    const bool hom = (isHomo[i] == TRUE);
    const bool ph = (isPseudo[i] == TRUE);
    if (het) hetero_rows.push_back(rows[i]);
    if (hom) {
      homo_rows.push_back(rows[i]);
      if (ph) {
        homo_ph_rows.push_back(rows[i]);
      } else {
        homo_dip_rows.push_back(rows[i]);
      }
    }
  }

  const int max_t = omp_n_threads(ncores);

  // 1. Heterozygous calls on X/Z of heterogametic individuals
  if (doX && xColInd.size() > 0 && !hetero_rows.empty()) {
    const size_t mx = static_cast<size_t>(xColInd.size());
    const int* x_ptr = INTEGER(xColInd);
    const bool can_par = (!do_reimpute || meth != IMP_RANDOM) && (mx >= 4) &&
      (max_t > 1) && col_vec_unique(xColInd, m_fbm);
    const int nt = can_par
      ? std::min<int>(max_t, static_cast<int>(std::max<size_t>(1, mx / 4)))
      : 1;

#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if (nt > 1)
#endif
    {
      std::vector<size_t> masked;
      masked.reserve(hetero_rows.size());

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (size_t j = 0; j < mx; ++j) {
        const size_t c0 = static_cast<size_t>(x_ptr[j] - 1);
        unsigned char* col = ptr + c0 * n_fbm;
        masked.clear();
        for (size_t r : hetero_rows) {
          const unsigned char b = col[r];
          if (obs_het[b] || (do_reimpute && b == 5)) {
            masked.push_back(r);
          }
        }
        if (masked.empty()) continue;

        if (!do_reimpute) {
          for (size_t r : masked) {
            col[r] = na_b;
          }
        } else {
          double n_ref = 0.0;
          double n_alt = 0.0;
          for (size_t r : homo_dip_rows) {
            const unsigned char b = col[r];
            if (obs_called[b]) {
              n_alt += obs_val[b];
              n_ref += (2.0 - obs_val[b]);
            }
          }
          for (size_t r : homo_ph_rows) {
            const unsigned char b = col[r];
            if (obs_called[b]) {
              n_alt += obs_val[b] * 0.5;
              n_ref += (2.0 - obs_val[b]) * 0.5;
            }
          }
          for (size_t r : hetero_rows) {
            const unsigned char b = col[r];
            if (obs_called[b]) {
              if (obs_val[b] == 2.0) n_alt += 1.0;
              else if (obs_val[b] == 0.0) n_ref += 1.0;
            }
          }
          fill_haploid_cells(col, masked, n_ref, n_alt, meth, na_b);
        }
      }
    }
  }

  // 2. Any non-missing (or imputed 4..6) calls on Y/W of homogametic individuals
  if (doYHomo && yColInd.size() > 0 && !homo_rows.empty()) {
    const size_t my = static_cast<size_t>(yColInd.size());
    const int* y_ptr = INTEGER(yColInd);
    const bool can_par = (my >= 4) && (max_t > 1) &&
      col_vec_unique(yColInd, m_fbm);
    const int nt = can_par
      ? std::min<int>(max_t, static_cast<int>(std::max<size_t>(1, my / 4)))
      : 1;

#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) if (nt > 1) schedule(static)
#endif
    for (size_t j = 0; j < my; ++j) {
      const size_t c0 = static_cast<size_t>(y_ptr[j] - 1);
      unsigned char* col = ptr + c0 * n_fbm;
      for (size_t r : homo_rows) {
        const unsigned char b = col[r];
        if (obs_called[b] || (wasImputed && b >= 4 && b <= 6)) {
          col[r] = na_b;
        }
      }
    }
  }

  // 3. Heterozygous calls on Y/W of heterogametic individuals
  if (doYHet && yColInd.size() > 0 && !hetero_rows.empty()) {
    const size_t my = static_cast<size_t>(yColInd.size());
    const int* y_ptr = INTEGER(yColInd);
    const bool can_par = (!do_reimpute || meth != IMP_RANDOM) && (my >= 4) &&
      (max_t > 1) && col_vec_unique(yColInd, m_fbm);
    const int nt = can_par
      ? std::min<int>(max_t, static_cast<int>(std::max<size_t>(1, my / 4)))
      : 1;

#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if (nt > 1)
#endif
    {
      std::vector<size_t> masked;
      masked.reserve(hetero_rows.size());

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (size_t j = 0; j < my; ++j) {
        const size_t c0 = static_cast<size_t>(y_ptr[j] - 1);
        unsigned char* col = ptr + c0 * n_fbm;
        masked.clear();
        for (size_t r : hetero_rows) {
          const unsigned char b = col[r];
          if (obs_het[b] || (do_reimpute && b == 5)) {
            masked.push_back(r);
          }
        }
        if (masked.empty()) continue;

        if (!do_reimpute) {
          for (size_t r : masked) {
            col[r] = na_b;
          }
        } else {
          double n_ref = 0.0;
          double n_alt = 0.0;
          for (size_t r : hetero_rows) {
            const unsigned char b = col[r];
            if (obs_called[b]) {
              if (obs_val[b] == 2.0) n_alt += 1.0;
              else if (obs_val[b] == 0.0) n_ref += 1.0;
            }
          }
          fill_haploid_cells(col, masked, n_ref, n_alt, meth, na_b);
        }
      }
    }
  }

  // 4. Heterozygous calls on MT for all individuals
  if (doMT && mtColInd.size() > 0) {
    const size_t mm = static_cast<size_t>(mtColInd.size());
    const int* mt_ptr = INTEGER(mtColInd);
    const bool can_par = (!do_reimpute || meth != IMP_RANDOM) && (mm >= 4) &&
      (max_t > 1) && col_vec_unique(mtColInd, m_fbm);
    const int nt = can_par
      ? std::min<int>(max_t, static_cast<int>(std::max<size_t>(1, mm / 4)))
      : 1;

#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if (nt > 1)
#endif
    {
      std::vector<size_t> masked;
      masked.reserve(rows.size());

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (size_t j = 0; j < mm; ++j) {
        const size_t c0 = static_cast<size_t>(mt_ptr[j] - 1);
        unsigned char* col = ptr + c0 * n_fbm;
        masked.clear();
        for (size_t r : rows) {
          const unsigned char b = col[r];
          if (obs_het[b] || (do_reimpute && b == 5)) {
            masked.push_back(r);
          }
        }
        if (masked.empty()) continue;

        if (!do_reimpute) {
          for (size_t r : masked) {
            col[r] = na_b;
          }
        } else {
          double n_ref = 0.0;
          double n_alt = 0.0;
          for (size_t r : rows) {
            const unsigned char b = col[r];
            if (obs_called[b]) {
              if (obs_val[b] == 2.0) n_alt += 1.0;
              else if (obs_val[b] == 0.0) n_ref += 1.0;
            }
          }
          fill_haploid_cells(col, masked, n_ref, n_alt, meth, na_b);
        }
      }
    }
  }
}

/******************************************************************************/
// 7. Reset stale imputed raw bytes (>= 4) to observed missing (naByte) in-place
/******************************************************************************/

// [[Rcpp::export]]
void clear_stale_imputed_bytes_cpp(Environment BM, int naByte, int ncores) {
  XPtr<FBM_RW> xp = BM["address_rw"];
  unsigned char* ptr = static_cast<unsigned char*>(xp->matrix());
  const size_t n_fbm = xp->nrow();
  const size_t m_fbm = xp->ncol();
  if (n_fbm == 0 || m_fbm == 0) return;
  if (naByte < 0 || naByte > 255) {
    stop("'naByte' must be in [0, 255]");
  }
  const unsigned char na_b = static_cast<unsigned char>(naByte);
  const int nt = (m_fbm >= 16)
    ? std::min<int>(omp_n_threads(ncores),
                    static_cast<int>(std::max<size_t>(1, m_fbm / 16)))
    : 1;

#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) if (nt > 1) schedule(static)
#endif
  for (size_t j = 0; j < m_fbm; ++j) {
    unsigned char* col = ptr + j * n_fbm;
    for (size_t i = 0; i < n_fbm; ++i) {
      if (col[i] >= 4) {
        col[i] = na_b;
      }
    }
  }
}
