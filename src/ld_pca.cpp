/******************************************************************************/

// Ancestry-adjusted linkage disequilibrium (r^2_S) for loci_ld_prune() and
// loci_ld_clump(), accounting for population structure and admixture via an
// orthonormal basis C (n x q, C^T C = I_q, first column 1 / sqrt(n)) spanning
// an intercept and principal components or ancestry proportions (Bercovich et
// al. 2025, Genetics 229(3):iyaf009), extended to missing genotypes (without
// imputation) and pseudohaploid or mixed diploid/pseudohaploid cohorts.
//
// Method:
// 1. At each locus l, fit the expected genotype dosage g_hat_{il} = c_i^T b_l
//    by least squares over all individuals O_l genotyped at locus l:
//    - complete locus (|O_l| = n): b_l = C^T g_l (no linear solve);
//    - incomplete locus (q < |O_l| < n): solve (C_{O_l}^T C_{O_l}) b_l =
//      C_{O_l}^T g_{O_l} by a q x q Cholesky decomposition cached per
//      thread by a hash of the missingness bitmask;
//    - when C_{O_l} is rank-deficient or nearly so (reciprocal condition
//      number of C_{O_l}^T C_{O_l} below 1e-10, e.g. a locus not genotyped in
//      a whole population, with near-hard ancestry proportions as covariates),
//      the fitted values are still unique: b_l is the minimum-norm solution,
//      from the pseudo-inverse of C_{O_l}^T C_{O_l} (eigenvalues below 1e-12
//      of the largest dropped, i.e. collinear directions of the basis),
//      refined twice against the residuals (iterative refinement of the
//      normal equations) so that its accuracy does not suffer from their
//      squared condition number;
//    - loci with |O_l| <= q have no estimable residuals (treated as
//      insufficient).
// 2. For a pair of estimable loci (a, b), compute r^2_S over the individuals
//    S = O_a \cap O_b genotyped at both loci, with residuals e_{il} = g_{il} -
//    c_i^T b_l and residual variance weights d_i = 1 for diploids and d_i =
//    1/2 for 0/2-coded pseudohaploids (capped at 1 when pseudohaploids are
//    present):
//    - complete pair (|O_a| = |O_b| = n): by orthogonality (C^T e_a = 0),
//      e_a^T e_b = g_a^T g_b - b_a^T b_b, requiring only the 4 bit-packed
//      popcounts per 64-bit word plus q multiply-adds, and no residual vector
//      in memory;
//    - incomplete pair (|O_a| < n or |O_b| < n): first count |S| via popcount
//      on the valid bitplanes (exiting immediately if |S| < min_shared), then
//      evaluate the sample covariance and d_i-weighted residual variances on
//      S using single-precision residual vectors cached per thread in a
//      bounded 64-byte-aligned direct-mapped cache (see LdResidCache: about
//      64 MB across all threads, but at least one slot and one scratch
//      vector per thread).

#ifndef EIGEN_DONT_PARALLELIZE
#error "EIGEN_DONT_PARALLELIZE should be defined (see src/Makevars)"
#endif

#include "ld_bitpacked.h"
#include <Eigen/Core>
#include <Eigen/Cholesky>
#include <Eigen/Eigenvalues>
#include <cstring>

/******************************************************************************/

enum LdAdjPloidyMode {
  LD_ADJ_ALL_DIPLOID = 0,
  LD_ADJ_ALL_PSEUDO = 1,
  LD_ADJ_MIXED_PSEUDO = 2
};

// Precomputed orthonormal basis C (n x q, C^T C = I_q) and per-individual
// outer products w_i = c_i c_i^T (P = q(q+1)/2 upper-triangle entries), plus
// ploidy masks for pseudohaploid variance weighting. Built once per call
// before any OpenMP parallel region.
struct LdAdjBasis {
  std::size_t n = 0;
  std::size_t nw = 0;
  uint64_t last_mask = ~uint64_t(0);
  std::size_t q = 0;
  std::size_t q2 = 0;
  LdAdjPloidyMode mode = LD_ADJ_ALL_DIPLOID;
  bool cap_at_one = false;
  bool unit_intercept = false;
  // row-major n x q2 basis rows, column sums over 0..n-1, and q x q total Gram
  // matrix C^T C (used to form A = C^T C - C_miss^T C_miss without storing an
  // O(n q^2) per-individual outer-product table)
  std::vector<double> Cr;
  std::vector<double> ctot;
  Eigen::MatrixXd gram_tot;
  // for MIXED_PSEUDO: bitplane of pseudohaploid individuals and their indices
  std::vector<uint64_t> ph_mask;
  std::vector<uint32_t> ph_list;
  // for X/Z (locus_class == 1): only homogametic pseudohaploids carry 2 copies
  // sampled independently per locus (0.5x variance scaling); heterogametic
  // individuals carry 1 copy (1.0x). Y/W/MT (locus_class >= 2) always use 1.0x.
  LdAdjPloidyMode mode_xz = LD_ADJ_ALL_DIPLOID;
  bool cap_at_one_xz = false;
  std::vector<uint64_t> ph_mask_xz;
  std::vector<uint32_t> ph_list_xz;
};

static LdAdjBasis ld_adj_make_basis(const NumericMatrix& C,
                                    const IntegerVector& ph_ind,
                                    std::size_t n,
                                    const LdSource& src) {
  if (static_cast<std::size_t>(C.nrow()) != n || C.ncol() < 1) {
    Rcpp::stop("C should have n rows and at least one column.");
  }
  if (ph_ind.size() != 0 && static_cast<std::size_t>(ph_ind.size()) != n) {
    Rcpp::stop("ph_ind should be empty or have one value per individual.");
  }
  LdAdjBasis B;
  B.n = n;
  B.nw = (n + 63) / 64;
  B.last_mask = (n % 64 == 0) ? ~uint64_t(0) :
    ((uint64_t(1) << (n % 64)) - 1);
  B.q = static_cast<std::size_t>(C.ncol());
  B.q2 = (B.q + 1) / 2 * 2;

  B.Cr.assign(n * B.q2, 0.0);
  B.ctot.assign(B.q2, 0.0);
  B.gram_tot.setZero(B.q, B.q);

  const double* p_C = C.begin();
  // Detect whether column 0 is the unit-norm intercept 1 / sqrt(n) (always
  // true from ld_pca_basis()), and if so re-orthogonalize columns 1..q-1 in
  // 256-row blocks to eliminate O(n * eps) QR drift at large sample sizes.
  const double c0 = (n > 0) ? (1.0 / std::sqrt(static_cast<double>(n))) : 0.0;
  bool unit_ic = (n > 0);
  if (unit_ic) {
    const double tol = 1e-11 * c0;
    for (std::size_t i = 0; i < n; i++) {
      if (std::fabs(p_C[i] - c0) > tol) {
        unit_ic = false;
        break;
      }
    }
  }
  B.unit_intercept = unit_ic;

  for (std::size_t i = 0; i < n; i++) {
    double* ci = B.Cr.data() + i * B.q2;
    ci[0] = unit_ic ? c0 : p_C[i];
    for (std::size_t a = 1; a < B.q; a++) {
      ci[a] = p_C[i + a * n];
    }
  }
  if (unit_ic && B.q > 1) {
    auto blocked_dot = [&](std::size_t col_x, std::size_t col_y) {
      double tot = 0.0;
      std::size_t i = 0;
      while (i < n) {
        const std::size_t i_end = std::min(n, i + std::size_t(256));
        double blk = 0.0;
        for (; i < i_end; i++) {
          const double* ci = B.Cr.data() + i * B.q2;
          blk += ci[col_x] * ci[col_y];
        }
        tot += blk;
      }
      return tot;
    };
    for (std::size_t a = 1; a < B.q; a++) {
      for (std::size_t prev = 0; prev < a; prev++) {
        const double proj = blocked_dot(prev, a);
        for (std::size_t i = 0; i < n; i++) {
          double* ci = B.Cr.data() + i * B.q2;
          ci[a] -= proj * ci[prev];
        }
      }
      const double nsq = blocked_dot(a, a);
      if (nsq > 0.0) {
        const double inv_norm = 1.0 / std::sqrt(nsq);
        for (std::size_t i = 0; i < n; i++) {
          B.Cr[i * B.q2 + a] *= inv_norm;
        }
      }
    }
  }

  // Accumulate ctot and the q x q total Gram matrix in 256-row blocks to keep
  // summation drift O(sqrt(n) * eps) with O(q^2) memory instead of O(n * q^2).
  using RowMatMap = Eigen::Map<
    const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>,
    0, Eigen::OuterStride<>>;
  std::vector<double> c_blk(B.q2, 0.0);
  std::size_t i = 0;
  while (i < n) {
    const std::size_t i_end = std::min(n, i + std::size_t(256));
    const std::size_t blk_rows = i_end - i;
    RowMatMap blk_map(B.Cr.data() + i * B.q2,
                      static_cast<Eigen::Index>(blk_rows),
                      static_cast<Eigen::Index>(B.q),
                      Eigen::OuterStride<>(static_cast<Eigen::Index>(B.q2)));
    B.gram_tot.noalias() += blk_map.transpose() * blk_map;
    std::fill(c_blk.begin(), c_blk.end(), 0.0);
    for (; i < i_end; i++) {
      const double* ci = B.Cr.data() + i * B.q2;
      for (std::size_t a = 0; a < B.q; a++) {
        c_blk[a] += ci[a];
      }
    }
    for (std::size_t a = 0; a < B.q; a++) B.ctot[a] += c_blk[a];
  }
  for (std::size_t a = 0; a < B.q; a++) {
    for (std::size_t b = 0; b < a; b++) {
      B.gram_tot(a, b) = B.gram_tot(b, a);
    }
  }
  if (unit_ic) {
    B.ctot[0] = std::sqrt(static_cast<double>(n));
  }

  if (ph_ind.size() == 0 || n == 0) {
    B.mode = LD_ADJ_ALL_DIPLOID;
    B.cap_at_one = false;
  } else {
    const int* p_ph = ph_ind.begin();
    std::size_t n_ph = 0;
    B.ph_mask.assign(B.nw, 0);
    for (std::size_t i = 0; i < n; i++) {
      if (p_ph[i] != 0) {
        n_ph++;
        B.ph_mask[i >> 6] |= (uint64_t(1) << (i & 63u));
        B.ph_list.push_back(static_cast<uint32_t>(i));
      }
    }
    if (n_ph == 0) {
      B.mode = LD_ADJ_ALL_DIPLOID;
      B.cap_at_one = false;
      B.ph_mask.clear();
    } else if (n_ph == n) {
      B.mode = LD_ADJ_ALL_PSEUDO;
      B.cap_at_one = true;
      B.ph_mask.clear();
      B.ph_list.clear();
    } else {
      B.mode = LD_ADJ_MIXED_PSEUDO;
      B.cap_at_one = true;
    }
    // Build X/Z homogametic-pseudohaploid mask directly from ph_ind and
    // src.indiv_class_mode (independent of B.ph_mask which is cleared when
    // n_ph == n).
    if (n_ph > 0 && !src.indiv_class_mode.empty()) {
      const uint8_t* mode_xz = src.indiv_class_mode.data() + n;
      std::size_t n_elig_xz = 0, n_homo_ph = 0;
      B.ph_mask_xz.assign(B.nw, 0);
      for (std::size_t i = 0; i < n; i++) {
        if (mode_xz[i] != 0) n_elig_xz++;
        if (p_ph[i] != 0 && mode_xz[i] == 1) {
          n_homo_ph++;
          B.ph_mask_xz[i >> 6] |= (uint64_t(1) << (i & 63u));
          B.ph_list_xz.push_back(static_cast<uint32_t>(i));
        }
      }
      if (n_homo_ph == 0) {
        B.mode_xz = LD_ADJ_ALL_DIPLOID;
        B.cap_at_one_xz = false;
        B.ph_mask_xz.clear();
        B.ph_list_xz.clear();
      } else if (n_homo_ph == n_elig_xz) {
        B.mode_xz = LD_ADJ_ALL_PSEUDO;
        B.cap_at_one_xz = true;
        B.ph_mask_xz.clear();
        B.ph_list_xz.clear();
      } else {
        B.mode_xz = LD_ADJ_MIXED_PSEUDO;
        B.cap_at_one_xz = true;
      }
    }
  }
  return B;
}

/******************************************************************************/

// Exact mean-centred cross-product (n * sxy - sa * sb) / n in 64-bit
// integers, so that mean cancellation never suffers O(n^2 * eps)
// floating-point loss on complete loci. The genotypes are 0, 1 or 2, so
// sxy <= 4 n and sa, sb <= 2 n: both products are at most 4 n^2, which is
// exact in int64_t up to n of about 1.5e9 individuals (ISO C++ has no 128-bit
// integers: __int128 gives a -Wpedantic warning, which R CMD check reports).
static inline double ld_exact_centered_num(int64_t n, int64_t sxy,
                                           int64_t sa, int64_t sb) {
  const int64_t num = n * sxy - sa * sb;
  return static_cast<double>(num) / static_cast<double>(n);
}

// Register-blocked row sums over individuals listed in idx (as in
// grm_loci_lsq_cpp() in gt_grm_plink.cpp), accumulated in 256-row chunks.
template <int NB>
static inline void ld_lsq_block_sums(const uint32_t* idx, std::size_t n_idx,
                                     const double* M, std::size_t stride,
                                     std::size_t k0, double* __restrict out) {
  double total[NB];
  for (int k = 0; k < NB; k++) total[k] = 0.0;
  std::size_t j = 0;
  while (j < n_idx) {
    const std::size_t j_end = std::min(n_idx, j + std::size_t(256));
    double s[NB];
    for (int k = 0; k < NB; k++) s[k] = 0.0;
    for (; j < j_end; j++) {
      const double* __restrict r =
        M + static_cast<std::size_t>(idx[j]) * stride + k0;
#if defined(__GNUC__) && !defined(__clang__)
      #pragma GCC unroll 8
#endif
      for (int k = 0; k < NB; k++) s[k] += r[k];
    }
    for (int k = 0; k < NB; k++) total[k] += s[k];
  }
  for (int k = 0; k < NB; k++) out[k0 + k] = total[k];
}

static inline void ld_lsq_sum_rows(const uint64_t* mask, std::size_t nw,
                                   const double* M, std::size_t stride,
                                   std::size_t len, uint32_t* idx,
                                   double* __restrict out) {
  std::size_t n_idx = 0;
  for (std::size_t w = 0; w < nw; w++) {
    uint64_t bits = mask[w];
    while (bits) {
      idx[n_idx++] = static_cast<uint32_t>(
        64 * w + static_cast<std::size_t>(__builtin_ctzll(bits)));
      bits &= bits - 1;
    }
  }
  std::size_t k0 = 0;
  for (; k0 + 8 <= len; k0 += 8) {
    ld_lsq_block_sums<8>(idx, n_idx, M, stride, k0, out);
  }
  if (k0 + 4 <= len) {
    ld_lsq_block_sums<4>(idx, n_idx, M, stride, k0, out);
    k0 += 4;
  }
  if (k0 + 2 <= len) {
    ld_lsq_block_sums<2>(idx, n_idx, M, stride, k0, out);
  }
}

// Sum rows of Cr over any 0/1 bitplane (complete or incomplete: missing
// genotypes have 0 bits in ge1 and eq2), summing the complement and
// subtracting from ctot whenever more than half of the bits are set.
static inline void ld_sum_plane(const uint64_t* plane, int64_t count,
                                const LdAdjBasis& B, uint32_t* idx,
                                uint64_t* inv_buf, double* __restrict out) {
  if (count == 0) {
    std::fill(out, out + B.q2, 0.0);
    return;
  }
  if (2 * static_cast<std::size_t>(count) <= B.n) {
    ld_lsq_sum_rows(plane, B.nw, B.Cr.data(), B.q2, B.q2, idx, out);
  } else {
    for (std::size_t w = 0; w + 1 < B.nw; w++) inv_buf[w] = ~plane[w];
    if (B.nw > 0) inv_buf[B.nw - 1] = (~plane[B.nw - 1]) & B.last_mask;
    ld_lsq_sum_rows(inv_buf, B.nw, B.Cr.data(), B.q2, B.q2, idx, out);
    for (std::size_t a = 0; a < B.q; a++) out[a] = B.ctot[a] - out[a];
  }
}

// Form C_sub^T C_sub over the individuals selected by `mask` using a 64-row
// L1 tile of `B.Cr` (avoids storing an O(n * q^2) outer-product matrix).
static inline void ld_lsq_gram_rows(const uint64_t* mask, std::size_t nw,
                                    const LdAdjBasis& B, uint32_t* idx,
                                    Eigen::MatrixXd& tile,
                                    Eigen::MatrixXd& out) {
  std::size_t n_idx = 0;
  for (std::size_t w = 0; w < nw; w++) {
    uint64_t bits = mask[w];
    while (bits) {
      idx[n_idx++] = static_cast<uint32_t>(
        64 * w + static_cast<std::size_t>(__builtin_ctzll(bits)));
      bits &= bits - 1;
    }
  }
  const std::size_t q = B.q;
  const std::size_t q2 = B.q2;
  const double* Cr = B.Cr.data();
  out.setZero(static_cast<Eigen::Index>(q), static_cast<Eigen::Index>(q));
  std::size_t j = 0;
  while (j < n_idx) {
    const std::size_t chunk = std::min<std::size_t>(64, n_idx - j);
    for (std::size_t r = 0; r < chunk; r++) {
      const double* ci = Cr + static_cast<std::size_t>(idx[j + r]) * q2;
      for (std::size_t a = 0; a < q; a++) {
        tile(static_cast<Eigen::Index>(r), static_cast<Eigen::Index>(a)) = ci[a];
      }
    }
    auto top = tile.topRows(static_cast<Eigen::Index>(chunk));
    out.noalias() += top.transpose() * top;
    j += chunk;
  }
}

static inline std::size_t ld_lsq_cache_slots(std::size_t q, std::size_t nw,
                                             std::size_t m) {
  const std::size_t slot_bytes = 8 * (q * q + nw) + 64;
  std::size_t slots = 1024;
  while (slots > 16 &&
         (slots * slot_bytes > (std::size_t(4) << 20) || slots / 2 >= m)) {
    slots /= 2;
  }
  return slots;
}

static inline std::size_t ld_lsq_slot(const uint64_t* mask, std::size_t nw,
                                      std::size_t slots) {
  uint64_t h = 0;
  for (std::size_t w = 0; w < nw; w++) {
    uint64_t z = (h ^ mask[w]) + 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    h = z ^ (z >> 31);
  }
  return static_cast<std::size_t>(h & (slots - 1));
}

// Fast reciprocal condition check for A = L L^T (same bound and fallback to
// Eigen::LLT::rcond() as grm_lsq_solvable() in gt_grm_plink.cpp).
static bool ld_lsq_solvable(const Eigen::LLT<Eigen::MatrixXd>& llt,
                            const Eigen::MatrixXd& A, double tol,
                            double* Linv) {
  if (llt.info() != Eigen::Success) return false;
  const Eigen::Index q = A.rows();
  double norm_a = 0.0;
  for (Eigen::Index j = 0; j < q; j++) {
    double col = 0.0;
    for (Eigen::Index i = 0; i < q; i++) col += std::abs(A(i, j));
    norm_a = std::max(norm_a, col);
  }
  const Eigen::MatrixXd& L = llt.matrixLLT();
  for (Eigen::Index j = 0; j < q; j++) {
    double* x = Linv + j * q;
    for (Eigen::Index i = 0; i < j; i++) x[i] = 0.0;
    for (Eigen::Index i = j; i < q; i++) {
      double sum = (i == j) ? 1.0 : 0.0;
      for (Eigen::Index k = j; k < i; k++) sum -= L(i, k) * x[k];
      x[i] = sum / L(i, i);
    }
  }
  double norm_1 = 0.0, norm_inf = 0.0;
  for (Eigen::Index j = 0; j < q; j++) {
    double col = 0.0, row = 0.0;
    for (Eigen::Index i = 0; i < q; i++) {
      col += std::abs(Linv[i + j * q]);
      row += std::abs(Linv[j + i * q]);
    }
    norm_1 = std::max(norm_1, col);
    norm_inf = std::max(norm_inf, row);
  }
  if (1.0 / (norm_a * norm_1 * norm_inf) >= 100.0 * tol) return true;
  return llt.rcond() >= tol;
}

/**
 * @brief Pseudo-inverse of a rank-deficient (or nearly so) subset Gram matrix.
 *
 * @details A = C_O^T C_O is symmetric positive semi-definite; its eigenvalues
 *   below 1e-12 of the largest (directions along which the basis varies by
 *   less than about 1e-6 of its largest spread over the genotyped
 *   individuals) are dropped, as collinear directions. b = P C_O^T g is then
 *   the minimum-norm least-squares solution, and C_O b the least-squares
 *   fitted values (see ld_lsq_refine() for their accuracy). lm() drops
 *   columns with a tolerance relative to each column's own norm, so it can
 *   keep (or drop) nearly collinear directions that this does not.
 *
 * @return false if the eigendecomposition fails (the locus is then treated
 *   as not estimable)
 */
static bool ld_lsq_pinv(const Eigen::MatrixXd& A,
                        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>& eig,
                        Eigen::MatrixXd& P) {
  eig.compute(A);
  if (eig.info() != Eigen::Success) return false;
  // (eigenvalues in increasing order)
  const Eigen::VectorXd& lam = eig.eigenvalues();
  const Eigen::MatrixXd& V = eig.eigenvectors();
  const Eigen::Index q = A.rows();
  const double tol = 1e-12 * lam(q - 1);
  P.setZero(q, q);
  for (Eigen::Index k = 0; k < q; k++) {
    if (lam(k) > tol) {
      P.noalias() += (V.col(k) / lam(k)) * V.col(k).transpose();
    }
  }
  return true;
}

/**
 * @brief Iterative refinement of a least-squares solution b from the
 *   pseudo-inverse P of the normal equations (see ld_lsq_pinv()).
 *
 * @details b += P C_O^T (g_O - C_O b), with the residuals computed from the
 *   genotypes (bitplanes) and the basis rows. Solving the normal equations
 *   loses accuracy with the square of the condition number of C_O (up to
 *   1e12 for the systems that fail the Cholesky check but keep all their
 *   eigenvalues: residuals off by up to 1e-4); each step divides the error by
 *   about 1 / (eps cond(A)), down to the accuracy of a QR solve. One pass
 *   over the genotyped individuals per step, for these loci only.
 */
static void ld_lsq_refine(const uint64_t* valid, const uint64_t* ge1,
                          const uint64_t* eq2, const LdAdjBasis& B,
                          const Eigen::MatrixXd& P, double* beta,
                          Eigen::VectorXd& s_vec, Eigen::VectorXd& d_vec) {
  const std::size_t q = B.q;
  const std::size_t q2 = B.q2;
  const double* Cr = B.Cr.data();
  for (int step = 0; step < 2; step++) {
    // s = C_O^T (g_O - C_O b)
    s_vec.setZero();
    for (std::size_t w = 0; w < B.nw; w++) {
      uint64_t bits = valid[w];
      while (bits) {
        const unsigned sh = static_cast<unsigned>(__builtin_ctzll(bits));
        bits &= bits - 1;
        const std::size_t i = 64 * w + sh;
        const double g = static_cast<double>(((ge1[w] >> sh) & 1ULL) +
                                             ((eq2[w] >> sh) & 1ULL));
        const double* ci = Cr + i * q2;
        double pred = 0.0;
        for (std::size_t a = 0; a < q; a++) pred += ci[a] * beta[a];
        const double r = g - pred;
        for (std::size_t a = 0; a < q; a++) {
          s_vec(static_cast<Eigen::Index>(a)) += ci[a] * r;
        }
      }
    }
    // b += P s
    d_vec.noalias() = P * s_vec;
    for (std::size_t a = 0; a < q; a++) {
      beta[a] += d_vec(static_cast<Eigen::Index>(a));
    }
  }
}

// Per-thread scratch buffers and direct-mapped Cholesky cache for solving
// per-locus regressions on incomplete loci (allocated outside OpenMP, except
// the q x q pseudo-inverses, sized the first time a slot needs one). The
// state of a cache slot is 0 (empty), 1 (Cholesky factor), 2 (pseudo-inverse
// of a rank-deficient system, in cache_pinv) or 3 (not estimable).
struct LdLsqSolver {
  std::size_t cache_slots = 16;
  std::vector<uint64_t> mask_buf;
  std::vector<uint32_t> idx;
  std::vector<double> rhs1, rhs2, Linv;
  Eigen::MatrixXd tile, gram_sub, A;
  Eigen::VectorXd rhs_vec, beta_vec;
  std::vector<uint64_t> cache_mask;
  std::vector<unsigned char> cache_state;
  std::vector<Eigen::LLT<Eigen::MatrixXd>> cache_llt;
  std::vector<Eigen::MatrixXd> cache_pinv;
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig;

  LdLsqSolver(const LdAdjBasis& B, std::size_t m_hint)
    : cache_slots(ld_lsq_cache_slots(B.q, B.nw, std::max<std::size_t>(1, m_hint))),
      mask_buf(B.nw, 0),
      idx(64 * std::max<std::size_t>(1, B.nw)),
      rhs1(B.q2, 0.0),
      rhs2(B.q2, 0.0),
      Linv(B.q * B.q, 0.0),
      tile(64, B.q),
      gram_sub(B.q, B.q),
      A(B.q, B.q),
      rhs_vec(B.q),
      beta_vec(B.q),
      cache_mask(cache_slots * B.nw, 0),
      cache_state(cache_slots, 0),
      cache_llt(cache_slots, Eigen::LLT<Eigen::MatrixXd>(B.q)),
      cache_pinv(cache_slots),
      eig(static_cast<Eigen::Index>(B.q)) {}
};

/******************************************************************************/

// Packed loci with per-locus OLS coefficients beta (q doubles per slot),
// precomputed complete-locus denominator var_complete, and estimability flag.
template <bool Ring>
struct LdAdjPlanesT {
  std::size_t nw = 0;
  std::size_t q = 0;
  std::size_t mask = 0;
  // 0-based start of this chromosome in src.cols, so l0 + k is a globally
  // unique tag across all chromosomes in a pruning or clumping call
  std::size_t l0 = 0;
  std::vector<uint64_t> planes;
  std::vector<int64_t> n_valid, sum, ssq;
  std::vector<double> beta;
  std::vector<double> var_complete;
  std::vector<unsigned char> estimable;
  // non-empty only when B.mode != LD_ADJ_ALL_DIPLOID && !src.locus_class.empty():
  // 0 = auto/PAR, 1 = X/Z, 2/3 = Y/W/MT
  std::vector<uint8_t> locus_class;

  std::size_t slot(std::size_t k) const {
    return Ring ? (k & mask) : k;
  }
  const uint64_t* slot_planes(std::size_t s) const {
    return planes.data() + s * 3 * nw;
  }
  const double* slot_beta(std::size_t s) const {
    return beta.data() + s * q;
  }
};
typedef LdAdjPlanesT<false> LdAdjPlanes;
typedef LdAdjPlanesT<true> LdAdjRing;

/**
 * @brief Pack one locus and solve its structure regression b_l over its
 *   observed individuals.
 */
static void ld_adj_pack_locus(const LdSource& src, std::size_t l_global,
                              const LdAdjBasis& B, LdLsqSolver& solver,
                              uint64_t* valid, int64_t& n_valid_out,
                              int64_t& sum_out, int64_t& ssq_out,
                              double* beta_out, double& var_complete_out,
                              unsigned char& estimable_out) {
  const std::size_t nw = B.nw;
  const std::size_t n = B.n;
  const std::size_t q = B.q;
  ld_pack_locus(src, l_global, nw, valid, n_valid_out, sum_out, ssq_out);

  if (n_valid_out <= static_cast<int64_t>(q)) {
    std::fill(beta_out, beta_out + q, 0.0);
    var_complete_out = 0.0;
    estimable_out = 0;
    return;
  }

  const uint64_t* ge1 = valid + nw;
  const uint64_t* eq2 = valid + 2 * nw;
  const int64_t n_ge1 = (3 * sum_out - ssq_out) / 2;
  const int64_t n_eq2 = (ssq_out - sum_out) / 2;

  if (n_valid_out == static_cast<int64_t>(n)) {
    // Complete locus: C^T C = I_q, so b_l = C^T g_l directly.
    ld_sum_plane(ge1, n_ge1, B, solver.idx.data(),
                 solver.mask_buf.data(), solver.rhs1.data());
    ld_sum_plane(eq2, n_eq2, B, solver.idx.data(),
                 solver.mask_buf.data(), solver.rhs2.data());
    double sse = 0.0;
    if (B.unit_intercept) {
      beta_out[0] =
        static_cast<double>(sum_out) / std::sqrt(static_cast<double>(n));
      double b2_rest = 0.0;
      for (std::size_t a = 1; a < q; a++) {
        const double bk = solver.rhs1[a] + solver.rhs2[a];
        beta_out[a] = bk;
        b2_rest += bk * bk;
      }
      sse = ld_exact_centered_num(static_cast<int64_t>(n), ssq_out,
                                  sum_out, sum_out) - b2_rest;
    } else {
      double b2 = 0.0;
      for (std::size_t a = 0; a < q; a++) {
        const double bk = solver.rhs1[a] + solver.rhs2[a];
        beta_out[a] = bk;
        b2 += bk * bk;
      }
      sse = static_cast<double>(ssq_out) - b2;
    }
    estimable_out = 1;
    // the cutoff applies to the weighted variance, as for incomplete loci
    // (ld_r2()); the weighted variance is at most sse, so a locus with sse
    // under the cutoff has no variance in any mode
    const double zero_tol = 1e-11 * static_cast<double>(n);
    const uint8_t cls = src.locus_class.empty() ? 0 : src.locus_class[l_global];
    const LdAdjPloidyMode eff_mode = (cls == 0) ? B.mode :
      ((cls == 1) ? B.mode_xz : LD_ADJ_ALL_DIPLOID);
    if (sse <= zero_tol) {
      var_complete_out = 0.0;
    } else if (eff_mode == LD_ADJ_ALL_DIPLOID) {
      var_complete_out = sse;
    } else if (eff_mode == LD_ADJ_ALL_PSEUDO) {
      const double vc = 0.5 * sse;
      var_complete_out = (vc <= zero_tol) ? 0.0 : vc;
    } else {
      const std::vector<uint32_t>& eff_ph_list =
        (cls == 0) ? B.ph_list : B.ph_list_xz;
      const double* Cr = B.Cr.data();
      const std::size_t q2 = B.q2;
      double sse_ph = 0.0;
      for (uint32_t idx : eff_ph_list) {
        const std::size_t w = idx >> 6;
        const unsigned sh = idx & 63u;
        const double g = static_cast<double>(((ge1[w] >> sh) & 1ULL) +
                                             ((eq2[w] >> sh) & 1ULL));
        const double* ci = Cr + static_cast<std::size_t>(idx) * q2;
        double pred = 0.0;
        for (std::size_t a = 0; a < q; a++) pred += ci[a] * beta_out[a];
        const double diff = g - pred;
        sse_ph += diff * diff;
      }
      const double vc = sse - 0.5 * sse_ph;
      var_complete_out = (vc <= zero_tol) ? 0.0 : vc;
    }
    return;
  }

  // Incomplete locus (q < n_valid < n): cached q x q Cholesky solve.
  uint64_t* miss = solver.mask_buf.data();
  for (std::size_t w = 0; w + 1 < nw; w++) miss[w] = ~valid[w];
  miss[nw - 1] = (~valid[nw - 1]) & B.last_mask;

  const std::size_t slot = ld_lsq_slot(miss, nw, solver.cache_slots);
  uint64_t* cmask = solver.cache_mask.data() + slot * nw;
  if (solver.cache_state[slot] == 0 ||
      std::memcmp(cmask, miss, nw * sizeof(uint64_t)) != 0) {
    std::memcpy(cmask, miss, nw * sizeof(uint64_t));
    const int64_t n_miss = static_cast<int64_t>(n) - n_valid_out;
    if (n_miss <= n_valid_out) {
      ld_lsq_gram_rows(miss, nw, B, solver.idx.data(), solver.tile,
                       solver.gram_sub);
      solver.A.noalias() = B.gram_tot - solver.gram_sub;
    } else {
      ld_lsq_gram_rows(valid, nw, B, solver.idx.data(), solver.tile,
                       solver.gram_sub);
      solver.A = solver.gram_sub;
    }
    for (std::size_t a = 0; a < q; a++) {
      for (std::size_t b = 0; b < a; b++) {
        solver.A(a, b) = solver.A(b, a);
      }
    }
    solver.cache_llt[slot].compute(solver.A);
    const bool ok = ld_lsq_solvable(solver.cache_llt[slot], solver.A, 1e-10,
                                    solver.Linv.data());
    if (ok) {
      solver.cache_state[slot] = 1;
    } else {
      // rank-deficient or ill-conditioned: the pseudo-inverse still gives
      // the unique least-squares fitted values (see ld_lsq_pinv())
      const bool ok_pinv =
        ld_lsq_pinv(solver.A, solver.eig, solver.cache_pinv[slot]);
      solver.cache_state[slot] = ok_pinv ? 2 : 3;
    }
  }

  if (solver.cache_state[slot] == 3) {
    std::fill(beta_out, beta_out + q, 0.0);
    var_complete_out = 0.0;
    estimable_out = 0;
    return;
  }

  ld_sum_plane(ge1, n_ge1, B, solver.idx.data(),
               solver.mask_buf.data(), solver.rhs1.data());
  ld_sum_plane(eq2, n_eq2, B, solver.idx.data(),
               solver.mask_buf.data(), solver.rhs2.data());
  for (std::size_t a = 0; a < q; a++) {
    solver.rhs_vec(a) = solver.rhs1[a] + solver.rhs2[a];
  }
  if (solver.cache_state[slot] == 1) {
    solver.beta_vec = solver.cache_llt[slot].solve(solver.rhs_vec);
    for (std::size_t a = 0; a < q; a++) beta_out[a] = solver.beta_vec(a);
  } else {
    solver.beta_vec.noalias() = solver.cache_pinv[slot] * solver.rhs_vec;
    for (std::size_t a = 0; a < q; a++) beta_out[a] = solver.beta_vec(a);
    ld_lsq_refine(valid, ge1, eq2, B, solver.cache_pinv[slot], beta_out,
                  solver.rhs_vec, solver.beta_vec);
  }
  var_complete_out = 0.0;
  estimable_out = 1;
}

static LdAdjPlanes ld_adj_pack(const LdSource& src, const LdAdjBasis& B,
                               std::size_t l0, std::size_t m,
                               std::vector<LdLsqSolver>& solvers,
                               int ncores) {
  LdAdjPlanes lp;
  lp.nw = B.nw;
  lp.q = B.q;
  lp.l0 = l0;
  lp.planes.assign(m * 3 * lp.nw, 0);
  lp.n_valid.assign(m, 0);
  lp.sum.assign(m, 0);
  lp.ssq.assign(m, 0);
  lp.beta.assign(m * lp.q, 0.0);
  lp.var_complete.assign(m, 0.0);
  lp.estimable.assign(m, 0);
  const bool track_cls =
    (B.mode != LD_ADJ_ALL_DIPLOID) && !src.locus_class.empty();
  if (track_cls) lp.locus_class.assign(m, 0);
  const std::size_t nw = lp.nw;
  const std::size_t q = lp.q;
  #pragma omp parallel num_threads(ncores)
  {
#ifdef _OPENMP
    LdLsqSolver& solver = solvers[omp_get_thread_num()];
#else
    LdLsqSolver& solver = solvers[0];
#endif
    #pragma omp for schedule(dynamic, 256)
    for (std::size_t l = 0; l < m; l++) {
      ld_adj_pack_locus(src, l0 + l, B, solver,
                        lp.planes.data() + l * 3 * nw,
                        lp.n_valid[l], lp.sum[l], lp.ssq[l],
                        lp.beta.data() + l * q, lp.var_complete[l],
                        lp.estimable[l]);
      if (track_cls) lp.locus_class[l] = src.locus_class[l0 + l];
    }
  }
  return lp;
}

/******************************************************************************/

// Materialise single-precision residuals e_i = g_i - c_i^T b_l (0.0f where
// missing) for one packed slot into a 64-byte-aligned buffer.
template <bool Ring>
static inline void ld_adj_fill_residuals(const LdAdjPlanesT<Ring>& lp,
                                         std::size_t s, const LdAdjBasis& B,
                                         float* __restrict e_out,
                                         double& sum_out, double& ssq_out) {
  const std::size_t n = B.n;
  const std::size_t nw = B.nw;
  const std::size_t q = B.q;
  const std::size_t q2 = B.q2;
  const uint64_t* valid = lp.slot_planes(s);
  const uint64_t* ge1 = valid + nw;
  const uint64_t* eq2 = valid + 2 * nw;
  const double* beta = lp.slot_beta(s);
  const double* Cr = B.Cr.data();
  double sum_e = 0.0, ssq_e = 0.0;

  for (std::size_t w = 0; w < nw; w++) {
    const std::size_t i0 = w * 64;
    const std::size_t i1 = std::min(n, i0 + 64);
    const uint64_t v = valid[w];
    if (v == 0) {
      std::fill(e_out + i0, e_out + i1, 0.0f);
      continue;
    }
    const uint64_t a1 = ge1[w];
    const uint64_t a2 = eq2[w];
    for (std::size_t i = i0; i < i1; i++) {
      const unsigned sh = static_cast<unsigned>(i - i0);
      const uint64_t vm = (v >> sh) & 1ULL;
      if (!vm) {
        e_out[i] = 0.0f;
        continue;
      }
      const double g = static_cast<double>(((a1 >> sh) & 1ULL) +
                                           ((a2 >> sh) & 1ULL));
      const double* ci = Cr + i * q2;
      double pred = 0.0;
      for (std::size_t a = 0; a < q; a++) pred += ci[a] * beta[a];
      const float ef = static_cast<float>(g - pred);
      e_out[i] = ef;
      const double ed = static_cast<double>(ef);
      sum_e += ed;
      ssq_e += ed * ed;
    }
  }
  sum_out = sum_e;
  ssq_out = ssq_e;
}

// Per-thread 64-byte-aligned direct-mapped cache of single-precision residual
// vectors (plus one dedicated scratch vector so the two loci of a pair can
// never alias the same buffer). The slots of all threads share 64 MB, but
// each thread keeps at least one slot and the scratch vector, so the total
// exceeds 64 MB when 8 n bytes times the number of threads does (128 MB at
// n = 1e6 on 16 threads). Allocated on construction, or later by
// ensure_allocated() when `allocate` is false: the paths that pack whole
// chromosomes first (clumping of large chromosomes, pruning without
// by_chrom) call it only when a packed locus is incomplete; those that pack
// loci on the fly (pruning in windows, clumping of small chromosomes in
// parallel) allocate up front.
struct LdResidCache {
  std::size_t n_stride = 0;
  std::size_t slots = 1;
  std::size_t mask = 0;
  std::vector<float> raw;
  std::vector<int64_t> tags;
  std::vector<double> slot_sum;
  std::vector<double> slot_ssq;
  int64_t scratch_tag = -1;
  double scratch_sum = 0.0;
  double scratch_ssq = 0.0;

  LdResidCache(std::size_t n, std::size_t max_needed, int ncores,
               bool allocate = true) {
    // multiple of 16 floats (64 bytes) so every slot is 64-byte aligned
    n_stride = ((n + 15) / 16) * 16;
    if (n_stride == 0) n_stride = 16;
    const std::size_t budget_per_thread =
      (std::size_t(64) << 20) /
      static_cast<std::size_t>(std::max(ncores, 1));
    const std::size_t vec_bytes = n_stride * sizeof(float);
    // Account for the +1 dedicated scratch vector, with slots down to 1 (the
    // floor of one slot and the scratch vector can exceed the per-thread
    // share at large n).
    const std::size_t max_vecs = budget_per_thread / vec_bytes;
    const std::size_t max_slots = (max_vecs > 1) ? (max_vecs - 1) : 1;
    const std::size_t target = std::min<std::size_t>(
      std::max<std::size_t>(1, max_needed),
      std::min<std::size_t>(2048, max_slots));
    slots = 1;
    while (slots * 2 <= target) slots *= 2;
    mask = slots - 1;
    if (allocate) ensure_allocated();
  }

  void ensure_allocated() {
    if (raw.empty()) {
      raw.assign((slots + 1) * n_stride + 16, 0.0f);
      tags.assign(slots, -1);
      slot_sum.assign(slots, 0.0);
      slot_ssq.assign(slots, 0.0);
      scratch_tag = -1;
      scratch_sum = 0.0;
      scratch_ssq = 0.0;
    }
  }

  float* base_ptr() {
    const std::uintptr_t addr =
      (reinterpret_cast<std::uintptr_t>(raw.data()) + 63u) &
      ~std::uintptr_t(63u);
    return reinterpret_cast<float*>(addr);
  }
  float* slot_ptr(std::size_t c) { return base_ptr() + c * n_stride; }
  float* scratch_ptr() { return base_ptr() + slots * n_stride; }

  template <bool Ring>
  void get_pair(const LdAdjPlanesT<Ring>& lp, std::size_t ka, std::size_t sa,
                std::size_t kb, std::size_t sb, const LdAdjBasis& B,
                bool b_in_scratch, const float*& ea, const float*& eb,
                double& sum_a, double& ssq_a, double& sum_b, double& ssq_b) {
    const int64_t ga = static_cast<int64_t>(lp.l0 + ka);
    const int64_t gb = static_cast<int64_t>(lp.l0 + kb);
    const std::size_t ca = static_cast<std::size_t>(ga) & mask;
    float* pa = slot_ptr(ca);
    if (tags[ca] != ga) {
      ld_adj_fill_residuals(lp, sa, B, pa, slot_sum[ca], slot_ssq[ca]);
      tags[ca] = ga;
    }
    ea = pa;
    sum_a = slot_sum[ca];
    ssq_a = slot_ssq[ca];

    const std::size_t cb = static_cast<std::size_t>(gb) & mask;
    if (b_in_scratch || cb == ca) {
      float* pb = scratch_ptr();
      if (scratch_tag != gb) {
        ld_adj_fill_residuals(lp, sb, B, pb, scratch_sum, scratch_ssq);
        scratch_tag = gb;
      }
      eb = pb;
      sum_b = scratch_sum;
      ssq_b = scratch_ssq;
    } else {
      float* pb = slot_ptr(cb);
      if (tags[cb] != gb) {
        ld_adj_fill_residuals(lp, sb, B, pb, slot_sum[cb], slot_ssq[cb]);
        tags[cb] = gb;
      }
      eb = pb;
      sum_b = slot_sum[cb];
      ssq_b = slot_ssq[cb];
    }
  }
};

/******************************************************************************/

// Thread-local view connecting shared/ring LdAdjPlanesT with the basis,
// residual cache, and min_shared threshold so ld_prune_body() and
// ld_clump_locus() work unmodified.
template <bool Ring, bool ClumpScratch>
struct LdAdjView {
  const LdAdjPlanesT<Ring>& lp;
  const LdAdjBasis& basis;
  LdResidCache* rcache;
  int64_t min_shared;
  const std::vector<int64_t>& n_valid;
  const std::vector<int64_t>& sum;
  const std::vector<int64_t>& ssq;

  LdAdjView(const LdAdjPlanesT<Ring>& lp_, const LdAdjBasis& basis_,
            LdResidCache* rcache_, int64_t min_shared_)
    : lp(lp_), basis(basis_), rcache(rcache_), min_shared(min_shared_),
      n_valid(lp_.n_valid), sum(lp_.sum), ssq(lp_.ssq) {}

  std::size_t slot(std::size_t k) const { return lp.slot(k); }
};

// (see ld_not_estimable() in ld_bitpacked.h)
template <bool Ring, bool ClumpScratch>
PW_ALWAYS_INLINE bool ld_not_estimable(const LdAdjView<Ring, ClumpScratch>& v,
                                       std::size_t k) {
  return !v.lp.estimable[v.lp.slot(k)];
}

template <bool Ring, bool ClumpScratch>
PW_ALWAYS_INLINE LdR2 ld_r2(const LdAdjView<Ring, ClumpScratch>& v,
                            std::size_t ka, std::size_t kb, int64_t n) {
  const LdAdjPlanesT<Ring>& lp = v.lp;
  const LdAdjBasis& B = v.basis;
  const std::size_t sa = lp.slot(ka), sb = lp.slot(kb);
  if (!lp.estimable[sa] || !lp.estimable[sb]) {
    return LdR2{R_NaN, -1};
  }
  const std::size_t nw = lp.nw;
  const uint64_t* a = lp.slot_planes(sa);
  const uint64_t* b = lp.slot_planes(sb);

  // Fast path: both loci are complete (no residual vectors touched).
  if (lp.n_valid[sa] == n && lp.n_valid[sb] == n) {
    if (n < v.min_shared) return LdR2{R_NaN, n};
    const double va = lp.var_complete[sa];
    const double vb = lp.var_complete[sb];
    if (va <= 0.0 || vb <= 0.0) return LdR2{R_NaN, n};
    const uint64_t* a1 = a + nw;
    const uint64_t* a2 = a + 2 * nw;
    const uint64_t* b1 = b + nw;
    const uint64_t* b2 = b + 2 * nw;
    int64_t sxy = 0;
    for (std::size_t w = 0; w < nw; w++) {
      sxy += ld_pop(a1[w] & b1[w]) + ld_pop(a1[w] & b2[w]) +
        ld_pop(a2[w] & b1[w]) + ld_pop(a2[w] & b2[w]);
    }
    const double* ba = lp.slot_beta(sa);
    const double* bb = lp.slot_beta(sb);
    const std::size_t q = lp.q;
    double cov = 0.0;
    if (B.unit_intercept) {
      double dot_b_rest = 0.0;
      for (std::size_t k = 1; k < q; k++) dot_b_rest += ba[k] * bb[k];
      cov = ld_exact_centered_num(n, sxy, lp.sum[sa], lp.sum[sb]) - dot_b_rest;
    } else {
      double dot_b = 0.0;
      for (std::size_t k = 0; k < q; k++) dot_b += ba[k] * bb[k];
      cov = static_cast<double>(sxy) - dot_b;
    }
    double r2 = (cov * cov) / (va * vb);
    bool cap = B.cap_at_one;
    if (!lp.locus_class.empty()) {
      const uint8_t ca = lp.locus_class[sa];
      const uint8_t cb = lp.locus_class[sb];
      const bool cap_a = (ca == 0) ? B.cap_at_one :
        ((ca == 1) ? B.cap_at_one_xz : false);
      const bool cap_b = (cb == 0) ? B.cap_at_one :
        ((cb == 1) ? B.cap_at_one_xz : false);
      cap = cap_a || cap_b;
    }
    if (cap && r2 > 1.0) r2 = 1.0;
    return LdR2{r2, n};
  }

  // Incomplete path: count shared genotyped individuals first.
  int64_t nj = 0;
  for (std::size_t w = 0; w < nw; w++) {
    nj += ld_pop(a[w] & b[w]);
  }
  if (nj < v.min_shared) return LdR2{R_NaN, nj};

  const float* ea = nullptr;
  const float* eb = nullptr;
  double sum_a = 0.0, ssq_a = 0.0, sum_b = 0.0, ssq_b = 0.0;
  v.rcache->get_pair(lp, ka, sa, kb, sb, B, ClumpScratch, ea, eb,
                     sum_a, ssq_a, sum_b, ssq_b);

  const int64_t n_only_a = lp.n_valid[sa] - nj;
  const int64_t n_only_b = lp.n_valid[sb] - nj;
  double sx = 0.0, sxx = 0.0, sy = 0.0, syy = 0.0, sxy = 0.0;

  if (n_only_a <= nj / 4 && n_only_b <= nj / 4) {
    // Low-missingness fast path: missing entries in ea/eb are 0.0f, so sxy
    // is a branchless contiguous dot product over [0, n) in double, and
    // sx/sxx/sy/syy subtract only the sparse differing bits in double.
    const std::size_t nu = static_cast<std::size_t>(n);
    for (std::size_t i = 0; i < nu; i++) {
      sxy += static_cast<double>(ea[i]) * static_cast<double>(eb[i]);
    }
    sx = sum_a;
    sxx = ssq_a;
    if (n_only_a > 0) {
      for (std::size_t w = 0; w < nw; w++) {
        uint64_t da = a[w] & ~b[w];
        if (!da) continue;
        const std::size_t i0 = w * 64;
        while (da) {
          const std::size_t idx =
            i0 + static_cast<std::size_t>(__builtin_ctzll(da));
          da &= da - 1;
          const double xa = static_cast<double>(ea[idx]);
          sx -= xa;
          sxx -= xa * xa;
        }
      }
    }
    sy = sum_b;
    syy = ssq_b;
    if (n_only_b > 0) {
      for (std::size_t w = 0; w < nw; w++) {
        uint64_t db = b[w] & ~a[w];
        if (!db) continue;
        const std::size_t i0 = w * 64;
        while (db) {
          const std::size_t idx =
            i0 + static_cast<std::size_t>(__builtin_ctzll(db));
          db &= db - 1;
          const double xb = static_cast<double>(eb[idx]);
          sy -= xb;
          syy -= xb * xb;
        }
      }
    }
  } else {
    // High-missingness path: direct accumulation over a & b avoids
    // catastrophic cancellation.
    for (std::size_t w = 0; w < nw; w++) {
      uint64_t sh = a[w] & b[w];
      if (!sh) continue;
      const std::size_t i0 = w * 64;
      if (sh == ~uint64_t(0)) {
        const float* pa = ea + i0;
        const float* pb = eb + i0;
        for (int k = 0; k < 64; k++) {
          const double xa = static_cast<double>(pa[k]);
          const double xb = static_cast<double>(pb[k]);
          sx += xa;
          sxx += xa * xa;
          sy += xb;
          syy += xb * xb;
          sxy += xa * xb;
        }
      } else {
        while (sh) {
          const std::size_t idx =
            i0 + static_cast<std::size_t>(__builtin_ctzll(sh));
          sh &= sh - 1;
          const double xa = static_cast<double>(ea[idx]);
          const double xb = static_cast<double>(eb[idx]);
          sx += xa;
          sxx += xa * xa;
          sy += xb;
          syy += xb * xb;
          sxy += xa * xb;
        }
      }
    }
  }

  const double dnj = static_cast<double>(nj);
  const double mean_x = sx / dnj;
  const double mean_y = sy / dnj;
  const double cov = sxy - sx * mean_y;
  double var_x = sxx - sx * mean_x;
  double var_y = syy - sy * mean_y;

  LdAdjPloidyMode mode_a = B.mode, mode_b = B.mode;
  const uint64_t* mask_a = B.ph_mask.data();
  const uint64_t* mask_b = B.ph_mask.data();
  bool cap = B.cap_at_one;
  if (!lp.locus_class.empty()) {
    const uint8_t ca = lp.locus_class[sa];
    const uint8_t cb = lp.locus_class[sb];
    if (ca == 1) {
      mode_a = B.mode_xz;
      mask_a = B.ph_mask_xz.data();
    } else if (ca >= 2) {
      mode_a = LD_ADJ_ALL_DIPLOID;
      mask_a = nullptr;
    }
    if (cb == 1) {
      mode_b = B.mode_xz;
      mask_b = B.ph_mask_xz.data();
    } else if (cb >= 2) {
      mode_b = LD_ADJ_ALL_DIPLOID;
      mask_b = nullptr;
    }
    const bool cap_a = (ca == 0) ? B.cap_at_one :
      ((ca == 1) ? B.cap_at_one_xz : false);
    const bool cap_b = (cb == 0) ? B.cap_at_one :
      ((cb == 1) ? B.cap_at_one_xz : false);
    cap = cap_a || cap_b;
  }

  if (mode_a == LD_ADJ_ALL_PSEUDO && mode_b == LD_ADJ_ALL_PSEUDO) {
    var_x *= 0.5;
    var_y *= 0.5;
  } else if (mode_a == LD_ADJ_MIXED_PSEUDO && mode_b == LD_ADJ_MIXED_PSEUDO &&
             mask_a == mask_b) {
    int64_t nj_ph = 0;
    double sx_ph = 0.0, sxx_ph = 0.0, sy_ph = 0.0, syy_ph = 0.0;
    for (std::size_t w = 0; w < nw; w++) {
      uint64_t sh_ph = a[w] & b[w] & mask_a[w];
      if (!sh_ph) continue;
      nj_ph += ld_pop(sh_ph);
      const std::size_t i0 = w * 64;
      while (sh_ph) {
        const std::size_t idx =
          i0 + static_cast<std::size_t>(__builtin_ctzll(sh_ph));
        sh_ph &= sh_ph - 1;
        const double xa = static_cast<double>(ea[idx]);
        const double xb = static_cast<double>(eb[idx]);
        sx_ph += xa;
        sxx_ph += xa * xa;
        sy_ph += xb;
        syy_ph += xb * xb;
      }
    }
    if (nj_ph > 0) {
      const double dnj_ph = static_cast<double>(nj_ph);
      var_x -= 0.5 * (sxx_ph - 2.0 * mean_x * sx_ph + dnj_ph * mean_x * mean_x);
      var_y -= 0.5 * (syy_ph - 2.0 * mean_y * sy_ph + dnj_ph * mean_y * mean_y);
    }
  } else if (mode_a != LD_ADJ_ALL_DIPLOID || mode_b != LD_ADJ_ALL_DIPLOID) {
    auto adjust_var = [&](LdAdjPloidyMode md, const uint64_t* phm,
                          const float* e_vec, double mean_v, double& var_v) {
      if (md == LD_ADJ_ALL_PSEUDO) {
        var_v *= 0.5;
      } else if (md == LD_ADJ_MIXED_PSEUDO) {
        int64_t nj_ph = 0;
        double s_ph = 0.0, ss_ph = 0.0;
        for (std::size_t w = 0; w < nw; w++) {
          uint64_t sh_ph = a[w] & b[w] & phm[w];
          if (!sh_ph) continue;
          nj_ph += ld_pop(sh_ph);
          const std::size_t i0 = w * 64;
          while (sh_ph) {
            const std::size_t idx =
              i0 + static_cast<std::size_t>(__builtin_ctzll(sh_ph));
            sh_ph &= sh_ph - 1;
            const double xv = static_cast<double>(e_vec[idx]);
            s_ph += xv;
            ss_ph += xv * xv;
          }
        }
        if (nj_ph > 0) {
          const double dnj_ph = static_cast<double>(nj_ph);
          var_v -= 0.5 * (ss_ph - 2.0 * mean_v * s_ph +
                          dnj_ph * mean_v * mean_v);
        }
      }
    };
    adjust_var(mode_a, mask_a, ea, mean_x, var_x);
    adjust_var(mode_b, mask_b, eb, mean_y, var_y);
  }

  const double zero_tol = 1e-11 * dnj;
  if (var_x <= zero_tol || var_y <= zero_tol) {
    return LdR2{R_NaN, nj};
  }
  double r2 = (cov * cov) / (var_x * var_y);
  if (cap && r2 > 1.0) r2 = 1.0;
  return LdR2{r2, nj};
}

/******************************************************************************/

/**
 * @brief Ancestry-adjusted r^2 of given pairs of loci (for unit tests and
 *   validation against lm() + cor()).
 */
// [[Rcpp::export]]
List ld_r2_pairs_pca_cpp(
    Environment BM,
    const IntegerVector& rowInd,
    const IntegerVector& colInd,
    const IntegerMatrix& pairs,
    const NumericMatrix& C,
    const IntegerVector& ph_ind = IntegerVector(0),
    Rcpp::Nullable<IntegerVector> locus_class = R_NilValue,
    Rcpp::Nullable<IntegerMatrix> indiv_mode = R_NilValue) {
  if (pairs.nrow() != 2) {
    Rcpp::stop("pairs should be a 2-row matrix.");
  }
  const std::size_t n = rowInd.size();
  const int m = colInd.size();
  const LdSource src = ld_source(BM, rowInd, colInd, ph_ind.size() > 0,
                                 locus_class, indiv_mode);
  const LdAdjBasis B = ld_adj_make_basis(C, ph_ind, n, src);
  std::vector<LdLsqSolver> solvers(1, LdLsqSolver(B, std::max(m, 1)));
  const LdAdjPlanes lp = ld_adj_pack(src, B, 0, m, solvers, 1);
  LdResidCache rcache(n, std::max(m, 16), 1, false);
  for (int l = 0; l < m; l++) {
    if (lp.estimable[l] && lp.n_valid[l] < static_cast<int64_t>(n)) {
      rcache.ensure_allocated();
      break;
    }
  }
  const LdAdjView<false, false> view(lp, B, &rcache, 2);

  const int n_pairs = pairs.ncol();
  NumericVector r2(n_pairs);
  IntegerVector n_shared(n_pairs);
  LogicalVector estimable(n_pairs);
  const std::size_t nw = lp.nw;

  for (int p = 0; p < n_pairs; p++) {
    const int a = pairs(0, p), b = pairs(1, p);
    if (a < 1 || a > m || b < 1 || b > m) {
      Rcpp::stop("pairs out of bounds.");
    }
    const std::size_t ka = static_cast<std::size_t>(a - 1);
    const std::size_t kb = static_cast<std::size_t>(b - 1);
    LdR2 r = ld_r2(view, ka, kb, static_cast<int64_t>(n));
    if (r.n_shared >= 0) {
      n_shared[p] = static_cast<int>(r.n_shared);
      estimable[p] = true;
      r2[p] = (r.n_shared < 2) ? R_NaN : r.r2;
    } else {
      const uint64_t* va = lp.slot_planes(ka);
      const uint64_t* vb = lp.slot_planes(kb);
      int64_t nj = 0;
      for (std::size_t w = 0; w < nw; w++) nj += ld_pop(va[w] & vb[w]);
      n_shared[p] = static_cast<int>(nj);
      estimable[p] = false;
      r2[p] = R_NaN;
    }
  }
  return List::create(_["r2"] = r2,
                      _["n_shared"] = n_shared,
                      _["estimable"] = estimable);
}

/******************************************************************************/

typedef LdAdjView<false, true> LdAdjClumpView;
typedef bool (*LdAdjClumpDecide)(int, int*, int, const LdAdjClumpView&,
                                 int64_t, double, int, bool, int*);

static bool ld_adj_clump_decide_generic(int j0, int* ind_to_check, int nb_check,
                                        const LdAdjClumpView& view, int64_t n,
                                        double thr, int min_shared,
                                        bool remove_insufficient, int* p_keep) {
  return ld_clump_decide_body(j0, ind_to_check, nb_check, view, n, thr,
                              min_shared, remove_insufficient, p_keep);
}

#ifdef PW_X86_POPCNT
__attribute__((target("popcnt")))
static bool ld_adj_clump_decide_popcnt(int j0, int* ind_to_check, int nb_check,
                                       const LdAdjClumpView& view, int64_t n,
                                       double thr, int min_shared,
                                       bool remove_insufficient, int* p_keep) {
  return ld_clump_decide_body(j0, ind_to_check, nb_check, view, n, thr,
                              min_shared, remove_insufficient, p_keep);
}
#endif

/**
 * @brief Ancestry-adjusted LD clumping of each chromosome.
 */
// [[Rcpp::export]]
IntegerVector ld_clump_pca_cpp(
    Environment BM,
    const IntegerVector& rowInd,
    const IntegerVector& colInd,
    const IntegerVector& chrom_size,
    const IntegerVector& ordInd,
    SEXP pos,
    double size,
    double thr,
    int min_shared,
    bool remove_insufficient,
    const NumericMatrix& C,
    const IntegerVector& ph_ind,
    int ncores,
    Rcpp::Nullable<IntegerVector> locus_class = R_NilValue,
    Rcpp::Nullable<IntegerMatrix> indiv_mode = R_NilValue) {
  const int m = colInd.size();
  if (TYPEOF(pos) != INTSXP && TYPEOF(pos) != REALSXP) {
    Rcpp::stop("pos should be a numeric vector.");
  }
  if (ordInd.size() != m || Rf_xlength(pos) != m) {
    Rcpp::stop("ordInd and pos should have one value per locus.");
  }
  if (min_shared < 2) {
    Rcpp::stop("min_shared should be at least 2.");
  }
  const int n_chrom = chrom_size.size();
  std::vector<int> chrom_start(n_chrom + 1, 0);
  int max_mc = 0;
  for (int c = 0; c < n_chrom; c++) {
    const int mc = chrom_size[c];
    if (mc == NA_INTEGER || mc < 1 || mc > m - chrom_start[c]) {
      Rcpp::stop("chrom_size should give the number of loci of each "
                 "chromosome.");
    }
    chrom_start[c + 1] = chrom_start[c] + mc;
    if (mc > max_mc) max_mc = mc;
  }
  if (chrom_start[n_chrom] != m) {
    Rcpp::stop("chrom_size should give the number of loci of each "
               "chromosome.");
  }
  std::vector<int> rank(m, 0);
  for (int c = 0; c < n_chrom; c++) {
    for (int k = chrom_start[c]; k < chrom_start[c + 1]; k++) {
      const int o = ordInd[k];
      if (o <= chrom_start[c] || o > chrom_start[c + 1] || rank[o - 1] != 0) {
        Rcpp::stop("ordInd should be a permutation of the loci of each "
                   "chromosome.");
      }
      rank[o - 1] = k + 1;
    }
  }
  if (m == 0) return IntegerVector(0);
  if (ncores < 1) ncores = 1;
#ifndef _OPENMP
  ncores = 1;
#endif

  const std::size_t n_u = rowInd.size();
  const LdSource src = ld_source(BM, rowInd, colInd, ph_ind.size() > 0,
                                 locus_class, indiv_mode);
  const LdAdjBasis B = ld_adj_make_basis(C, ph_ind, n_u, src);
  const int64_t n = rowInd.size();
  const std::size_t nw = B.nw;
  const std::size_t q = B.q;
  LdPos lpos;
  if (TYPEOF(pos) == INTSXP) {
    lpos.pi = INTEGER(pos);
  } else {
    lpos.pd = REAL(pos);
  }

  LdAdjClumpDecide decide = ld_adj_clump_decide_generic;
#ifdef PW_X86_POPCNT
  if (pw_cpu_has_popcnt()) decide = ld_adj_clump_decide_popcnt;
#endif

  std::vector<int> keep(m, -1);
  const int* p_ord = ordInd.begin();
  const int* p_size = chrom_size.begin();

  // Single-locus chromosomes/contigs need no packing or regression: they have
  // no neighbour on their chromosome and are always kept.
  const double small_bytes = std::min(4.0, 64.0 / ncores) * 1024 * 1024;
  std::vector<int> small, large;
  for (int c = 0; c < n_chrom; c++) {
    const int mc = chrom_size[c];
    if (mc == 1) {
      keep[chrom_start[c]] = 1;
      continue;
    }
    const double bytes = (3.0 * nw + q + 2.0) * 8.0 * mc;
    if (bytes <= small_bytes) {
      small.push_back(c);
    } else {
      large.push_back(c);
    }
  }
  if (small.size() < 4 * static_cast<std::size_t>(ncores)) {
    large.insert(large.end(), small.begin(), small.end());
    small.clear();
  }

  if (large.empty() && small.empty()) {
    return IntegerVector(keep.begin(), keep.end());
  }

  // Persistent per-thread Cholesky solvers, residual caches, and buffers,
  // allocated once outside all OpenMP regions.
  std::vector<LdLsqSolver> solvers(
    ncores, LdLsqSolver(B, static_cast<std::size_t>(std::max(max_mc, 16))));
  std::vector<LdResidCache> rcaches(
    ncores, LdResidCache(n_u, std::min<std::size_t>(std::max(max_mc, 16), 512),
                         ncores, !small.empty()));
  std::vector<std::vector<int>> to_check(ncores);

  // Large chromosomes: pack in parallel, then clump in parallel.
  for (const int c : large) {
    const int l0 = chrom_start[c], mc = chrom_size[c];
    const LdAdjPlanes lp = ld_adj_pack(src, B, l0, mc, solvers, ncores);
    for (int l = 0; l < mc; l++) {
      if (lp.estimable[l] && lp.n_valid[l] < n) {
        for (int th = 0; th < ncores; th++) rcaches[th].ensure_allocated();
        break;
      }
    }
    std::vector<double> cpos(mc);
    for (int l = 0; l < mc; l++) cpos[l] = lpos[l0 + l];
    const int* c_rank = rank.data() + l0;
    int* c_keep = keep.data() + l0;
    for (int th = 0; th < ncores; th++) {
      if (to_check[th].size() < static_cast<std::size_t>(mc)) {
        to_check[th].resize(mc);
      }
    }
    // the loci in order of importance, taken one at a time by the threads
    // (see ld_clump_next())
    int next_k = 0;
    #pragma omp parallel num_threads(ncores)
    {
#ifdef _OPENMP
      const int th = omp_get_thread_num();
#else
      const int th = 0;
#endif
      int* ind_to_check = to_check[th].data();
      const LdAdjClumpView view(lp, B, &rcaches[th], min_shared);
      for (int k = ld_clump_next(&next_k); k < mc;
           k = ld_clump_next(&next_k)) {
        const int j0 = p_ord[l0 + k] - 1 - l0;
        ld_clump_locus(j0, mc, view, n, c_rank, cpos.data(), size, thr,
                       min_shared, remove_insufficient, c_keep, ind_to_check,
                       decide);
      }
    }
    Rcpp::checkUserInterrupt();
  }

  // Small chromosomes/contigs: in parallel, one thread per chromosome.
  int stop_flag = 0, n_threads_done = 0;
  if (!small.empty()) {
    std::size_t max_small = 0;
    for (const int c : small) {
      max_small = std::max(max_small, static_cast<std::size_t>(chrom_size[c]));
    }
    std::vector<LdAdjPlanes> small_lp(ncores);
    std::vector<std::vector<double>> small_pos(ncores);
    for (int th = 0; th < ncores; th++) {
      small_lp[th].nw = nw;
      small_lp[th].q = q;
      small_lp[th].planes.resize(max_small * 3 * nw);
      small_lp[th].n_valid.resize(max_small);
      small_lp[th].sum.resize(max_small);
      small_lp[th].ssq.resize(max_small);
      small_lp[th].beta.resize(max_small * q);
      small_lp[th].var_complete.resize(max_small);
      small_lp[th].estimable.resize(max_small);
      if (B.mode != LD_ADJ_ALL_DIPLOID && !src.locus_class.empty()) {
        small_lp[th].locus_class.resize(max_small);
      }
      small_pos[th].resize(max_small);
      if (to_check[th].size() < max_small) to_check[th].resize(max_small);
    }
    #pragma omp parallel num_threads(ncores)
    {
#ifdef _OPENMP
      const int th = omp_get_thread_num();
#else
      const int th = 0;
#endif
      const bool on_r_thread = th == 0;
      LdAdjPlanes& lp = small_lp[th];
      LdLsqSolver& solver = solvers[th];
      LdResidCache& rcache = rcaches[th];
      std::vector<double>& cpos = small_pos[th];
      int* ind_to_check = to_check[th].data();
      std::size_t n_decided = 0;
      #pragma omp for schedule(dynamic, 1) nowait
      for (std::size_t s = 0; s < small.size(); s++) {
        int f;
        #pragma omp atomic read
        f = stop_flag;
        if (f) continue;
        const int c = small[s];
        const int l0 = chrom_start[c], mc = p_size[c];
        lp.l0 = static_cast<std::size_t>(l0);
        for (int l = 0; l < mc; l++) {
          ld_adj_pack_locus(src, l0 + l, B, solver,
                            lp.planes.data() + l * 3 * nw,
                            lp.n_valid[l], lp.sum[l], lp.ssq[l],
                            lp.beta.data() + l * q, lp.var_complete[l],
                            lp.estimable[l]);
          if (!lp.locus_class.empty()) {
            lp.locus_class[l] = src.locus_class[l0 + l];
          }
          cpos[l] = lpos[l0 + l];
        }
        const LdAdjClumpView view(lp, B, &rcache, min_shared);
        const int* c_rank = rank.data() + l0;
        int* c_keep = keep.data() + l0;
        for (int k = 0; k < mc; k++) {
          const int j0 = p_ord[l0 + k] - 1 - l0;
          ld_clump_locus(j0, mc, view, n, c_rank, cpos.data(), size, thr,
                         min_shared, remove_insufficient, c_keep,
                         ind_to_check, decide);
        }
        n_decided += mc;
        if (on_r_thread && n_decided >= 16384) {
          n_decided = 0;
          if (ld_interrupt_pending()) {
            #pragma omp atomic write
            stop_flag = 1;
          }
        }
      }
      ld_done_polling(on_r_thread, &n_threads_done, &stop_flag);
    }
  }
  if (stop_flag) throw Rcpp::internal::InterruptedException();
  Rcpp::checkUserInterrupt();
  return IntegerVector(keep.begin(), keep.end());
}

/******************************************************************************/

PW_ALWAYS_INLINE int ld_adj_prune_full_impl(const LdAdjPlanes& lp,
                                            const LdAdjBasis& B,
                                            LdResidCache& rcache,
                                            int64_t n, std::size_t m,
                                            const LdPos& pos, int window_size,
                                            bool window_kb, int step,
                                            double thr, const double* maf,
                                            int min_shared,
                                            bool remove_insufficient,
                                            char* pruned) {
  std::vector<std::size_t> live(m + 1, 0), start_arr(m + 1, 0);
  auto enter = [](std::size_t, std::size_t) { return true; };
  auto stop = []() {
    Rcpp::checkUserInterrupt();
    return false;
  };
  const LdAdjView<false, false> view(lp, B, &rcache, min_shared);
  return ld_prune_body(view, enter, stop, n, m, pos, window_size, window_kb,
                       step, thr, maf, min_shared, remove_insufficient,
                       pruned, live, start_arr);
}

static int ld_adj_prune_full_generic(const LdAdjPlanes& lp,
                                     const LdAdjBasis& B, LdResidCache& rcache,
                                     int64_t n, std::size_t m,
                                     const LdPos& pos, int window_size,
                                     bool window_kb, int step, double thr,
                                     const double* maf, int min_shared,
                                     bool remove_insufficient, char* pruned) {
  return ld_adj_prune_full_impl(lp, B, rcache, n, m, pos, window_size,
                                window_kb, step, thr, maf, min_shared,
                                remove_insufficient, pruned);
}

#ifdef PW_X86_POPCNT
__attribute__((target("popcnt")))
static int ld_adj_prune_full_popcnt(const LdAdjPlanes& lp,
                                    const LdAdjBasis& B, LdResidCache& rcache,
                                    int64_t n, std::size_t m, const LdPos& pos,
                                    int window_size, bool window_kb, int step,
                                    double thr, const double* maf,
                                    int min_shared, bool remove_insufficient,
                                    char* pruned) {
  return ld_adj_prune_full_impl(lp, B, rcache, n, m, pos, window_size,
                                window_kb, step, thr, maf, min_shared,
                                remove_insufficient, pruned);
}
#endif

PW_ALWAYS_INLINE int ld_adj_prune_ring_impl(const LdSource& src,
                                            const LdAdjBasis& B,
                                            LdLsqSolver& solver,
                                            LdResidCache& rcache,
                                            std::size_t l0, std::size_t m,
                                            const LdPos& pos, int window_size,
                                            bool window_kb, int step,
                                            double thr, const double* maf,
                                            int min_shared,
                                            bool remove_insufficient,
                                            char* pruned, std::size_t slots,
                                            LdAdjRing& ring,
                                            std::vector<std::size_t>& live,
                                            std::vector<std::size_t>& start_arr,
                                            int& n_moves, bool on_r_thread,
                                            int* stop_flag) {
  const std::size_t nw = ring.nw;
  const std::size_t q = ring.q;
  ring.l0 = l0;
  ring.mask = (slots == m) ? ~static_cast<std::size_t>(0) : slots - 1;
  std::fill(live.begin(), live.begin() + slots + 1, 0);
  std::fill(start_arr.begin(), start_arr.begin() + slots + 1, 0);
  auto enter = [&](std::size_t l, std::size_t ws) {
    if (l - ws >= slots) return false;
    const std::size_t s = l & ring.mask;
    ld_adj_pack_locus(src, l0 + l, B, solver,
                      ring.planes.data() + s * 3 * nw,
                      ring.n_valid[s], ring.sum[s], ring.ssq[s],
                      ring.beta.data() + s * q, ring.var_complete[s],
                      ring.estimable[s]);
    if (!ring.locus_class.empty()) {
      ring.locus_class[s] = src.locus_class[l0 + l];
    }
    return true;
  };
  auto stop = [&]() {
    if (++n_moves < 64) return false;
    n_moves = 0;
    if (on_r_thread && ld_interrupt_pending()) {
      #pragma omp atomic write
      *stop_flag = 1;
    }
    int f;
    #pragma omp atomic read
    f = *stop_flag;
    return f != 0;
  };
  const LdAdjView<true, false> view(ring, B, &rcache, min_shared);
  return ld_prune_body(view, enter, stop, static_cast<int64_t>(src.n), m,
                       pos, window_size, window_kb, step, thr, maf,
                       min_shared, remove_insufficient, pruned, live,
                       start_arr);
}

static int ld_adj_prune_ring_generic(const LdSource& src, const LdAdjBasis& B,
                                     LdLsqSolver& solver, LdResidCache& rcache,
                                     std::size_t l0, std::size_t m,
                                     const LdPos& pos, int window_size,
                                     bool window_kb, int step, double thr,
                                     const double* maf, int min_shared,
                                     bool remove_insufficient, char* pruned,
                                     std::size_t slots, LdAdjRing& ring,
                                     std::vector<std::size_t>& live,
                                     std::vector<std::size_t>& start_arr,
                                     int& n_moves, bool on_r_thread,
                                     int* stop_flag) {
  return ld_adj_prune_ring_impl(src, B, solver, rcache, l0, m, pos,
                                window_size, window_kb, step, thr, maf,
                                min_shared, remove_insufficient, pruned,
                                slots, ring, live, start_arr, n_moves,
                                on_r_thread, stop_flag);
}

#ifdef PW_X86_POPCNT
__attribute__((target("popcnt")))
static int ld_adj_prune_ring_popcnt(const LdSource& src, const LdAdjBasis& B,
                                    LdLsqSolver& solver, LdResidCache& rcache,
                                    std::size_t l0, std::size_t m,
                                    const LdPos& pos, int window_size,
                                    bool window_kb, int step, double thr,
                                    const double* maf, int min_shared,
                                    bool remove_insufficient, char* pruned,
                                    std::size_t slots, LdAdjRing& ring,
                                    std::vector<std::size_t>& live,
                                    std::vector<std::size_t>& start_arr,
                                    int& n_moves, bool on_r_thread,
                                    int* stop_flag) {
  return ld_adj_prune_ring_impl(src, B, solver, rcache, l0, m, pos,
                                window_size, window_kb, step, thr, maf,
                                min_shared, remove_insufficient, pruned,
                                slots, ring, live, start_arr, n_moves,
                                on_r_thread, stop_flag);
}
#endif

/**
 * @brief Ancestry-adjusted LD pruning of the loci of each chromosome.
 */
// [[Rcpp::export]]
IntegerVector ld_prune_pca_cpp(
    Environment BM,
    const IntegerVector& rowInd,
    const IntegerVector& colInd,
    const IntegerVector& chrom_start,
    const IntegerVector& chrom_size,
    SEXP pos,
    int window_size,
    bool window_kb,
    int step,
    double thr,
    const NumericVector& maf,
    int min_shared,
    bool remove_insufficient,
    const NumericMatrix& C,
    const IntegerVector& ph_ind,
    int ncores,
    Rcpp::Nullable<IntegerVector> locus_class = R_NilValue,
    Rcpp::Nullable<IntegerMatrix> indiv_mode = R_NilValue) {
  const std::size_t m = colInd.size();
  if (TYPEOF(pos) != INTSXP && TYPEOF(pos) != REALSXP) {
    Rcpp::stop("pos should be a numeric vector.");
  }
  if (static_cast<std::size_t>(Rf_xlength(pos)) != m ||
      static_cast<std::size_t>(maf.size()) != m) {
    Rcpp::stop("pos and maf should have one value per locus.");
  }
  if (window_size < 1 || step < 1) {
    Rcpp::stop("window_size and step should be positive.");
  }
  if (min_shared < 2) {
    Rcpp::stop("min_shared should be at least 2.");
  }
  const std::size_t n_chrom = chrom_start.size();
  if (static_cast<std::size_t>(chrom_size.size()) != n_chrom) {
    Rcpp::stop("chrom_start and chrom_size should have the same length.");
  }
  std::size_t m_max = 0, m_multi = 0;
  std::vector<std::size_t> multi_chroms;
  multi_chroms.reserve(n_chrom);
  for (std::size_t c = 0; c < n_chrom; c++) {
    const int c0 = chrom_start[c], mc = chrom_size[c];
    const int prev_end = (c == 0) ? 0 : chrom_start[c - 1] + chrom_size[c - 1];
    if (c0 == NA_INTEGER || mc == NA_INTEGER || mc < 1 || c0 < prev_end ||
        static_cast<std::size_t>(c0) + mc > m) {
      Rcpp::stop("the chromosomes should be increasing ranges of loci that "
                 "do not overlap.");
    }
    if (mc > 1) {
      multi_chroms.push_back(c);
      m_max = std::max(m_max, static_cast<std::size_t>(mc));
      m_multi += static_cast<std::size_t>(mc);
    }
  }
  IntegerVector keep(m);
  const int* p_start = chrom_start.begin();
  const int* p_size = chrom_size.begin();
  // Single-locus chromosomes are always kept (as in PLINK).
  if (m_multi == 0) {
    for (std::size_t c = 0; c < n_chrom; c++) keep[p_start[c]] = 1;
    return keep;
  }
  if (ncores < 1) ncores = 1;
#ifndef _OPENMP
  ncores = 1;
#endif

  const std::size_t n_u = rowInd.size();
  const LdSource src = ld_source(BM, rowInd, colInd, ph_ind.size() > 0,
                                 locus_class, indiv_mode);
  const LdAdjBasis B = ld_adj_make_basis(C, ph_ind, n_u, src);
  const int64_t n = rowInd.size();
  LdPos lpos;
  if (TYPEOF(pos) == INTSXP) {
    lpos.pi = INTEGER(pos);
  } else {
    lpos.pd = REAL(pos);
  }
  const double* p_maf = maf.begin();
  std::vector<char> pruned(m, 0);
#ifdef PW_X86_POPCNT
  const bool use_popcnt = pw_cpu_has_popcnt();
#endif

  const std::size_t nw = B.nw;
  const std::size_t q = B.q;
  const double t = ncores;
  bool by_chrom = 3.0 * std::max(static_cast<double>(m_max), m_multi / t)
    <= m_multi * (1.0 + 2.0 / t);
  std::vector<std::size_t> slots(multi_chroms.size(), 0);
  std::size_t max_slots = 0;
  if (by_chrom) {
    for (std::size_t idx = 0; idx < multi_chroms.size(); idx++) {
      const std::size_t c = multi_chroms[idx];
      slots[idx] = ld_ring_slots(lpos.from(p_start[c]), p_size[c], window_size,
                                 window_kb, step);
      max_slots = std::max(max_slots, slots[idx]);
    }
    const double slot_bytes = (3.0 * nw + q + 4.0 + 2.0) * 8.0;
    const double rings = t * (max_slots + 1.0) * slot_bytes;
    const double full = (m_max + 1.0) * slot_bytes;
    by_chrom = rings <= std::max(full, 64.0 * 1024 * 1024);
  }

  std::vector<LdLsqSolver> solvers(
    ncores, LdLsqSolver(B, std::max<std::size_t>(m_max, 16)));

  if (by_chrom) {
    std::vector<std::size_t> order(multi_chroms.size());
    for (std::size_t idx = 0; idx < multi_chroms.size(); idx++) order[idx] = idx;
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t a, std::size_t b) {
                       return p_size[multi_chroms[a]] > p_size[multi_chroms[b]];
                     });
    std::vector<LdResidCache> rcaches(
      ncores, LdResidCache(n_u, std::max<std::size_t>(max_slots, 16), ncores));
    std::vector<LdAdjRing> rings(ncores);
    std::vector<std::vector<std::size_t>> lives(ncores), starts(ncores);
    for (int th = 0; th < ncores; th++) {
      rings[th].nw = nw;
      rings[th].q = q;
      rings[th].planes.resize(max_slots * 3 * nw);
      rings[th].n_valid.resize(max_slots);
      rings[th].sum.resize(max_slots);
      rings[th].ssq.resize(max_slots);
      rings[th].beta.resize(max_slots * q);
      rings[th].var_complete.resize(max_slots);
      rings[th].estimable.resize(max_slots);
      if (B.mode != LD_ADJ_ALL_DIPLOID && !src.locus_class.empty()) {
        rings[th].locus_class.resize(max_slots);
      }
      lives[th].resize(max_slots + 1);
      starts[th].resize(max_slots + 1);
    }
    int stop_flag = 0, overflow = 0, n_threads_done = 0;
    #pragma omp parallel num_threads(ncores)
    {
#ifdef _OPENMP
      const int th = omp_get_thread_num();
#else
      const int th = 0;
#endif
      const bool on_r_thread = th == 0;
      LdAdjRing& ring = rings[th];
      LdLsqSolver& solver = solvers[th];
      LdResidCache& rcache = rcaches[th];
      std::vector<std::size_t>& live = lives[th];
      std::vector<std::size_t>& start_arr = starts[th];
      int n_moves = 0;
      #pragma omp for schedule(dynamic, 1) nowait
      for (std::size_t k = 0; k < order.size(); k++) {
        int f;
        #pragma omp atomic read
        f = stop_flag;
        if (f) continue;
        const std::size_t idx = order[k];
        const std::size_t c = multi_chroms[idx];
        const std::size_t l0 = p_start[c], mc = p_size[c];
        const LdPos cpos = lpos.from(l0);
        int res;
#ifdef PW_X86_POPCNT
        if (use_popcnt) {
          res = ld_adj_prune_ring_popcnt(src, B, solver, rcache, l0, mc, cpos,
                                         window_size, window_kb, step, thr,
                                         p_maf + l0, min_shared,
                                         remove_insufficient, &pruned[l0],
                                         slots[idx], ring, live, start_arr,
                                         n_moves, on_r_thread, &stop_flag);
        } else {
          res = ld_adj_prune_ring_generic(src, B, solver, rcache, l0, mc, cpos,
                                          window_size, window_kb, step, thr,
                                          p_maf + l0, min_shared,
                                          remove_insufficient, &pruned[l0],
                                          slots[idx], ring, live, start_arr,
                                          n_moves, on_r_thread, &stop_flag);
        }
#else
        res = ld_adj_prune_ring_generic(src, B, solver, rcache, l0, mc, cpos,
                                        window_size, window_kb, step, thr,
                                        p_maf + l0, min_shared,
                                        remove_insufficient, &pruned[l0],
                                        slots[idx], ring, live, start_arr,
                                        n_moves, on_r_thread, &stop_flag);
#endif
        if (res == 2) {
          #pragma omp atomic write
          overflow = 1;
          #pragma omp atomic write
          stop_flag = 1;
        }
      }
      ld_done_polling(on_r_thread, &n_threads_done, &stop_flag);
    }
    if (overflow) {
      Rcpp::stop("internal error: a window of pruning outgrew its buffer.");
    }
    if (stop_flag) throw Rcpp::internal::InterruptedException();
    Rcpp::checkUserInterrupt();
  } else {
    LdResidCache rcache(n_u, std::min<std::size_t>(m_max, 2048), 1, false);
    for (const std::size_t c : multi_chroms) {
      const std::size_t l0 = p_start[c], mc = p_size[c];
      const LdAdjPlanes lp = ld_adj_pack(src, B, l0, mc, solvers, ncores);
      for (std::size_t l = 0; l < mc; l++) {
        if (lp.estimable[l] && lp.n_valid[l] < n) {
          rcache.ensure_allocated();
          break;
        }
      }
      const LdPos cpos = lpos.from(l0);
#ifdef PW_X86_POPCNT
      if (use_popcnt) {
        ld_adj_prune_full_popcnt(lp, B, rcache, n, mc, cpos, window_size,
                                 window_kb, step, thr, p_maf + l0, min_shared,
                                 remove_insufficient, &pruned[l0]);
      } else {
        ld_adj_prune_full_generic(lp, B, rcache, n, mc, cpos, window_size,
                                  window_kb, step, thr, p_maf + l0, min_shared,
                                  remove_insufficient, &pruned[l0]);
      }
#else
      ld_adj_prune_full_generic(lp, B, rcache, n, mc, cpos, window_size,
                                window_kb, step, thr, p_maf + l0, min_shared,
                                remove_insufficient, &pruned[l0]);
#endif
    }
  }
  for (std::size_t c = 0; c < n_chrom; c++) {
    const std::size_t l0 = p_start[c], mc = p_size[c];
    for (std::size_t l = l0; l < l0 + mc; l++) keep[l] = !pruned[l];
  }
  return keep;
}
