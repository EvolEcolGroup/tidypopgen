/******************************************************************************/

// The Fortran string lengths of BLAS calls (FCONE) need USE_FC_LEN_T before
// the R headers are included
#define USE_FC_LEN_T
#include <bigstatsr/BMAcc.h>
#include "fbm_geno_codes.h"
#include <R_ext/BLAS.h>
// Eigen's products must run on the thread that calls them, inside the
// package's own OpenMP regions, so that results do not depend on the number
// of cores: src/Makevars defines EIGEN_DONT_PARALLELIZE (see
// grm_rank_update() in gt_grm_plink.cpp)
#ifndef EIGEN_DONT_PARALLELIZE
#error "EIGEN_DONT_PARALLELIZE should be defined (see src/Makevars)"
#endif
// Eigen (from RcppEigen) provides matrix products that do not depend on the
// BLAS that R uses (see gt_grm_plink.cpp)
#include <Eigen/Core>
#include <cmath>
#include <vector>

#ifndef FCONE
#define FCONE
#endif

/******************************************************************************/

/**
 * @brief Decode the genotypes of one locus for pca_project_cpp().
 *
 * @details For each individual i: z[i], the centred and scaled genotype (0
 *   if missing); the square of z[i] added to row_sums_sq[i]; 1 added to
 *   n_missing[i] if the genotype is missing; and, only with WITH_MI (for the
 *   least squares projection), mi[i], the indicator of a missing genotype.
 *   WITH_MI is a template parameter, so that the test is not repeated for
 *   each genotype.
 *
 * @param p_col the raw bytes of the locus (its column of the FBM)
 * @param rows the 0-based rows of the n individuals
 * @param n the number of individuals
 * @param geno_of_byte the genotype of each raw byte: 0, 1 or 2, or
 *   FBM_GENO_MISSING (see fbm_geno_classes())
 * @param c,inv_s the centre of the locus and the inverse of its scale (0
 *   for loci without a scale)
 * @param z,row_sums_sq,n_missing,mi see above (mi is not used without
 *   WITH_MI)
 */
template <bool WITH_MI>
inline std::size_t pca_decode_locus(const unsigned char* p_col,
                                    const std::size_t* rows, std::size_t n,
                                    const uint8_t* geno_of_byte,
                                    double c, double inv_s, double* z,
                                    double* row_sums_sq, double* n_missing,
                                    double* mi,
                                    std::vector<uint32_t>* miss_i) {
  std::size_t n_miss = 0;
  for (std::size_t i = 0; i < n; i++) {
    const uint8_t g = geno_of_byte[p_col[rows[i]]];
    const bool is_missing = (g == FBM_GENO_MISSING);
    // (g is 0, 1 or 2 when not missing, as a double exactly its decoded
    // value)
    const double v = is_missing ? 0.0 : (g - c) * inv_s;
    z[i] = v;
    row_sums_sq[i] += v * v;
    n_missing[i] += is_missing;
    if (WITH_MI) {
      if (is_missing) {
        n_miss++;
        if (miss_i != nullptr) {
          miss_i->push_back(static_cast<uint32_t>(i));
        } else {
          mi[i] = 1.0;
        }
      } else if (miss_i == nullptr) {
        mi[i] = 0.0;
      }
    }
  }
  return n_miss;
}

/******************************************************************************/

/**
 * @brief Projection of individuals on the loadings V of a gt_pca, for
 *   predict.gt_pca().
 *
 * @details For each individual, over the loci of colInd:
 *   - XV: the product of the centred and scaled genotypes (missing
 *     genotypes set to 0) by the loadings V (n x K);
 *   - the sum of squares of the scaled genotypes (for OADP);
 *   - the number of missing genotypes (for the "plink" projection, which
 *     divides XV by the fraction of loci genotyped);
 *   - if lsq_pcs (1-based columns of V) is not empty, the sum of v_l v_l'
 *     over the loci l missing in that individual, with v_l row l of
 *     V[, lsq_pcs] (n x K2^2, as vectorised K2 x K2 matrices): what has to
 *     be removed from crossprod(V[, lsq_pcs]) to obtain the crossproduct over
 *     the loci genotyped in that individual, for the least squares
 *     projection.
 *
 *   Rather than visiting each genotype in turn, the loci are processed in
 *   blocks: the standardised genotypes Z (n x nb) and the indicators of
 *   missing genotypes M (n x nb) of a block are decoded (see
 *   pca_decode_locus()), and XV += Z V_block and Miss += M W_block are
 *   matrix products, with W_block (nb x K2(K2+1)/2) the products of the
 *   loadings of each locus. Blocks with no missing genotypes skip the
 *   missingness update entirely, and blocks with <5% missingness accumulate
 *   Miss sparsely without materialising M or W_block. The products use the
 *   BLAS (use_blas) or Eigen, the two engines of gt_pca(); predict() chooses
 *   as gt_pca(engine = "auto") does (grm_use_blas("auto")). See Zhang, Dey
 *   and Lee (2020), Fast and robust ancestry prediction using principal
 *   component analysis, Bioinformatics 36:3439-3446, for OADP.
 *
 * @param BM the FBM.code256 of the genotypes, decoded through its code256:
 *   bytes that decode to anything other than 0, 1 or 2 (NA, or other
 *   dosages) are missing, as in the GRM of gt_pca() (see fbm_geno_classes())
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param center,scale the centre and scale of each locus (from the gt_pca)
 * @param V the loadings, one row per locus of colInd
 * @param lsq_pcs the (1-based) columns of V for the least squares
 *   projection (empty for none)
 * @param block_size the number of loci decoded at a time
 * @param use_blas whether to use the BLAS (otherwise Eigen)
 * @param ncores the number of OpenMP threads (Eigen only; each product runs
 *   on one of them; one if below 1)
 * @return a list with XV, row_sums_sq, n_missing and miss (see above)
 */
// [[Rcpp::export]]
List pca_project_cpp(Environment BM,
                     const IntegerVector& rowInd,
                     const IntegerVector& colInd,
                     const NumericVector& center,
                     const NumericVector& scale,
                     const NumericMatrix& V,
                     const IntegerVector& lsq_pcs,
                     double block_size,
                     bool use_blas,
                     int ncores) {
  XPtr<FBM> xpBM = BM["address"];
  // raw (undecoded) bytes of the FBM, stored column-major
  const unsigned char* p_mat =
    static_cast<const unsigned char*>(xpBM->matrix());
  const std::size_t nrow_fbm = xpBM->nrow();
  const std::size_t ncol_fbm = xpBM->ncol();
  const std::size_t n = rowInd.size();
  const std::size_t m = colInd.size();
  const std::size_t K = V.ncol();
  const std::size_t K2 = lsq_pcs.size();
  // the distinct products of the loadings of a locus (k1 <= k2)
  const std::size_t P = K2 * (K2 + 1) / 2;
  if (static_cast<std::size_t>(V.nrow()) != m ||
      static_cast<std::size_t>(center.size()) != m ||
      static_cast<std::size_t>(scale.size()) != m) {
    Rcpp::stop("V, center and scale should have one row or value per locus.");
  }
  if (ISNAN(block_size) || block_size < 1.0) {
    Rcpp::stop("block_size should be positive.");
  }
#ifdef _OPENMP
  // (at least one thread, as in grm_loadings_cpp(); only for OpenMP)
  const int n_threads = std::max(ncores, 1);
#endif

  // 0-based rows, columns and least squares components, checked
  const std::vector<std::size_t> rows = fbm_offsets(rowInd, nrow_fbm);
  const std::vector<std::size_t> cols = fbm_offsets(colInd, ncol_fbm);
  const std::vector<std::size_t> pcs =
    fbm_offsets(lsq_pcs, K, "lsq_pcs out of bounds.");

  // the genotype of each raw byte, decoded through the code256: 0, 1 or 2,
  // and missing for any other decoded value (NA, or another dosage), with
  // the rule of the GRM of gt_pca() (grm_z_lut()) and of the pairwise
  // kernels (see fbm_geno_classes())
  uint8_t geno_of_byte[256];
  fbm_geno_classes(BM, geno_of_byte);

  const double* p_V = V.begin();
  const std::size_t m_max = std::max<std::size_t>(m, 1);
  const std::size_t bs = (block_size >= static_cast<double>(m_max))
    ? m_max
    : static_cast<std::size_t>(block_size);
  NumericMatrix XV(n, K);
  double* p_XV = XV.begin();
  std::vector<double> miss_u(n * P, 0.0);
  std::vector<double> row_sums_sq(n, 0.0);
  std::vector<double> n_missing(n, 0.0);

  if (n > 0 && m > 0) {
  std::vector<double> Z(n * bs), Vb(bs * K);
  // Dense Mi/Wb buffers are allocated lazily only if a block has >=5% missing
  std::vector<double> Mi, Wb;
  std::vector<std::size_t> miss_offsets(K2 > 0 ? bs + 1 : 0, 0);
  std::vector<uint32_t> miss_i;
  std::vector<double> w_loc(P);

  for (std::size_t l0 = 0; l0 < m; l0 += bs) {
    const std::size_t nb = std::min(bs, m - l0);
    const std::size_t sparse_limit = (n * nb) / 20;
    bool sparse_mode = true;
    std::size_t block_miss = 0;
    if (K2 > 0) {
      miss_i.clear();
      miss_offsets[0] = 0;
    }

    // decode the block (one thread: see grm_fill_block() in gt_grm_plink.cpp)
    for (std::size_t s = 0; s < nb; s++) {
      const std::size_t l = l0 + s;
      const unsigned char* p_col = p_mat + cols[l] * nrow_fbm;
      // loci without a scale (monomorphic) are 0 for every genotype
      const bool scaled = scale[l] > 0 && std::isfinite(scale[l]);
      const double c = center[l];
      const double inv_s = scaled ? 1.0 / scale[l] : 0.0;
      double* z = &Z[s * n];
      // (the indicators of missing genotypes only for least squares)
      if (K2 > 0) {
        if (sparse_mode) {
          block_miss += pca_decode_locus<true>(
            p_col, rows.data(), n, geno_of_byte, c, inv_s, z,
            row_sums_sq.data(), n_missing.data(), nullptr, &miss_i
          );
          miss_offsets[s + 1] = miss_i.size();
          if (block_miss > sparse_limit) {
            // transition to dense Mi for the rest of this block
            if (Mi.empty()) {
              Mi.assign(n * bs, 0.0);
            } else {
              std::fill(Mi.begin(), Mi.begin() + n * nb, 0.0);
            }
            for (std::size_t ps = 0; ps <= s; ps++) {
              double* mi_col = &Mi[ps * n];
              for (std::size_t idx = miss_offsets[ps];
                   idx < miss_offsets[ps + 1]; idx++) {
                mi_col[miss_i[idx]] = 1.0;
              }
            }
            sparse_mode = false;
          }
        } else {
          block_miss += pca_decode_locus<true>(
            p_col, rows.data(), n, geno_of_byte, c, inv_s, z,
            row_sums_sq.data(), n_missing.data(), &Mi[s * n], nullptr
          );
        }
      } else {
        pca_decode_locus<false>(p_col, rows.data(), n, geno_of_byte, c,
                                inv_s, z, row_sums_sq.data(),
                                n_missing.data(), nullptr, nullptr);
      }
      // the loadings of this locus
      for (std::size_t k = 0; k < K; k++) Vb[s + k * nb] = p_V[l + k * m];
    }

    const bool dense_miss = (K2 > 0 && block_miss > 0 && !sparse_mode);
    if (dense_miss) {
      if (Wb.empty()) Wb.resize(bs * P);
      for (std::size_t s = 0; s < nb; s++) {
        const std::size_t l = l0 + s;
        std::size_t q = 0;
        for (std::size_t a = 0; a < K2; a++) {
          const double va = p_V[l + pcs[a] * m];
          for (std::size_t b = a; b < K2; b++, q++) {
            Wb[s + q * nb] = va * p_V[l + pcs[b] * m];
          }
        }
      }
    }

    // XV += Z V_block, and Miss += M W_block (dense when >=5% missing)
    if (use_blas) {
      int n_i = static_cast<int>(n), nb_i = static_cast<int>(nb);
      int K_i = static_cast<int>(K), P_i = static_cast<int>(P);
      double one = 1.0;
      if (K > 0) {
        F77_CALL(dgemm)("N", "N", &n_i, &K_i, &nb_i, &one, Z.data(), &n_i,
                        Vb.data(), &nb_i, &one, p_XV, &n_i FCONE FCONE);
      }
      if (dense_miss) {
        F77_CALL(dgemm)("N", "N", &n_i, &P_i, &nb_i, &one, Mi.data(), &n_i,
                        Wb.data(), &nb_i, &one, miss_u.data(), &n_i
                        FCONE FCONE);
      }
    } else {
      typedef Eigen::Map<Eigen::MatrixXd> MapMat;
      typedef Eigen::Map<const Eigen::MatrixXd> ConstMapMat;
      const Eigen::Index n_e = static_cast<Eigen::Index>(n);
      const Eigen::Index nb_e = static_cast<Eigen::Index>(nb);
      MapMat xv(p_XV, n_e, static_cast<Eigen::Index>(K));
      MapMat mu(miss_u.data(), n_e, static_cast<Eigen::Index>(P));
      ConstMapMat z(Z.data(), n_e, nb_e);
      ConstMapMat vb(Vb.data(), nb_e, static_cast<Eigen::Index>(K));
      ConstMapMat mi(dense_miss ? Mi.data() : nullptr,
                     dense_miss ? n_e : 0, dense_miss ? nb_e : 0);
      ConstMapMat wb(dense_miss ? Wb.data() : nullptr,
                     dense_miss ? nb_e : 0,
                     dense_miss ? static_cast<Eigen::Index>(P) : 0);
      // in parallel over blocks of individuals (rows)
      const Eigen::Index chunk = 256;
      const Eigen::Index n_chunks = (n_e + chunk - 1) / chunk;
      // (each product on the thread of its block of individuals: Eigen does
      // not use threads of its own, see the top of this file)
      #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
      for (Eigen::Index c = 0; c < n_chunks; c++) {
        Eigen::Index i0 = c * chunk;
        Eigen::Index ni = std::min(chunk, n_e - i0);
        if (K > 0) {
          xv.middleRows(i0, ni).noalias() += z.middleRows(i0, ni) * vb;
        }
        if (dense_miss) {
          mu.middleRows(i0, ni).noalias() += mi.middleRows(i0, ni) * wb;
        }
      }
    }

    // Sparse missingness update when 0 < block_miss <= 5% of block entries
    if (K2 > 0 && block_miss > 0 && sparse_mode) {
      for (std::size_t s = 0; s < nb; s++) {
        const std::size_t m0 = miss_offsets[s];
        const std::size_t m1 = miss_offsets[s + 1];
        if (m0 == m1) continue;
        const std::size_t l = l0 + s;
        std::size_t q = 0;
        for (std::size_t a = 0; a < K2; a++) {
          const double va = p_V[l + pcs[a] * m];
          for (std::size_t b = a; b < K2; b++, q++) {
            w_loc[q] = va * p_V[l + pcs[b] * m];
          }
        }
        for (std::size_t q2 = 0; q2 < P; q2++) {
          const double wq = w_loc[q2];
          double* mu_q = miss_u.data() + q2 * n;
          for (std::size_t idx = m0; idx < m1; idx++) {
            mu_q[miss_i[idx]] += wq;
          }
        }
      }
    }
    Rcpp::checkUserInterrupt();
  }
  }

  // the missing crossproducts as full (vectorised) K2 x K2 matrices
  NumericMatrix miss(no_init(n, K2 * K2));
  std::size_t q = 0;
  for (std::size_t a = 0; a < K2; a++) {
    for (std::size_t b = a; b < K2; b++, q++) {
      for (std::size_t i = 0; i < n; i++) {
        miss(i, a + b * K2) = miss_u[i + q * n];
        miss(i, b + a * K2) = miss_u[i + q * n];
      }
    }
  }
  return List::create(
    _["XV"] = XV,
    _["row_sums_sq"] = NumericVector(row_sums_sq.begin(), row_sums_sq.end()),
    _["n_missing"] = NumericVector(n_missing.begin(), n_missing.end()),
    _["miss"] = miss
  );
}
