/******************************************************************************/

// The Fortran string lengths of BLAS calls (FCONE) need USE_FC_LEN_T before
// the R headers are included
#define USE_FC_LEN_T
#include "pairwise_bitpacked.h"
#include <R_ext/BLAS.h>
// Eigen (from RcppEigen) provides portable, vectorised matrix products that
// do not depend on the BLAS that R uses
#include <Eigen/Core>
// (Cholesky decompositions of small systems, in grm_loci_lsq_cpp())
#include <Eigen/Cholesky>
#include <chrono>
#include <cmath>
#include <limits>

#ifndef FCONE
#define FCONE
#endif

/******************************************************************************/

/**
 * @brief Checked 0-based rows and columns of the FBM for rowInd and colInd
 *   (see fbm_offsets()).
 */
static void grm_offsets(XPtr<FBM> xpBM, const IntegerVector& rowInd,
                        const IntegerVector& colInd,
                        std::vector<std::size_t>& rows,
                        std::vector<std::size_t>& cols) {
  rows = fbm_offsets(rowInd, xpBM->nrow());
  cols = fbm_offsets(colInd, xpBM->ncol());
}

/**
 * @brief The standardised value of each genotype at each locus, and the
 *   genotype of each raw byte of the FBM.
 *
 * @details 4 values per locus, for genotypes 0, 1 and 2 and for missing
 *   (always 0): (g - center) / scale. Loci with a zero (or undefined) scale,
 *   i.e. monomorphic loci, are 0 for every genotype.
 *
 * @param BM the FBM.code256 of the genotypes
 * @param center,scale the centre (2 p) and scale of each of the m loci
 * @param m the number of loci
 * @param geno_of_byte filled with the genotype (0, 1, 2, or
 *   FBM_GENO_MISSING) of each raw byte, decoded through the code256 (see
 *   fbm_geno_classes())
 * @return the 4 m standardised values
 */
static std::vector<double> grm_z_lut(Environment BM,
                                     const NumericVector& center,
                                     const NumericVector& scale,
                                     std::size_t m,
                                     uint8_t* geno_of_byte) {
  if (static_cast<std::size_t>(center.size()) != m ||
      static_cast<std::size_t>(scale.size()) != m) {
    Rcpp::stop("center and scale should have one value per locus.");
  }
  // bytes decoding to anything other than 0, 1 or 2 are missing (3)
  fbm_geno_classes(BM, geno_of_byte);
  std::vector<double> zlut(4 * m, 0.0);
  for (std::size_t l = 0; l < m; l++) {
    if (scale[l] > 0 && std::isfinite(scale[l]) && std::isfinite(center[l])) {
      for (int g = 0; g < 3; g++) {
        zlut[4 * l + g] = (g - center[l]) / scale[l];
      }
    }
  }
  return zlut;
}

/**
 * @brief Fill a block of standardised genotypes.
 *
 * @details The n x nb block Z (column-major) gets the standardised genotypes
 *   of loci l0 to l0 + nb - 1. This is done on one thread: the fill is a
 *   small part of the work, and an OpenMP team spinning between blocks would
 *   compete with the threads of the BLAS (with 1,000 individuals, half the
 *   CPU time went to spinning).
 *
 * @param Z the block (n x nb doubles)
 * @param n,l0,nb the number of individuals, the first locus and the number
 *   of loci of the block
 * @param p_mat,nrow_fbm the raw bytes of the FBM and its number of rows
 * @param rows,cols the 0-based rows and columns of the individuals and loci
 * @param zlut,geno_of_byte the standardised values and the genotype of each
 *   raw byte (see grm_z_lut())
 * @return the number of missing genotypes in the block
 */
static std::size_t grm_fill_block(double* Z, std::size_t n, std::size_t l0,
                                  std::size_t nb, const unsigned char* p_mat,
                                  std::size_t nrow_fbm,
                                  const std::vector<std::size_t>& rows,
                                  const std::vector<std::size_t>& cols,
                                  const std::vector<double>& zlut,
                                  const uint8_t* geno_of_byte) {
  std::size_t n_missing = 0;
  for (std::size_t s = 0; s < nb; s++) {
    // the bytes of this locus are contiguous in the column-major FBM
    const unsigned char* p_col = p_mat + cols[l0 + s] * nrow_fbm;
    const double* lut = &zlut[4 * (l0 + s)];
    double* z = Z + s * n;
    for (std::size_t i = 0; i < n; i++) {
      uint8_t g = geno_of_byte[p_col[rows[i]]];
      n_missing += (g == FBM_GENO_MISSING);
      z[i] = lut[g];
    }
  }
  return n_missing;
}

// G (n x n, lower triangle) += Z Z^T, with Z an n x nb block (column-major).
// With use_blas, the BLAS that R uses (dsyrk): fastest with an optimised
// BLAS (OpenBLAS, MKL, Accelerate), but slow with R's reference BLAS (the
// default on Windows). Otherwise Eigen's own matrix product, in parallel over
// panels of columns of the lower triangle, which needs no BLAS. Eigen uses
// single precision, twice as fast as double, for sub-blocks of at most
// GRM_FLOAT_LOCI loci, whose products are added to the double accumulator:
// the relative error of the relationship matrix is then about 1e-7, well
// below the 6 significant digits that PLINK writes. With the vector
// instructions of every x86-64 CPU (SSE2), this runs at about the speed of
// OpenBLAS in double precision, many times faster than the reference BLAS.
static const std::size_t GRM_FLOAT_LOCI = 1024;

static void grm_rank_update(double* G, const double* Z, std::size_t n,
                            std::size_t nb, bool use_blas, int ncores) {
  if (use_blas) {
    int n_int = static_cast<int>(n);
    int nb_int = static_cast<int>(nb);
    double one = 1.0;
    F77_CALL(dsyrk)("L", "N", &n_int, &nb_int, &one, Z, &n_int, &one, G,
                    &n_int FCONE FCONE);
    return;
  }
  typedef Eigen::Map<Eigen::MatrixXd> MapMat;
  const Eigen::Index n_e = static_cast<Eigen::Index>(n);
  MapMat g(G, n_e, n_e);
  // panels of 256 columns: rows j0 to n - 1 of columns j0 to j0 + w - 1;
  // later panels are shorter, so use a dynamic schedule
  const Eigen::Index panel = 256;
  const Eigen::Index n_panels = (n_e + panel - 1) / panel;
  for (std::size_t s0 = 0; s0 < nb; s0 += GRM_FLOAT_LOCI) {
    const Eigen::Index ns =
      static_cast<Eigen::Index>(std::min(GRM_FLOAT_LOCI, nb - s0));
    // this sub-block of loci in single precision
    Eigen::MatrixXf zf = Eigen::Map<const Eigen::MatrixXd>(
      Z + s0 * n, n_e, ns).cast<float>();
    #pragma omp parallel for num_threads(ncores) schedule(dynamic, 1)
    for (Eigen::Index p = 0; p < n_panels; p++) {
      Eigen::Index j0 = p * panel;
      Eigen::Index w = std::min(panel, n_e - j0);
      Eigen::MatrixXf prod =
        zf.middleRows(j0, n_e - j0) * zf.middleRows(j0, w).transpose();
      g.block(j0, j0, n_e - j0, w) += prod.cast<double>();
    }
  }
}

// Seconds taken by grm_rank_update() for a random n x nb block, to choose
// the faster engine (see gt_pca())
// [[Rcpp::export]]
double grm_rank_update_seconds(int n, int nb, bool use_blas, int ncores) {
  std::vector<double> Z(static_cast<std::size_t>(n) * nb);
  for (std::size_t q = 0; q < Z.size(); q++) {
    Z[q] = static_cast<double>((q * 2654435761u) % 1000) / 500.0 - 1.0;
  }
  std::vector<double> G(static_cast<std::size_t>(n) * n, 0.0);
  auto start = std::chrono::steady_clock::now();
  grm_rank_update(G.data(), Z.data(), n, nb, use_blas, ncores);
  auto end = std::chrono::steady_clock::now();
  return std::chrono::duration<double>(end - start).count();
}

/******************************************************************************/

// Variance-standardised genetic relationship matrix with PLINK 1.9's handling
// of missing genotypes (plink --make-rel, which --pca decomposes):
//   G[i, j] = sum_l z_il z_jl / n_ij,
// where z_il = (g_il - 2 p_l) / sqrt(2 p_l (1 - p_l)) for valid genotypes and
// 0 for missing ones (and at monomorphic loci, which PLINK keeps in n_ij), and
// n_ij is the number of loci valid in both individuals.
// The numerator is accumulated over blocks of block_size loci (lower
// triangle), with the BLAS or with Eigen (use_blas, see grm_rank_update());
// the denominator is counted with the bit-packed popcount kernel of
// pairwise_bitpacked.h.
// center (2 p) and scale (sqrt(2 p (1 - p))) are given for the loci in colInd.
// Returns the full symmetric n x n matrix; pairs with no locus valid in both
// individuals are NaN (as in PLINK). The attribute "n_missing" gives the
// number of missing genotypes.
// [[Rcpp::export]]
NumericMatrix grm_plink_cpp(Environment BM,
                            const IntegerVector& rowInd,
                            const IntegerVector& colInd,
                            const NumericVector& center,
                            const NumericVector& scale,
                            int block_size,
                            int ncores,
                            bool use_blas) {
  XPtr<FBM> xpBM = BM["address"];
  const unsigned char* p_mat =
    static_cast<const unsigned char*>(xpBM->matrix());
  std::size_t nrow_fbm = xpBM->nrow();
  std::size_t n = rowInd.size();
  std::size_t m = colInd.size();
  if (block_size < 1) Rcpp::stop("block_size should be positive.");
  std::vector<std::size_t> rows, cols;
  grm_offsets(xpBM, rowInd, colInd, rows, cols);
  uint8_t geno_of_byte[256];
  std::vector<double> zlut = grm_z_lut(BM, center, scale, m, geno_of_byte);

  // numerator: G += Z Z^T for each block Z of standardised genotypes (lower
  // triangle only)
  NumericMatrix G(n, n);
  double* p_G = G.begin();
  std::size_t bs = std::min<std::size_t>(block_size, std::max<std::size_t>(m, 1));
  std::vector<double> Z(n * bs);
  std::size_t n_missing = 0;
  for (std::size_t l0 = 0; l0 < m; l0 += bs) {
    std::size_t nb = std::min(bs, m - l0);
    n_missing += grm_fill_block(Z.data(), n, l0, nb, p_mat, nrow_fbm, rows,
                                cols, zlut, geno_of_byte);
    grm_rank_update(p_G, Z.data(), n, nb, use_blas, ncores);
    Rcpp::checkUserInterrupt();
  }

  // denominator: the number of loci valid in both individuals, for the packed
  // lower triangle (pair (j, i), j >= i, at tri_start[i] + j - i); without
  // missing genotypes, it is the number of loci for every pair
  std::vector<std::size_t> tri_start;
  std::vector<uint32_t> counts;
  if (n_missing > 0) {
    counts = pw_bitpacked_counts<PwValid>(BM, rowInd, colInd, tri_start,
                                          ncores);
  }

  // divide, and copy the lower triangle into the upper one
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t i = 0; i < n; i++) {
    for (std::size_t j = i; j < n; j++) {
      double n_valid = (n_missing > 0) ?
        static_cast<double>(counts[tri_start[i] + j - i]) :
        static_cast<double>(m);
      double value = n_valid > 0 ? p_G[j + i * n] / n_valid : nan;
      p_G[j + i * n] = value;
      p_G[i + j * n] = value;
    }
  }
  // the number of missing genotypes, so that gt_pca() can record whether the
  // genotypes it decomposed were complete (pairwise_grm() drops it)
  G.attr("n_missing") = static_cast<double>(n_missing);
  return G;
}

// Loadings of a gt_pca(): V = Z^T U / d, with Z the standardised
// genotypes (missing as 0) of the loci in colInd, U the n x k eigenvectors
// and d the singular values; for complete data, this is V of the singular
// value decomposition Z = U D V^T.
// [[Rcpp::export]]
NumericMatrix grm_loadings_cpp(Environment BM,
                               const IntegerVector& rowInd,
                               const IntegerVector& colInd,
                               const NumericVector& center,
                               const NumericVector& scale,
                               const NumericMatrix& U,
                               const NumericVector& d,
                               int block_size,
                               int ncores,
                               bool use_blas) {
  XPtr<FBM> xpBM = BM["address"];
  const unsigned char* p_mat =
    static_cast<const unsigned char*>(xpBM->matrix());
  std::size_t nrow_fbm = xpBM->nrow();
  std::size_t n = rowInd.size();
  std::size_t m = colInd.size();
  std::size_t k = U.ncol();
  if (static_cast<std::size_t>(U.nrow()) != n ||
      static_cast<std::size_t>(d.size()) != k) {
    Rcpp::stop("U should be n x k and d of length k.");
  }
  if (block_size < 1) Rcpp::stop("block_size should be positive.");
  std::vector<std::size_t> rows, cols;
  grm_offsets(xpBM, rowInd, colInd, rows, cols);
  uint8_t geno_of_byte[256];
  std::vector<double> zlut = grm_z_lut(BM, center, scale, m, geno_of_byte);

  NumericMatrix V(m, k);
  double* p_V = V.begin();
  const double* p_U = U.begin();
  std::size_t bs = std::min<std::size_t>(block_size, std::max<std::size_t>(m, 1));
  std::vector<double> Z(n * bs);
  std::vector<double> block(bs * k);
  int n_int = static_cast<int>(n);
  int k_int = static_cast<int>(k);
  double one = 1.0, zero = 0.0;
  for (std::size_t l0 = 0; l0 < m; l0 += bs) {
    std::size_t nb = std::min(bs, m - l0);
    grm_fill_block(Z.data(), n, l0, nb, p_mat, nrow_fbm, rows, cols, zlut,
                   geno_of_byte);
    // block (nb x k) = Z^T (nb x n) U (n x k), with the BLAS or Eigen
    int nb_int = static_cast<int>(nb);
    if (use_blas) {
      F77_CALL(dgemm)("T", "N", &nb_int, &k_int, &n_int, &one, Z.data(),
                      &n_int, p_U, &n_int, &zero, block.data(), &nb_int
                      FCONE FCONE);
    } else {
      Eigen::Map<const Eigen::MatrixXd> z(Z.data(), n_int, nb_int);
      Eigen::Map<const Eigen::MatrixXd> u(p_U, n_int, k_int);
      Eigen::Map<Eigen::MatrixXd> out(block.data(), nb_int, k_int);
      out.noalias() = z.transpose() * u;
    }
    // copy into V (m x k, column-major), dividing by d
    for (std::size_t c = 0; c < k; c++) {
      for (std::size_t s = 0; s < nb; s++) {
        p_V[(l0 + s) + c * m] = block[s + c * nb] / d[c];
      }
    }
    Rcpp::checkUserInterrupt();
  }
  return V;
}

/******************************************************************************/

/**
 * @brief Least squares regression of each locus on an intercept and the
 *   columns of S, over the individuals genotyped at that locus (the loadings
 *   of the loci in gt_dapc() with a PCA of missing genotypes).
 *
 * @details S (n x K) holds (scaled) scores of the PCA. With X = [1, S]
 *   (n x q, q = K + 1), O the individuals genotyped at locus l and z_l its
 *   standardised genotypes (as in grm_plink_cpp()), the coefficients b_l
 *   solve
 *     (X_O^T X_O) b_l = X_O^T z_O,
 *   with
 *     X_O^T X_O = X^T X - sum_{i missing at l} x_i x_i^T, and
 *     X_O^T z_O = sum_g z(g) sum_{i with genotype g at l} x_i,
 *   since z takes one value z(g) for each genotype g (0, 1, 2) of a locus.
 *   Each locus therefore needs, from its bytes, the sums of x_i over the
 *   individuals with genotypes 1 and 2 (those with genotype 0 are the rest)
 *   and the sum of the products w_i = x_i x_i^T (the P = q(q+1)/2 entries
 *   a <= b) over the missing individuals; the first q entries of w_i (the
 *   pairs (0, b)) are x_i itself. This reads each genotype once, without
 *   decoding blocks of doubles or matrix products (which took 8 times longer
 *   on 1,043 individuals and 643,591 loci with 44% missing genotypes), in
 *   parallel over the loci. The q x q system of each locus is then solved by
 *   a Cholesky decomposition.
 *   With complete genotypes, and columns of S that are orthogonal and of
 *   mean 0 (the scores of a PCA), the coefficients of S are the loadings V
 *   of the PCA, up to the scale of S.
 *   Loci genotyped in fewer than q individuals, or whose system is nearly
 *   singular (reciprocal condition number below 1e-10, as in the least
 *   squares of predict.gt_pca()), get NA.
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd,colInd the (1-based) rows and columns of the individuals and
 *   loci
 * @param center,scale the centre and scale of each locus
 * @param S the n x K regressors (without the intercept)
 * @param ncores the number of OpenMP threads
 * @return the m x K coefficients of the columns of S (not of the
 *   intercept), with the number of individuals genotyped at each locus as
 *   the attribute "n_genotyped" (for the minimum that gt_dapc() asks for,
 *   see max_missing)
 */
// [[Rcpp::export]]
NumericMatrix grm_loci_lsq_cpp(Environment BM,
                               const IntegerVector& rowInd,
                               const IntegerVector& colInd,
                               const NumericVector& center,
                               const NumericVector& scale,
                               const NumericMatrix& S,
                               int ncores) {
  XPtr<FBM> xpBM = BM["address"];
  const unsigned char* p_mat =
    static_cast<const unsigned char*>(xpBM->matrix());
  const std::size_t nrow_fbm = xpBM->nrow();
  const std::size_t n = rowInd.size();
  const std::size_t m = colInd.size();
  const std::size_t K = S.ncol();
  // the columns of X = [1, S], and the number of their distinct products
  const std::size_t q = K + 1;
  const std::size_t P = q * (q + 1) / 2;
  if (static_cast<std::size_t>(S.nrow()) != n) {
    Rcpp::stop("S should have one row per individual.");
  }
  std::vector<std::size_t> rows, cols;
  grm_offsets(xpBM, rowInd, colInd, rows, cols);
  uint8_t geno_of_byte[256];
  std::vector<double> zlut = grm_z_lut(BM, center, scale, m, geno_of_byte);

  // the products w_i of each individual (row-major, n x P2, pairs a <= b in
  // the order (0, 0), (0, 1), ..., (0, q - 1), (1, 1), ...), so that the
  // first q entries of w_i are x_i; and X^T X, their sums over individuals.
  // The rows are padded with zeros to an even number of entries (P2), and
  // the regressors are summed over an even number of entries (q2; the extra
  // entry is never read), so that the compiler can add them two at a time
  const std::size_t P2 = (P + 1) / 2 * 2;
  const std::size_t q2 = (q + 1) / 2 * 2;
  const double* p_S = S.begin();
  std::vector<double> W(n * P2, 0.0), xtx(P, 0.0);
  // pair_index[a + b * q]: the index, among the P products, of the pair (a, b)
  std::vector<std::size_t> pair_index(q * q);
  std::vector<double> x(q);
  for (std::size_t i = 0; i < n; i++) {
    x[0] = 1.0;
    for (std::size_t k = 0; k < K; k++) x[k + 1] = p_S[i + k * n];
    std::size_t p = 0;
    for (std::size_t a = 0; a < q; a++) {
      for (std::size_t b = a; b < q; b++, p++) {
        W[i * P2 + p] = x[a] * x[b];
        xtx[p] += x[a] * x[b];
        pair_index[a + b * q] = p;
        pair_index[b + a * q] = p;
      }
    }
  }

  NumericMatrix B(m, K);
  double* p_B = B.begin();
  // the number of individuals genotyped at each locus
  IntegerVector n_genotyped(m);
  int* p_n = n_genotyped.begin();
  // (NA_REAL is read once, outside the parallel loops)
  const double na = NA_REAL;
  // the loci are processed in chunks, to check for user interrupts
  const std::size_t chunk = 16384;
  for (std::size_t l0 = 0; l0 < m; l0 += chunk) {
    const Eigen::Index nb = static_cast<Eigen::Index>(std::min(chunk, m - l0));
    #pragma omp parallel num_threads(ncores)
    {
      // the sums of x_i over the individuals with genotypes 1 and 2, and of
      // w_i over the missing ones (rows 1 to 3 of acc, of P2 entries each)
      std::vector<double> acc(4 * P2);
      Eigen::MatrixXd A(q, q);
      Eigen::VectorXd rhs(q), beta(q);
      Eigen::LLT<Eigen::MatrixXd> llt(q);
      #pragma omp for schedule(dynamic, 64)
      for (Eigen::Index s = 0; s < nb; s++) {
        const std::size_t l = l0 + s;
        // the bytes of this locus are contiguous in the column-major FBM
        const unsigned char* p_col = p_mat + cols[l] * nrow_fbm;
        std::fill(acc.begin(), acc.end(), 0.0);
        for (std::size_t i = 0; i < n; i++) {
          const uint8_t g = geno_of_byte[p_col[rows[i]]];
          // (genotype 0 is not summed: it is the rest)
          if (g == 0) continue;
          // x_i (the first q entries of w_i) for genotypes 1 and 2, all of
          // w_i for missing genotypes, two entries at a time
          const std::size_t len = (g == FBM_GENO_MISSING) ? P2 : q2;
          const double* __restrict w = &W[i * P2];
          double* __restrict a = &acc[g * P2];
          for (std::size_t k = 0; k < len; k += 2) {
            a[k] += w[k];
            a[k + 1] += w[k + 1];
          }
        }
        const double* miss = &acc[3 * P2];
        // X_O^T z_O, from the sums by genotype (those of genotype 0 are the
        // totals minus the others)
        const double* lut = &zlut[4 * l];
        for (std::size_t b = 0; b < q; b++) {
          const double sum1 = acc[P2 + b];
          const double sum2 = acc[2 * P2 + b];
          const double sum0 = xtx[b] - sum1 - sum2 - miss[b];
          rhs[b] = lut[0] * sum0 + lut[1] * sum1 + lut[2] * sum2;
        }
        // X_O^T X_O
        for (std::size_t a = 0; a < q; a++) {
          for (std::size_t b = 0; b < q; b++) {
            const std::size_t pq = pair_index[a + b * q];
            A(a, b) = xtx[pq] - miss[pq];
          }
        }
        // the number of individuals genotyped is the entry of the intercept
        // (a sum of ones, so an exact integer)
        p_n[l] = static_cast<int>(A(0, 0) + 0.5);
        bool ok = A(0, 0) > static_cast<double>(q) - 0.5;
        if (ok) {
          llt.compute(A);
          ok = llt.info() == Eigen::Success && llt.rcond() >= 1e-10;
        }
        if (ok) beta = llt.solve(rhs);
        for (std::size_t k = 0; k < K; k++) {
          p_B[l + k * m] = ok ? beta[k + 1] : na;
        }
      }
    }
    Rcpp::checkUserInterrupt();
  }
  B.attr("n_genotyped") = n_genotyped;
  return B;
}
