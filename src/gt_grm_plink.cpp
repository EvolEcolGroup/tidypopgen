/******************************************************************************/

// The Fortran string lengths of BLAS calls (FCONE) need USE_FC_LEN_T before
// the R headers are included
#define USE_FC_LEN_T
#include "pairwise_bitpacked.h"
#include <R_ext/BLAS.h>
// Eigen's products must run on the thread that calls them, inside the
// package's own OpenMP regions, so that results do not depend on the number
// of cores: src/Makevars defines EIGEN_DONT_PARALLELIZE (see
// grm_rank_update_single() in gt_grm_plink.cpp)
#ifndef EIGEN_DONT_PARALLELIZE
#error "EIGEN_DONT_PARALLELIZE should be defined (see src/Makevars)"
#endif
// Eigen (from RcppEigen) provides portable, vectorised matrix products that
// do not depend on the BLAS that R uses
#include <Eigen/Core>
// (Cholesky decompositions of small systems, in grm_loci_lsq_cpp())
#include <Eigen/Cholesky>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
// (omp_get_thread_num(), in grm_loadings_cpp() and grm_rank_update_single())
#ifdef _OPENMP
#include <omp.h>
#endif
// (dladdr(), dlopen() and dlsym(): the single-precision products of R's BLAS
// library are looked up at run time, see grm_blas_single())
#ifndef _WIN32
#include <dlfcn.h>
#define GRM_BLAS_LOOKUP 1
#endif

#ifndef FCONE
#define FCONE
#endif
#ifndef FCLEN
#define FCLEN
#endif

/******************************************************************************/

// Single-precision products with R's BLAS library (engine "blas_single").
//
// R's interface to the BLAS (R_ext/BLAS.h) has only double-precision routines,
// and R's reference BLAS (the default on Windows and in the CRAN builds for
// macOS) has no single-precision ones. Optimised libraries have them, and
// sgemm is about twice as fast as dsyrk (on an i9-13900, OpenBLAS 0.3.26: 159
// and 79 GFLOPS on one core). grm_blas_single() looks for them at run time in
// the library that provides R's dsyrk, so that they come from the same BLAS
// as R's products, and nothing is linked or loaded beyond what R uses.
//
// They are used only with OpenBLAS (identified by openblas_get_config()), from
// version 0.3.10, in its builds for threads (openblas_get_parallel() 1 for
// pthreads, 2 for OpenMP): grm_rank_update_single() calls sgemm from several
// OpenMP threads at once, each on its own panel of the GRM, with OpenBLAS's own
// threads set to one (openblas_set_num_threads(), restored afterwards; see
// GrmBlasThreads), as OpenBLAS advises for programs that call it from several
// threads. Its versions 0.3.4 to 0.3.10 fixed races between such calls (0.3.4
// also added the version to openblas_get_config()); its single-threaded
// builds are only safe to call from several threads when built with
// USE_LOCKING, which cannot be checked, so they are not used. Other libraries
// (MKL, BLIS, Accelerate, FlexiBLAS) are not looked for, as their threads
// would need to be controlled in other ways. Sharing the products of tiles of
// the GRM among the package's own threads, rather than one call on
// OpenBLAS's threads, was faster on the i9-13900, whose performance and
// efficiency cores differ in speed: OpenBLAS gives each of its threads an
// equal share of a product, so the slower cores held up the others (17,468
// individuals, blocks of 1,024 loci: one ssyrk on OpenBLAS's threads, then
// added to the GRM, 694 GFLOPS on the 8 performance cores and 655 on 23
// threads; tiles on the package's threads, 856 and 1,108; dsyrk, 517 and
// 466; see grm_rank_update_single()). Each tile's product is then always
// computed by the same single-threaded call, so the GRM is the same whatever
// the number of cores. Not looked for on Windows (no dlfcn.h).

// sgemm_ (Fortran interface, with the hidden lengths of its two character
// arguments, as R's BLAS.h declares dgemm_)
typedef void (*grm_sgemm_t)(const char*, const char*, const int*, const int*,
                            const int*, const float*, const float*,
                            const int*, const float*, const int*,
                            const float*, float*, const int* FCLEN FCLEN);

// The single-precision products of R's BLAS library, if usable (see above):
// sgemm, and the functions that get and set OpenBLAS's number of threads.
struct GrmBlasSingle {
  grm_sgemm_t sgemm = nullptr;
  int (*get_threads)() = nullptr;
  void (*set_threads)(int) = nullptr;
  // the largest number of threads that may call sgemm at once (see
  // grm_find_blas_single())
  int max_callers = 0;
};

// A pointer to a function from one to an object, and back (as dlsym() returns
// and dladdr() takes them), without the cast between the two kinds of
// pointers that ISO C++ leaves to the compiler
template <class To, class From>
static To grm_pointer_cast(From from) {
  static_assert(sizeof(To) == sizeof(From), "pointers of different sizes");
  To to;
  std::memcpy(&to, &from, sizeof(To));
  return to;
}

// Look for the single-precision products in the library that provides R's
// dsyrk (see above); the result is empty when they cannot be used.
static GrmBlasSingle grm_find_blas_single() {
  GrmBlasSingle found;
#ifdef GRM_BLAS_LOOKUP
  // the library of R's dsyrk
  Dl_info info;
  void* dsyrk_address = grm_pointer_cast<void*>(&F77_NAME(dsyrk));
  if (dladdr(dsyrk_address, &info) == 0 || info.dli_fname == nullptr) {
    return found;
  }
  // (already loaded by R: RTLD_NOLOAD only gives a handle to it)
  void* lib = dlopen(info.dli_fname, RTLD_LAZY | RTLD_NOLOAD);
  if (lib == nullptr) return found;
  // OpenBLAS, version 0.3.10 or later ("OpenBLAS 0.3.26 DYNAMIC_ARCH ...")
  typedef char* (*config_t)();
  config_t config =
    grm_pointer_cast<config_t>(dlsym(lib, "openblas_get_config"));
  const char* cfg = (config != nullptr) ? config() : nullptr;
  int major = 0, minor = 0, patch = 0;
  bool openblas = cfg != nullptr &&
    std::sscanf(cfg, "OpenBLAS %d.%d.%d", &major, &minor, &patch) == 3 &&
    (major > 0 || minor > 3 || (minor == 3 && patch >= 10)) &&
    std::strstr(cfg, "USE64BITINT") == nullptr &&
    std::strstr(cfg, "INTERFACE64") == nullptr;
  // a build for threads (pthreads, 1, or OpenMP, 2; not a single-threaded
  // build, 0)
  typedef int (*parallel_t)();
  parallel_t parallel =
    grm_pointer_cast<parallel_t>(dlsym(lib, "openblas_get_parallel"));
  openblas = openblas && parallel != nullptr &&
    (parallel() == 1 || parallel() == 2);
  if (openblas) {
    found.sgemm = grm_pointer_cast<grm_sgemm_t>(dlsym(lib, "sgemm_"));
    found.get_threads = grm_pointer_cast<int (*)()>(
      dlsym(lib, "openblas_get_num_threads"));
    found.set_threads = grm_pointer_cast<void (*)(int)>(
      dlsym(lib, "openblas_set_num_threads"));
    if (found.sgemm == nullptr || found.get_threads == nullptr ||
        found.set_threads == nullptr) {
      found = GrmBlasSingle();
    }
    // OpenBLAS keeps a fixed pool of memory buffers, at least 50 and twice
    // its MAX_THREADS (e.g. 128 for the MAX_THREADS=64 of Debian's and
    // Ubuntu's builds), and each call on one thread takes one of them while
    // it runs; with more calls at once than buffers, OpenBLAS stops the
    // program ("too many memory regions"). The package's threads that call
    // sgemm at once are therefore at most MAX_THREADS (half the buffers),
    // read from openblas_get_config(), or 25 when it does not say
    const char* max_threads = std::strstr(cfg, "MAX_THREADS=");
    int max_callers = 25;
    if (max_threads != nullptr &&
        std::sscanf(max_threads, "MAX_THREADS=%d", &max_callers) != 1) {
      max_callers = 25;
    }
    found.max_callers = std::max(max_callers, 1);
  }
  // (the library stays loaded: R uses it)
  dlclose(lib);
#endif
  return found;
}

// The single-precision products, looked up once per session
static const GrmBlasSingle& grm_blas_single() {
  static const GrmBlasSingle found = grm_find_blas_single();
  return found;
}

// Whether engine "blas_single" can be used (see above), for gt_pca() and
// pairwise_grm()
// [[Rcpp::export]]
bool grm_blas_single_available() {
  return grm_blas_single().sgemm != nullptr;
}

// OpenBLAS on one thread while this object exists, then on as many as before
// (also when an interrupt or an error ends the products early)
class GrmBlasThreads {
public:
  explicit GrmBlasThreads(const GrmBlasSingle& blas) : blas_(blas) {
    old_ = blas_.get_threads();
    if (old_ != 1) blas_.set_threads(1);
  }
  ~GrmBlasThreads() {
    if (old_ != 1) blas_.set_threads(old_);
  }
private:
  const GrmBlasSingle& blas_;
  int old_;
};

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
 *   of loci l0 to l0 + nb - 1, in double precision (T = double) or rounded to
 *   single precision (T = float, the same values as the doubles cast to
 *   float). With the BLAS in double precision, grm_plink_cpp() calls it on
 *   one thread: the fill is a small part of the work, and an OpenMP team
 *   spinning between blocks would compete with the threads of the BLAS (with
 *   1,000 individuals, half the CPU time went to spinning). With the
 *   single-precision engines, whose products run on the package's own
 *   threads, and in grm_loadings_cpp(), several threads call it at once, each
 *   on its own loci (it only reads the FBM and the lookup tables).
 *
 * @param Z the block (n x nb values)
 * @param n,l0,nb the number of individuals, the first locus and the number
 *   of loci of the block
 * @param p_mat,nrow_fbm the raw bytes of the FBM and its number of rows
 * @param rows,cols the 0-based rows and columns of the individuals and loci
 * @param zlut,geno_of_byte the standardised values and the genotype of each
 *   raw byte (see grm_z_lut())
 */
template <class T>
static void grm_fill_block(T* Z, std::size_t n, std::size_t l0,
                           std::size_t nb, const unsigned char* p_mat,
                           std::size_t nrow_fbm,
                           const std::vector<std::size_t>& rows,
                           const std::vector<std::size_t>& cols,
                           const std::vector<double>& zlut,
                           const uint8_t* geno_of_byte) {
  for (std::size_t s = 0; s < nb; s++) {
    // the bytes of this locus are contiguous in the column-major FBM
    const unsigned char* p_col = p_mat + cols[l0 + s] * nrow_fbm;
    const double* lut = &zlut[4 * (l0 + s)];
    T* z = Z + s * n;
    for (std::size_t i = 0; i < n; i++) {
      z[i] = static_cast<T>(lut[geno_of_byte[p_col[rows[i]]]]);
    }
  }
}

// The engines of the products of the GRM (see grm_rank_update_blas() and
// grm_rank_update_single())
enum GrmEngine { GRM_INTERNAL, GRM_BLAS, GRM_BLAS_SINGLE };

// G (n x n, lower triangle) += Z Z^T, with Z an n x nb block (column-major),
// with one of three engines:
// - GRM_BLAS: the BLAS that R uses (dsyrk), in double precision, on the
//   BLAS's own threads: fastest with an optimised BLAS (OpenBLAS, MKL,
//   Accelerate), but slow with R's reference BLAS (the default on Windows).
// - GRM_INTERNAL: Eigen's own matrix product, which needs no BLAS.
// - GRM_BLAS_SINGLE: the single-precision sgemm of R's BLAS library, when it
//   is OpenBLAS (see grm_blas_single()).
// The last two (grm_rank_update_single(), on a block Z already in single
// precision) use single precision, twice as fast as double, for sub-blocks
// of at most GRM_FLOAT_LOCI loci, whose products are added to the double
// accumulator: the relative error of the relationship matrix is then about
// 1e-7, well below the 6 significant digits that PLINK writes (on 16,161
// individuals of the AADR, the PC scores differed from those of dsyrk by at
// most 2e-6 of their standard deviation). They run in parallel on the
// package's own threads (a dynamic schedule), over panels of GRM_PANEL
// columns of the lower triangle (rows j0 to n - 1 of columns j0 to j0 + w -
// 1), each product on the thread of its task:
// - Eigen's (with the vector instructions of every x86-64 CPU, SSE2, about
//   the speed of OpenBLAS in double precision, many times faster than the
//   reference BLAS), one task per panel;
// - OpenBLAS's sgemm on one thread, one task per tile of a panel, of
//   GRM_TILE rows, or GRM_TILE / 2 when that would give fewer than
//   GRM_MIN_TILES tiles (see grm_tile_rows()), into the thread's own buffer
//   of GRM_TILE x GRM_PANEL floats (panel_bufs, at least one per thread,
//   allocated by the caller), added to G by that thread. Tiles give enough
//   tasks for all the threads with a few thousand individuals, and on CPUs
//   with cores of different speeds a slow core does not hold up the others
//   for long: on the 8 performance and 15 efficiency cores of an i9-13900,
//   with 1,043 individuals, whose 5 panels are of unequal sizes, panels ran
//   at 305 GFLOPS on the performance cores and 169 on 23 threads, tiles of
//   256 rows (15) at 599 and 366, and of 128 rows (25) at 572 and 576
//   (dsyrk: 445 and 458); with 17,468 individuals, tiles of 256 rows ran at
//   856 and 1,108 GFLOPS, of 128 rows at 827 and 1,063 (dsyrk: 517 and
//   466). OpenBLAS's rounding depends on the shape of each product, so the
//   tiles depend only on n, never on the number of threads.
// Without EIGEN_DONT_PARALLELIZE (defined in src/Makevars), Eigen runs a large
// product on threads of its own unless it is called from an active parallel
// region, i.e. one of more than one thread, so with ncores = 1 it used more
// cores than n_cores and summed the single-precision products in another
// order (the GRM differed from that of ncores >= 2); and its number of
// threads is shared by every package in the process (Eigen::setNbThreads()).
// With either single-precision engine, the products, and so the GRM, are the
// same whatever ncores.
static const std::size_t GRM_FLOAT_LOCI = 1024;
static const std::size_t GRM_PANEL = 256;
static const std::size_t GRM_TILE = 256;
static const std::size_t GRM_MIN_TILES = 64;

// The number of rows of the tiles of engine "blas_single" for n individuals:
// GRM_TILE, or half of it when that would give fewer than GRM_MIN_TILES
// tiles (a function of n only, so that the GRM does not depend on the
// number of threads; see above)
static std::size_t grm_tile_rows(std::size_t n) {
  std::size_t n_tiles = 0;
  for (std::size_t j0 = 0; j0 < n; j0 += GRM_PANEL) {
    n_tiles += (n - j0 + GRM_TILE - 1) / GRM_TILE;
  }
  return n_tiles < GRM_MIN_TILES ? GRM_TILE / 2 : GRM_TILE;
}

static void grm_rank_update_blas(double* G, const double* Z, std::size_t n,
                                 std::size_t nb) {
  if (n == 0 || nb == 0) return;
  int n_int = static_cast<int>(n);
  int nb_int = static_cast<int>(nb);
  double one = 1.0;
  F77_CALL(dsyrk)("L", "N", &n_int, &nb_int, &one, Z, &n_int, &one, G,
                  &n_int FCONE FCONE);
}

static void grm_rank_update_single(double* G, const float* Z, std::size_t n,
                                   std::size_t nb, GrmEngine engine,
                                   int ncores,
                                   std::vector<std::vector<float>>&
                                     panel_bufs) {
  typedef Eigen::Map<Eigen::MatrixXd> MapMat;
  const Eigen::Index n_e = static_cast<Eigen::Index>(n);
  MapMat g(G, n_e, n_e);
#ifdef _OPENMP
  // (at least one thread, as in grm_loadings_cpp(); only for OpenMP)
  const int n_threads = std::max(ncores, 1);
#endif
  // the tasks (first column j0 and first row r0 of each): whole panels with
  // Eigen, tiles with OpenBLAS (see grm_tile_rows()); later panels are
  // shorter, and the last tile of a panel too, so use a dynamic schedule
  const Eigen::Index panel = static_cast<Eigen::Index>(GRM_PANEL);
  const Eigen::Index tile = engine == GRM_BLAS_SINGLE ?
    static_cast<Eigen::Index>(grm_tile_rows(n)) : n_e;
  std::vector<Eigen::Index> task_j0, task_r0;
  for (Eigen::Index j0 = 0; j0 < n_e; j0 += panel) {
    for (Eigen::Index r0 = j0; r0 < n_e; r0 += tile) {
      task_j0.push_back(j0);
      task_r0.push_back(r0);
    }
  }
  const Eigen::Index n_tasks = static_cast<Eigen::Index>(task_j0.size());
  const GrmBlasSingle& blas = grm_blas_single();
#ifdef _OPENMP
  // with OpenBLAS, at most blas.max_callers threads call sgemm at once (see
  // grm_find_blas_single()); the tiles do not depend on the number of
  // threads, so neither does the GRM
  const int team = engine == GRM_BLAS_SINGLE ?
    std::min(n_threads, blas.max_callers) : n_threads;
#endif
  for (std::size_t s0 = 0; s0 < nb; s0 += GRM_FLOAT_LOCI) {
    const Eigen::Index ns =
      static_cast<Eigen::Index>(std::min(GRM_FLOAT_LOCI, nb - s0));
    // this sub-block of loci (n x ns, column-major)
    const float* p_zf = Z + s0 * n;
    Eigen::Map<const Eigen::MatrixXf> zf(p_zf, n_e, ns);
    #pragma omp parallel for num_threads(team) schedule(dynamic, 1)
    for (Eigen::Index t = 0; t < n_tasks; t++) {
      const Eigen::Index j0 = task_j0[t], r0 = task_r0[t];
      const Eigen::Index w = std::min(panel, n_e - j0);
      const Eigen::Index m = std::min(tile, n_e - r0);
      if (engine == GRM_BLAS_SINGLE) {
        // rows r0 to r0 + m - 1 of the sub-block, times rows j0 to j0 + w - 1,
        // transposed, into this thread's buffer (m x w)
#ifdef _OPENMP
        float* prod = panel_bufs[omp_get_thread_num()].data();
#else
        float* prod = panel_bufs[0].data();
#endif
        const int m_int = static_cast<int>(m);
        const int w_int = static_cast<int>(w);
        const int ns_int = static_cast<int>(ns);
        const int n_int = static_cast<int>(n_e);
        const float one = 1.0f, zero = 0.0f;
        blas.sgemm("N", "T", &m_int, &w_int, &ns_int, &one, p_zf + r0, &n_int,
                   p_zf + j0, &n_int, &zero, prod, &m_int FCONE FCONE);
        // added to rows r0 to r0 + m - 1 of columns j0 to j0 + w - 1 of G
        for (Eigen::Index c = 0; c < w; c++) {
          double* g_col = G + (j0 + c) * n_e + r0;
          const float* prod_col = prod + c * m;
          for (Eigen::Index r = 0; r < m; r++) {
            g_col[r] += prod_col[r];
          }
        }
      } else {
        // (a whole panel: r0 is j0, and m is n - j0)
        Eigen::MatrixXf prod =
          zf.middleRows(r0, m) * zf.middleRows(j0, w).transpose();
        g.block(r0, j0, m, w) += prod.cast<double>();
      }
    }
  }
}

/******************************************************************************/

/**
 * @brief The number of missing genotypes of the individuals and loci used.
 *
 * @details One pass over the bytes of the FBM, in parallel over the loci (a
 *   dynamic schedule, as the cores may differ in speed), decoded through
 *   geno_of_byte (see grm_z_lut()). It reads each genotype once, so it costs
 *   little next to the relationship matrix, whose cost grows with the square
 *   of the number of individuals.
 *
 * @param p_mat,nrow_fbm the raw bytes of the FBM and its number of rows
 * @param rows,cols the 0-based rows and columns of the individuals and loci
 * @param geno_of_byte the genotype of each raw byte (see grm_z_lut())
 * @param ncores the number of OpenMP threads (one if below 1)
 * @return the number of missing genotypes
 */
static bool grm_has_missing(const unsigned char* p_mat,
                            std::size_t nrow_fbm,
                            const std::vector<std::size_t>& rows,
                            const std::vector<std::size_t>& cols,
                            const uint8_t* geno_of_byte,
                            int ncores) {
  const std::size_t n = rows.size();
  const std::ptrdiff_t m = static_cast<std::ptrdiff_t>(cols.size());
  if (n == 0 || m == 0) return false;
  // Quick sequential probe of locus 0: avoids OpenMP overhead on datasets
  // with missing data at the first locus
  {
    const unsigned char* p_col0 = p_mat + cols[0] * nrow_fbm;
    for (std::size_t i = 0; i < n; i++) {
      if (geno_of_byte[p_col0[rows[i]]] == FBM_GENO_MISSING) return true;
    }
  }
  if (m == 1) return false;
  std::atomic<bool> found(false);
#ifdef _OPENMP
  // (at least one thread, as in grm_loadings_cpp(); only for OpenMP)
  const int n_threads = std::max(ncores, 1);
#endif
  #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 256)
  for (std::ptrdiff_t l = 1; l < m; l++) {
    if (found.load(std::memory_order_relaxed)) continue;
    const unsigned char* p_col = p_mat + cols[l] * nrow_fbm;
    for (std::size_t i = 0; i < n; i++) {
      if (geno_of_byte[p_col[rows[i]]] == FBM_GENO_MISSING) {
        found.store(true, std::memory_order_relaxed);
        break;
      }
    }
  }
  return found.load(std::memory_order_relaxed);
}

// Variance-standardised genetic relationship matrix with PLINK 1.9's handling
// of missing genotypes (plink --make-rel, which --pca decomposes):
//   G[i, j] = sum_l z_il z_jl / n_ij,
// where z_il = (g_il - 2 p_l) / sqrt(2 p_l (1 - p_l)) for valid genotypes and
// 0 for missing ones (and at monomorphic loci, which PLINK keeps in n_ij), and
// n_ij is the number of loci valid in both individuals.
// The denominator is counted first, with the bit-packed popcount kernel of
// pairwise_bitpacked.h (only when some genotypes are missing: otherwise it is
// the number of loci for every pair), so that pairs with no locus valid in
// both individuals are known before the numerator, which takes most of the
// time (its cost grows with n^2 m). With stop_empty (gt_pca(), which cannot
// decompose a matrix with such pairs), the function then returns at once: a
// 0 x 0 matrix with the attributes below (on the full AADR, 17,468
// individuals, this saves 12 minutes of products before the error).
// The numerator is accumulated over blocks of block_size loci (lower
// triangle), with one of the engines of grm_rank_update_blas() and
// grm_rank_update_single(): "blas" (dsyrk of
// R's BLAS, double precision), "internal" (Eigen, single precision) or
// "blas_single" (OpenBLAS's sgemm, single precision; an error if
// grm_blas_single_available() is false).
// center (2 p) and scale (sqrt(2 p (1 - p))) are given for the loci in colInd.
// Returns the full symmetric n x n matrix; pairs with no locus valid in both
// individuals are NaN (as in PLINK). The attribute "n_missing" gives the
// number of missing genotypes, and "n_empty" the number of pairs of distinct
// individuals with no locus valid in both.
// [[Rcpp::export]]
NumericMatrix grm_plink_cpp(Environment BM,
                            const IntegerVector& rowInd,
                            const IntegerVector& colInd,
                            const NumericVector& center,
                            const NumericVector& scale,
                            double block_size,
                            int ncores,
                            std::string engine,
                            bool stop_empty = false) {
  XPtr<FBM> xpBM = BM["address"];
  const unsigned char* p_mat =
    static_cast<const unsigned char*>(xpBM->matrix());
  std::size_t nrow_fbm = xpBM->nrow();
  std::size_t n = rowInd.size();
  std::size_t m = colInd.size();
  if (ISNAN(block_size) || block_size < 1.0) {
    Rcpp::stop("block_size should be positive.");
  }
  // the engine of the products (see grm_rank_update_blas() and
  // grm_rank_update_single())
  GrmEngine grm_engine;
  if (engine == "blas") {
    grm_engine = GRM_BLAS;
  } else if (engine == "internal") {
    grm_engine = GRM_INTERNAL;
  } else if (engine == "blas_single") {
    if (!grm_blas_single_available()) {
      Rcpp::stop("the single-precision products of R's BLAS are not "
                 "available.");
    }
    grm_engine = GRM_BLAS_SINGLE;
  } else {
    Rcpp::stop("engine should be 'blas', 'internal' or 'blas_single'.");
  }
  std::vector<std::size_t> rows, cols;
  grm_offsets(xpBM, rowInd, colInd, rows, cols);
  uint8_t geno_of_byte[256];
  std::vector<double> zlut = grm_z_lut(BM, center, scale, m, geno_of_byte);
#ifdef _OPENMP
  // (at least one thread, as in grm_loadings_cpp(); only for OpenMP)
  const int n_threads = std::max(ncores, 1);
#endif

  // denominator: the number of loci valid in both individuals, for the packed
  // lower triangle (pair (j, i), j >= i, at tri_start[i] + j - i); without
  // missing genotypes, it is the number of loci for every pair
  const bool has_missing =
    grm_has_missing(p_mat, nrow_fbm, rows, cols, geno_of_byte, ncores);
  std::size_t n_missing = 0;
  std::vector<std::size_t> tri_start;
  std::vector<uint32_t> counts;
  // the pairs of distinct individuals (j > i) with no locus valid in both
  std::size_t n_empty = 0;
  if (has_missing) {
    counts = pw_bitpacked_counts<PwValid>(BM, rowInd, colInd, tri_start,
                                          ncores);
    std::size_t n_valid_total = 0;
    const std::ptrdiff_t n_p = static_cast<std::ptrdiff_t>(n);
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 64) \
      reduction(+ : n_empty, n_valid_total)
    for (std::ptrdiff_t i = 0; i < n_p; i++) {
      const uint32_t* counts_i = &counts[tri_start[i]];
      n_valid_total += static_cast<std::size_t>(counts_i[0]);
      for (std::size_t j = static_cast<std::size_t>(i) + 1; j < n; j++) {
        n_empty += (counts_i[j - i] == 0);
      }
    }
    n_missing = n * m - n_valid_total;
  } else if (m == 0 && n > 1) {
    // (no locus at all: every pair is empty)
    n_empty = n * (n - 1) / 2;
  }
  if (stop_empty && n_empty > 0) {
    NumericMatrix empty(0, 0);
    empty.attr("n_missing") = static_cast<double>(n_missing);
    empty.attr("n_empty") = static_cast<double>(n_empty);
    return empty;
  }

  // numerator: G += Z Z^T for each block Z of standardised genotypes (lower
  // triangle only)
  NumericMatrix G(n, n);
  double* p_G = G.begin();
  const std::size_t m_max = std::max<std::size_t>(m, 1);
  std::size_t bs = (block_size >= static_cast<double>(m_max))
    ? m_max
    : static_cast<std::size_t>(block_size);
  // the block of standardised genotypes: doubles for dsyrk, floats for the
  // single-precision engines
  const bool single = (grm_engine != GRM_BLAS);
  // with the single-precision engines, blocks of whole sub-blocks of
  // GRM_FLOAT_LOCI loci: the products of each sub-block pass over the whole
  // GRM, so the default block of 1,038 loci for 16,161 individuals (about
  // 128 MB of doubles) cost about as much as two of 1,024 (an extra pass for
  // 14 loci in each block)
  if (single && bs > GRM_FLOAT_LOCI) {
    bs = bs / GRM_FLOAT_LOCI * GRM_FLOAT_LOCI;
  }
  if (n > 0 && m > 0) {
    std::vector<double> Z(single ? 0 : n * bs);
    std::vector<float> Zf(single ? n * bs : 0);
    // with "blas_single", a buffer of GRM_TILE x GRM_PANEL floats for the
    // products of each thread (allocated here, so that running out of memory
    // is an R error; one without OpenMP), and OpenBLAS on one thread during
    // the products, as several threads call it at once (restored afterwards,
    // also after an interrupt)
    std::vector<std::vector<float>> panel_bufs;
    std::unique_ptr<GrmBlasThreads> blas_threads;
    if (grm_engine == GRM_BLAS_SINGLE) {
#ifdef _OPENMP
      const std::size_t n_bufs = static_cast<std::size_t>(n_threads);
#else
      const std::size_t n_bufs = 1;
#endif
      panel_bufs.assign(n_bufs, std::vector<float>(GRM_TILE * GRM_PANEL));
      blas_threads.reset(new GrmBlasThreads(grm_blas_single()));
    }
    for (std::size_t l0 = 0; l0 < m; l0 += bs) {
      std::size_t nb = std::min(bs, m - l0);
      if (single) {
        // decoded in parallel over the loci, straight into single precision
        // (the same values as the doubles cast to float): on one thread, the
        // decoding left the other cores waiting (about 14 s of 685 s on 16,161
        // individuals of the AADR, 8 cores)
        const std::ptrdiff_t nb_p = static_cast<std::ptrdiff_t>(nb);
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 16)
        for (std::ptrdiff_t s = 0; s < nb_p; s++) {
          grm_fill_block(Zf.data() + s * n, n, l0 + s, 1, p_mat, nrow_fbm, rows,
                         cols, zlut, geno_of_byte);
        }
        grm_rank_update_single(p_G, Zf.data(), n, nb, grm_engine, ncores,
                               panel_bufs);
      } else {
        grm_fill_block(Z.data(), n, l0, nb, p_mat, nrow_fbm, rows, cols, zlut,
                       geno_of_byte);
        grm_rank_update_blas(p_G, Z.data(), n, nb);
      }
      Rcpp::checkUserInterrupt();
    }
    blas_threads.reset();
  }

  // divide, and copy the lower triangle into the upper one (in parallel over
  // columns i: lower-triangle (j, i) and upper-triangle (i, j) are disjoint
  // across distinct i)
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::ptrdiff_t n_p = static_cast<std::ptrdiff_t>(n);
  #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 64)
  for (std::ptrdiff_t ii = 0; ii < n_p; ii++) {
    const std::size_t i = static_cast<std::size_t>(ii);
    const uint32_t* counts_i =
      (n_missing > 0) ? &counts[tri_start[i]] : nullptr;
    double* col_i = p_G + i * n;
    for (std::size_t j = i; j < n; j++) {
      double n_valid = counts_i
        ? static_cast<double>(counts_i[j - i])
        : static_cast<double>(m);
      double value = n_valid > 0 ? col_i[j] / n_valid : nan;
      col_i[j] = value;
      p_G[i + j * n] = value;
    }
  }
  // the number of missing genotypes, so that gt_pca() can record whether the
  // genotypes it decomposed were complete, and the number of pairs with no
  // locus valid in both, which gt_pca() rejects (pairwise_grm() drops both)
  G.attr("n_missing") = static_cast<double>(n_missing);
  G.attr("n_empty") = static_cast<double>(n_empty);
  return G;
}

// The number of consecutive loci of each task of grm_loadings_cpp(); the
// tasks are counted from the first locus, whatever the number of threads and
// the block size, so that the loadings of each locus are always computed by
// the same product
static const std::size_t GRM_LOADINGS_TASK = 256;

/**
 * @brief Loadings of a gt_pca(): V = Z^T U / d.
 *
 * @details Z is the n x m matrix of the standardised genotypes (missing as
 *   0, see grm_z_lut()) of the loci in colInd, U the n x k eigenvectors of
 *   the GRM and d the singular values; for complete data, this is V of the
 *   singular value decomposition Z = U D V^T.
 *
 *   The loci are split into tasks of GRM_LOADINGS_TASK consecutive loci,
 *   counted from the first locus (the last task may be shorter). The tasks
 *   run in parallel on ncores OpenMP threads (at most one per task), in
 *   super-blocks of block_size loci (rounded up to whole tasks, and at least
 *   one task per thread), with a check for user interrupts between
 *   super-blocks, outside the parallel region. Each thread decodes the loci
 *   of its task into its own buffer of n x GRM_LOADINGS_TASK doubles
 *   (grm_fill_block()), multiplies it by U with Eigen, in double precision
 *   and on that thread only, and writes the rows of its loci in V. The
 *   buffers are allocated before the parallel region, only for the threads
 *   that have tasks (one set without OpenMP), so that running out of memory
 *   is an R error.
 *
 *   The partition of the loci into tasks depends only on m, and each task's
 *   product is the same whatever thread runs it, so the loadings are
 *   identical whatever ncores and block_size, and whichever engine computed
 *   the GRM (this kernel does not use the BLAS). Besides V, each thread
 *   used takes n x GRM_LOADINGS_TASK doubles for its genotypes and
 *   GRM_LOADINGS_TASK x k for its products (about 2 MB for 1,000
 *   individuals).
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256,
 *   see grm_z_lut())
 * @param rowInd,colInd the (1-based) rows and columns of the individuals and
 *   loci
 * @param center,scale the centre and scale of each locus
 * @param U the n x k eigenvectors
 * @param d the k singular values
 * @param block_size the number of loci of a super-block (between checks for
 *   user interrupts)
 * @param ncores the number of OpenMP threads (one if below 1)
 * @return the m x k loadings
 */
// [[Rcpp::export]]
NumericMatrix grm_loadings_cpp(Environment BM,
                               const IntegerVector& rowInd,
                               const IntegerVector& colInd,
                               const NumericVector& center,
                               const NumericVector& scale,
                               const NumericMatrix& U,
                               const NumericVector& d,
                               double block_size,
                               int ncores) {
  XPtr<FBM> xpBM = BM["address"];
  const unsigned char* p_mat =
    static_cast<const unsigned char*>(xpBM->matrix());
  const std::size_t nrow_fbm = xpBM->nrow();
  const std::size_t n = rowInd.size();
  const std::size_t m = colInd.size();
  const std::size_t k = U.ncol();
  if (static_cast<std::size_t>(U.nrow()) != n ||
      static_cast<std::size_t>(d.size()) != k) {
    Rcpp::stop("U should be n x k and d of length k.");
  }
  if (ISNAN(block_size) || block_size < 1.0) {
    Rcpp::stop("block_size should be positive.");
  }
  // (at least one thread: the other steps of gt_pca() accept n_cores = 0)
  const int n_threads = std::max(ncores, 1);
  std::vector<std::size_t> rows, cols;
  grm_offsets(xpBM, rowInd, colInd, rows, cols);
  uint8_t geno_of_byte[256];
  std::vector<double> zlut = grm_z_lut(BM, center, scale, m, geno_of_byte);

  NumericMatrix V(no_init(m, k));
  // (raw pointers, read and written by the threads without the R API)
  double* p_V = V.begin();
  const double* p_U = U.begin();
  const double* p_d = d.begin();
  const Eigen::Index n_e = static_cast<Eigen::Index>(n);
  const Eigen::Index k_e = static_cast<Eigen::Index>(k);
  // the tasks, and the threads used: at most one per task (a thread without
  // a task would only take memory)
  const std::size_t task = GRM_LOADINGS_TASK;
  const std::size_t n_tasks = (m + task - 1) / task;
  const std::size_t n_used =
    std::min(static_cast<std::size_t>(n_threads), n_tasks);
  // the buffers of each thread used, allocated here, outside the parallel
  // region, so that running out of memory is an R error: the standardised
  // genotypes of a task (n x task, column-major) and their products with U
  // (task x k). Without OpenMP (e.g. CRAN's builds for macOS), only thread 0
  // runs: one set of buffers
#ifdef _OPENMP
  const std::size_t n_buffers = n_used;
#else
  const std::size_t n_buffers = std::min<std::size_t>(n_used, 1);
#endif
  std::vector<std::vector<double>> Z_threads(n_buffers,
                                             std::vector<double>(n * task));
  std::vector<std::vector<double>> block_threads(
    n_buffers, std::vector<double>(task * k));
  // the number of tasks of a super-block: block_size loci, rounded up to
  // whole tasks, and at least one task per thread used
  const std::size_t m_max = std::max<std::size_t>(m, 1);
  const std::size_t bs_loci = (block_size >= static_cast<double>(m_max))
    ? m_max
    : static_cast<std::size_t>(block_size);
  const std::size_t super_tasks = std::max<std::size_t>(
    (bs_loci + task - 1) / task, n_used);
  for (std::size_t t0 = 0; t0 < n_tasks; t0 += super_tasks) {
    const std::size_t nt = std::min(super_tasks, n_tasks - t0);
#ifdef _OPENMP
    // (at most one thread per task of this super-block; only for OpenMP)
    const int team = static_cast<int>(std::min(n_used, nt));
#endif
    #pragma omp parallel num_threads(team)
    {
      // this thread's buffers
#ifdef _OPENMP
      const int thread = omp_get_thread_num();
#else
      const int thread = 0;
#endif
      double* Z = Z_threads[thread].data();
      double* block = block_threads[thread].data();
      Eigen::Map<const Eigen::MatrixXd> u(p_U, n_e, k_e);
      #pragma omp for schedule(dynamic, 1)
      for (Eigen::Index t = 0; t < static_cast<Eigen::Index>(nt); t++) {
        // the first locus and the number of loci of this task
        const std::size_t l0 = (t0 + static_cast<std::size_t>(t)) * task;
        const std::size_t nb = std::min(task, m - l0);
        grm_fill_block(Z, n, l0, nb, p_mat, nrow_fbm, rows, cols, zlut,
                       geno_of_byte);
        // block (nb x k) = Z^T (nb x n) U (n x k), in double precision
        const Eigen::Index nb_e = static_cast<Eigen::Index>(nb);
        Eigen::Map<const Eigen::MatrixXd> z(Z, n_e, nb_e);
        Eigen::Map<Eigen::MatrixXd> out(block, nb_e, k_e);
        out.noalias() = z.transpose() * u;
        // the rows of these loci in V (m x k, column-major), divided by d
        for (std::size_t c = 0; c < k; c++) {
          for (std::size_t s = 0; s < nb; s++) {
            p_V[(l0 + s) + c * m] = block[s + c * nb] / p_d[c];
          }
        }
      }
    }
    Rcpp::checkUserInterrupt();
  }
  return V;
}

/******************************************************************************/

// The number of slots of the cache of grm_loci_lsq_cpp() of each thread (a
// power of 2), at most: fewer when the systems are large (see
// grm_lsq_cache_slots())
static const std::size_t GRM_LSQ_CACHE_SLOTS = 1024;

/**
 * @brief The number of slots of the cache of grm_loci_lsq_cpp() of each
 *   thread: GRM_LSQ_CACHE_SLOTS, or fewer (a power of 2, at least 16) so
 *   that the cache of a thread takes at most about 4 MB, and that there are
 *   not more slots than loci.
 *
 * @param q the size of the systems (q x q)
 * @param nw the number of 64-bit words of a pattern of missing genotypes
 * @param m the number of loci
 */
static std::size_t grm_lsq_cache_slots(std::size_t q, std::size_t nw,
                                       std::size_t m) {
  const std::size_t slot_bytes = 8 * (q * q + q + nw) + 64;
  std::size_t slots = GRM_LSQ_CACHE_SLOTS;
  while (slots > 16 &&
         (slots * slot_bytes > (std::size_t(4) << 20) || slots / 2 >= m)) {
    slots /= 2;
  }
  return slots;
}

/**
 * @brief The slot of a pattern of missing genotypes in the cache of
 *   grm_loci_lsq_cpp(): a hash of its nw words (bit i of word w set for
 *   individual 64 w + i missing; the finaliser of splitmix64 on each word).
 *
 * @param mask the nw words of the pattern
 * @param nw the number of words
 * @param slots the number of slots (a power of 2)
 */
static inline std::size_t grm_lsq_slot(const uint64_t* mask, std::size_t nw,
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

/**
 * @brief The sums of NB consecutive entries (from k0) of the rows of W of
 *   the n_idx individuals idx, in the order of idx, accumulated in
 *   registers and written to a (see grm_lsq_sum_rows()).
 */
template <int NB>
static inline void grm_lsq_block_sums(const uint32_t* idx, std::size_t n_idx,
                                      const double* W, std::size_t P2,
                                      std::size_t k0, double* __restrict a) {
  double s[NB];
  for (int k = 0; k < NB; k++) s[k] = 0.0;
  for (std::size_t j = 0; j < n_idx; j++) {
    const double* __restrict r =
      W + static_cast<std::size_t>(idx[j]) * P2 + k0;
    // (unrolled, so that the sums stay in registers; clang unrolls such
    // short loops by itself)
#if defined(__GNUC__) && !defined(__clang__)
    #pragma GCC unroll 8
#endif
    for (int k = 0; k < NB; k++) s[k] += r[k];
  }
  for (int k = 0; k < NB; k++) a[k0 + k] = s[k];
}

/**
 * @brief The sums of the rows of W (n x P2, row-major) of the individuals
 *   whose bits are set in mask, over their first len entries (an even
 *   number), written to a (see grm_loci_lsq_cpp()).
 *
 * @details The individuals of the mask are listed first (in increasing
 *   order), then each block of 8 entries (and the last 4 and 2) is summed
 *   over all of them in registers: no sum is stored and reloaded for each
 *   individual. Each entry is summed from 0 in the order of the
 *   individuals, as before (the same values).
 *
 * @param mask the nw words of a set of individuals (bit i of word w for
 *   individual 64 w + i)
 * @param nw the number of words
 * @param W the rows w_i of the individuals
 * @param P2 the length of a row of W
 * @param len the number of entries summed (even, at most P2)
 * @param idx a buffer of at least 64 nw indices
 * @param a the len sums
 */
static inline void grm_lsq_sum_rows(const uint64_t* mask, std::size_t nw,
                                    const double* W, std::size_t P2,
                                    std::size_t len, uint32_t* idx,
                                    double* __restrict a) {
  // the individuals of the mask: each set bit, lowest first
  std::size_t n_idx = 0;
  for (std::size_t w = 0; w < nw; w++) {
    uint64_t bits = mask[w];
    while (bits) {
      idx[n_idx++] = static_cast<uint32_t>(64 * w +
        static_cast<std::size_t>(__builtin_ctzll(bits)));
      bits &= bits - 1;
    }
  }
  std::size_t k0 = 0;
  for (; k0 + 8 <= len; k0 += 8) {
    grm_lsq_block_sums<8>(idx, n_idx, W, P2, k0, a);
  }
  if (k0 + 4 <= len) {
    grm_lsq_block_sums<4>(idx, n_idx, W, P2, k0, a);
    k0 += 4;
  }
  if (k0 + 2 <= len) {
    grm_lsq_block_sums<2>(idx, n_idx, W, P2, k0, a);
  }
}

/**
 * @brief Whether the system of a locus of grm_loci_lsq_cpp() is solvable:
 *   its Cholesky decomposition succeeded and the reciprocal condition
 *   number that Eigen estimates (LLT::rcond()) is at least tol.
 *
 * @details LLT::rcond() estimates 1 / (||A||_1 ||A^-1||_1) with a lower
 *   bound of ||A^-1||_1 (the method of Hager and Higham, as LAPACK's
 *   dlacn2), so the estimate is at least the reciprocal condition number
 *   itself. With A = L L^T, ||A^-1||_1 <= ||L^-1||_inf ||L^-1||_1, and L^-1
 *   takes q^3 / 6 multiply-adds, in a buffer of the thread, whereas the
 *   estimate takes up to 10 solves and allocates vectors (it took longer
 *   than the decomposition). So if 1 / (||A||_1 ||L^-1||_inf ||L^-1||_1) is
 *   at least 100 tol, the estimate is at least tol (the margin covers the
 *   rounding of both computations, about the condition number times the
 *   precision of doubles), and it is not computed; otherwise (nearly
 *   singular systems, or NaN), it is, so the decision is always that of
 *   LLT::rcond() >= tol.
 *
 * @param llt the decomposition of A
 * @param A the q x q system (both triangles)
 * @param tol the smallest reciprocal condition number accepted
 * @param Linv a buffer of q x q doubles (column-major), for L^-1
 */
static bool grm_lsq_solvable(const Eigen::LLT<Eigen::MatrixXd>& llt,
                             const Eigen::MatrixXd& A, double tol,
                             double* Linv) {
  if (llt.info() != Eigen::Success) return false;
  const Eigen::Index q = A.rows();
  // ||A||_1, the largest sum of absolute values of a column
  double norm_a = 0.0;
  for (Eigen::Index j = 0; j < q; j++) {
    double col = 0.0;
    for (Eigen::Index i = 0; i < q; i++) col += std::abs(A(i, j));
    norm_a = std::max(norm_a, col);
  }
  // L^-1 (lower triangular), one column at a time by forward substitution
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
  // ||L^-1||_1 (largest column sum) and ||L^-1||_inf (largest row sum)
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
  // (false for NaN, which then goes to the estimate)
  if (1.0 / (norm_a * norm_1 * norm_inf) >= 100 * tol) return true;
  return llt.rcond() >= tol;
}

/**
 * @brief The buffers of a thread of grm_loci_lsq_cpp(): the patterns of a
 *   locus, its sums, and the cache of the Cholesky decompositions of the
 *   systems of the last patterns of missing genotypes met.
 */
struct GrmLsqThread {
  // the individuals with genotypes 1 and 2, and those missing, at the locus
  // (3 x nw words)
  std::vector<uint64_t> masks;
  // the sums of x_i over the individuals with genotypes 1 and 2 (rows 1 and
  // 2), and of w_i over the missing ones (row 3), P2 entries each
  std::vector<double> acc;
  Eigen::MatrixXd A;
  Eigen::VectorXd rhs, beta;
  // L^-1, for grm_lsq_solvable() (q x q)
  std::vector<double> Linv;
  // the individuals of a mask (see grm_lsq_sum_rows())
  std::vector<uint32_t> idx;
  // the cache, by slot: the pattern of missing genotypes (nw words), the
  // sums of x_i over its missing individuals (the first q entries of the sum
  // of their w_i, for X_O^T z_O), the state (0 empty, 1 solvable, 2 too few
  // individuals or nearly singular: NA) and the Cholesky decomposition
  std::vector<uint64_t> cache_mask;
  std::vector<double> cache_miss;
  std::vector<unsigned char> cache_state;
  std::vector<Eigen::LLT<Eigen::MatrixXd>> cache_llt;
  GrmLsqThread(std::size_t nw, std::size_t q, std::size_t P2,
               std::size_t slots)
    : masks(4 * nw), acc(4 * P2), A(q, q), rhs(q), beta(q), Linv(q * q), idx(64 * nw),
      cache_mask(slots * nw), cache_miss(slots * q), cache_state(slots, 0),
      cache_llt(slots, Eigen::LLT<Eigen::MatrixXd>(q)) {}
};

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
 *   The bytes of a locus are first turned into three bit masks (64
 *   individuals per word): the individuals with genotype 1, with genotype 2,
 *   and missing. The sums then visit the set bits of each mask, in the order
 *   of the individuals, with no branch on the genotype of each individual
 *   (which the CPU could not predict). The system of a locus depends only on
 *   its pattern of missing genotypes, which loci often share (all the loci
 *   without missing genotypes, and, with few individuals, those missing in
 *   the same individuals): the decomposition of the system of the loci
 *   without missing genotypes is computed once, and those of other patterns
 *   are kept in a cache of each thread (direct-mapped, by a hash of the
 *   pattern), so that a locus whose pattern is in the cache needs neither
 *   the sums over its missing individuals nor a decomposition (nor the
 *   estimate of its condition number, which took longer than the
 *   decomposition). The system of a pattern is the same whichever locus
 *   computed it (the sums visit the same individuals in the same order), so
 *   the results do not depend on the cache, nor on the number of threads.
 *   With complete genotypes, and columns of S that are orthogonal and of
 *   mean 0 (the scores of a PCA), the coefficients of S are the loadings V
 *   of the PCA, up to the scale of S.
 *   Loci genotyped in fewer than q individuals, or whose system is nearly
 *   singular (reciprocal condition number below 1e-10, as in the least
 *   squares of predict.gt_pca()), get NA; so do the loci with more than a
 *   fraction max_missing of their genotypes missing, without being solved.
 *
 * @param BM the FBM.code256 of the genotypes (decoded through its code256)
 * @param rowInd,colInd the (1-based) rows and columns of the individuals and
 *   loci
 * @param center,scale the centre and scale of each locus
 * @param S the n x K regressors (without the intercept)
 * @param coef_scale the K factors by which the coefficients of the columns
 *   of S are multiplied (e.g. to give the coefficients of the scores of the
 *   PCA when S holds scaled scores, see loci_lsq_loadings())
 * @param max_missing the largest fraction of missing genotypes of a locus
 *   for it to be solved (1 for all the loci)
 * @param ncores the number of OpenMP threads (one if below 1)
 * @return the m x K coefficients of the columns of S (not of the
 *   intercept), multiplied by coef_scale, with the number of individuals
 *   genotyped at each locus as the attribute "n_genotyped" (for the minimum
 *   that gt_dapc() asks for, see max_missing)
 */
// [[Rcpp::export]]
NumericMatrix grm_loci_lsq_cpp(Environment BM,
                               const IntegerVector& rowInd,
                               const IntegerVector& colInd,
                               const NumericVector& center,
                               const NumericVector& scale,
                               const NumericMatrix& S,
                               const NumericVector& coef_scale,
                               double max_missing,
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
  if (static_cast<std::size_t>(coef_scale.size()) != K) {
    Rcpp::stop("coef_scale should have one value per column of S.");
  }
  const double* p_cs = coef_scale.begin();
  std::vector<std::size_t> rows, cols;
  grm_offsets(xpBM, rowInd, colInd, rows, cols);
  uint8_t geno_of_byte[256];
  std::vector<double> zlut = grm_z_lut(BM, center, scale, m, geno_of_byte);
  // the bits of each raw byte in the masks of a locus: bit 0 for genotype
  // 1, bit 1 for genotype 2, bit 2 for missing (none for genotype 0)
  uint8_t bits_of_byte[256];
  for (int b = 0; b < 256; b++) {
    const uint8_t g = geno_of_byte[b];
    bits_of_byte[b] = (g == 1) ? 1 : (g == 2) ? 2 :
      (g == FBM_GENO_MISSING) ? 4 : 0;
  }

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
  // the system of the loci without missing genotypes, X^T X (the sums over
  // their missing individuals are 0), decomposed once; it is solvable if
  // there are at least q individuals and it is not nearly singular
  Eigen::MatrixXd A0(q, q);
  for (std::size_t a = 0; a < q; a++) {
    for (std::size_t b = 0; b < q; b++) {
      A0(a, b) = xtx[pair_index[a + b * q]] - 0.0;
    }
  }
  const std::vector<double> miss0(q, 0.0);
  Eigen::LLT<Eigen::MatrixXd> llt0(q);
  bool ok0 = A0(0, 0) > static_cast<double>(q) - 0.5;
  if (ok0) {
    llt0.compute(A0);
    ok0 = llt0.info() == Eigen::Success && llt0.rcond() >= 1e-10;
  }

  NumericMatrix B(no_init(m, K));
  double* p_B = B.begin();
  // the number of individuals genotyped at each locus
  IntegerVector n_genotyped(no_init(m));
  int* p_n = n_genotyped.begin();
  // (NA_REAL is read once, outside the parallel loops)
  const double na = NA_REAL;
  // the words of a pattern of individuals, and the slots of each cache
  const std::size_t nw = (n + 63) / 64;
  const uint64_t last_mask = (n % 64 == 0)
    ? ~uint64_t(0)
    : ((uint64_t(1) << (n % 64)) - 1);
  const std::size_t slots = grm_lsq_cache_slots(q, nw, m);
  // the buffers of each thread, allocated here, outside the parallel region,
  // so that running out of memory is an R error (one set without OpenMP)
#ifdef _OPENMP
  // (at least one thread, as in grm_loadings_cpp(); only for OpenMP)
  const int n_threads = std::max(ncores, 1);
  const std::size_t n_buffers = static_cast<std::size_t>(n_threads);
#else
  const std::size_t n_buffers = 1;
#endif
  std::vector<GrmLsqThread> buffers(n_buffers,
                                    GrmLsqThread(nw, q, P2, slots));
  // the loci are processed in chunks, to check for user interrupts
  const std::size_t chunk = 16384;
  for (std::size_t l0 = 0; l0 < m; l0 += chunk) {
    const Eigen::Index nb = static_cast<Eigen::Index>(std::min(chunk, m - l0));
    #pragma omp parallel num_threads(n_threads)
    {
      // this thread's buffers
#ifdef _OPENMP
      GrmLsqThread& buf = buffers[omp_get_thread_num()];
#else
      GrmLsqThread& buf = buffers[0];
#endif
      uint64_t* mask1 = buf.masks.data();
      uint64_t* mask2 = mask1 + nw;
      uint64_t* mask_miss = mask2 + nw;
      uint64_t* mask_obs = mask_miss + nw;
      double* acc = buf.acc.data();
      #pragma omp for schedule(dynamic, 64)
      for (Eigen::Index s = 0; s < nb; s++) {
        const std::size_t l = l0 + s;
        // the bytes of this locus are contiguous in the column-major FBM
        const unsigned char* p_col = p_mat + cols[l] * nrow_fbm;
        // the masks of the individuals with genotypes 1 and 2 and of the
        // missing ones, 64 individuals per word, and the number missing
        std::size_t n_miss = 0;
        for (std::size_t w = 0; w < nw; w++) {
          const std::size_t i0 = 64 * w;
          const std::size_t i1 = std::min(n, i0 + 64);
          uint64_t b1 = 0, b2 = 0, bm = 0;
          for (std::size_t i = i0; i < i1; i++) {
            const uint64_t c = bits_of_byte[p_col[rows[i]]];
            const unsigned int sh = static_cast<unsigned int>(i - i0);
            b1 |= (c & 1) << sh;
            b2 |= ((c >> 1) & 1) << sh;
            bm |= (c >> 2) << sh;
            n_miss += static_cast<std::size_t>(c >> 2);
          }
          mask1[w] = b1;
          mask2[w] = b2;
          mask_miss[w] = bm;
        }
        const std::size_t n_obs = n - n_miss;
        p_n[l] = static_cast<int>(n_obs);
        // loci with more than max_missing of their genotypes missing, or fewer
        // than q genotyped individuals, are NA without building the system
        if (static_cast<double>(n_miss) / static_cast<double>(n) >
              max_missing || n_obs < q) {
          for (std::size_t k = 0; k < K; k++) p_B[l + k * m] = na;
          continue;
        }
        // check the decomposition of this missingness pattern BEFORE summing
        // mask1/mask2 so unsolvable cached patterns skip RHS accumulation
        const Eigen::LLT<Eigen::MatrixXd>* llt = &llt0;
        bool ok = ok0;
        const double* miss = miss0.data();
        if (n_miss > 0) {
          const std::size_t slot = grm_lsq_slot(mask_miss, nw, slots);
          uint64_t* slot_mask = &buf.cache_mask[slot * nw];
          double* slot_miss = &buf.cache_miss[slot * q];
          Eigen::LLT<Eigen::MatrixXd>& slot_llt = buf.cache_llt[slot];
          if (buf.cache_state[slot] == 0 ||
              !std::equal(mask_miss, mask_miss + nw, slot_mask)) {
            double* sum_tmp = acc + 3 * P2;
            if (n_miss > n_obs) {
              // more missing than observed: sum observed rows directly to save
              // work and avoid cancellation in xtx - sum_miss
              for (std::size_t w = 0; w + 1 < nw; w++) {
                mask_obs[w] = ~mask_miss[w];
              }
              mask_obs[nw - 1] = (~mask_miss[nw - 1]) & last_mask;
              grm_lsq_sum_rows(mask_obs, nw, W.data(), P2, P2, buf.idx.data(),
                               sum_tmp);
              for (std::size_t a = 0; a < q; a++) {
                for (std::size_t b = 0; b < q; b++) {
                  buf.A(a, b) = sum_tmp[pair_index[a + b * q]];
                }
              }
              for (std::size_t b = 0; b < q; b++) {
                slot_miss[b] = xtx[b] - sum_tmp[b];
              }
            } else {
              // sum over missing individuals and subtract from xtx
              grm_lsq_sum_rows(mask_miss, nw, W.data(), P2, P2, buf.idx.data(),
                               sum_tmp);
              for (std::size_t a = 0; a < q; a++) {
                for (std::size_t b = 0; b < q; b++) {
                  const std::size_t pq = pair_index[a + b * q];
                  buf.A(a, b) = xtx[pq] - sum_tmp[pq];
                }
              }
              std::copy(sum_tmp, sum_tmp + q, slot_miss);
            }
            // n_obs >= q was checked above
            slot_llt.compute(buf.A);
            bool slot_ok = grm_lsq_solvable(slot_llt, buf.A, 1e-10,
                                            buf.Linv.data());
            std::copy(mask_miss, mask_miss + nw, slot_mask);
            buf.cache_state[slot] = slot_ok ? 1 : 2;
          }
          llt = &slot_llt;
          ok = buf.cache_state[slot] == 1;
          miss = slot_miss;
        }
        if (!ok) {
          for (std::size_t k = 0; k < K; k++) p_B[l + k * m] = na;
          continue;
        }
        // the sums of x_i over the individuals with genotypes 1 and 2
        grm_lsq_sum_rows(mask1, nw, W.data(), P2, q2, buf.idx.data(),
                         acc + P2);
        grm_lsq_sum_rows(mask2, nw, W.data(), P2, q2, buf.idx.data(),
                         acc + 2 * P2);
        // X_O^T z_O, from the sums by genotype (those of genotype 0 are the
        // totals minus the others)
        const double* lut = &zlut[4 * l];
        for (std::size_t b = 0; b < q; b++) {
          const double sum1 = acc[P2 + b];
          const double sum2 = acc[2 * P2 + b];
          const double sum0 = xtx[b] - sum1 - sum2 - miss[b];
          buf.rhs[b] = lut[0] * sum0 + lut[1] * sum1 + lut[2] * sum2;
        }
        buf.beta = llt->solve(buf.rhs);
        for (std::size_t k = 0; k < K; k++) {
          p_B[l + k * m] = buf.beta[k + 1] * p_cs[k];
        }
      }
    }
    Rcpp::checkUserInterrupt();
  }
  B.attr("n_genotyped") = n_genotyped;
  return B;
}
