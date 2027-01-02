#ifndef GT_IND_COUNTS_H
#define GT_IND_COUNTS_H

/******************************************************************************/

#include "fbm_byte_acc.h"
#include <vector>
#include <cstdint>
#include <algorithm>
#include <climits>
// (omp_get_thread_num(), in gt_ind_het_na_counts())
#ifdef _OPENMP
#include <omp.h>
#endif

/******************************************************************************/

// Shared kernel for per-individual (row-wise) counts of heterozygous and
// missing genotypes, used by gt_ind_hetero().
//
// Rather than decoding every genotype through the code256 accessor (a double
// lookup plus data-dependent branches, which the compiler cannot keep in
// registers because of the accessor's indirections), each raw byte of the FBM
// is mapped through a small lookup table (built once from code256, and from
// each individual's ploidy) to a packed 64 bit increment: the number of
// heterozygotes in the low 32 bits and the number of missing genotypes in the
// high 32 bits. The inner loop is then a single load and add per genotype,
// with no branches. Individuals that need different tables (e.g. different
// ploidy) are given different lut "classes", each a block of 256 entries.
// The genotypes are read through FBMByteAcc (see fbm_byte_acc.h), which
// resolves each locus to a pointer to its column without copying the column
// indices.

// Pack a heterozygote and a missing indicator into a single increment
inline uint64_t gt_pack_het_na(bool het, bool na) {
  return static_cast<uint64_t>(het) | (static_cast<uint64_t>(na) << 32);
}

// The inner loop over individuals, for a group of N_COLS loci (p_cols points at
// the start of each locus in the FBM). Processing several loci at once means
// that each individual's counter is read and written once per group rather
// than once per genotype. The two template flags drop the extra loads that are
// not needed in the most common case (all rows of the FBM in their original
// order, and a single lookup table, as for diploid data).
template <int N_COLS, bool all_rows, bool single_class>
struct GtIndHetNaCols {
  static inline void run(const unsigned char* const* p_cols,
                         const uint64_t* p_lut,
                         const std::size_t* p_rows,
                         const std::size_t* p_class,
                         uint64_t* p_counts,
                         std::size_t n) {
    for (std::size_t i = 0; i < n; i++) {
      std::size_t row = all_rows ? i : p_rows[i];
      const uint64_t* this_lut = single_class ? p_lut : p_lut + p_class[i];
      uint64_t incr = 0;
      for (int k = 0; k < N_COLS; k++) {
        incr += this_lut[p_cols[k][row]];
      }
      p_counts[i] += incr;
    }
  }
};

template <bool all_rows, bool single_class>
struct GtIndHetNaCols<4, all_rows, single_class> {
  static inline void run(const unsigned char* const* p_cols,
                         const uint64_t* p_lut,
                         const std::size_t* p_rows,
                         const std::size_t* p_class,
                         uint64_t* p_counts,
                         std::size_t n) {
    const unsigned char* c0 = p_cols[0];
    const unsigned char* c1 = p_cols[1];
    const unsigned char* c2 = p_cols[2];
    const unsigned char* c3 = p_cols[3];
    for (std::size_t i = 0; i < n; i++) {
      std::size_t row = all_rows ? i : p_rows[i];
      const uint64_t* this_lut = single_class ? p_lut : p_lut + p_class[i];
      p_counts[i] += (this_lut[c0[row]] + this_lut[c1[row]]) +
                     (this_lut[c2[row]] + this_lut[c3[row]]);
    }
  }
};

template <bool all_rows, bool single_class>
struct GtIndHetNaCols<1, all_rows, single_class> {
  static inline void run(const unsigned char* const* p_cols,
                         const uint64_t* p_lut,
                         const std::size_t* p_rows,
                         const std::size_t* p_class,
                         uint64_t* p_counts,
                         std::size_t n) {
    const unsigned char* c0 = p_cols[0];
    for (std::size_t i = 0; i < n; i++) {
      std::size_t row = all_rows ? i : p_rows[i];
      const uint64_t* this_lut = single_class ? p_lut : p_lut + p_class[i];
      p_counts[i] += this_lut[c0[row]];
    }
  }
};

template <int N_COLS, bool all_rows, bool single_class>
inline void gt_ind_het_na_cols(const unsigned char* const* p_cols,
                               const uint64_t* p_lut,
                               const std::size_t* p_rows,
                               const std::size_t* p_class,
                               uint64_t* p_counts,
                               std::size_t n) {
  GtIndHetNaCols<N_COLS, all_rows, single_class>::run(
    p_cols, p_lut, p_rows, p_class, p_counts, n);
}

// dispatch on the template flags (for N_COLS loci)
template <int N_COLS>
inline void gt_ind_het_na_dispatch(bool all_rows, bool single_class,
                                   const unsigned char* const* p_cols,
                                   const uint64_t* p_lut,
                                   const std::size_t* p_rows,
                                   const std::size_t* p_class,
                                   uint64_t* p_counts,
                                   std::size_t n) {
  if (all_rows && single_class) {
    gt_ind_het_na_cols<N_COLS, true, true>(p_cols, p_lut, p_rows, p_class,
                                           p_counts, n);
  } else if (all_rows) {
    gt_ind_het_na_cols<N_COLS, true, false>(p_cols, p_lut, p_rows, p_class,
                                            p_counts, n);
  } else if (single_class) {
    gt_ind_het_na_cols<N_COLS, false, true>(p_cols, p_lut, p_rows, p_class,
                                            p_counts, n);
  } else {
    gt_ind_het_na_cols<N_COLS, false, false>(p_cols, p_lut, p_rows, p_class,
                                             p_counts, n);
  }
}

/**
 * @brief Count heterozygotes and missing genotypes for each individual.
 *
 * @details All the loci are counted in one call, in blocks of loci processed
 *   one after the other: the loci of a block are shared among the threads
 *   (in groups of 4 loci, each thread taking consecutive groups), and user
 *   interrupts are checked between blocks, outside of the parallel region.
 *   Each thread adds into its own counters (n x 8 bytes per thread),
 *   allocated once, before the first block, and summed after the last one.
 *   The counts are integers, so they do not depend on the number of threads
 *   or on the size of the blocks. Stops if there are no loci.
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param lut n_classes * 256 packed increments (see gt_pack_het_na())
 * @param row_class for each selected individual, the offset (class * 256)
 *   of its table in lut (all 0 when there is a single class)
 * @param ncores the number of OpenMP threads (one if below 1)
 * @param block_size the maximum number of loci of each block (rounded down
 *   to the same whole number of groups of 4 loci for each thread, but at
 *   least one group per thread)
 * @return a 2 x n integer matrix (row 1: n_het, row 2: n_na)
 */
// Core implementation sharing an existing FBMByteAcc and scratch buffer so
// class-aware callers (gt_ind_missingness_classes_cpp) avoid reconstructing
// FBMByteAcc and reallocating thread buffers per chromosome class.
inline void gt_ind_het_na_counts_core(const FBMByteAcc& acc,
                                      const std::vector<std::size_t>& rows,
                                      const std::size_t* col_idx_ptr,
                                      std::size_t m,
                                      bool all_rows,
                                      const std::vector<uint64_t>& lut,
                                      const std::vector<std::size_t>& row_class,
                                      int ncores,
                                      std::size_t block_size,
                                      std::vector<uint64_t>& counts_threads,
                                      std::size_t& out_stride) {
  const std::size_t n = rows.size();
  if (n == 0 || m == 0) {
    out_stride = 0;
    return;
  }

  bool single_class = (lut.size() == 256);

  // the number of threads: at least one, and at most one per group of 4 loci
  const std::size_t n_groups_all = (m + 3) / 4;
  const std::size_t n_used = std::max<std::size_t>(
    1, std::min(static_cast<std::size_t>(std::max(ncores, 1)), n_groups_all));

#ifdef _OPENMP
  const std::size_t n_sets = n_used;
  const int n_threads = static_cast<int>(n_used);
#else
  const std::size_t n_sets = 1;
#endif
  // pad each thread's counter slice to 128 bytes (16 uint64_t) plus a guard
  // pair to avoid adjacent cache-line prefetcher false sharing on small n
  const std::size_t stride = ((n + 15) / 16) * 16 + 16;
  out_stride = stride;
  const std::size_t needed = n_sets * stride;
  if (counts_threads.size() < needed) {
    counts_threads.resize(needed);
  }
  std::fill(counts_threads.begin(), counts_threads.begin() + needed, 0);

  const std::size_t loci_per_round = 4 * n_used;
  block_size = std::max<std::size_t>(block_size / loci_per_round, 1) *
    loci_per_round;

  for (std::size_t b0 = 0; b0 < m; b0 += block_size) {
    const std::size_t b1 = std::min(m, b0 + block_size);
    const std::size_t n_groups = (b1 - b0 + 3) / 4;
    #pragma omp parallel num_threads(n_threads)
    {
#ifdef _OPENMP
      const std::size_t thread = static_cast<std::size_t>(omp_get_thread_num());
#else
      const std::size_t thread = 0;
#endif
      uint64_t* p_counts = counts_threads.data() + thread * stride;
      const uint64_t* p_lut = lut.data();
      const std::size_t* p_rows = rows.data();
      const std::size_t* p_class = row_class.data();

      #pragma omp for schedule(static)
      for (std::size_t g = 0; g < n_groups; g++) {
        std::size_t j0 = b0 + g * 4;
        std::size_t n_cols = std::min<std::size_t>(4, b1 - j0);
        const unsigned char* p_cols[4];
        for (std::size_t k = 0; k < n_cols; k++) {
          std::size_t loc_j = col_idx_ptr ? col_idx_ptr[j0 + k] : (j0 + k);
          p_cols[k] = acc.col(loc_j);
        }
        if (n_cols == 4) {
          gt_ind_het_na_dispatch<4>(all_rows, single_class, p_cols, p_lut,
                                    p_rows, p_class, p_counts, n);
        } else {
          for (std::size_t k = 0; k < n_cols; k++) {
            gt_ind_het_na_dispatch<1>(all_rows, single_class, p_cols + k,
                                      p_lut, p_rows, p_class, p_counts, n);
          }
        }
      }
    }
    Rcpp::checkUserInterrupt();
  }

  // sum the counters of the threads into those of the first thread
  uint64_t* counts = counts_threads.data();
  for (std::size_t t = 1; t < n_sets; t++) {
    const uint64_t* counts_t = counts_threads.data() + t * stride;
    for (std::size_t i = 0; i < n; i++) {
      counts[i] += counts_t[i];
    }
  }
}

inline IntegerMatrix gt_ind_het_na_counts(Environment BM,
                                          const IntegerVector& rowInd,
                                          const IntegerVector& colInd,
                                          const std::vector<uint64_t>& lut,
                                          const std::vector<std::size_t>& row_class,
                                          int ncores,
                                          std::size_t block_size) {

  // raw (undecoded) bytes of the selected rows and columns of the FBM
  // (indices are checked against the dimensions of the FBM)
  FBMByteAcc acc(BM, rowInd, colInd);
  const std::vector<std::size_t>& rows = acc.rows(); // 0-based

  std::size_t n = acc.nrow(); // number of individuals
  std::size_t m = acc.ncol(); // number of loci

  // without loci, there is nothing to count (as in the pairwise kernels;
  // rates would be 0 / 0)
  if (m == 0) {
    Rcpp::stop("There are no loci.");
  }
  // each count is at most the number of loci, and must fit in its 32 bits of
  // the packed counters and in an R integer
  if (m > static_cast<std::size_t>(INT_MAX)) {
    Rcpp::stop("too many loci (more than %d)", INT_MAX);
  }
  if (n == 0) {
    return IntegerMatrix(2, 0);
  }

  // are we using all the rows of the FBM, in their original order?
  bool all_rows = (n == acc.nrow_fbm());
  for (std::size_t i = 0; all_rows && i < n; i++) {
    all_rows = (rows[i] == i);
  }

  std::vector<uint64_t> counts_threads;
  std::size_t stride = 0;
  gt_ind_het_na_counts_core(acc, rows, nullptr, m, all_rows, lut, row_class,
                            ncores, block_size, counts_threads, stride);

  // unpack the counts into a matrix of 2 rows, n_het and n_na
  const uint64_t* counts = counts_threads.data();
  IntegerMatrix het_counts(2, n);
  for (std::size_t i = 0; i < n; i++) {
    het_counts(0, i) = static_cast<int>(counts[i] & 0xFFFFFFFFu);
    het_counts(1, i) = static_cast<int>(counts[i] >> 32);
  }
  return het_counts;
}

/******************************************************************************/

#endif // GT_IND_COUNTS_H
