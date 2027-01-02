#ifndef TIDYPOPGEN_FBM_BYTE_ACC_H
#define TIDYPOPGEN_FBM_BYTE_ACC_H

/******************************************************************************/
// Fast, read-only access to the genotypes of an FBM.code256, used by the
// per-locus kernels (allele frequencies, missingness, pi, HWE, ...).
//
// bigstatsr's SubBMCode256Acc decodes every genotype through two index
// vectors (rowInd and colInd, both copied to std::vector<size_t>, i.e. 8 bytes
// per locus) and a bounds-checked Rcpp NumericVector lookup, returning a
// double; kernels then accumulate those doubles into Rcpp matrices inside the
// OpenMP loop. On HGDP (1043 x 643733) this runs at ~110 M genotypes/s, about
// 15x slower than simply reading the bytes. Here instead:
// - each locus is resolved once to a pointer to the start of its column, and
//   the column indices are not copied;
// - individuals are reordered by group (stable, so the order within a group is
//   kept) and split into runs that share a group and a lookup table, and runs
//   of consecutive rows are read directly from the column pointer;
// - code256 is turned into integer lookup tables on the raw bytes, built at
//   call time (so imputed codes keep working), where each entry packs several
//   counters (e.g. alt allele count and valid allele count) into one 64-bit
//   word, so each genotype costs a single integer addition;
// - no Rcpp object is touched inside the OpenMP regions: totals are kept in
//   thread-local buffers and results are written through raw pointers.
//
// Kernels either loop over all loci with lut_sums() (push interface, with a
// callback that stores the results of each locus), or call
// LutSums::locus() from their own loops (pull interface). alt_valid_counts()
// wraps the common case of alternate and valid allele counts by group.
/******************************************************************************/

#include <bigstatsr/BMCodeAcc.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

/******************************************************************************/

// Number of OpenMP threads (always >= 1; always 1 without OpenMP so thread
// buffers never over-allocate on single-threaded builds).
inline int omp_n_threads(int ncores) {
#ifdef _OPENMP
  return std::max(ncores, 1);
#else
  (void) ncores;
  return 1;
#endif
}

inline size_t omp_thread_id() {
#ifdef _OPENMP
  return static_cast<size_t>(omp_get_thread_num());
#else
  return 0;
#endif
}

// Pad an element count to a 128-byte multiple plus a full 128-byte guard band
// so adjacent threads' hoisted scratch buffers never share a 64-byte cache
// line or 128-byte spatial-prefetch pair regardless of heap base alignment.
template <typename T>
inline size_t pad_cache_line(size_t count) {
  const size_t elems_128 = (128 + sizeof(T) - 1) / sizeof(T);
  const size_t min_count = std::max<size_t>(count, 1);
  return ((min_count + elems_128 - 1) / elems_128 + 1) * elems_128;
}

// Validate non-negative group count before converting to size_t (ngroups == 0
// is allowed when n == 0, e.g. 0-row grouped tibbles).
inline size_t check_ngroups(int ngroups) {
  if (ngroups < 0) {
    stop("ngroups must be non-negative");
  }
  return static_cast<size_t>(ngroups);
}

// Convert double block_size (which can be Inf from bigstatsr::block_size(0, 1)
// or exceed INT_MAX) into a safe positive size_t, optionally capped by max_cap.
inline size_t sanitize_block_size(double block_size,
                                  size_t m,
                                  bool allow_nonpositive = true,
                                  size_t max_cap = 0) {
  if (!allow_nonpositive && (ISNAN(block_size) || block_size < 1.0)) {
    stop("block_size should be a positive integer");
  }
  size_t limit = std::max<size_t>(m, 1);
  if (max_cap > 0 && limit > max_cap) {
    limit = max_cap;
  }
  if (ISNAN(block_size) || block_size < 1.0) {
    return 1;
  }
  if (block_size >= static_cast<double>(limit)) {
    return limit;
  }
  return static_cast<size_t>(block_size);
}

/******************************************************************************/

/**
 * @brief Is a decoded genotype heterozygous?
 *
 * @details The rule shared by every kernel that counts heterozygotes: a
 *   genotype is heterozygous if its dosage is an integer strictly between 0
 *   and the ploidy of the individual (e.g. 1 for a diploid; 1, 2 or 3 for a
 *   tetraploid). Non-integer dosages (e.g. from imputation probabilities)
 *   are never heterozygous, whatever the ploidy, and neither are missing
 *   genotypes (NA and NaN fail every comparison). Kernels apply it once per
 *   byte value when they build their lookup tables, never per genotype.
 * @param x the decoded dosage (a value of code256)
 * @param ploidy the ploidy of the individual
 * @return true if the genotype is heterozygous
 */
inline bool is_het_dosage(double x, double ploidy) {
  return x > 0 && x < ploidy && x == std::floor(x);
}

/******************************************************************************/

/**
 * @brief Weight of the alternate allele dosage of an individual.
 *
 * @details The alternate allele count of an individual is its dosage times
 *   this weight: 0.5 for pseudohaploids (ploidy 1 in a dataset flagged as
 *   pseudohaploid), whose single observed allele is stored as a homozygous
 *   0/2 dosage, and 1 otherwise, including true haploids (ploidy 1 in a
 *   dataset that is not pseudohaploid), whose dosages are 0/1. For diploid
 *   and pseudohaploid data this is the same as 1 / (3 - ploidy).
 * @param ploidy the ploidy of the individual
 * @param is_pseudohaploid whether the dataset is flagged as pseudohaploid
 *   (kernels that only handle diploid and pseudohaploid data pass true)
 * @return the weight, 0.5 or 1
 */
inline double allele_weight(double ploidy, bool is_pseudohaploid) {
  return (is_pseudohaploid && ploidy == 1) ? 0.5 : 1;
}

/**
 * @brief Weights and allele copies of each individual, for allele counts.
 *
 * @details For each individual i, weight[i] is the weight of its alternate
 *   allele dosage (see allele_weight()) and copies[i] the number of allele
 *   copies it contributes when its genotype is not missing, its ploidy.
 *   These are the inputs of alt_valid_counts() and of the other kernels
 *   that count alleles (allele frequencies, pi, Tajima's D, SFS, Fst).
 * @param ploidy the ploidy of each individual
 * @param is_pseudohaploid whether the dataset is flagged as pseudohaploid
 * @param weight output, the weight of each individual
 * @param copies output, the allele copies of each individual
 */
inline void allele_weights(const NumericVector& ploidy, bool is_pseudohaploid,
                           std::vector<double>& weight,
                           std::vector<double>& copies) {
  size_t n = ploidy.size();
  weight.resize(n);
  copies.resize(n);
  for (size_t i = 0; i < n; i++) {
    weight[i] = allele_weight(ploidy[i], is_pseudohaploid);
    copies[i] = ploidy[i];
  }
}

/******************************************************************************/

/**
 * @brief Nucleotide diversity (pi) from allele counts.
 *
 * @details The unbiased gene diversity of Nei & Roychoudhury (1974),
 *   n / (n - 1) * (1 - p^2 - (1 - p)^2) with p = alt / n, written as the
 *   proportion of pairs of the n valid allele copies that differ:
 *   alt * (n - alt) / (n * (n - 1) / 2) (for any ploidy, see DeGiorgio,
 *   Jankovic & Rosenberg 2010, eqn 3). It is not defined with fewer than 2
 *   valid allele copies, where `undefined` is returned (NA for loci_pi(), 0
 *   for the sums of Tajima's D). For diploids n is even, so n > 1 is the
 *   same as n > 0. The arithmetic (and so the rounding) is the same in every
 *   kernel that uses it.
 * @param alt the number of alternate allele copies
 * @param valid the number of valid allele copies (n)
 * @param undefined the value returned when valid < 2
 * @return pi
 */
inline double pi_from_counts(double alt, double valid, double undefined) {
  return (valid > 1) ? (alt * (valid - alt) / (valid * (valid - 1) / 2)) :
    undefined;
}

/******************************************************************************/

/**
 * @brief Equality of two values, with all NaN (and NA) values equal.
 *
 * @details Used to compare keys such as ploidies when assigning individuals
 *   to classes (see class_ids()): with plain ==, every individual with a
 *   missing value would get its own class.
 * @param a,b the values to compare
 * @return true if a == b, or both are NaN
 */
inline bool same_value(double a, double b) {
  return a == b || (std::isnan(a) && std::isnan(b));
}

/**
 * @brief Assign individuals to classes, one per distinct key.
 *
 * @details Used to give individuals that need different lookup tables
 *   (e.g. different ploidies) different classes. Individuals 0, ..., n - 1
 *   are assigned to classes numbered in the order in which their key first
 *   appears; same(i, k) must return true if individuals i and k have the
 *   same key (compared with same_value(), so that missing values form a
 *   single class). The first individual of each class is recorded in first,
 *   so that its key can be read from the per-individual vectors. Classes are
 *   found by linear search, as there are only a few (e.g. one per ploidy).
 * @param n the number of individuals
 * @param same function of two individuals, true if they have the same key
 * @param first output, the first individual of each class
 * @return the class of each individual
 */
template <class Same>
inline std::vector<size_t> class_ids(size_t n, Same same,
                                     std::vector<size_t>& first) {
  first.clear();
  std::vector<size_t> ids(n);
  for (size_t i = 0; i < n; i++) {
    // look for the class of an earlier individual with the same key
    size_t c = 0;
    while (c < first.size() && !same(i, first[c])) c++;
    // a new key starts a new class
    if (c == first.size()) first.push_back(i);
    ids[i] = c;
  }
  return ids;
}

/******************************************************************************/

/**
 * @brief Accessor to the raw bytes of a subset (rows and columns) of an
 *   FBM.code256.
 *
 * @details Each locus is resolved to a pointer to the start of its column
 *   (col()), the rows are converted once to 0-based indices, and code256 is
 *   copied into a plain array (code()), so that kernels can build lookup
 *   tables on the raw bytes (see the file comment). The row and column
 *   indices are checked once, when the accessor is built: missing values
 *   first (subtracting 1 from NA_INTEGER, the smallest int, would overflow),
 *   then the bounds.
 */
class FBMByteAcc {
public:
  /**
   * @brief Build the accessor, checking the indices.
   * @param BM the FBM.code256 (an environment with its address and code256)
   * @param rowInd the (1-based) rows of the individuals
   * @param colInd the (1-based) columns of the loci; the vector is used
   *   directly (not copied), so it must outlive the accessor
   */
  FBMByteAcc(Environment BM,
             const IntegerVector& rowInd,
             const IntegerVector& colInd) {
    XPtr<FBM> xpBM = BM["address"];
    _pMat = static_cast<const unsigned char*>(xpBM->matrix());
    _nrow_fbm = xpBM->nrow();
    // missing indices would overflow when converted to 0-based indices
    for (R_xlen_t i = 0; i < rowInd.size(); i++) {
      if (rowInd[i] == NA_INTEGER) stop("rowInd must not contain NA");
    }
    // 0-based row indices (checking bounds)
    _rows = vec_int_to_size(rowInd, _nrow_fbm, 1);
    // check the bounds of the (1-based) column indices, but keep using the
    // integer vector itself rather than a copy
    size_t ncol_fbm = xpBM->ncol();
    _ncol = colInd.size();
    _colInd = colInd.begin();
    for (size_t j = 0; j < _ncol; j++) {
      // NA first, as NA_INTEGER - 1 would overflow
      if (_colInd[j] == NA_INTEGER) stop("colInd must not contain NA");
      myassert_bounds(static_cast<size_t>(_colInd[j] - 1), ncol_fbm);
    }
    // copy the code used to decode each byte into a plain array
    NumericVector code256 = BM["code256"];
    if (code256.size() != 256) {
      stop("code256 must have length 256");
    }
    for (int b = 0; b < 256; b++) _code256[b] = code256[b];
  }

  size_t nrow() const { return _rows.size(); }
  size_t ncol() const { return _ncol; }
  // number of rows of the whole FBM
  size_t nrow_fbm() const { return _nrow_fbm; }
  const std::vector<size_t>& rows() const { return _rows; }
  // value decoded from byte b (NA for missing genotypes)
  double code(int b) const { return _code256[b]; }

  // pointer to the first byte (first row of the FBM) of the j-th locus
  inline const unsigned char* col(size_t j) const {
    return _pMat + _nrow_fbm * static_cast<size_t>(_colInd[j] - 1);
  }

  // TRUE if every non-missing value of code256 is an integer between 0 and
  // max_value, so that lookup tables of integer counts give exact results
  bool has_int_codes(double max_value) const {
    for (int b = 0; b < 256; b++) {
      double x = _code256[b];
      if (!ISNAN(x) && !(x >= 0 && x <= max_value && x == (int) x)) {
        return false;
      }
    }
    return true;
  }

  // TRUE if every non-missing value of code256 is a non-negative multiple of
  // 1 / scale in [0, max_value] within floating-point tolerance (e.g.
  // bigsnpr::CODE_DOSAGE with scale = 100, max_value = 255), so scaled
  // integer lookup tables match double summation to 0.5 ULP
  bool has_scaled_int_codes(int scale, double max_value) const {
    const double dscale = static_cast<double>(scale);
    const double limit = max_value * dscale;
    for (int b = 0; b < 256; b++) {
      double x = _code256[b];
      if (!ISNAN(x)) {
        double sx = x * dscale;
        double rx = std::round(sx);
        if (!(rx >= 0.0 && rx <= limit &&
              std::fabs(sx - rx) <= 1e-11 * std::max(1.0, rx) &&
              std::fabs(rx / dscale - x) <= 1e-14 * std::max(1.0, std::fabs(x)))) {
          return false;
        }
      }
    }
    return true;
  }

private:
  const unsigned char* _pMat;
  size_t _nrow_fbm;
  std::vector<size_t> _rows;
  const int* _colInd;
  size_t _ncol;
  double _code256[256];
};

/******************************************************************************/

// A run of individuals (positions start to end-1 in GroupedRows::rows) that
// belong to the same group and use the same lookup table
struct RowRun {
  size_t start;
  size_t end;
  size_t group;
  size_t lut;
  bool contiguous; // TRUE if the rows are consecutive in the FBM
};

// Individuals reordered by group (and, within group, by lookup table), keeping
// their original relative order (stable sort), and split into runs
class GroupedRows {
public:
  // empty (to be assigned later)
  GroupedRows() {}

  // rows: 0-based FBM rows; group_ids and lut_ids: group and lookup table
  // of each individual; max_len: maximum length of a run (to avoid
  // overflowing the packed counters)
  GroupedRows(const std::vector<size_t>& rows0,
              const std::vector<size_t>& group_ids,
              const std::vector<size_t>& lut_ids,
              size_t max_len) {
    size_t n = rows0.size();
    // stable ordering by group and then lookup table
    order.resize(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
      if (group_ids[a] != group_ids[b]) return group_ids[a] < group_ids[b];
      return lut_ids[a] < lut_ids[b];
    });
    rows.resize(n);
    for (size_t k = 0; k < n; k++) rows[k] = rows0[order[k]];
    // split into runs of the same group and lookup table, preserving maximal
    // contiguous stretches of length >= MIN_CONTIG while coalescing shorter
    // non-contiguous fragments into a single contiguous = false run so sparse
    // row deletions keep the fast contiguous inner loop without regressing
    // dense random subsets
    const size_t MIN_CONTIG = 32;
    auto emit_split = [&](size_t s, size_t e, size_t g, size_t l, bool contig) {
      while (s < e) {
        size_t chunk = std::min(e - s, max_len);
        runs.push_back({s, s + chunk, g, l, contig});
        s += chunk;
      }
    };
    size_t k = 0;
    while (k < n) {
      size_t chunk_start = k;
      size_t g = group_ids[order[k]];
      size_t l = lut_ids[order[k]];
      while (k < n && group_ids[order[k]] == g && lut_ids[order[k]] == l) {
        k++;
      }
      size_t chunk_end = k;
      bool all_contig = true;
      for (size_t t = chunk_start + 1; t < chunk_end; t++) {
        if (rows[t] != rows[t - 1] + 1) {
          all_contig = false;
          break;
        }
      }
      if (all_contig) {
        emit_split(chunk_start, chunk_end, g, l, true);
        continue;
      }
      size_t non_contig_start = chunk_start;
      size_t s = chunk_start;
      while (s < chunk_end) {
        size_t e = s + 1;
        while (e < chunk_end && rows[e] == rows[e - 1] + 1) {
          e++;
        }
        if (e - s >= MIN_CONTIG) {
          if (non_contig_start < s) {
            emit_split(non_contig_start, s, g, l, false);
          }
          emit_split(s, e, g, l, true);
          non_contig_start = e;
        }
        s = e;
      }
      if (non_contig_start < chunk_end) {
        emit_split(non_contig_start, chunk_end, g, l, false);
      }
    }
  }

  std::vector<size_t> order; // order[k] = original position of k-th indiv
  std::vector<size_t> rows;  // 0-based FBM rows, sorted
  std::vector<RowRun> runs;
};

// convert 0-based group ids from R, checking that they are within range
inline std::vector<size_t> check_group_ids(const IntegerVector& groupIds,
                                           size_t n, size_t ngroups) {
  if (static_cast<size_t>(groupIds.size()) != n) {
    stop("groupIds must have one entry per individual (rowInd)");
  }
  std::vector<size_t> group_ids(n);
  for (size_t i = 0; i < n; i++) {
    if (groupIds[i] < 0 || static_cast<size_t>(groupIds[i]) >= ngroups) {
      stop("groupIds must be between 0 and ngroups - 1");
    }
    group_ids[i] = groupIds[i];
  }
  return group_ids;
}

/******************************************************************************/

// Sum packed lookup values over each run of individuals, for each locus.
//
// Each lookup table has 256 entries (one per byte value) of NFIELDS counters
// of 64 / NFIELDS bits each, packed in a 64-bit word (e.g. NFIELDS = 2 gives
// two 32-bit counters, NFIELDS = 3 three 21-bit counters). For locus j, the
// packed words of all individuals in a run are added up, and the counters
// are unpacked and added into tot[group * NFIELDS + field] (64-bit totals).
// Runs are short enough that the packed counters cannot overflow (see
// max_run_length(), to be used when building the GroupedRows).

// largest run of individuals for which the packed counters cannot overflow
template <int NFIELDS>
inline size_t max_run_length(const std::vector<uint64_t>& luts) {
  const int width = 64 / NFIELDS;
  const uint64_t mask = (width == 64) ? ~uint64_t(0)
                                      : ((uint64_t(1) << width) - 1);
  // largest value of any counter in any lookup table entry
  uint64_t max_value = 1;
  for (size_t e = 0; e < luts.size(); e++) {
    for (int k = 0; k < NFIELDS; k++) {
      max_value = std::max(max_value, (luts[e] >> (k * width)) & mask);
    }
  }
  return static_cast<size_t>(mask / max_value);
}

// Per-locus sums (pull interface): locus(j, tot) fills tot (ngroups * NFIELDS
// 64-bit totals) for locus j. It only reads plain C++ objects, so it can be
// called from multiple OpenMP threads, each with its own tot buffer. The
// accessor, grouped rows and lookup tables must outlive this object.
template <int NFIELDS>
class LutSums {
public:
  LutSums(const FBMByteAcc& acc,
          const GroupedRows& grouped,
          const std::vector<uint64_t>& luts,
          size_t ngroups)
    : _acc(acc), _grouped(grouped), _luts(luts), _ngroups(ngroups) {}

  size_t ngroups() const { return _ngroups; }

  inline void locus(size_t j, uint64_t* tot) const {
    const int width = 64 / NFIELDS;
    const uint64_t mask = (width == 64) ? ~uint64_t(0)
                                        : ((uint64_t(1) << width) - 1);
    const size_t* rows = _grouped.rows.data();
    const std::vector<RowRun>& runs = _grouped.runs;
    const unsigned char* col = _acc.col(j);
    std::fill(tot, tot + _ngroups * NFIELDS, 0);
    for (size_t r = 0; r < runs.size(); r++) {
      const RowRun& run = runs[r];
      const uint64_t* lut = _luts.data() + 256 * run.lut;
      uint64_t packed = 0;
      if (run.contiguous) {
        // consecutive rows: read the bytes directly
        const unsigned char* p = col + rows[run.start];
        size_t len = run.end - run.start;
        for (size_t i = 0; i < len; i++) packed += lut[p[i]];
      } else {
        for (size_t i = run.start; i < run.end; i++) {
          packed += lut[col[rows[i]]];
        }
      }
      // unpack the counters into the totals for this group
      uint64_t* t = tot + run.group * NFIELDS;
      for (int k = 0; k < NFIELDS; k++) {
        t[k] += (packed >> (k * width)) & mask;
      }
    }
  }

  // The same as locus() for the four loci j, ..., j + 3, with their totals
  // in tot, tot + ngroups * NFIELDS, ... (4 * ngroups * NFIELDS values).
  // Each run of individuals is read once for the four loci, which saves the
  // loading of row indices and the setup of each run (the cost of grouped
  // kernels with many small groups) for three loci out of four, and gives
  // four independent sums: with 51 groups on HGDP, this is about 30% faster
  // than four calls to locus().
  inline void loci4(size_t j0, size_t j1, size_t j2, size_t j3,
                    uint64_t* tot) const {
    const int width = 64 / NFIELDS;
    const uint64_t mask = (width == 64) ? ~uint64_t(0)
                                        : ((uint64_t(1) << width) - 1);
    const size_t* rows = _grouped.rows.data();
    const std::vector<RowRun>& runs = _grouped.runs;
    const unsigned char* col0 = _acc.col(j0);
    const unsigned char* col1 = _acc.col(j1);
    const unsigned char* col2 = _acc.col(j2);
    const unsigned char* col3 = _acc.col(j3);
    const size_t stride = _ngroups * NFIELDS;
    std::fill(tot, tot + 4 * stride, 0);
    for (size_t r = 0; r < runs.size(); r++) {
      const RowRun& run = runs[r];
      const uint64_t* lut = _luts.data() + 256 * run.lut;
      uint64_t p0 = 0, p1 = 0, p2 = 0, p3 = 0;
      if (run.contiguous) {
        size_t first = rows[run.start];
        size_t last = first + (run.end - run.start);
        for (size_t i = first; i < last; i++) {
          p0 += lut[col0[i]];
          p1 += lut[col1[i]];
          p2 += lut[col2[i]];
          p3 += lut[col3[i]];
        }
      } else {
        for (size_t i = run.start; i < run.end; i++) {
          size_t row = rows[i];
          p0 += lut[col0[row]];
          p1 += lut[col1[row]];
          p2 += lut[col2[row]];
          p3 += lut[col3[row]];
        }
      }
      // unpack the counters into the totals of this group for each locus
      uint64_t* t = tot + run.group * NFIELDS;
      for (int k = 0; k < NFIELDS; k++) {
        t[k] += (p0 >> (k * width)) & mask;
        t[stride + k] += (p1 >> (k * width)) & mask;
        t[2 * stride + k] += (p2 >> (k * width)) & mask;
        t[3 * stride + k] += (p3 >> (k * width)) & mask;
      }
    }
  }

  inline void loci4(size_t j, uint64_t* tot) const {
    loci4(j, j + 1, j + 2, j + 3, tot);
  }

private:
  const FBMByteAcc& _acc;
  const GroupedRows& _grouped;
  const std::vector<uint64_t>& _luts;
  size_t _ngroups;
};

// Default block callback of lut_sums(), dosage_sums() and
// alt_valid_counts(), which does nothing.
struct NoBlockDone {
  void operator()(size_t, size_t) const {}
};

// Loop over all loci (push interface): for each locus j, compute the sums
// with LutSums::locus() (or LutSums::loci4() for four loci at a time) and
// call finish(j, tot) to compute and store the statistics of that locus.
// Loci are processed in blocks of block_size,
// checking for user interrupts between blocks (outside of the parallel
// region). finish() is called in parallel, in no particular order; after
// each block, block_done(j0, j1) is called once (outside of the parallel
// region) with the range [j0, j1) of the loci of the block, so that results
// stored by finish() for that block can be combined in the order of the loci.
template <int NFIELDS, class Finish, class BlockDone = NoBlockDone>
void lut_sums(const FBMByteAcc& acc,
              const GroupedRows& grouped,
              const std::vector<uint64_t>& luts,
              size_t ngroups,
              int ncores,
              size_t block_size,
              Finish finish,
              BlockDone block_done = BlockDone()) {
  const LutSums<NFIELDS> sums(acc, grouped, luts, ngroups);
  const size_t m = acc.ncol();
  if (block_size < 1) block_size = 1;
  const int n_threads = static_cast<int>(std::min<size_t>(
    static_cast<size_t>(omp_n_threads(ncores)),
    std::max<size_t>(1, (m + 3) / 4)));
  const size_t stride = ngroups * NFIELDS;
  const size_t tot_stride = pad_cache_line<uint64_t>(4 * stride);
  std::vector<uint64_t> tot_buf(static_cast<size_t>(n_threads) * tot_stride);

  for (size_t j0 = 0; j0 < m; j0 += block_size) {
    size_t j1 = std::min(m, j0 + block_size);
    // loci are summed four at a time, and the last (up to three) loci of the
    // block one at a time
    size_t n_quads = (j1 - j0) / 4;
    size_t j_rest = j0 + 4 * n_quads;
#pragma omp parallel num_threads(n_threads)
{
    uint64_t* tot = tot_buf.data() + omp_thread_id() * tot_stride;
#pragma omp for nowait
    for (size_t q = 0; q < n_quads; q++) {
      size_t j = j0 + 4 * q;
      sums.loci4(j, tot);
      for (size_t u = 0; u < 4; u++) {
        finish(j + u, tot + u * stride);
      }
    }
#pragma omp for
    for (size_t j = j_rest; j < j1; j++) {
      sums.locus(j, tot);
      finish(j, tot);
    }
}
    block_done(j0, j1);
    Rcpp::checkUserInterrupt();
  }
}

// Guided-schedule variant of lut_sums() for kernels whose per-locus cost
// varies strongly across loci (e.g. exact HWE tests on rare vs common sites).
template <int NFIELDS, class Finish, class BlockDone = NoBlockDone>
void lut_sums_dynamic(const FBMByteAcc& acc,
                      const GroupedRows& grouped,
                      const std::vector<uint64_t>& luts,
                      size_t ngroups,
                      int ncores,
                      size_t block_size,
                      Finish finish,
                      BlockDone block_done = BlockDone()) {
  const LutSums<NFIELDS> sums(acc, grouped, luts, ngroups);
  const size_t m = acc.ncol();
  if (block_size < 1) block_size = 1;
  const int n_threads = static_cast<int>(std::min<size_t>(
    static_cast<size_t>(omp_n_threads(ncores)),
    std::max<size_t>(1, (m + 3) / 4)));
  const size_t stride = ngroups * NFIELDS;
  const size_t tot_stride = pad_cache_line<uint64_t>(4 * stride);
  std::vector<uint64_t> tot_buf(static_cast<size_t>(n_threads) * tot_stride);

  for (size_t j0 = 0; j0 < m; j0 += block_size) {
    size_t j1 = std::min(m, j0 + block_size);
    size_t n_quads = (j1 - j0) / 4;
    size_t j_rest = j0 + 4 * n_quads;
#pragma omp parallel num_threads(n_threads)
{
    uint64_t* tot = tot_buf.data() + omp_thread_id() * tot_stride;
#pragma omp for schedule(guided) nowait
    for (size_t q = 0; q < n_quads; q++) {
      size_t j = j0 + 4 * q;
      sums.loci4(j, tot);
      for (size_t u = 0; u < 4; u++) {
        finish(j + u, tot + u * stride);
      }
    }
#pragma omp for schedule(guided)
    for (size_t j = j_rest; j < j1; j++) {
      sums.locus(j, tot);
      finish(j, tot);
    }
}
    block_done(j0, j1);
    Rcpp::checkUserInterrupt();
  }
}

// The same as lut_sums(), over a subset of loci given by their 0-based
// indices in `locus_indices` (e.g. the loci of one chromosome class).
// finish(j, tot) receives the original locus index j = locus_indices[idx], so
// callers write directly to their output buffer in the original locus order.
template <int NFIELDS, class Finish, class BlockDone = NoBlockDone>
void lut_sums_indexed(const FBMByteAcc& acc,
                      const std::vector<size_t>& locus_indices,
                      const GroupedRows& grouped,
                      const std::vector<uint64_t>& luts,
                      size_t ngroups,
                      int ncores,
                      size_t block_size,
                      Finish finish,
                      BlockDone block_done = BlockDone()) {
  const LutSums<NFIELDS> sums(acc, grouped, luts, ngroups);
  const size_t k_m = locus_indices.size();
  const size_t* idx_ptr = locus_indices.data();
  if (block_size < 1) block_size = 1;
  const int n_threads = static_cast<int>(std::min<size_t>(
    static_cast<size_t>(omp_n_threads(ncores)),
    std::max<size_t>(1, (k_m + 3) / 4)));
  const size_t stride = ngroups * NFIELDS;
  const size_t tot_stride = pad_cache_line<uint64_t>(4 * stride);
  std::vector<uint64_t> tot_buf(static_cast<size_t>(n_threads) * tot_stride);

  for (size_t i0 = 0; i0 < k_m; i0 += block_size) {
    size_t i1 = std::min(k_m, i0 + block_size);
    size_t n_quads = (i1 - i0) / 4;
    size_t i_rest = i0 + 4 * n_quads;
#pragma omp parallel num_threads(n_threads)
{
    uint64_t* tot = tot_buf.data() + omp_thread_id() * tot_stride;
#pragma omp for nowait
    for (size_t q = 0; q < n_quads; q++) {
      size_t idx = i0 + 4 * q;
      size_t j0 = idx_ptr[idx];
      size_t j1 = idx_ptr[idx + 1];
      size_t j2 = idx_ptr[idx + 2];
      size_t j3 = idx_ptr[idx + 3];
      sums.loci4(j0, j1, j2, j3, tot);
      finish(j0, tot);
      finish(j1, tot + stride);
      finish(j2, tot + 2 * stride);
      finish(j3, tot + 3 * stride);
    }
#pragma omp for
    for (size_t idx = i_rest; idx < i1; idx++) {
      size_t j = idx_ptr[idx];
      sums.locus(j, tot);
      finish(j, tot);
    }
}
    block_done(i0, i1);
    Rcpp::checkUserInterrupt();
  }
}

// Guided-schedule variant of lut_sums_indexed() for non-uniform HWE/QC loops.
template <int NFIELDS, class Finish, class BlockDone = NoBlockDone>
void lut_sums_indexed_dynamic(const FBMByteAcc& acc,
                              const std::vector<size_t>& locus_indices,
                              const GroupedRows& grouped,
                              const std::vector<uint64_t>& luts,
                              size_t ngroups,
                              int ncores,
                              size_t block_size,
                              Finish finish,
                              BlockDone block_done = BlockDone()) {
  const LutSums<NFIELDS> sums(acc, grouped, luts, ngroups);
  const size_t k_m = locus_indices.size();
  const size_t* idx_ptr = locus_indices.data();
  if (block_size < 1) block_size = 1;
  const int n_threads = static_cast<int>(std::min<size_t>(
    static_cast<size_t>(omp_n_threads(ncores)),
    std::max<size_t>(1, (k_m + 3) / 4)));
  const size_t stride = ngroups * NFIELDS;
  const size_t tot_stride = pad_cache_line<uint64_t>(4 * stride);
  std::vector<uint64_t> tot_buf(static_cast<size_t>(n_threads) * tot_stride);

  for (size_t i0 = 0; i0 < k_m; i0 += block_size) {
    size_t i1 = std::min(k_m, i0 + block_size);
    size_t n_quads = (i1 - i0) / 4;
    size_t i_rest = i0 + 4 * n_quads;
#pragma omp parallel num_threads(n_threads)
{
    uint64_t* tot = tot_buf.data() + omp_thread_id() * tot_stride;
#pragma omp for schedule(guided) nowait
    for (size_t q = 0; q < n_quads; q++) {
      size_t idx = i0 + 4 * q;
      size_t j0 = idx_ptr[idx];
      size_t j1 = idx_ptr[idx + 1];
      size_t j2 = idx_ptr[idx + 2];
      size_t j3 = idx_ptr[idx + 3];
      sums.loci4(j0, j1, j2, j3, tot);
      finish(j0, tot);
      finish(j1, tot + stride);
      finish(j2, tot + 2 * stride);
      finish(j3, tot + 3 * stride);
    }
#pragma omp for schedule(guided)
    for (size_t idx = i_rest; idx < i1; idx++) {
      size_t j = idx_ptr[idx];
      sums.locus(j, tot);
      finish(j, tot);
    }
}
    block_done(i0, i1);
    Rcpp::checkUserInterrupt();
  }
}

/******************************************************************************/

// Weighted sums of decoded dosages (as doubles), for each locus and group.
//
// This is the fallback for codes that are not small integers (e.g. dosages),
// where integer lookup tables cannot be used. For each locus j and group g,
// tot[2 * g] is the sum of dosage * weight[i] and tot[2 * g + 1] the sum of
// copies[i] over non-missing genotypes (weight and copies are given in the
// original order of the individuals). Individuals are added in their original
// order within each group, so results are identical to accumulating over
// individuals in order. grouped should be built with all lut_ids equal.
// block_done(j0, j1) is called after each block, as in lut_sums().
template <class Finish, class BlockDone = NoBlockDone>
void dosage_sums(const FBMByteAcc& acc,
                 const GroupedRows& grouped,
                 const std::vector<double>& weight,
                 const std::vector<double>& copies,
                 size_t ngroups,
                 int ncores,
                 size_t block_size,
                 Finish finish,
                 BlockDone block_done = BlockDone()) {
  const size_t m = acc.ncol();
  const size_t n = grouped.rows.size();
  const size_t* rows = grouped.rows.data();
  const std::vector<RowRun>& runs = grouped.runs;
  // reorder the weights to match the sorted individuals
  std::vector<double> weight_sorted(n), copies_sorted(n);
  for (size_t k = 0; k < n; k++) {
    weight_sorted[k] = weight[grouped.order[k]];
    copies_sorted[k] = copies[grouped.order[k]];
  }
  double code256[256];
  for (int b = 0; b < 256; b++) code256[b] = acc.code(b);
  if (block_size < 1) block_size = 1;
  const int n_threads = omp_n_threads(ncores);
  const size_t tot_len = ngroups * 2;
  const size_t tot_stride = pad_cache_line<double>(tot_len);
  std::vector<double> tot_buf(static_cast<size_t>(n_threads) * tot_stride);

  for (size_t j0 = 0; j0 < m; j0 += block_size) {
    size_t j1 = std::min(m, j0 + block_size);
#pragma omp parallel num_threads(n_threads)
{
    double* tot = tot_buf.data() + omp_thread_id() * tot_stride;
#pragma omp for
    for (size_t j = j0; j < j1; j++) {
      const unsigned char* col = acc.col(j);
      std::fill(tot, tot + tot_len, 0.0);
      for (size_t r = 0; r < runs.size(); r++) {
        const RowRun& run = runs[r];
        double* t = tot + run.group * 2;
        for (size_t i = run.start; i < run.end; i++) {
          double x = code256[col[rows[i]]];
          if (x > -1) {
            t[0] += x * weight_sorted[i];
            t[1] += copies_sorted[i];
          }
        }
      }
      finish(j, tot);
    }
}
    block_done(j0, j1);
    Rcpp::checkUserInterrupt();
  }
}

// The same as dosage_sums(), over a subset of loci given by their 0-based
// indices in `locus_indices`. finish(j, tot) receives the original locus
// index j = locus_indices[idx].
// Does raw FBM byte `b` represent a hard-called heterozygous genotype for a
// hemizygous individual stored as 0 / stored_max (e.g. male on X, stored as
// 0/2)?
// - With integer-only code tables (CODE_012, CODE_IMPUTE_PRED, polyploid 0..p,
//   phased codes), every decoded value strictly between 0 and stored_max is a
//   heterozygous haploid call.
// - With fractional dosage code tables (e.g. bigsnpr::CODE_DOSAGE, where bytes
//   0..2 are hard calls 0/1/2, byte 3 is NA, bytes 4..6 are hard-imputed 0/1/2
//   and bytes 7..207 are fractional dosages 0.00..2.00), only hard-called
//   heterozygote bytes (0 < b < stored_max with code(b) == b, plus byte 5 in
//   CODE_DOSAGE's hard-imputed 0/1/2 slot) are marked as heterozygous haploid
//   calls; fractional dosage bytes (e.g. byte 107 decoding to 1.00) remain
//   valid weighted dosages.
inline bool is_hemizygous_het_byte(const FBMByteAcc& acc,
                                   int b,
                                   int stored_max,
                                   bool int_codes) {
  double x = acc.code(b);
  if (!(x > -1)) return false;
  if (int_codes) {
    return x > 0.0 && x < static_cast<double>(stored_max);
  }
  if (b > 0 && b < stored_max && x == static_cast<double>(b)) {
    return true;
  }
  if (stored_max == 2 && b == 5 &&
      acc.code(0) == 0.0 && acc.code(1) == 1.0 && acc.code(2) == 2.0 &&
      !(acc.code(3) > -1) &&
      acc.code(4) == 0.0 && acc.code(5) == 1.0 && acc.code(6) == 2.0) {
    return true;
  }
  return false;
}

template <class Finish, class BlockDone = NoBlockDone>
void dosage_sums_indexed(const FBMByteAcc& acc,
                         const std::vector<size_t>& locus_indices,
                         const GroupedRows& grouped,
                         const std::vector<double>& code_tables,
                         const std::vector<double>& weight,
                         const std::vector<double>& copies,
                         size_t ngroups,
                         int ncores,
                         size_t block_size,
                         Finish finish,
                         BlockDone block_done = BlockDone()) {
  const size_t k_m = locus_indices.size();
  const size_t* idx_ptr = locus_indices.data();
  const size_t n = grouped.rows.size();
  const size_t* rows = grouped.rows.data();
  const std::vector<RowRun>& runs = grouped.runs;
  std::vector<double> weight_sorted(n), copies_sorted(n);
  for (size_t k = 0; k < n; k++) {
    weight_sorted[k] = weight[grouped.order[k]];
    copies_sorted[k] = copies[grouped.order[k]];
  }
  if (block_size < 1) block_size = 1;
  const int n_threads = omp_n_threads(ncores);
  const size_t tot_len = ngroups * 2;
  const size_t tot_stride = pad_cache_line<double>(tot_len);
  std::vector<double> tot_buf(static_cast<size_t>(n_threads) * tot_stride);

  for (size_t i0 = 0; i0 < k_m; i0 += block_size) {
    size_t i1 = std::min(k_m, i0 + block_size);
#pragma omp parallel num_threads(n_threads)
{
    double* tot = tot_buf.data() + omp_thread_id() * tot_stride;
#pragma omp for
    for (size_t idx = i0; idx < i1; idx++) {
      size_t j = idx_ptr[idx];
      const unsigned char* col = acc.col(j);
      std::fill(tot, tot + tot_len, 0.0);
      for (size_t r = 0; r < runs.size(); r++) {
        const RowRun& run = runs[r];
        double* t = tot + run.group * 2;
        const double* code256 = code_tables.data() + run.lut * 256;
        for (size_t i = run.start; i < run.end; i++) {
          double x = code256[col[rows[i]]];
          if (x > -1) {
            t[0] += x * weight_sorted[i];
            t[1] += copies_sorted[i];
          }
        }
      }
      finish(j, tot);
    }
}
    block_done(i0, i1);
    Rcpp::checkUserInterrupt();
  }
}

/******************************************************************************/

/**
 * @brief Build the lookup tables of a set of classes of individuals.
 *
 * @details Each class (e.g. a ploidy, or a (copies, weight) pair) gets a
 *   table of 256 packed 64-bit entries, one per byte value of the FBM, with
 *   entry(c, x) for the bytes whose decoded value x is a non-missing
 *   genotype (x > -1, which NA and NaN fail), and 0 for missing genotypes,
 *   so that they add nothing. The tables are stored one after the other (the
 *   table of class c starts at 256 * c), as LutSums expects. Shared by
 *   alt_valid_counts(), GroupedSummariesDipPseudo and
 *   grouped_het_obs_polyploid().
 * @param acc the accessor, which gives the decoded value of each byte
 * @param nclasses the number of classes
 * @param entry function of the class and the decoded value, returning the
 *   packed counters of a non-missing genotype
 * @return the nclasses * 256 entries of the tables
 */
template <class Entry>
inline std::vector<uint64_t> build_luts(const FBMByteAcc& acc,
                                        size_t nclasses, Entry entry) {
  std::vector<uint64_t> luts(256 * nclasses, 0);
  for (size_t c = 0; c < nclasses; c++) {
    for (int b = 0; b < 256; b++) {
      double x = acc.code(b);
      // missing genotypes (NA and NaN fail this comparison) add nothing
      if (x > -1) luts[256 * c + b] = entry(c, x);
    }
  }
  return luts;
}

// Variant of build_luts() that also passes the raw byte index `b` to `entry`
// so hemizygous CODE_DOSAGE tables can distinguish hard-called het bytes
// (bytes 1 and 5) from fractional dosage bytes decoding to 1.00 (byte 107).
template <class Entry>
inline std::vector<uint64_t> build_luts_by_byte(const FBMByteAcc& acc,
                                                size_t nclasses, Entry entry) {
  std::vector<uint64_t> luts(256 * nclasses, 0);
  for (size_t c = 0; c < nclasses; c++) {
    for (int b = 0; b < 256; b++) {
      double x = acc.code(b);
      if (x > -1) luts[256 * c + b] = entry(c, b, x);
    }
  }
  return luts;
}

/******************************************************************************/

/**
 * @brief Weighted count of alternate alleles and number of valid allele
 *   copies, for each locus and group.
 *
 * @details For individual i with a non-missing genotype of dosage x,
 *   x * weight[i] is added to the alternate allele count and copies[i]
 *   (usually its ploidy) to the number of valid allele copies; weight[i] is
 *   0.5 for pseudohaploids (whose single allele is stored as a 0/2 dosage)
 *   and 1 otherwise (see allele_weights()). The kernel of the allele
 *   frequencies, pi, Tajima's D and the SFS.
 *
 *   When all codes are integers (or hundredth-scaled dosages such as
 *   bigsnpr::CODE_DOSAGE) and weights are 1 or 0.5, it uses one lookup
 *   table per (copies, weight) class (see class_ids() and build_luts()),
 *   packing 2 * x * weight (or 200 * x * weight for hundredth dosages) and
 *   copies into two 32-bit counters summed by lut_sums<2>(). Otherwise it
 *   falls back on summing doubles in the original order of the individuals
 *   (dosage_sums()).
 * @param acc the accessor of the genotypes
 * @param group_ids the (0-based) group of each individual
 * @param ngroups the number of groups
 * @param weight the weight of the dosage of each individual
 * @param copies the number of allele copies of each individual
 * @param ncores the number of OpenMP threads
 * @param block_size the number of loci in each block
 * @param finish callback finish(j, g, alt, valid), called for each locus j
 *   and group g (in parallel, in no particular order)
 * @param block_done callback block_done(j0, j1), called after each block
 *   of loci, outside of the parallel region (see lut_sums())
 */
template <class Finish, class BlockDone = NoBlockDone>
void alt_valid_counts(const FBMByteAcc& acc,
                      const std::vector<size_t>& group_ids,
                      size_t ngroups,
                      const std::vector<double>& weight,
                      const std::vector<double>& copies,
                      int ncores,
                      size_t block_size,
                      Finish finish,
                      BlockDone block_done = BlockDone()) {
  const size_t n = acc.nrow();
  // check whether we can use integer (or hundredth-scaled integer) lookup tables
  bool int_codes = acc.has_int_codes(255);
  bool scaled_codes = !int_codes && acc.has_scaled_int_codes(100, 255);
  bool use_luts = int_codes || scaled_codes;
  for (size_t i = 0; i < n && use_luts; i++) {
    bool int_copies = copies[i] >= 0 && copies[i] <= 255 &&
      copies[i] == (int) copies[i];
    if (!int_copies || !(weight[i] == 1 || weight[i] == 0.5)) {
      use_luts = false;
    }
  }

  if (use_luts && int_codes) {
    // find the distinct (copies, weight) classes, and the class of each
    // individual (first[c] is the first individual of class c)
    std::vector<size_t> first;
    std::vector<size_t> lut_ids = class_ids(n, [&](size_t i, size_t k) {
      return same_value(copies[i], copies[k]) &&
        same_value(weight[i], weight[k]);
    }, first);
    // one lookup table per class: low 32 bits hold 2 * x * weight, high 32
    // bits the number of copies; missing genotypes add nothing
    std::vector<uint64_t> luts = build_luts(acc, first.size(),
                                            [&](size_t c, double x) {
      uint64_t alt2 = static_cast<uint64_t>(2 * x * weight[first[c]]);
      uint64_t n_copies = static_cast<uint64_t>(copies[first[c]]);
      return alt2 | (n_copies << 32);
    });
    GroupedRows grouped(acc.rows(), group_ids, lut_ids,
                        max_run_length<2>(luts));
    if (ngroups == 1) {
      lut_sums<2>(acc, grouped, luts, 1, ncores, block_size,
                  [&](size_t j, const uint64_t* tot) {
                    finish(j, 0, tot[0] / 2.0, static_cast<double>(tot[1]));
                  }, block_done);
    } else {
      lut_sums<2>(acc, grouped, luts, ngroups, ncores, block_size,
                  [&](size_t j, const uint64_t* tot) {
                    for (size_t g = 0; g < ngroups; g++) {
                      finish(j, g, tot[2 * g] / 2.0,
                             static_cast<double>(tot[2 * g + 1]));
                    }
                  }, block_done);
    }
  } else if (use_luts && scaled_codes) {
    // hundredth-scaled integer LUT (e.g. CODE_DOSAGE): pack 200 * x * weight
    std::vector<size_t> first;
    std::vector<size_t> lut_ids = class_ids(n, [&](size_t i, size_t k) {
      return same_value(copies[i], copies[k]) &&
        same_value(weight[i], weight[k]);
    }, first);
    std::vector<uint64_t> luts = build_luts(acc, first.size(),
                                            [&](size_t c, double x) {
      uint64_t alt200 =
        static_cast<uint64_t>(std::llround(200.0 * x * weight[first[c]]));
      uint64_t n_copies = static_cast<uint64_t>(copies[first[c]]);
      return alt200 | (n_copies << 32);
    });
    GroupedRows grouped(acc.rows(), group_ids, lut_ids,
                        max_run_length<2>(luts));
    if (ngroups == 1) {
      lut_sums<2>(acc, grouped, luts, 1, ncores, block_size,
                  [&](size_t j, const uint64_t* tot) {
                    finish(j, 0, tot[0] / 200.0, static_cast<double>(tot[1]));
                  }, block_done);
    } else {
      lut_sums<2>(acc, grouped, luts, ngroups, ncores, block_size,
                  [&](size_t j, const uint64_t* tot) {
                    for (size_t g = 0; g < ngroups; g++) {
                      finish(j, g, tot[2 * g] / 200.0,
                             static_cast<double>(tot[2 * g + 1]));
                    }
                  }, block_done);
    }
  } else {
    // sum doubles, keeping the original order of individuals within groups
    std::vector<size_t> lut_ids(n, 0);
    GroupedRows grouped(acc.rows(), group_ids, lut_ids,
                        std::numeric_limits<size_t>::max());
    dosage_sums(acc, grouped, weight, copies, ngroups, ncores, block_size,
                [&](size_t j, const double* tot) {
                  for (size_t g = 0; g < ngroups; g++) {
                    finish(j, g, tot[2 * g], tot[2 * g + 1]);
                  }
                }, block_done);
  }
}

/******************************************************************************/

/**
 * @brief Partition 0-based locus indices by class (e.g. chromosome class).
 *
 * @details Validates `locusClass` (length m, values in 0 .. nclasses - 1, no
 *   NA) and groups the locus indices 0 .. m - 1 into one vector per class,
 *   keeping their original order within each class.
 * @param locusClass 0-based class of each locus (length m)
 * @param m number of loci
 * @param nclasses number of classes
 * @return nclasses vectors of 0-based locus indices
 */
inline std::vector<std::vector<size_t>> partition_loci_by_class(
    const IntegerVector& locusClass, size_t m, size_t nclasses) {
  if (static_cast<size_t>(locusClass.size()) != m) {
    stop("locusClass must have one entry per locus (colInd)");
  }
  std::vector<size_t> counts(nclasses, 0);
  for (size_t j = 0; j < m; j++) {
    int c = locusClass[j];
    if (c == NA_INTEGER || c < 0 || static_cast<size_t>(c) >= nclasses) {
      stop("locusClass values must be between 0 and nclasses - 1");
    }
    counts[static_cast<size_t>(c)]++;
  }
  std::vector<std::vector<size_t>> class_loci(nclasses);
  for (size_t c = 0; c < nclasses; c++) {
    class_loci[c].reserve(counts[c]);
  }
  for (size_t j = 0; j < m; j++) {
    class_loci[static_cast<size_t>(locusClass[j])].push_back(j);
  }
  return class_loci;
}

/**
 * @brief Weighted alternate and valid allele counts by group, with per-
 *   (individual, locus class) ploidy rules (sex chromosomes and mtDNA).
 *
 * @details Each locus belongs to a class `c` in `0 .. nclasses - 1` (e.g.
 *   0 = autosome/PAR, 1 = X/Z, 2 = Y/W, 3 = MT), and `indivMode(i, c)`
 *   encodes how individual `i` is counted at loci of class `c`:
 *   - `0`: excluded (ploidy 0, e.g. females or unknown sex on Y);
 *   - `mode > 0`: normal genotype of ploidy `mode` (weight 1, copies = mode;
 *     includes diploids `+2`, polyploids `+p`, and true haploids `+1`);
 *   - `-1`: pseudohaploid coded as 0/2 (weight 0.5, copies = 1);
 *   - `mode <= -2`: hemizygous coded as 0 / (`-mode`) (e.g. `-2` for diploid
 *     or pseudohaploid males on X/Y and everyone on MT; `-p` for polyploids).
 *     With integer codes (`has_int_codes(255)`), `0` contributes 0 alt and 1
 *     valid allele, `-mode` contributes 1 alt and 1 valid allele, and any
 *     intermediate heterozygous call (e.g. `1` for `-2`) is treated as
 *     missing (0 alt, 0 valid), matching PLINK. With continuous dosages,
 *     weight is `1.0 / (-mode)` and copies is `1`.
 *
 *   Loci are partitioned once by class and each class is processed with its
 *   own lookup tables and non-excluded `GroupedRows`, calling
 *   `finish(j, g, alt, valid)` with the original locus index `j`.
 */
template <class Finish>
void alt_valid_counts_by_class(const FBMByteAcc& acc,
                               const IntegerVector& locusClass,
                               const IntegerMatrix& indivMode,
                               const std::vector<size_t>& group_ids,
                               size_t ngroups,
                               int ncores,
                               size_t block_size,
                               Finish finish) {
  const size_t n = acc.nrow();
  const size_t m = acc.ncol();
  const size_t nclasses = static_cast<size_t>(indivMode.ncol());
  if (static_cast<size_t>(indivMode.nrow()) != n) {
    stop("indivMode must have one row per individual (rowInd)");
  }
  std::vector<std::vector<size_t>> class_loci =
    partition_loci_by_class(locusClass, m, nclasses);
  const std::vector<size_t>& all_rows = acc.rows();
  const bool int_codes = acc.has_int_codes(255);
  const bool scaled_codes = !int_codes && acc.has_scaled_int_codes(100, 255);

  for (size_t c = 0; c < nclasses; c++) {
    const std::vector<size_t>& loci = class_loci[c];
    if (loci.empty()) continue;

    // keep only individuals that are not excluded (mode != 0) for this class
    std::vector<size_t> sub_rows;
    std::vector<size_t> sub_groups;
    std::vector<int> sub_mode;
    sub_rows.reserve(n);
    sub_groups.reserve(n);
    sub_mode.reserve(n);
    bool use_int_luts = int_codes;
    bool use_scaled_luts = scaled_codes;
    for (size_t i = 0; i < n; i++) {
      int mode = indivMode(i, c);
      if (mode == NA_INTEGER) stop("indivMode must not contain NA");
      if (mode == 0) continue;
      sub_rows.push_back(all_rows[i]);
      sub_groups.push_back(group_ids[i]);
      sub_mode.push_back(mode);
      if (mode > 255 || mode < -255) {
        use_int_luts = false;
        use_scaled_luts = false;
      }
      // hemizygous polyploid weights 1/(-mode) for mode <= -3 are not exact
      // integer multiples of 1/200
      if (mode <= -3) use_scaled_luts = false;
    }

    const size_t sub_n = sub_rows.size();
    if (sub_n == 0) {
      // no eligible individuals for this class (e.g. all-female data on Y)
      for (size_t idx = 0; idx < loci.size(); idx++) {
        size_t j = loci[idx];
        for (size_t g = 0; g < ngroups; g++) {
          finish(j, g, 0.0, 0.0);
        }
      }
      continue;
    }

    if (use_int_luts) {
      std::vector<size_t> first;
      std::vector<size_t> lut_ids = class_ids(sub_n, [&](size_t i, size_t k) {
        return sub_mode[i] == sub_mode[k];
      }, first);
      std::vector<uint64_t> luts = build_luts(acc, first.size(),
                                              [&](size_t cls, double x) {
        int mode = sub_mode[first[cls]];
        if (mode > 0) {
          uint64_t alt2 = static_cast<uint64_t>(2 * x);
          uint64_t n_copies = static_cast<uint64_t>(mode);
          return alt2 | (n_copies << 32);
        } else if (mode == -1) {
          uint64_t alt2 = static_cast<uint64_t>(x);
          return alt2 | (uint64_t(1) << 32);
        } else {
          double stored_max = static_cast<double>(-mode);
          if (x == 0) {
            return uint64_t(1) << 32;
          } else if (x == stored_max) {
            return uint64_t(2) | (uint64_t(1) << 32);
          }
          // heterozygous haploid call (0 < x < stored_max): treated as missing
          return uint64_t(0);
        }
      });
      GroupedRows grouped(sub_rows, sub_groups, lut_ids,
                          max_run_length<2>(luts));
      if (ngroups == 1) {
        lut_sums_indexed<2>(acc, loci, grouped, luts, 1, ncores, block_size,
                            [&](size_t j, const uint64_t* tot) {
                              finish(j, 0, tot[0] / 2.0,
                                     static_cast<double>(tot[1]));
                            });
      } else {
        lut_sums_indexed<2>(acc, loci, grouped, luts, ngroups, ncores,
                            block_size,
                            [&](size_t j, const uint64_t* tot) {
                              for (size_t g = 0; g < ngroups; g++) {
                                finish(j, g, tot[2 * g] / 2.0,
                                       static_cast<double>(tot[2 * g + 1]));
                              }
                            });
      }
    } else if (use_scaled_luts) {
      std::vector<size_t> first;
      std::vector<size_t> lut_ids = class_ids(sub_n, [&](size_t i, size_t k) {
        return sub_mode[i] == sub_mode[k];
      }, first);
      std::vector<uint64_t> luts = build_luts_by_byte(
        acc, first.size(), [&](size_t cls, int b, double x) -> uint64_t {
          int mode = sub_mode[first[cls]];
          if (mode > 0) {
            uint64_t alt200 = static_cast<uint64_t>(std::llround(200.0 * x));
            uint64_t n_copies = static_cast<uint64_t>(mode);
            return alt200 | (n_copies << 32);
          } else if (mode == -1) {
            uint64_t alt200 = static_cast<uint64_t>(std::llround(100.0 * x));
            return alt200 | (uint64_t(1) << 32);
          } else {
            // mode == -2: mask hard-called het bytes (e.g. 1 and 5) while
            // keeping fractional dosage bytes (e.g. byte 107 = 1.00)
            if (is_hemizygous_het_byte(acc, b, 2, false) ||
                x < 0.0 || x > 2.0) {
              return uint64_t(0);
            }
            uint64_t alt200 = static_cast<uint64_t>(std::llround(100.0 * x));
            return alt200 | (uint64_t(1) << 32);
          }
        });
      GroupedRows grouped(sub_rows, sub_groups, lut_ids,
                          max_run_length<2>(luts));
      if (ngroups == 1) {
        lut_sums_indexed<2>(acc, loci, grouped, luts, 1, ncores, block_size,
                            [&](size_t j, const uint64_t* tot) {
                              finish(j, 0, tot[0] / 200.0,
                                     static_cast<double>(tot[1]));
                            });
      } else {
        lut_sums_indexed<2>(acc, loci, grouped, luts, ngroups, ncores,
                            block_size,
                            [&](size_t j, const uint64_t* tot) {
                              for (size_t g = 0; g < ngroups; g++) {
                                finish(j, g, tot[2 * g] / 200.0,
                                       static_cast<double>(tot[2 * g + 1]));
                              }
                            });
      }
    } else {
      std::vector<double> sub_weight(sub_n), sub_copies(sub_n);
      std::vector<int> sub_key(sub_n);
      for (size_t i = 0; i < sub_n; i++) {
        int mode = sub_mode[i];
        if (mode > 0) {
          sub_weight[i] = 1.0;
          sub_copies[i] = static_cast<double>(mode);
          sub_key[i] = 0;
        } else if (mode == -1) {
          sub_weight[i] = 0.5;
          sub_copies[i] = 1.0;
          sub_key[i] = 0;
        } else {
          sub_weight[i] = 1.0 / static_cast<double>(-mode);
          sub_copies[i] = 1.0;
          sub_key[i] = mode;
        }
      }
      // Build one 256-entry decoding table per distinct hemizygous key so that
      // hard-called haploid heterozygotes are masked to NA while genuine
      // fractional imputed dosages remain weighted.
      std::vector<size_t> first;
      std::vector<size_t> lut_ids = class_ids(sub_n, [&](size_t i, size_t k) {
        return sub_key[i] == sub_key[k];
      }, first);
      std::vector<double> code_tables(256 * first.size());
      for (size_t cls = 0; cls < first.size(); cls++) {
        int key = sub_key[first[cls]];
        for (int b = 0; b < 256; b++) {
          double x = acc.code(b);
          if (key <= -2 &&
              (is_hemizygous_het_byte(acc, b, -key, int_codes) ||
               (!ISNAN(x) && (x < 0.0 || x > static_cast<double>(-key))))) {
            code_tables[256 * cls + b] = NA_REAL;
          } else {
            code_tables[256 * cls + b] = x;
          }
        }
      }
      GroupedRows grouped(sub_rows, sub_groups, lut_ids,
                          std::numeric_limits<size_t>::max());
      dosage_sums_indexed(acc, loci, grouped, code_tables, sub_weight,
                          sub_copies, ngroups, ncores, block_size,
                          [&](size_t j, const double* tot) {
                            for (size_t g = 0; g < ngroups; g++) {
                              finish(j, g, tot[2 * g], tot[2 * g + 1]);
                            }
                          });
    }
  }
}

/******************************************************************************/

/**
 * @brief Block-wise variant of alt_valid_counts_by_class() for kernels that
 *   aggregate across loci in bounded memory (Hudson Fst, Tajima's D, SFS).
 *
 * @details Partitions loci by class and processes each class in blocks of at
 *   most block_size loci. For each block, computes b_alt[k * ngroups + g] and
 *   b_valid[k * ngroups + g] in parallel, then invokes
 *   block_done(orig_j_ptr, nb, b_alt.data(), b_valid.data()) outside the
 *   OpenMP region (where orig_j_ptr[k] is the original 0-based locus index).
 */
template <class BlockDone>
void alt_valid_counts_by_class_blocks(const FBMByteAcc& acc,
                                      const IntegerVector& locusClass,
                                      const IntegerMatrix& indivMode,
                                      const std::vector<size_t>& group_ids,
                                      size_t ngroups,
                                      int ncores,
                                      size_t block_size,
                                      BlockDone block_done) {
  const size_t n = acc.nrow();
  const size_t m = acc.ncol();
  const size_t nclasses = static_cast<size_t>(indivMode.ncol());
  if (static_cast<size_t>(indivMode.nrow()) != n) {
    stop("indivMode must have one row per individual (rowInd)");
  }
  if (block_size < 1) block_size = 1;
  std::vector<std::vector<size_t>> class_loci =
    partition_loci_by_class(locusClass, m, nclasses);
  if (m == 0) return;
  const std::vector<size_t>& all_rows = acc.rows();
  const bool int_codes = acc.has_int_codes(255);
  const bool scaled_codes = !int_codes && acc.has_scaled_int_codes(100, 255);

  const size_t max_cap =
    std::max<size_t>(1, 8000000 / std::max<size_t>(ngroups, 1));
  const size_t bs = std::min(block_size, std::min(m, max_cap));
  std::vector<double> b_alt(bs * ngroups), b_valid(bs * ngroups);

  for (size_t c = 0; c < nclasses; c++) {
    const std::vector<size_t>& loci = class_loci[c];
    const size_t k_m = loci.size();
    if (k_m == 0) continue;

    std::vector<size_t> sub_rows, sub_groups;
    std::vector<int> sub_mode;
    sub_rows.reserve(n);
    sub_groups.reserve(n);
    sub_mode.reserve(n);
    bool use_int_luts = int_codes;
    bool use_scaled_luts = scaled_codes;
    for (size_t i = 0; i < n; i++) {
      int mode = indivMode(i, c);
      if (mode == NA_INTEGER) stop("indivMode must not contain NA");
      if (mode == 0) continue;
      sub_rows.push_back(all_rows[i]);
      sub_groups.push_back(group_ids[i]);
      sub_mode.push_back(mode);
      if (mode > 255 || mode < -255) {
        use_int_luts = false;
        use_scaled_luts = false;
      }
      if (mode <= -3) use_scaled_luts = false;
    }

    const size_t sub_n = sub_rows.size();
    if (sub_n == 0) {
      for (size_t i0 = 0; i0 < k_m; i0 += bs) {
        size_t i1 = std::min(k_m, i0 + bs);
        size_t nb = i1 - i0;
        std::fill(b_alt.begin(), b_alt.begin() + nb * ngroups, 0.0);
        std::fill(b_valid.begin(), b_valid.begin() + nb * ngroups, 0.0);
        block_done(loci.data() + i0, nb, b_alt.data(), b_valid.data());
        Rcpp::checkUserInterrupt();
      }
      continue;
    }

    const int n_threads = static_cast<int>(std::min<size_t>(
      static_cast<size_t>(omp_n_threads(ncores)),
      std::max<size_t>(1, (k_m + 3) / 4)));

    if (use_int_luts || use_scaled_luts) {
      std::vector<size_t> first;
      std::vector<size_t> lut_ids = class_ids(sub_n, [&](size_t i, size_t k) {
        return sub_mode[i] == sub_mode[k];
      }, first);
      std::vector<uint64_t> luts;
      if (use_int_luts) {
        luts = build_luts(acc, first.size(), [&](size_t cls, double x) {
          int mode = sub_mode[first[cls]];
          if (mode > 0) {
            uint64_t alt2 = static_cast<uint64_t>(2 * x);
            uint64_t n_copies = static_cast<uint64_t>(mode);
            return alt2 | (n_copies << 32);
          } else if (mode == -1) {
            uint64_t alt2 = static_cast<uint64_t>(x);
            return alt2 | (uint64_t(1) << 32);
          } else {
            double stored_max = static_cast<double>(-mode);
            if (x == 0) return uint64_t(1) << 32;
            if (x == stored_max) return uint64_t(2) | (uint64_t(1) << 32);
            return uint64_t(0);
          }
        });
      } else {
        luts = build_luts_by_byte(
          acc, first.size(), [&](size_t cls, int b, double x) -> uint64_t {
            int mode = sub_mode[first[cls]];
            if (mode > 0) {
              uint64_t alt200 = static_cast<uint64_t>(std::llround(200.0 * x));
              uint64_t n_copies = static_cast<uint64_t>(mode);
              return alt200 | (n_copies << 32);
            } else if (mode == -1) {
              uint64_t alt200 = static_cast<uint64_t>(std::llround(100.0 * x));
              return alt200 | (uint64_t(1) << 32);
            } else {
              if (is_hemizygous_het_byte(acc, b, 2, false) ||
                  x < 0.0 || x > 2.0) {
                return uint64_t(0);
              }
              uint64_t alt200 = static_cast<uint64_t>(std::llround(100.0 * x));
              return alt200 | (uint64_t(1) << 32);
            }
          });
      }
      GroupedRows grouped(sub_rows, sub_groups, lut_ids,
                          max_run_length<2>(luts));
      const LutSums<2> sums(acc, grouped, luts, ngroups);
      const size_t* idx_ptr = loci.data();
      const size_t stride = ngroups * 2;
      const size_t tot_stride = pad_cache_line<uint64_t>(4 * stride);
      std::vector<uint64_t> tot_buf(
        static_cast<size_t>(n_threads) * tot_stride);
      for (size_t i0 = 0; i0 < k_m; i0 += bs) {
        size_t i1 = std::min(k_m, i0 + bs);
        size_t nb = i1 - i0;
        size_t n_quads = nb / 4;
        size_t i_rest = i0 + 4 * n_quads;
#pragma omp parallel num_threads(n_threads)
{
        uint64_t* tot = tot_buf.data() + omp_thread_id() * tot_stride;
#pragma omp for nowait
        for (size_t q = 0; q < n_quads; q++) {
          size_t idx = i0 + 4 * q;
          sums.loci4(idx_ptr[idx], idx_ptr[idx + 1],
                     idx_ptr[idx + 2], idx_ptr[idx + 3], tot);
          for (size_t r = 0; r < 4; r++) {
            size_t slot = (idx - i0 + r) * ngroups;
            const uint64_t* t = tot + r * stride;
            if (use_int_luts) {
              for (size_t g = 0; g < ngroups; g++) {
                b_alt[slot + g] = 0.5 * t[2 * g];
                b_valid[slot + g] = static_cast<double>(t[2 * g + 1]);
              }
            } else {
              for (size_t g = 0; g < ngroups; g++) {
                b_alt[slot + g] = t[2 * g] / 200.0;
                b_valid[slot + g] = static_cast<double>(t[2 * g + 1]);
              }
            }
          }
        }
#pragma omp for
        for (size_t idx = i_rest; idx < i1; idx++) {
          sums.locus(idx_ptr[idx], tot);
          size_t slot = (idx - i0) * ngroups;
          if (use_int_luts) {
            for (size_t g = 0; g < ngroups; g++) {
              b_alt[slot + g] = 0.5 * tot[2 * g];
              b_valid[slot + g] = static_cast<double>(tot[2 * g + 1]);
            }
          } else {
            for (size_t g = 0; g < ngroups; g++) {
              b_alt[slot + g] = tot[2 * g] / 200.0;
              b_valid[slot + g] = static_cast<double>(tot[2 * g + 1]);
            }
          }
        }
}
        block_done(idx_ptr + i0, nb, b_alt.data(), b_valid.data());
        Rcpp::checkUserInterrupt();
      }
    } else {
      std::vector<double> sub_weight(sub_n), sub_copies(sub_n);
      std::vector<int> sub_key(sub_n);
      for (size_t i = 0; i < sub_n; i++) {
        int mode = sub_mode[i];
        if (mode > 0) {
          sub_weight[i] = 1.0;
          sub_copies[i] = static_cast<double>(mode);
          sub_key[i] = 0;
        } else if (mode == -1) {
          sub_weight[i] = 0.5;
          sub_copies[i] = 1.0;
          sub_key[i] = 0;
        } else {
          sub_weight[i] = 1.0 / static_cast<double>(-mode);
          sub_copies[i] = 1.0;
          sub_key[i] = mode;
        }
      }
      std::vector<size_t> first;
      std::vector<size_t> lut_ids = class_ids(sub_n, [&](size_t i, size_t k) {
        return sub_key[i] == sub_key[k];
      }, first);
      std::vector<double> code_tables(256 * first.size());
      for (size_t cls = 0; cls < first.size(); cls++) {
        int key = sub_key[first[cls]];
        for (int b = 0; b < 256; b++) {
          double x = acc.code(b);
          if (key <= -2 &&
              (is_hemizygous_het_byte(acc, b, -key, int_codes) ||
               (!ISNAN(x) && (x < 0.0 || x > static_cast<double>(-key))))) {
            code_tables[256 * cls + b] = NA_REAL;
          } else {
            code_tables[256 * cls + b] = x;
          }
        }
      }
      GroupedRows grouped(sub_rows, sub_groups, lut_ids,
                          std::numeric_limits<size_t>::max());
      std::vector<double> weight_sorted(sub_n), copies_sorted(sub_n);
      for (size_t k = 0; k < sub_n; k++) {
        weight_sorted[k] = sub_weight[grouped.order[k]];
        copies_sorted[k] = sub_copies[grouped.order[k]];
      }
      const size_t* idx_ptr = loci.data();
      const size_t* rows = grouped.rows.data();
      const std::vector<RowRun>& runs = grouped.runs;
      const size_t tot_len = ngroups * 2;
      const size_t tot_stride = pad_cache_line<double>(tot_len);
      std::vector<double> tot_buf(
        static_cast<size_t>(n_threads) * tot_stride);
      for (size_t i0 = 0; i0 < k_m; i0 += bs) {
        size_t i1 = std::min(k_m, i0 + bs);
        size_t nb = i1 - i0;
#pragma omp parallel num_threads(n_threads)
{
        double* tot = tot_buf.data() + omp_thread_id() * tot_stride;
#pragma omp for
        for (size_t idx = i0; idx < i1; idx++) {
          const unsigned char* col = acc.col(idx_ptr[idx]);
          std::fill(tot, tot + tot_len, 0.0);
          for (size_t r = 0; r < runs.size(); r++) {
            const RowRun& run = runs[r];
            double* t = tot + run.group * 2;
            const double* code256 = code_tables.data() + run.lut * 256;
            for (size_t i = run.start; i < run.end; i++) {
              double x = code256[col[rows[i]]];
              if (x > -1) {
                t[0] += x * weight_sorted[i];
                t[1] += copies_sorted[i];
              }
            }
          }
          size_t slot = (idx - i0) * ngroups;
          for (size_t g = 0; g < ngroups; g++) {
            b_alt[slot + g] = tot[2 * g];
            b_valid[slot + g] = tot[2 * g + 1];
          }
        }
}
        block_done(idx_ptr + i0, nb, b_alt.data(), b_valid.data());
        Rcpp::checkUserInterrupt();
      }
    }
  }
}

/******************************************************************************/

/**
 * @brief Summaries of the genotypes of diploid (and pseudohaploid)
 *   individuals by group, for each locus.
 *
 * @details Used by kernels that process loci in their own blocks
 *   (pop_stats_dip_pseudo_cpp() and pairwise_pop_fst_cpp()), through
 *   block_sums(), or locus() and loci4() (pull interface).
 *
 *   For locus j (0-based index into colInd), locus() returns, for each group
 *   g, alt_sum[g], the sum of alternate allele dosages (multiplied by
 *   allele_weight(), i.e. halved for pseudohaploids: individuals of ploidy 1
 *   are pseudohaploid, as this class is only used for diploid and
 *   pseudohaploid data), n_alleles[g], the number of valid alleles (sum of
 *   ploidy), and het2[g], twice the number of heterozygotes (see
 *   is_het_dosage(); the diploid rule, i.e. dosage 1, is used for every
 *   individual, since heterozygote counts are only used for diploid data:
 *   pseudohaploid data only reach pairwise_pop_fst() with method "Hudson",
 *   which does not use them), over the individuals with a valid genotype.
 *
 *   When all codes are integers and ploidy is 1 or 2, it uses one lookup
 *   table per ploidy that packs 2 * dosage * weight, ploidy and the
 *   heterozygote indicator into three 21-bit counters (LutSums<3>), so each
 *   genotype costs one integer addition; as the sums are exact, results are
 *   identical to summing doubles. Otherwise (e.g. dosages), it sums doubles
 *   by individual, in the original order within each group. locus() only
 *   reads plain C++ objects, so it can be called from multiple OpenMP
 *   threads, each with its own buffer of buffer_size() 64-bit integers.
 */
class GroupedSummariesDipPseudo {
public:
  /**
   * @brief Build the lookup tables (or the per-individual constants of the
   *   fallback path), checking the arguments.
   * @param BM the FBM.code256 of the genotypes
   * @param rowInd the (1-based) rows of the individuals
   * @param colInd the (1-based) columns of the loci
   * @param groupIds the (0-based) group of each individual
   * @param ngroups the number of groups
   * @param ploidy the ploidy of each individual (1 for pseudohaploids)
   */
  GroupedSummariesDipPseudo(Environment BM,
                            const IntegerVector& rowInd,
                            const IntegerVector& colInd,
                            const IntegerVector& groupIds,
                            size_t ngroups,
                            const NumericVector& ploidy)
    : _acc(BM, rowInd, colInd), _ngroups(ngroups) {
    size_t n = _acc.nrow();
    if (ploidy.size() != (R_xlen_t) n) {
      stop("ploidy must have one entry per individual (rowInd)");
    }
    // 0-based group of each individual (checked)
    std::vector<size_t> group_ids = check_group_ids(groupIds, n, ngroups);
    // weight of the dosages (0.5 for pseudohaploids, i.e. individuals of
    // ploidy 1 in this class) and allele copies of each individual
    std::vector<double> multiplier, copies;
    allele_weights(ploidy, true, multiplier, copies);

    // use lookup tables if codes are integers (or hundredth-scaled dosages
    // in [0, 2], e.g. CODE_DOSAGE) and ploidy is 1 or 2
    bool int_codes = _acc.has_int_codes(255);
    bool scaled_codes = !int_codes && _acc.has_scaled_int_codes(100, 2);
    _use_luts = int_codes || scaled_codes;
    _alt_div = scaled_codes ? 200.0 : 2.0;
    for (size_t i = 0; i < n && _use_luts; i++) {
      if (!(copies[i] == 1 || copies[i] == 2)) _use_luts = false;
    }

    if (_use_luts) {
      // one lookup table per ploidy (table 0 for ploidy 1, 1 for ploidy 2):
      // (2 or 200) * dosage * weight, ploidy and the heterozygote indicator
      std::vector<size_t> lut_ids(n);
      for (size_t i = 0; i < n; i++) lut_ids[i] = (copies[i] == 1) ? 0 : 1;
      const double scale = _alt_div;
      _luts = build_luts(_acc, 2, [&](size_t c, double x) {
        double p = c + 1;
        uint64_t alt_s = static_cast<uint64_t>(
          std::llround(scale * x * allele_weight(p, true)));
        // heterozygotes are counted with the diploid rule for every
        // individual (only diploids use them: see the class comment)
        uint64_t het = is_het_dosage(x, 2) ? 1 : 0;
        return alt_s | (static_cast<uint64_t>(p) << 21) | (het << 42);
      });
      _grouped = GroupedRows(_acc.rows(), group_ids, lut_ids,
                             max_run_length<3>(_luts));
    } else {
      // keep the original order of individuals within each group, with
      // their multiplier and ploidy, and decode bytes into doubles
      _grouped = GroupedRows(_acc.rows(), group_ids,
                             std::vector<size_t>(n, 0),
                             std::numeric_limits<size_t>::max());
      _multiplier.resize(n);
      _copies.resize(n);
      for (size_t k = 0; k < n; k++) {
        _multiplier[k] = multiplier[_grouped.order[k]];
        _copies[k] = copies[_grouped.order[k]];
      }
      for (int b = 0; b < 256; b++) {
        double x = _acc.code(b);
        _dosage[b] = x;
        _is_valid[b] = (x > -1);
        // we add 2 for heterozygotes so that we can then divide by valid
        // alleles (heterozygote counts are meaningless for pseudohaploids)
        _het_inc[b] = is_het_dosage(x, 2) ? 2.0 : 0.0;
      }
    }
  }

  size_t nrow() const { return _acc.nrow(); }
  size_t ncol() const { return _acc.ncol(); }
  size_t ngroups() const { return _ngroups; }
  // size of the (per-thread) buffer needed by locus(), and by loci4()
  size_t buffer_size() const { return 3 * _ngroups; }
  size_t buffer_size4() const { return 4 * 3 * _ngroups; }

  /**
   * @brief Summarise a block of loci by group, in parallel.
   *
   * @details The loop over the loci of a block shared by
   *   pop_stats_dip_pseudo_cpp() and pairwise_fst_blocks(). In an OpenMP
   *   parallel region of ncores threads, each thread uses its own preallocated
   *   buffers and calls make_finish() once, to get its own callback. Loci are
   *   summed four at a time with loci4(), and the last (up to three) loci of
   *   the block one at a time with locus(); for each locus j0 + jj, the
   *   callback finish(jj, alt_sum, n_alleles, het2) is called with the sums of
   *   its groups (arrays of ngroups values, see locus()), in parallel and in
   *   no particular order. The callback is a template parameter, so it is
   *   inlined into the loops, as when the loop was written out in each kernel.
   * @param j0 the first locus of the block (0-based index into colInd)
   * @param nb the number of loci in the block
   * @param ncores the number of OpenMP threads
   * @param make_finish function with no arguments returning the callback
   */
  template <class MakeFinish>
  void block_sums(size_t j0, size_t nb, int ncores,
                  MakeFinish make_finish) const {
    const int n_threads = static_cast<int>(std::min<size_t>(
      static_cast<size_t>(omp_n_threads(ncores)),
      std::max<size_t>(1, (nb + 3) / 4)));
    const size_t n_dbl = 12 * _ngroups;
    const size_t dbl_stride = pad_cache_line<double>(n_dbl);
    const size_t u64_stride = pad_cache_line<uint64_t>(buffer_size4());
    std::vector<double> dbl_buf(static_cast<size_t>(n_threads) * dbl_stride);
    std::vector<uint64_t> u64_buf(static_cast<size_t>(n_threads) * u64_stride);
#pragma omp parallel num_threads(n_threads)
{
    const size_t tid = omp_thread_id();
    double* alt_sum4 = dbl_buf.data() + tid * dbl_stride;
    double* n_alleles4 = alt_sum4 + 4 * _ngroups;
    double* het24 = n_alleles4 + 4 * _ngroups;
    uint64_t* buffer4 = u64_buf.data() + tid * u64_stride;
    // the callback of this thread
    auto finish = make_finish();
    // loci are summed four at a time, and the last (up to three) loci of the
    // block one at a time
    size_t n_quads = nb / 4;
    const bool fast_lut = _use_luts && (_alt_div == 2.0);
    if (fast_lut) {
#pragma omp for nowait
      for (size_t q = 0; q < n_quads; q++) {
        loci4_int_lut(j0 + 4 * q, alt_sum4, n_alleles4, het24, buffer4);
        for (size_t u = 0; u < 4; u++) {
          finish(4 * q + u, alt_sum4 + u * _ngroups, n_alleles4 + u * _ngroups,
                 het24 + u * _ngroups);
        }
      }
    } else {
#pragma omp for nowait
      for (size_t q = 0; q < n_quads; q++) {
        loci4(j0 + 4 * q, alt_sum4, n_alleles4, het24, buffer4);
        for (size_t u = 0; u < 4; u++) {
          finish(4 * q + u, alt_sum4 + u * _ngroups, n_alleles4 + u * _ngroups,
                 het24 + u * _ngroups);
        }
      }
    }
#pragma omp for
    for (size_t jj = 4 * n_quads; jj < nb; jj++) {
      locus(j0 + jj, alt_sum4, n_alleles4, het24, buffer4);
      finish(jj, alt_sum4, n_alleles4, het24);
    }
}
  }

  /**
   * @brief Fast-path loci4() for integer lookup tables (_alt_div == 2.0).
   */
#if defined(__GNUC__)
  inline __attribute__((always_inline))
#else
  inline
#endif
  void loci4_int_lut(size_t j, double* alt_sum, double* n_alleles,
                     double* het2, uint64_t* buffer) const {
    LutSums<3>(_acc, _grouped, _luts, _ngroups).loci4(j, buffer);
    for (size_t u = 0; u < 4; u++) {
      const uint64_t* b = buffer + u * 3 * _ngroups;
      size_t o = u * _ngroups;
      for (size_t g = 0; g < _ngroups; g++) {
        alt_sum[o + g] = 0.5 * b[3 * g];
        n_alleles[o + g] = static_cast<double>(b[3 * g + 1]);
        het2[o + g] = 2.0 * b[3 * g + 2];
      }
    }
  }

  /**
   * @brief The same as locus() for the four loci j, ..., j + 3.
   * @details With lookup tables, the four loci are summed at once (see
   *   LutSums::loci4()); otherwise locus() is called for each of them.
   * @param j the first locus (0-based index into colInd)
   * @param alt_sum,n_alleles,het2 outputs of 4 * ngroups elements each (the
   *   groups of locus j + u start at u * ngroups)
   * @param buffer a buffer of buffer_size4() elements
   */
  inline void loci4(size_t j, double* alt_sum, double* n_alleles,
                    double* het2, uint64_t* buffer) const {
    if (_use_luts) {
      if (_alt_div == 2.0) {
        loci4_int_lut(j, alt_sum, n_alleles, het2, buffer);
      } else {
        LutSums<3>(_acc, _grouped, _luts, _ngroups).loci4(j, buffer);
        for (size_t u = 0; u < 4; u++) {
          const uint64_t* b = buffer + u * 3 * _ngroups;
          size_t o = u * _ngroups;
          for (size_t g = 0; g < _ngroups; g++) {
            alt_sum[o + g] = b[3 * g] / _alt_div;
            n_alleles[o + g] = static_cast<double>(b[3 * g + 1]);
            het2[o + g] = 2.0 * b[3 * g + 2];
          }
        }
      }
    } else {
      for (size_t u = 0; u < 4; u++) {
        size_t o = u * _ngroups;
        locus(j + u, alt_sum + o, n_alleles + o, het2 + o, buffer);
      }
    }
  }

  /**
   * @brief Summarise locus j by group.
   * @param j the locus (0-based index into colInd)
   * @param alt_sum output, the weighted sum of alternate allele dosages of
   *   each group (ngroups elements)
   * @param n_alleles output, the number of valid alleles of each group
   * @param het2 output, twice the number of heterozygotes of each group
   * @param buffer a buffer of buffer_size() elements
   */
  inline void locus(size_t j, double* alt_sum, double* n_alleles,
                    double* het2, uint64_t* buffer) const {
    if (_use_luts) {
      LutSums<3>(_acc, _grouped, _luts, _ngroups).locus(j, buffer);
      if (_alt_div == 2.0) {
        for (size_t g = 0; g < _ngroups; g++) {
          alt_sum[g] = 0.5 * buffer[3 * g];
          n_alleles[g] = static_cast<double>(buffer[3 * g + 1]);
          het2[g] = 2.0 * buffer[3 * g + 2];
        }
      } else {
        for (size_t g = 0; g < _ngroups; g++) {
          alt_sum[g] = buffer[3 * g] / _alt_div;
          n_alleles[g] = static_cast<double>(buffer[3 * g + 1]);
          het2[g] = 2.0 * buffer[3 * g + 2];
        }
      }
    } else {
      std::fill(alt_sum, alt_sum + _ngroups, 0.0);
      std::fill(n_alleles, n_alleles + _ngroups, 0.0);
      std::fill(het2, het2 + _ngroups, 0.0);
      const unsigned char* col = _acc.col(j);
      const std::vector<size_t>& rows = _grouped.rows;
      for (size_t r = 0; r < _grouped.runs.size(); r++) {
        const RowRun& run = _grouped.runs[r];
        size_t g = run.group;
        for (size_t k = run.start; k < run.end; k++) {
          unsigned char b = col[rows[k]];
          if (_is_valid[b]) {
            alt_sum[g] += _dosage[b] * _multiplier[k];
            n_alleles[g] += _copies[k];
            // adding 0 for homozygotes leaves the sum unchanged
            het2[g] += _het_inc[b];
          }
        }
      }
    }
  }

private:
  FBMByteAcc _acc;
  size_t _ngroups;
  bool _use_luts;
  double _alt_div;
  GroupedRows _grouped;
  // lookup tables (integer codes)
  std::vector<uint64_t> _luts;
  // per-individual constants (in the order of _grouped.rows) and decoded
  // bytes (other codes)
  std::vector<double> _multiplier, _copies;
  double _dosage[256];
  bool _is_valid[256];
  double _het_inc[256];
};

/******************************************************************************/

#endif // TIDYPOPGEN_FBM_BYTE_ACC_H
