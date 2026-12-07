#include <Rcpp.h>
#include <algorithm>
#include <cfloat>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <unordered_map>
#include <vector>
using namespace Rcpp;

/******************************************************************************/

/**
 * @brief Sums of the non-missing values in each window, for each column.
 *
 * @details This replaces runner::sum_run() and runner::mean_run() (with
 *   na_rm = TRUE) in windows_stats_generic(), and sums the statistics of the
 *   blocks of the jackknife: the windows are defined once (see
 *   .window_definitions()), and each window is then summed directly, which
 *   is much faster than finding the loci of each window with runner
 *   (especially when windows are defined in bp), and works on many columns
 *   at once. Values are added in the order of the loci, so the sums are the
 *   same as those of runner (in double) or of R's sum() (in long double).
 * @param x a matrix with loci as rows (in the order of the loci table)
 * @param loci the 1-based indices of the loci (rows of x), ordered by
 *   chromosome
 * @param lo,hi window w includes loci[lo[w]], ..., loci[hi[w] - 1]
 *   (0-based positions in loci)
 * @param long_double should sums be accumulated in long double (as R's
 *   sum()), rather than in double (as runner::sum_run())?
 * @return a list with two matrices with one row per window and one column
 *   per column of x: `sum`, the sum of the non-missing values, and `n`, the
 *   number of non-missing values
 */
// [[Rcpp::export]]
List window_sums_cpp(const NumericMatrix& x,
                     const IntegerVector& loci,
                     const IntegerVector& lo,
                     const IntegerVector& hi,
                     bool long_double) {
  size_t n_loci = x.nrow();
  size_t n_col = x.ncol();
  size_t n_win = lo.size();
  if ((size_t) hi.size() != n_win) stop("lo and hi should have the same length");
  const int* p_loci = loci.begin();
  const int* p_lo = lo.begin();
  const int* p_hi = hi.begin();
  // check the indices once, so that we can then use raw pointers
  for (R_xlen_t k = 0; k < loci.size(); k++) {
    if (p_loci[k] < 1 || (size_t) p_loci[k] > n_loci) {
      stop("loci should be indices of rows of x");
    }
  }
  for (size_t w = 0; w < n_win; w++) {
    if (p_lo[w] < 0 || p_hi[w] < p_lo[w] || p_hi[w] > loci.size()) {
      stop("invalid window boundaries");
    }
  }
  NumericMatrix sums(n_win, n_col);
  NumericMatrix counts(n_win, n_col);
  const double* p_x = x.begin();
  double* p_sums = sums.begin();
  double* p_counts = counts.begin();

  for (size_t s = 0; s < n_col; s++) {
    const double* x_col = p_x + s * n_loci;
    double* sum_col = p_sums + s * n_win;
    double* cnt_col = p_counts + s * n_win;
    for (size_t w = 0; w < n_win; w++) {
      double count = 0;
      if (long_double) {
        long double sum = 0.0;
        for (int k = p_lo[w]; k < p_hi[w]; k++) {
          double value = x_col[p_loci[k] - 1];
          if (!std::isnan(value)) {
            sum += value;
            count++;
          }
        }
        sum_col[w] = (double) sum;
      } else {
        double sum = 0.0;
        for (int k = p_lo[w]; k < p_hi[w]; k++) {
          double value = x_col[p_loci[k] - 1];
          if (!std::isnan(value)) {
            sum += value;
            count++;
          }
        }
        sum_col[w] = sum;
      }
      cnt_col[w] = count;
    }
  }
  return List::create(_["sum"] = sums, _["n"] = counts);
}

/******************************************************************************/
// Helpers for chromosome grouping, window definitions and jackknife blocks.
// Designed for datasets with millions of contigs (e.g. RAD-seq: 13M contigs
// of 1-5 loci), where per-chromosome R loops or large hash tables dominate.

namespace {

// Check whether all non-NA entries of a STRSXP are pure ASCII (so CHARSXP
// pointer identity in R's global string cache equals string equality).
bool is_ascii_charsxp(SEXP s) {
  if (s == NA_STRING) return true;
  const unsigned char* p = reinterpret_cast<const unsigned char*>(CHAR(s));
  while (*p != '\0') {
    if (*p >= 128) return false;
    p++;
  }
  return true;
}

// Compute the number of windows on a chromosome and whether an extra trailing
// window is appended, matching R's seq(from, to, by) + trailing-loci check in
// .window_definitions().
inline void chrom_window_params(double min_pos, double max_pos,
                                double window_size, double step_size,
                                double& from, int64_t& n_steps,
                                double& last_at, bool& extra,
                                int64_t& n_win) {
  double r1 = std::ceil(min_pos / window_size);
  double r2 = std::ceil(max_pos / window_size);
  from = r1 * window_size;
  double to = r2 * window_size;
  n_steps = 0;
  if (to > from) {
    double del = to - from;
    double denom = std::max(std::abs(to), std::abs(from));
    if (denom > 0.0 && (std::abs(del) / denom) >= 100.0 * DBL_EPSILON) {
      n_steps = static_cast<int64_t>(del / step_size + 1e-10);
      if (from + static_cast<double>(n_steps) * step_size > to) {
        n_steps--;
      }
      if (n_steps < 0) n_steps = 0;
    }
  }
  last_at = from + static_cast<double>(n_steps) * step_size;
  extra = (last_at < max_pos) && (last_at + step_size - window_size < max_pos);
  n_win = n_steps + 1 + (extra ? 1 : 0);
}

// Build counting-sorted 1-based locus order and chrom_first/chrom_last from
// 1-based chrom_id (length n_loci) with n_chrom distinct chromosomes.
void build_noncontiguous_order(const std::vector<int>& chrom_id,
                               int n_chrom,
                               IntegerVector& loci_out,
                               IntegerVector& chrom_first,
                               IntegerVector& chrom_last) {
  const R_xlen_t n_loci = static_cast<R_xlen_t>(chrom_id.size());
  std::vector<int> counts(n_chrom, 0);
  for (R_xlen_t i = 0; i < n_loci; i++) {
    counts[chrom_id[i] - 1]++;
  }
  chrom_first = IntegerVector(no_init(n_chrom));
  chrom_last = IntegerVector(no_init(n_chrom));
  int* p_first = chrom_first.begin();
  int* p_last = chrom_last.begin();
  std::vector<int> cursor(n_chrom);
  int off = 0;
  for (int c = 0; c < n_chrom; c++) {
    p_first[c] = off + 1;
    cursor[c] = off;
    off += counts[c];
    p_last[c] = off;
  }
  loci_out = IntegerVector(no_init(n_loci));
  int* p_loci = loci_out.begin();
  for (R_xlen_t i = 0; i < n_loci; i++) {
    int c = chrom_id[i] - 1;
    p_loci[cursor[c]++] = static_cast<int>(i) + 1;
  }
}

// Hashable (chrom_id, local_id) key for non-contiguous jackknife blocks.
struct BlockKey {
  int chrom_id;
  uint64_t local_bits;
  bool operator==(const BlockKey& o) const {
    return chrom_id == o.chrom_id && local_bits == o.local_bits;
  }
};

struct BlockKeyHash {
  std::size_t operator()(const BlockKey& k) const {
    uint64_t h = k.local_bits ^ (static_cast<uint64_t>(k.chrom_id) * 0x9e3779b97f4a7c15ULL);
    h ^= h >> 30;
    h *= 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 27;
    h *= 0x94d049bb133111ebULL;
    h ^= h >> 31;
    return static_cast<std::size_t>(h);
  }
};

inline uint64_t double_bits(double x) {
  // normalize -0.0 to +0.0 so both map to the same block key
  if (x == 0.0) x = 0.0;
  uint64_t bits;
  std::memcpy(&bits, &x, sizeof(bits));
  return bits;
}

} // namespace

/******************************************************************************/

/**
 * @brief Group loci by chromosome in order of first appearance.
 *
 * @details Supports factor, integer, and ASCII character chromosome vectors.
 *   In the usual case where each chromosome occupies a single contiguous run
 *   of loci, a single linear pass (using a compact bitset for factors, or
 *   monotonicity check for sorted integers) finds the chromosome boundaries
 *   without allocating per-locus index vectors or copying factor levels.
 *   Returns R_NilValue for other types or non-ASCII strings so the caller can
 *   fall back to R.
 *
 * @param chrom the chromosome column of a loci table
 * @param as_character if TRUE and chrom is a factor, return chromosomes as a
 *   character vector (reusing the factor's levels directly when all levels
 *   appear in order)
 * @param need_id if TRUE, also return the 1-based chromosome index of each
 *   locus
 * @return a list with `chromosomes`, `chrom_first`, `chrom_last`,
 *   `contiguous`, and optionally `loci` (only when not contiguous) and
 *   `chrom_id` (only when `need_id` is TRUE); or R_NilValue on fallback
 */
// [[Rcpp::export]]
SEXP chromosome_groups_cpp(SEXP chrom, bool as_character, bool need_id) {
  const R_xlen_t n_loci = Rf_xlength(chrom);

  // --- Factor chromosomes (most gen_tibbles, including RAD's 13M contigs) ---
  if (Rf_isFactor(chrom)) {
    const int* p_chr = INTEGER(chrom);
    SEXP levels = Rf_getAttrib(chrom, R_LevelsSymbol);
    const int n_levels = Rf_length(levels);

    // Fast contiguous pass: bit 0 for NA, bits 1..n_levels for factor levels.
    // For 13M levels this bitset is 1.6 MB and fits in cache.
    std::vector<uint64_t> seen(static_cast<std::size_t>(n_levels) / 64 + 1, 0);
    std::vector<int> run_first;
    std::vector<int> run_last;
    std::vector<int> run_code;
    bool contiguous = true;
    bool identity_levels = true;
    R_xlen_t i = 0;
    while (i < n_loci) {
      const int raw = p_chr[i];
      int bit_idx = 0;
      if (raw != NA_INTEGER) {
        if (raw < 1 || raw > n_levels) return R_NilValue;
        bit_idx = raw;
      }
      uint64_t& word = seen[bit_idx / 64];
      const uint64_t mask = uint64_t(1) << (bit_idx % 64);
      if (word & mask) {
        contiguous = false;
        break;
      }
      word |= mask;
      R_xlen_t j = i + 1;
      while (j < n_loci && p_chr[j] == raw) j++;
      const int c_idx = static_cast<int>(run_code.size());
      if (raw != c_idx + 1) identity_levels = false;
      run_first.push_back(static_cast<int>(i) + 1);
      run_last.push_back(static_cast<int>(j));
      run_code.push_back(raw);
      i = j;
    }

    if (contiguous) {
      const int n_chrom = static_cast<int>(run_code.size());
      if (n_chrom != n_levels) identity_levels = false;

      SEXP chromosomes;
      if (as_character) {
        if (identity_levels) {
          chromosomes = levels;
        } else {
          CharacterVector ch(no_init(n_chrom));
          for (int c = 0; c < n_chrom; c++) {
            int raw = run_code[c];
            SET_STRING_ELT(ch, c, raw == NA_INTEGER ? NA_STRING : STRING_ELT(levels, raw - 1));
          }
          chromosomes = ch;
        }
      } else {
        IntegerVector ch(no_init(n_chrom));
        int* p_ch = ch.begin();
        for (int c = 0; c < n_chrom; c++) p_ch[c] = run_code[c];
        ch.attr("levels") = levels;
        ch.attr("class") = "factor";
        chromosomes = ch;
      }

      IntegerVector cfirst(no_init(n_chrom)), clast(no_init(n_chrom));
      std::memcpy(cfirst.begin(), run_first.data(), n_chrom * sizeof(int));
      std::memcpy(clast.begin(), run_last.data(), n_chrom * sizeof(int));

      List out = List::create(
        _["chromosomes"] = chromosomes,
        _["chrom_first"] = cfirst,
        _["chrom_last"] = clast,
        _["contiguous"] = true
      );
      if (need_id) {
        IntegerVector cid(no_init(n_loci));
        int* p_cid = cid.begin();
        for (int c = 0; c < n_chrom; c++) {
          int id = c + 1;
          for (int k = run_first[c] - 1; k < run_last[c]; k++) {
            p_cid[k] = id;
          }
        }
        out["chrom_id"] = cid;
      }
      return out;
    }

    // General non-contiguous factor pass
    std::vector<int> level_to_id(static_cast<std::size_t>(n_levels) + 1, 0);
    std::vector<int> chrom_codes;
    std::vector<int> cid_vec(static_cast<std::size_t>(n_loci));
    for (R_xlen_t k = 0; k < n_loci; k++) {
      const int raw = p_chr[k];
      int slot = (raw == NA_INTEGER) ? 0 : raw;
      if (slot < 0 || slot > n_levels) return R_NilValue;
      int id = level_to_id[slot];
      if (id == 0) {
        id = static_cast<int>(chrom_codes.size()) + 1;
        level_to_id[slot] = id;
        chrom_codes.push_back(raw);
      }
      cid_vec[k] = id;
    }
    const int n_chrom = static_cast<int>(chrom_codes.size());
    IntegerVector loci_out, cfirst, clast;
    build_noncontiguous_order(cid_vec, n_chrom, loci_out, cfirst, clast);

    SEXP chromosomes;
    if (as_character) {
      CharacterVector ch(no_init(n_chrom));
      for (int c = 0; c < n_chrom; c++) {
        int raw = chrom_codes[c];
        SET_STRING_ELT(ch, c, raw == NA_INTEGER ? NA_STRING : STRING_ELT(levels, raw - 1));
      }
      chromosomes = ch;
    } else {
      IntegerVector ch(no_init(n_chrom));
      int* p_ch = ch.begin();
      for (int c = 0; c < n_chrom; c++) p_ch[c] = chrom_codes[c];
      ch.attr("levels") = levels;
      ch.attr("class") = "factor";
      chromosomes = ch;
    }

    List out = List::create(
      _["chromosomes"] = chromosomes,
      _["chrom_first"] = cfirst,
      _["chrom_last"] = clast,
      _["contiguous"] = false,
      _["loci"] = loci_out
    );
    if (need_id) {
      IntegerVector cid(no_init(n_loci));
      std::memcpy(cid.begin(), cid_vec.data(), n_loci * sizeof(int));
      out["chrom_id"] = cid;
    }
    return out;
  }

  // --- Integer chromosomes (e.g. chromosomes_as_int = TRUE) ---
  if (TYPEOF(chrom) == INTSXP) {
    const int* p_chr = INTEGER(chrom);

    // Fast monotonic pass: strictly increasing runs (plus at most one NA run)
    // require no hash table at all.
    std::vector<int> run_first, run_last, run_val;
    bool fast_ok = true;
    bool has_prev_non_na = false;
    bool has_na = false;
    int prev_non_na = 0;
    R_xlen_t i = 0;
    while (i < n_loci) {
      const int v = p_chr[i];
      if (v == NA_INTEGER) {
        if (has_na) {
          fast_ok = false;
          break;
        }
        has_na = true;
      } else {
        if (has_prev_non_na && v <= prev_non_na) {
          fast_ok = false;
          break;
        }
        prev_non_na = v;
        has_prev_non_na = true;
      }
      R_xlen_t j = i + 1;
      while (j < n_loci && p_chr[j] == v) j++;
      run_first.push_back(static_cast<int>(i) + 1);
      run_last.push_back(static_cast<int>(j));
      run_val.push_back(v);
      i = j;
    }

    if (fast_ok) {
      const int n_chrom = static_cast<int>(run_val.size());
      IntegerVector ch(no_init(n_chrom)), cfirst(no_init(n_chrom)),
        clast(no_init(n_chrom));
      std::memcpy(ch.begin(), run_val.data(), n_chrom * sizeof(int));
      std::memcpy(cfirst.begin(), run_first.data(), n_chrom * sizeof(int));
      std::memcpy(clast.begin(), run_last.data(), n_chrom * sizeof(int));
      List out = List::create(
        _["chromosomes"] = ch,
        _["chrom_first"] = cfirst,
        _["chrom_last"] = clast,
        _["contiguous"] = true
      );
      if (need_id) {
        IntegerVector cid(no_init(n_loci));
        int* p_cid = cid.begin();
        for (int c = 0; c < n_chrom; c++) {
          int id = c + 1;
          for (int k = run_first[c] - 1; k < run_last[c]; k++) {
            p_cid[k] = id;
          }
        }
        out["chrom_id"] = cid;
      }
      return out;
    }

    // General integer pass (unsorted or non-contiguous)
    std::unordered_map<int, int> val_to_id;
    std::vector<int> chrom_vals;
    std::vector<int> cid_vec(static_cast<std::size_t>(n_loci));
    bool contiguous = true;
    int prev_id = 0;
    for (R_xlen_t k = 0; k < n_loci; k++) {
      const int v = p_chr[k];
      int id;
      if (k > 0 && v == p_chr[k - 1]) {
        id = prev_id;
      } else {
        auto it = val_to_id.find(v);
        if (it == val_to_id.end()) {
          id = static_cast<int>(chrom_vals.size()) + 1;
          val_to_id.emplace(v, id);
          chrom_vals.push_back(v);
        } else {
          id = it->second;
          contiguous = false;
        }
        prev_id = id;
      }
      cid_vec[k] = id;
    }
    const int n_chrom = static_cast<int>(chrom_vals.size());
    IntegerVector ch(no_init(n_chrom));
    std::memcpy(ch.begin(), chrom_vals.data(), n_chrom * sizeof(int));

    if (contiguous) {
      IntegerVector cfirst(no_init(n_chrom)), clast(no_init(n_chrom));
      int* p_first = cfirst.begin();
      int* p_last = clast.begin();
      R_xlen_t k = 0;
      for (int c = 0; c < n_chrom; c++) {
        int id = c + 1;
        p_first[c] = static_cast<int>(k) + 1;
        while (k < n_loci && cid_vec[k] == id) k++;
        p_last[c] = static_cast<int>(k);
      }
      List out = List::create(
        _["chromosomes"] = ch,
        _["chrom_first"] = cfirst,
        _["chrom_last"] = clast,
        _["contiguous"] = true
      );
      if (need_id) {
        IntegerVector cid(no_init(n_loci));
        std::memcpy(cid.begin(), cid_vec.data(), n_loci * sizeof(int));
        out["chrom_id"] = cid;
      }
      return out;
    }

    IntegerVector loci_out, cfirst, clast;
    build_noncontiguous_order(cid_vec, n_chrom, loci_out, cfirst, clast);
    List out = List::create(
      _["chromosomes"] = ch,
      _["chrom_first"] = cfirst,
      _["chrom_last"] = clast,
      _["contiguous"] = false,
      _["loci"] = loci_out
    );
    if (need_id) {
      IntegerVector cid(no_init(n_loci));
      std::memcpy(cid.begin(), cid_vec.data(), n_loci * sizeof(int));
      out["chrom_id"] = cid;
    }
    return out;
  }

  // --- Character chromosomes (ASCII fast path via CHARSXP pointer identity) ---
  if (TYPEOF(chrom) == STRSXP) {
    std::unordered_map<SEXP, int> sexp_to_id;
    std::vector<SEXP> chrom_sexps;
    std::vector<int> cid_vec(static_cast<std::size_t>(n_loci));
    bool contiguous = true;
    int prev_id = 0;
    SEXP prev_s = nullptr;
    for (R_xlen_t k = 0; k < n_loci; k++) {
      SEXP s = STRING_ELT(chrom, k);
      int id;
      if (k > 0 && s == prev_s) {
        id = prev_id;
      } else {
        if (!is_ascii_charsxp(s)) return R_NilValue;
        auto it = sexp_to_id.find(s);
        if (it == sexp_to_id.end()) {
          id = static_cast<int>(chrom_sexps.size()) + 1;
          sexp_to_id.emplace(s, id);
          chrom_sexps.push_back(s);
        } else {
          id = it->second;
          contiguous = false;
        }
        prev_s = s;
        prev_id = id;
      }
      cid_vec[k] = id;
    }
    const int n_chrom = static_cast<int>(chrom_sexps.size());
    CharacterVector ch(no_init(n_chrom));
    for (int c = 0; c < n_chrom; c++) {
      SET_STRING_ELT(ch, c, chrom_sexps[c]);
    }
    if (contiguous) {
      IntegerVector cfirst(no_init(n_chrom)), clast(no_init(n_chrom));
      int* p_first = cfirst.begin();
      int* p_last = clast.begin();
      R_xlen_t k = 0;
      for (int c = 0; c < n_chrom; c++) {
        int id = c + 1;
        p_first[c] = static_cast<int>(k) + 1;
        while (k < n_loci && cid_vec[k] == id) k++;
        p_last[c] = static_cast<int>(k);
      }
      List out = List::create(
        _["chromosomes"] = ch,
        _["chrom_first"] = cfirst,
        _["chrom_last"] = clast,
        _["contiguous"] = true
      );
      if (need_id) {
        IntegerVector cid(no_init(n_loci));
        std::memcpy(cid.begin(), cid_vec.data(), n_loci * sizeof(int));
        out["chrom_id"] = cid;
      }
      return out;
    }

    IntegerVector loci_out, cfirst, clast;
    build_noncontiguous_order(cid_vec, n_chrom, loci_out, cfirst, clast);
    List out = List::create(
      _["chromosomes"] = ch,
      _["chrom_first"] = cfirst,
      _["chrom_last"] = clast,
      _["contiguous"] = false,
      _["loci"] = loci_out
    );
    if (need_id) {
      IntegerVector cid(no_init(n_loci));
      std::memcpy(cid.begin(), cid_vec.data(), n_loci * sizeof(int));
      out["chrom_id"] = cid;
    }
    return out;
  }

  return R_NilValue;
}

/******************************************************************************/

/**
 * @brief Define sliding windows across all chromosomes in two linear passes.
 *
 * @details Replaces the per-chromosome R loop in `.window_definitions()`.
 *   Pass 1 checks position ordering (for bp windows) and counts windows per
 *   chromosome so that all output vectors are allocated once at their exact
 *   final length. Pass 2 fills `start`, `end`, `windows_chrom`, `lo`, `hi`,
 *   `complete`, and (when `locus_windows` is TRUE) `locus_first` and
 *   `locus_last` using O(n_loci + n_windows) two-pointer scans.
 *
 * @param position `loci_table$position` (integer or numeric) when `is_bp` is
 *   TRUE, or NULL when `is_bp` is FALSE
 * @param loci 1-based locus indices ordered by chromosome, or empty when
 *   chromosomes are contiguous (identity order)
 * @param chrom_first,chrom_last 1-based range of each chromosome in `loci`
 * @param n_loci total number of loci
 * @param window_size,step_size window and step sizes (positive)
 * @param is_bp TRUE for base-pair windows, FALSE for SNP windows
 * @param locus_windows TRUE to compute `locus_first` and `locus_last`
 * @return a list with `start`, `end`, `windows_chrom`, `lo`, `hi`, `complete`,
 *   `n_windows`, `all_one_window`, and optionally `locus_first`, `locus_last`
 */
// [[Rcpp::export]]
List window_definitions_cpp(SEXP position,
                            const IntegerVector& loci,
                            const IntegerVector& chrom_first,
                            const IntegerVector& chrom_last,
                            int n_loci,
                            double window_size,
                            double step_size,
                            bool is_bp,
                            bool locus_windows) {
  const int n_chrom = chrom_first.size();
  if (chrom_last.size() != n_chrom) {
    stop("chrom_first and chrom_last should have the same length");
  }
  const bool contiguous = (loci.size() == 0);
  if (!contiguous && loci.size() != n_loci) {
    stop("loci should be empty or have length n_loci");
  }
  const int* p_loci = contiguous ? nullptr : loci.begin();
  const int* p_cfirst = chrom_first.begin();
  const int* p_clast = chrom_last.begin();

  const bool pos_is_int = is_bp && (TYPEOF(position) == INTSXP);
  const bool pos_is_real = is_bp && (TYPEOF(position) == REALSXP);
  if (is_bp && !pos_is_int && !pos_is_real) {
    stop("position must be integer or numeric");
  }
  const int* p_pos_i = pos_is_int ? INTEGER(position) : nullptr;
  const double* p_pos_d = pos_is_real ? REAL(position) : nullptr;
  if (is_bp && Rf_xlength(position) != n_loci) {
    stop("position must have length n_loci");
  }

  auto get_orig = [&](int q_off) -> int {
    return contiguous ? q_off : (p_loci[q_off] - 1);
  };
  auto get_pos_double = [&](int q_off) -> double {
    int orig = get_orig(q_off);
    return pos_is_int ? static_cast<double>(p_pos_i[orig]) : p_pos_d[orig];
  };
  auto get_idx_int = [&](int q_off) -> int {
    int orig = get_orig(q_off);
    if (pos_is_int) return p_pos_i[orig];
    double v = p_pos_d[orig];
    if (ISNA(v) || std::isnan(v) || v < INT_MIN || v > INT_MAX) {
      return NA_INTEGER;
    }
    return static_cast<int>(v);
  };

  // Pass 1: validate bp positions (sorted, non-NA) and count windows per chrom
  IntegerVector n_windows(no_init(n_chrom));
  int* p_nwin = n_windows.begin();
  int64_t total_windows = 0;
  bool all_one_window = true;

  for (int c = 0; c < n_chrom; c++) {
    const int off = p_cfirst[c] - 1;
    const int n_c = p_clast[c] - p_cfirst[c] + 1;
    double min_pos, max_pos;
    if (is_bp) {
      int prev_idx = get_idx_int(off);
      if (prev_idx == NA_INTEGER) {
        stop("loci must be sorted by position within each chromosome");
      }
      double v0 = get_pos_double(off);
      min_pos = v0;
      max_pos = v0;
      for (int q = 1; q < n_c; q++) {
        int cur_idx = get_idx_int(off + q);
        if (cur_idx == NA_INTEGER || cur_idx < prev_idx) {
          stop("loci must be sorted by position within each chromosome");
        }
        prev_idx = cur_idx;
        if (pos_is_real) {
          double vd = get_pos_double(off + q);
          if (vd < min_pos) min_pos = vd;
          if (vd > max_pos) max_pos = vd;
        }
      }
      if (pos_is_int) {
        max_pos = static_cast<double>(prev_idx);
      }
    } else {
      min_pos = 1.0;
      max_pos = static_cast<double>(n_c);
    }

    double from, last_at;
    int64_t n_steps, n_win_c;
    bool extra;
    chrom_window_params(min_pos, max_pos, window_size, step_size,
                        from, n_steps, last_at, extra, n_win_c);
    if (n_win_c > INT_MAX || total_windows + n_win_c > INT_MAX) {
      stop("too many windows (exceeds integer limit)");
    }
    p_nwin[c] = static_cast<int>(n_win_c);
    if (n_win_c != 1) all_one_window = false;
    total_windows += n_win_c;
  }

  const int tot_w = static_cast<int>(total_windows);
  NumericVector win_start(no_init(tot_w)), win_end(no_init(tot_w));
  IntegerVector windows_chrom(no_init(tot_w));
  IntegerVector lo(no_init(tot_w)), hi(no_init(tot_w));
  LogicalVector complete(no_init(tot_w));
  double* p_start = win_start.begin();
  double* p_end = win_end.begin();
  int* p_wchrom = windows_chrom.begin();
  int* p_lo = lo.begin();
  int* p_hi = hi.begin();
  int* p_comp = complete.begin();

  IntegerVector locus_first, locus_last;
  int* p_lfirst = nullptr;
  int* p_llast = nullptr;
  if (locus_windows) {
    locus_first = IntegerVector(no_init(n_loci));
    locus_last = IntegerVector(no_init(n_loci));
    p_lfirst = locus_first.begin();
    p_llast = locus_last.begin();
  }

  const int k = static_cast<int>(window_size);
  int win_offset = 0;

  // Pass 2: fill window boundaries, locus ranges and reverse locus->window map
  for (int c = 0; c < n_chrom; c++) {
    const int loci_offset = p_cfirst[c] - 1;
    const int n_c = p_clast[c] - p_cfirst[c] + 1;
    double min_pos, max_pos;
    if (is_bp) {
      if (pos_is_int) {
        min_pos = static_cast<double>(get_idx_int(loci_offset));
        max_pos = static_cast<double>(get_idx_int(loci_offset + n_c - 1));
      } else {
        double v0 = get_pos_double(loci_offset);
        min_pos = v0;
        max_pos = v0;
        for (int q = 1; q < n_c; q++) {
          double vd = get_pos_double(loci_offset + q);
          if (vd < min_pos) min_pos = vd;
          if (vd > max_pos) max_pos = vd;
        }
      }
    } else {
      min_pos = 1.0;
      max_pos = static_cast<double>(n_c);
    }

    double from, last_at;
    int64_t n_steps, n_win_c;
    bool extra;
    chrom_window_params(min_pos, max_pos, window_size, step_size,
                        from, n_steps, last_at, extra, n_win_c);
    const int n_w = static_cast<int>(n_win_c);

    if (!is_bp) {
      for (int t = 0; t < n_w; t++) {
        const double w_at = (extra && t == n_w - 1)
          ? (last_at + step_size)
          : (from + static_cast<double>(t) * step_size);
        const int w = win_offset + t;
        p_end[w] = w_at;
        p_start[w] = w_at - window_size + 1.0;
        p_wchrom[w] = c + 1;
        const int at_t = static_cast<int>(w_at);
        int lo_c = at_t - k;
        if (lo_c < 0) lo_c = 0;
        else if (lo_c > n_c) lo_c = n_c;
        int hi_c = at_t;
        if (hi_c < 0) hi_c = 0;
        else if (hi_c > n_c) hi_c = n_c;
        p_lo[w] = loci_offset + lo_c;
        p_hi[w] = loci_offset + hi_c;
        p_comp[w] = (static_cast<int64_t>(at_t) - k + 1 >= 1) &&
                    (at_t <= n_c);
      }
    } else {
      const int idx_first = get_idx_int(loci_offset);
      const int idx_last = get_idx_int(loci_offset + n_c - 1);
      int lo_ptr = 0;
      int hi_ptr = 0;
      for (int t = 0; t < n_w; t++) {
        const double w_at = (extra && t == n_w - 1)
          ? (last_at + step_size)
          : (from + static_cast<double>(t) * step_size);
        const int w = win_offset + t;
        p_end[w] = w_at;
        p_start[w] = w_at - window_size + 1.0;
        p_wchrom[w] = c + 1;
        const int at_t = static_cast<int>(w_at);
        const int64_t start_m1 = static_cast<int64_t>(at_t) - k;
        while (lo_ptr < n_c &&
               static_cast<int64_t>(get_idx_int(loci_offset + lo_ptr)) <= start_m1) {
          lo_ptr++;
        }
        while (hi_ptr < n_c && get_idx_int(loci_offset + hi_ptr) <= at_t) {
          hi_ptr++;
        }
        p_lo[w] = loci_offset + lo_ptr;
        p_hi[w] = loci_offset + hi_ptr;
        p_comp[w] = (start_m1 + 1 >= idx_first) && (at_t <= idx_last);
      }
    }

    if (locus_windows) {
      int f_ptr = 0;
      int l_ptr = 0;
      for (int q = 0; q < n_c; q++) {
        const int q_off = loci_offset + q;
        while (f_ptr < n_w && p_hi[win_offset + f_ptr] <= q_off) {
          f_ptr++;
        }
        while (l_ptr < n_w && p_lo[win_offset + l_ptr] <= q_off) {
          l_ptr++;
        }
        const int orig_l = get_orig(q_off);
        p_lfirst[orig_l] = win_offset + f_ptr;
        p_llast[orig_l] = win_offset + l_ptr - 1;
      }
    }

    win_offset += n_w;
  }

  List out = List::create(
    _["start"] = win_start,
    _["end"] = win_end,
    _["windows_chrom"] = windows_chrom,
    _["lo"] = lo,
    _["hi"] = hi,
    _["complete"] = complete,
    _["n_windows"] = n_windows,
    _["all_one_window"] = all_one_window
  );
  if (locus_windows) {
    out["locus_first"] = locus_first;
    out["locus_last"] = locus_last;
  }
  return out;
}

/******************************************************************************/

/**
 * @brief Assign loci to non-overlapping jackknife blocks in order of appearance.
 *
 * @details Blocks never span chromosomes and are numbered 1..n_blocks in order
 *   of first appearance, matching `.jackknife_block_ids()`. When chromosomes
 *   occupy contiguous runs and coordinates are non-decreasing within each
 *   chromosome (the common case, including RAD's 13M contigs), block IDs are
 *   assigned in a single linear pass with no sorting or hashing.
 *
 * @param chrom the chromosome column of a loci table
 * @param coord NULL for `unit_code == 0` ("snp"), `position` for `1` ("bp"),
 *   or `genetic_dist` for `2` ("cM")
 * @param block_size positive block size
 * @param unit_code 0 = "snp", 1 = "bp", 2 = "cM"
 * @return an integer vector of 1-based block IDs, or R_NilValue on fallback
 */
// [[Rcpp::export]]
SEXP jackknife_block_ids_cpp(SEXP chrom, SEXP coord, double block_size,
                             int unit_code) {
  const R_xlen_t n_loci = Rf_xlength(chrom);
  if (n_loci == 0) return IntegerVector(0);

  const bool coord_is_int = (unit_code != 0) && (TYPEOF(coord) == INTSXP);
  const bool coord_is_real = (unit_code != 0) && (TYPEOF(coord) == REALSXP);
  if (unit_code != 0 && !coord_is_int && !coord_is_real) {
    return R_NilValue;
  }
  const int* p_ci = coord_is_int ? INTEGER(coord) : nullptr;
  const double* p_cd = coord_is_real ? REAL(coord) : nullptr;
  if (unit_code != 0 && Rf_xlength(coord) != n_loci) {
    return R_NilValue;
  }

  auto get_local_id = [&](R_xlen_t i, int rank_in_chrom, bool& is_na) -> double {
    if (unit_code == 0) {
      is_na = false;
      return std::ceil(static_cast<double>(rank_in_chrom) / block_size);
    }
    double v;
    if (coord_is_int) {
      int vi = p_ci[i];
      if (vi == NA_INTEGER) {
        is_na = true;
        return 0.0;
      }
      v = static_cast<double>(vi);
    } else {
      v = p_cd[i];
      if (ISNA(v) || std::isnan(v)) {
        is_na = true;
        return 0.0;
      }
    }
    is_na = false;
    return (unit_code == 1) ? std::ceil(v / block_size)
                            : std::floor(v / block_size);
  };

  // Obtain chromosome grouping (fast contiguous path for factor/int/ASCII char)
  SEXP grp_sexp = chromosome_groups_cpp(chrom, /*as_character=*/true,
                                        /*need_id=*/false);
  if (grp_sexp == R_NilValue) return R_NilValue;
  List grp(grp_sexp);
  const bool contiguous = as<bool>(grp["contiguous"]);
  IntegerVector cfirst = grp["chrom_first"];
  IntegerVector clast = grp["chrom_last"];
  const int n_chrom = cfirst.size();
  const int* p_cfirst = cfirst.begin();
  const int* p_clast = clast.begin();

  IntegerVector block_id(no_init(n_loci));
  int* p_bid = block_id.begin();

  if (contiguous) {
    int cur_block = 0;
    for (int c = 0; c < n_chrom; c++) {
      const int start = p_cfirst[c] - 1;
      const int end = p_clast[c];
      bool is_na = false;
      double prev_lid = get_local_id(start, 1, is_na);
      if (is_na) return R_NilValue;
      cur_block++;
      p_bid[start] = cur_block;
      bool unsorted_in_chrom = false;
      for (int i = start + 1; i < end; i++) {
        double lid = get_local_id(i, i - start + 1, is_na);
        if (is_na) return R_NilValue;
        if (lid < prev_lid) {
          unsorted_in_chrom = true;
          break;
        }
        if (lid > prev_lid) {
          cur_block++;
          prev_lid = lid;
        }
        p_bid[i] = cur_block;
      }
      if (unsorted_in_chrom) {
        // Re-number just this chromosome in order of first appearance
        cur_block = p_bid[start] - 1;
        std::unordered_map<uint64_t, int> lid_to_block;
        for (int i = start; i < end; i++) {
          double lid = get_local_id(i, i - start + 1, is_na);
          if (is_na) return R_NilValue;
          uint64_t bits = double_bits(lid);
          auto it = lid_to_block.find(bits);
          if (it == lid_to_block.end()) {
            cur_block++;
            lid_to_block.emplace(bits, cur_block);
            p_bid[i] = cur_block;
          } else {
            p_bid[i] = it->second;
          }
        }
      }
    }
    return block_id;
  }

  // Non-contiguous chromosomes: need per-locus chrom_id and global key map
  SEXP grp_id_sexp = chromosome_groups_cpp(chrom, /*as_character=*/true,
                                           /*need_id=*/true);
  if (grp_id_sexp == R_NilValue) return R_NilValue;
  List grp_id(grp_id_sexp);
  IntegerVector cid = grp_id["chrom_id"];
  const int* p_cid = cid.begin();

  std::vector<int> chrom_rank(n_chrom, 0);
  std::unordered_map<BlockKey, int, BlockKeyHash> key_to_block;
  int cur_block = 0;
  for (R_xlen_t i = 0; i < n_loci; i++) {
    int c = p_cid[i];
    int rank = (unit_code == 0) ? (++chrom_rank[c - 1]) : 0;
    bool is_na = false;
    double lid = get_local_id(i, rank, is_na);
    if (is_na) return R_NilValue;
    BlockKey key{c, double_bits(lid)};
    auto it = key_to_block.find(key);
    if (it == key_to_block.end()) {
      cur_block++;
      key_to_block.emplace(key, cur_block);
      p_bid[i] = cur_block;
    } else {
      p_bid[i] = it->second;
    }
  }
  return block_id;
}

/******************************************************************************/

/**
 * @brief Weighted delete-m block jackknife (Busing et al. 1999).
 *
 * @details Vectorised over statistics (columns), accumulating sums in long
 *   double to match R's sum() without allocating per-block temporary vectors.
 *
 * @param theta_full estimates on all loci (one per column)
 * @param theta_loo leave-one-out estimates (blocks x statistics)
 * @param m number of loci in each block (blocks x statistics)
 * @return a list with `estimate`, `jack_estimate`, `se`, `z`, `n_blocks`
 */
// [[Rcpp::export]]
List jackknife_weighted_cpp(const NumericVector& theta_full,
                            const NumericMatrix& theta_loo,
                            const NumericMatrix& m) {
  const size_t n_blocks = theta_loo.nrow();
  const size_t n_stats = theta_loo.ncol();
  if ((size_t) m.nrow() != n_blocks || (size_t) m.ncol() != n_stats) {
    stop("theta_loo and m must have the same dimensions");
  }
  if ((size_t) theta_full.size() != n_stats) {
    stop("theta_full must have one value per column of theta_loo");
  }

  NumericVector estimate(n_stats), jack_estimate(n_stats, NA_REAL),
    se(n_stats, NA_REAL), z(n_stats, NA_REAL);
  IntegerVector n_blocks_used(n_stats, 0);

  const double* p_full = theta_full.begin();
  const double* p_loo = theta_loo.begin();
  const double* p_m = m.begin();

  for (size_t s = 0; s < n_stats; s++) {
    const double tf = p_full[s];
    estimate[s] = tf;
    const double* loo_col = p_loo + s * n_blocks;
    const double* m_col = p_m + s * n_blocks;

    int g = 0;
    long double n_sum = 0.0;
    bool all_finite = true;
    for (size_t b = 0; b < n_blocks; b++) {
      const double mb = m_col[b];
      if (mb > 0.0) {
        g++;
        n_sum += mb;
        if (!std::isfinite(loo_col[b])) all_finite = false;
      }
    }
    n_blocks_used[s] = g;
    if (g < 2 || !std::isfinite(tf) || !all_finite) {
      continue;
    }
    const double n = static_cast<double>(n_sum);
    long double w_sum = 0.0;
    for (size_t b = 0; b < n_blocks; b++) {
      const double mb = m_col[b];
      if (mb > 0.0) {
        w_sum += (1.0 - mb / n) * loo_col[b];
      }
    }
    const double je = static_cast<double>(g) * tf - static_cast<double>(w_sum);
    long double var_sum = 0.0;
    for (size_t b = 0; b < n_blocks; b++) {
      const double mb = m_col[b];
      if (mb > 0.0) {
        const double h = n / mb;
        const double tau = h * tf - (h - 1.0) * loo_col[b];
        const double diff = tau - je;
        var_sum += (diff * diff) / (h - 1.0);
      }
    }
    const double se_s = std::sqrt(static_cast<double>(var_sum) / static_cast<double>(g));
    jack_estimate[s] = je;
    se[s] = se_s;
    z[s] = je / se_s;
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
