#include <Rcpp.h>
#include <climits>
#include <cstdint>
#include <cstring>
#include <string>
#include <unordered_map>
#include <vector>
using namespace Rcpp;

/******************************************************************************/
// Checks of the order of the loci table, used by is_loci_table_ordered() and
// gt_update_backingfile(). Each check is a single pass over the columns of the
// loci table, with a few values per chromosome rather than per locus, so that
// no column is copied or split (which, at tens of millions of loci, costs
// seconds and more than a GB of memory).
//
// Chromosomes are given as the factor `chromosome` of the loci table (its
// integer codes, with NA for missing chromosomes).

/******************************************************************************/
// Are values unsorted within any group of loci?
//
// This is equivalent to splitting x by group and checking whether any group
// is unsorted with is.unsorted(): a group of more than one locus with a
// missing value gives NA, so the result is TRUE if any group is unsorted, NA
// if no group is unsorted but some give NA, and FALSE otherwise.
//
// It also reports whether two consecutive non-missing values of a group are
// equal ("ties"). When all groups are sorted, this is the same as finding
// duplicated pairs of group and value.
//
// chromosome: the factor of chromosomes of the loci
// level_group: for each level of chromosome, the 1-based group of the loci
//   with that level (several levels can share a group); NA puts the loci in
//   the same group as the missing chromosomes
// Returns a named logical vector, c(unsorted, ties)

// The same check when each level is its own group and each group is a single
// run of adjacent loci (the usual case, and the one is_loci_table_ordered()
// accepts): each run is then checked on its own, with a bit per level to
// tell whether a level was seen in an earlier run, rather than the state of
// every group, which with millions of chromosomes (e.g. the contigs of RAD
// data) does not fit in cache and costs a cache miss per locus. Returns
// false, without a result, as soon as a level (or the missing chromosome) is
// found in a second run; the general loop must then be used.
template <int RTYPE>
bool unsorted_by_run(const Vector<RTYPE>& x, const IntegerVector& chromosome,
                     int n_levels, bool& any_unsorted, bool& any_na,
                     bool& ties) {
  typedef typename traits::storage_type<RTYPE>::type stored_t;
  const stored_t* p_x = x.begin();
  const int* p_chr = chromosome.begin();
  const R_xlen_t n_loci = x.size();
  // a bit per level, and bit 0 for the missing chromosome
  std::vector<uint64_t> seen(static_cast<std::size_t>(n_levels) / 64 + 1, 0);
  any_unsorted = any_na = ties = false;
  R_xlen_t i = 0;
  while (i < n_loci) {
    const int run_code = p_chr[i];
    int code = run_code;
    if (code == NA_INTEGER) {
      code = 0;
    } else if (code < 1 || code > n_levels) {
      stop("chromosome should be a factor with the levels of level_group");
    }
    uint64_t& word = seen[code / 64];
    const uint64_t bit = uint64_t(1) << (code % 64);
    if (word & bit) return false;
    word |= bit;
    // the run of loci of this level, as one group (see unsorted_by_group())
    R_xlen_t j = i;
    bool has_na = false, unsorted = false, has_last = false;
    double last = 0.0;
    for (; j < n_loci && p_chr[j] == run_code; j++) {
      if (traits::is_na<RTYPE>(p_x[j])) {
        has_na = true;
        continue;
      }
      double value = p_x[j];
      if (has_last) {
        if (value < last) {
          unsorted = true;
        } else if (value == last) {
          ties = true;
        }
      }
      last = value;
      has_last = true;
    }
    if (j - i >= 2) {
      if (has_na) {
        any_na = true;
      } else if (unsorted) {
        any_unsorted = true;
      }
    }
    i = j;
  }
  return true;
}

template <int RTYPE>
LogicalVector unsorted_by_group(const Vector<RTYPE>& x,
                                const IntegerVector& chromosome,
                                const IntegerVector& level_group) {
  R_xlen_t n_loci = x.size();
  if (chromosome.size() != n_loci) {
    stop("x and chromosome should have the same length");
  }
  int n_levels = level_group.size();
  // each level its own group: try the check by runs first
  bool identity = true;
  for (int l = 0; l < n_levels && identity; l++) {
    identity = level_group[l] == l + 1;
  }
  if (identity) {
    bool any_unsorted, any_na, ties;
    if (unsorted_by_run<RTYPE>(x, chromosome, n_levels, any_unsorted, any_na,
                               ties)) {
      return LogicalVector::create(
        _["unsorted"] = any_unsorted ? TRUE : (any_na ? NA_LOGICAL : FALSE),
        _["ties"] = ties
      );
    }
  }
  // groups are 0 to n_levels - 1, and the missing chromosomes are group
  // n_levels
  int na_group = n_levels;
  // map each level (and NA, as level 0) to its 0-based group
  std::vector<int> group_of_code(n_levels + 1);
  group_of_code[0] = na_group;
  for (int l = 0; l < n_levels; l++) {
    int g = level_group[l];
    if (g == NA_INTEGER) {
      group_of_code[l + 1] = na_group;
    } else if (g < 1 || g > n_levels) {
      stop("level_group should be between 1 and the number of levels");
    } else {
      group_of_code[l + 1] = g - 1;
    }
  }

  // state of each group: number of loci, whether it has missing values,
  // whether it is unsorted, and its last non-missing value
  std::vector<R_xlen_t> n_in_group(n_levels + 1, 0);
  std::vector<char> has_na(n_levels + 1, 0);
  std::vector<char> unsorted(n_levels + 1, 0);
  std::vector<char> has_last(n_levels + 1, 0);
  std::vector<double> last(n_levels + 1, 0.0);
  bool ties = false;

  typedef typename traits::storage_type<RTYPE>::type stored_t;
  const stored_t* p_x = x.begin();
  const int* p_chr = chromosome.begin();
  for (R_xlen_t i = 0; i < n_loci; i++) {
    int code = p_chr[i];
    if (code == NA_INTEGER) {
      code = 0;
    } else if (code < 1 || code > n_levels) {
      stop("chromosome should be a factor with the levels of level_group");
    }
    int g = group_of_code[code];
    n_in_group[g]++;
    if (traits::is_na<RTYPE>(p_x[i])) {
      has_na[g] = 1;
      continue;
    }
    // compare with the previous value of the group (integers are exact as
    // doubles)
    double value = p_x[i];
    if (has_last[g]) {
      if (value < last[g]) {
        unsorted[g] = 1;
      } else if (value == last[g]) {
        ties = true;
      }
    }
    last[g] = value;
    has_last[g] = 1;
  }

  // combine the groups as any() over is.unsorted() would (is.unsorted() is
  // FALSE for a single value, even if it is missing)
  bool any_unsorted = false;
  bool any_na = false;
  for (int g = 0; g <= n_levels; g++) {
    if (n_in_group[g] < 2) continue;
    if (has_na[g]) {
      any_na = true;
    } else if (unsorted[g]) {
      any_unsorted = true;
    }
  }
  LogicalVector res = LogicalVector::create(
    _["unsorted"] = any_unsorted ? TRUE : (any_na ? NA_LOGICAL : FALSE),
    _["ties"] = ties
  );
  return res;
}

// [[Rcpp::export]]
LogicalVector unsorted_by_chromosome_cpp(SEXP x,
                                         const IntegerVector& chromosome,
                                         const IntegerVector& level_group) {
  switch (TYPEOF(x)) {
  case INTSXP:
    return unsorted_by_group<INTSXP>(IntegerVector(x), chromosome, level_group);
  case REALSXP:
    return unsorted_by_group<REALSXP>(NumericVector(x), chromosome,
                                      level_group);
  default:
    stop("x should be an integer or a numeric vector");
  }
}

/******************************************************************************/
// Is any chromosome split into more than one run of adjacent loci?
//
// This is equivalent to finding the runs of chromosome codes with rle() and
// checking whether any code appears in more than one run. As with rle(), each
// missing chromosome is a run of its own, so more than one missing chromosome
// gives TRUE.
//
// chromosome: the factor of chromosomes of the loci
// n_levels: the number of levels of chromosome

// [[Rcpp::export]]
bool chromosomes_not_adjacent_cpp(const IntegerVector& chromosome,
                                  int n_levels) {
  // whether each level has already been seen in an earlier run
  std::vector<char> seen(n_levels, 0);
  R_xlen_t n_missing = 0;
  // code of the previous locus (0 for none, as codes start at 1)
  int previous = 0;
  const int* p_chr = chromosome.begin();
  for (R_xlen_t i = 0; i < chromosome.size(); i++) {
    int code = p_chr[i];
    if (code == NA_INTEGER) {
      n_missing++;
      if (n_missing > 1) return true;
      previous = 0;
      continue;
    }
    if (code < 1 || code > n_levels) {
      stop("chromosome should be a factor with n_levels levels");
    }
    // a new run starts: its chromosome should not have been seen before
    if (code != previous) {
      if (seen[code - 1]) return true;
      seen[code - 1] = 1;
      previous = code;
    }
  }
  return false;
}

/******************************************************************************/

/******************************************************************************/
// The groups of the levels of a factor of chromosomes: levels that are the
// same chromosome once cast to integers by cast_chromosome_to_int() share a
// group, the 1-based index of the first of them, as
// match(levels_int, levels_int, incomparables = NA) with
// levels_int <- cast_chromosome_to_int(levels).
//
// cast_chromosome_to_int() strips a prefix "chromosome_", "chr_",
// "chromosome" or "chr" (ignoring case; the first of these that matches, as
// the longest match of its regular expression), gives numeric names their
// value, and codes other names by their stripped name. So levels share a
// group if they have the same numeric value, or the same stripped name. With
// millions of levels (e.g. the contigs of RAD data), the regular expressions
// and the hash of every name cost seconds; here, names are read once, and
// when no name is stripped, other names (unique, as the levels of a factor)
// are each their own group, with no hashing.
//
// Returns NULL where the R code is needed: a numeric name beyond the integer
// range (it casts to NA, with a warning), or a stripped name with non-ASCII
// characters (match() compares strings in their encoding).

// the length of the prefix stripped from a name (0 if none)
static std::size_t chr_prefix_length(const char* s) {
  static const char* prefixes[] = {"chromosome_", "chr_", "chromosome", "chr"};
  for (const char* p : prefixes) {
    std::size_t k = 0;
    while (p[k] != '\0' && s[k] != '\0' &&
           std::tolower(static_cast<unsigned char>(s[k])) == p[k]) {
      k++;
    }
    if (p[k] == '\0') return k;
  }
  return 0;
}

// [[Rcpp::export]]
SEXP chromosome_level_group_cpp(const CharacterVector& levels) {
  const R_xlen_t n = levels.size();
  // for each level: the length of its prefix, and its value if numeric (-1
  // if not, -2 for a missing level)
  std::vector<std::size_t> prefix(n, 0);
  std::vector<long long> value(n, -1);
  bool any_stripped = false, any_non_ascii = false, any_numeric = false;
  for (R_xlen_t l = 0; l < n; l++) {
    SEXP el = levels[l];
    if (el == NA_STRING) {
      value[l] = -2;
      continue;
    }
    const char* s = CHAR(el);
    const std::size_t k = chr_prefix_length(s);
    prefix[l] = k;
    if (k > 0) any_stripped = true;
    // a numeric name: digits only, at least one
    const char* r = s + k;
    long long v = 0;
    bool numeric = (*r != '\0');
    for (const char* c = r; *c != '\0'; c++) {
      if (*c < '0' || *c > '9') {
        numeric = false;
        break;
      }
      if (v <= INT_MAX) v = v * 10 + (*c - '0');
    }
    if (numeric) {
      // (beyond the integer range: the R code gives NA, with a warning)
      if (v > INT_MAX) return R_NilValue;
      value[l] = v;
      any_numeric = true;
    }
    if (!any_non_ascii) {
      for (const char* c = s; *c != '\0'; c++) {
        if (static_cast<unsigned char>(*c) >= 128) {
          any_non_ascii = true;
          break;
        }
      }
    }
  }
  if (any_stripped && any_non_ascii) return R_NilValue;

  IntegerVector group(n);
  std::unordered_map<long long, int> first_numeric;
  std::unordered_map<std::string, int> first_name;
  for (R_xlen_t l = 0; l < n; l++) {
    const int index = static_cast<int>(l) + 1;
    if (value[l] == -2) {
      group[l] = NA_INTEGER;
    } else if (value[l] >= 0) {
      group[l] = first_numeric.emplace(value[l], index).first->second;
    } else if (!any_stripped) {
      // a name that is not stripped, when no name is: unique
      group[l] = index;
    } else {
      const std::string key(CHAR(levels[l]) + prefix[l]);
      group[l] = first_name.emplace(key, index).first->second;
    }
  }
  (void) any_numeric;
  return group;
}
