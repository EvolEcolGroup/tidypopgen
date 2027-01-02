#include <Rcpp.h>
#include <algorithm>
#include <climits>
#include <cstring>
#include <cstdint>
#include <functional>
#include <vector>
#include "shared_helpers.h"
using namespace Rcpp;

/******************************************************************************/
// Membership of the elements of a character vector in a small table of
// strings, as with %in%, used to check and harmonise the alleles of the loci
// table (see check_allele_alphabet() and harmonise_missing_values()).
//
// With tens of millions of loci, %in% (or vctrs::vec_in()) allocates several
// vectors as long as the loci table, which add up to more than a GB of
// transient memory. Here each element is checked in a single pass, without
// allocating anything per element.
//
// R keeps a single copy (CHARSXP) of each string with a given encoding, and
// a single copy of each ASCII string (whatever its declared encoding), so an
// element is in the table if it is the same CHARSXP as one of the strings in
// the table. Otherwise (e.g. for the same non-ASCII string in two encodings)
// we compare the characters, translated to UTF-8 (or as bytes, if either
// string is marked as "bytes").
//
// As the alleles of a loci table take few distinct values, the result for
// each distinct CHARSXP is computed once and kept in a small hash table keyed
// by its address, so that each element then costs a single lookup (scanning
// the strings of the table instead is several times slower, as the branches
// depend on the alleles, which are in random order).

class StringTable {
public:
  StringTable(const CharacterVector& table) : n_cached(0) {
    for (R_xlen_t j = 0; j < table.size(); j++) {
      strings.push_back(table[j]);
    }
    for (size_t h = 0; h < cache_size; h++) {
      keys[h] = NULL;
      in_table[h] = 0;
    }
  }

  // is s (a CHARSXP) in the table?
  inline bool contains(SEXP s) {
    // find s in the hash table (open addressing with linear probing)
    size_t h = hash(s);
    while (keys[h] != NULL) {
      if (keys[h] == s) return in_table[h];
      h = (h + 1) & (cache_size - 1);
    }
    bool res = compare(s);
    // keep the result, leaving at least half of the hash table empty (if
    // there are more distinct strings, the others are compared every time)
    if (n_cached < cache_size / 2) {
      keys[h] = s;
      in_table[h] = res;
      n_cached++;
    }
    return res;
  }

private:
  static const size_t cache_size = 256; // a power of 2
  std::vector<SEXP> strings;
  SEXP keys[cache_size];
  char in_table[cache_size];
  size_t n_cached;

  // multiplicative (Fibonacci) hash of the address of a CHARSXP
  inline size_t hash(SEXP s) {
    uint64_t a = (uint64_t)(uintptr_t) s;
    return (size_t)((a * 0x9E3779B97F4A7C15ULL) >> 56) & (cache_size - 1);
  }

  // is s the same string as one in the table?
  bool compare(SEXP s) {
    for (size_t j = 0; j < strings.size(); j++) {
      if (s == strings[j]) return true;
    }
    // NA is a single CHARSXP, so it only matches itself
    if (s == NA_STRING) return false;
    for (size_t j = 0; j < strings.size(); j++) {
      SEXP t = strings[j];
      if (t == NA_STRING) continue;
      if (Rf_getCharCE(s) == CE_BYTES || Rf_getCharCE(t) == CE_BYTES) {
        if (std::strcmp(CHAR(s), CHAR(t)) == 0) return true;
      } else if (std::strcmp(Rf_translateCharUTF8(s),
                             Rf_translateCharUTF8(t)) == 0) {
        return true;
      }
    }
    return false;
  }
};

/******************************************************************************/
// all(x %in% table), stopping at the first element of x not in table

// [[Rcpp::export]]
bool all_in_cpp(const CharacterVector& x, const CharacterVector& table) {
  StringTable lookup(table);
  // read the elements directly (STRING_ELT() is a function call per element)
  const SEXP* p_x = STRING_PTR_RO(x);
  R_xlen_t n = x.size();
  for (R_xlen_t i = 0; i < n; i++) {
    if (!lookup.contains(p_x[i])) return false;
  }
  return true;
}

/******************************************************************************/
// which(x %in% table), as 1-based indices (doubles if x is a long vector)

// [[Rcpp::export]]
SEXP which_in_cpp(const CharacterVector& x, const CharacterVector& table) {
  StringTable lookup(table);
  std::vector<R_xlen_t> found;
  const SEXP* p_x = STRING_PTR_RO(x);
  R_xlen_t n = x.size();
  for (R_xlen_t i = 0; i < n; i++) {
    if (lookup.contains(p_x[i])) found.push_back(i + 1);
  }
  if (x.size() <= INT_MAX) {
    return IntegerVector(found.begin(), found.end());
  } else {
    return NumericVector(found.begin(), found.end());
  }
}

/******************************************************************************/
// The index (1-based) of the first element of a character vector that is a
// duplicate of an earlier one, or 0 if there is none, as anyDuplicated(), or
// -1 if this can not be decided here (and anyDuplicated() should be used),
// to check that the names of the loci are unique (see any_duplicated_names()).
//
// anyDuplicated() hashes the addresses of the CHARSXPs, with a table of 2^k
// ints for at least 2 * n elements (512 MB for 40M names). Here the table is
// up to 70% full (256 MB for 40M names), and the slot of each element is
// prefetched a few elements ahead, which makes it about 3 times faster. The
// addresses identify the strings if all the elements are in the native
// encoding (as ASCII strings always are, as they are never marked): R keeps
// a single CHARSXP for each string in each encoding, but the same text can
// be in two encodings (e.g. UTF-8 and latin1), so other vectors are left to
// anyDuplicated() (which translates them).

namespace {
inline void prefetch_slot(const void* a) {
#if defined(__GNUC__) || defined(__clang__)
  __builtin_prefetch(a);
#else
  (void) a;
#endif
}

// the hash of the address of a CHARSXP (with the first round of the final
// mix of MurmurHash3, mix64(); the slot is given by its top bits)
inline uint64_t string_address_hash(SEXP s) {
  return mix64<1>((uint64_t)(uintptr_t) s);
}
} // namespace

// [[Rcpp::export]]
double any_duplicated_strings_cpp(const CharacterVector& x) {
  const SEXP* p = STRING_PTR_RO(x);
  R_xlen_t n = x.size();
  if ((uint64_t) n >= (uint64_t) UINT32_MAX) return -1;
  for (R_xlen_t i = 0; i < n; i++) {
    if (p[i] != NA_STRING && Rf_getCharCE(p[i]) != CE_NATIVE) return -1;
  }
  // a table of 2^k slots, at most 70% full, holding the index + 1 of each
  // element (0 for an empty slot), with linear probing; the slot is given by
  // the top k bits of the hash
  int k = 4;
  while ((double)((uint64_t) 1 << k) * 0.7 < (double) n) k++;
  const uint64_t mask = ((uint64_t) 1 << k) - 1;
  const int shift = 64 - k;
  std::vector<uint32_t> slots((size_t) 1 << k, 0);
  const R_xlen_t ahead = 16;
  for (R_xlen_t i = 0; i < n; i++) {
    if (i + ahead < n) {
      prefetch_slot(&slots[string_address_hash(p[i + ahead]) >> shift]);
    }
    SEXP s = p[i];
    uint64_t h = string_address_hash(s) >> shift;
    while (slots[h] != 0) {
      if (p[slots[h] - 1] == s) return (double)(i + 1);
      h = (h + 1) & mask;
    }
    slots[h] = (uint32_t)(i + 1);
  }
  return 0;
}

/******************************************************************************/

/******************************************************************************/
// The names of chromosomes whose type may be recognised from the name (sex
// chromosomes, pseudo-autosomal regions, mtDNA) or declared with
// gt_set_chromosome_types(), as increasing 1-based indices into chr_names,
// for chromosome_name_special_types().
//
// A recognised name has at most max_chars characters (the longest is
// "chromosome_PAR1"). A name has at most as many characters as bytes, and
// exactly as many if it is ASCII, so ASCII strings are matched directly by
// ascii_is_recognised_chr() (zero allocations, rejecting millions of short
// contig names such as "contig_1" without handing them to R's regex), while
// non-ASCII names (whose characters are counted by nchar(), in R) are always
// kept as candidates. The names that can be declared are also candidates: R
// keeps a single CHARSXP for each ASCII string, so an ASCII name equals a
// declared ASCII name only if it is the same CHARSXP, and it never equals a
// non-ASCII one (whose translation to UTF-8 is not ASCII); non-ASCII names
// are candidates anyway. The candidates are then checked in R exactly as
// before (nchar(), the regular expression, and match() with the declared
// names).
//
// With millions of chromosomes (e.g. the contigs of RAD loci assembled de
// novo), this replaces nchar() and the logical vectors as long as chr_names
// (which also make R collect garbage more often, at a cost of seconds with
// millions of strings in memory) by a single pass that only reads the
// length of each string (and its bytes, if it is longer than max_chars).

namespace {
// does a string of len bytes have only ASCII characters (bytes below 128)?
inline bool bytes_are_ascii(const char* c, int len) {
  uint64_t acc = 0;
  int k = 0;
  // eight bytes at a time
  for (; k + 8 <= len; k += 8) {
    uint64_t w;
    std::memcpy(&w, c + k, 8);
    acc |= w;
  }
  for (; k < len; k++) acc |= (unsigned char) c[k];
  return (acc & 0x8080808080808080ULL) == 0;
}
inline unsigned char ascii_lower(unsigned char c) {
  return (c >= 'A' && c <= 'Z') ? (unsigned char)(c + 32) : c;
}

// Match the exact recognised ASCII chromosome names of
// chromosome_name_special_types(): optional prefix
// "chromosome_" / "chromosome" / "chr_" / "chr" (case-insensitive) followed by
// one of X, Y, Z, W, XY, PAR, PAR1, PAR2, MT, M, 0M.
inline bool ascii_is_recognised_chr(const char* s, int len) {
  if (len <= 0 || len > 15) return false;
  int off = 0;
  unsigned char c0 = ascii_lower((unsigned char)s[0]);
  if (c0 == 'c') {
    if (len >= 3 &&
        ascii_lower((unsigned char)s[1]) == 'h' &&
        ascii_lower((unsigned char)s[2]) == 'r') {
      if (len >= 10 &&
          ascii_lower((unsigned char)s[3]) == 'o' &&
          ascii_lower((unsigned char)s[4]) == 'm' &&
          ascii_lower((unsigned char)s[5]) == 'o' &&
          ascii_lower((unsigned char)s[6]) == 's' &&
          ascii_lower((unsigned char)s[7]) == 'o' &&
          ascii_lower((unsigned char)s[8]) == 'm' &&
          ascii_lower((unsigned char)s[9]) == 'e') {
        off = (len > 10 && s[10] == '_') ? 11 : 10;
      } else {
        off = (len > 3 && s[3] == '_') ? 4 : 3;
      }
    } else {
      return false;
    }
  }
  int rem = len - off;
  if (rem <= 0 || rem > 4) return false;
  unsigned char a = ascii_lower((unsigned char)s[off]);
  if (rem == 1) {
    return a == 'x' || a == 'y' || a == 'z' || a == 'w' || a == 'm';
  }
  unsigned char b = ascii_lower((unsigned char)s[off + 1]);
  if (rem == 2) {
    return (a == 'x' && b == 'y') || (a == 'm' && b == 't') ||
           (a == '0' && b == 'm');
  }
  unsigned char c = ascii_lower((unsigned char)s[off + 2]);
  if (rem == 3) {
    return a == 'p' && b == 'a' && c == 'r';
  }
  unsigned char d = ascii_lower((unsigned char)s[off + 3]);
  return a == 'p' && b == 'a' && c == 'r' && (d == '1' || d == '2');
}
} // namespace

// [[Rcpp::export]]
IntegerVector chromosome_name_candidates_cpp(const CharacterVector& chr_names,
                                             int max_chars,
                                             const CharacterVector& declared) {
  R_xlen_t n = chr_names.size();
  if (n > INT_MAX) {
    Rcpp::stop("too many chromosome names");
  }
  // the CHARSXPs of the declared ASCII names, sorted for a binary search;
  // all auto-recognised chromosome names are strictly ASCII, so non-ASCII
  // entries in chr_names only need to be returned as candidates when at least
  // one declared name is non-ASCII
  std::vector<SEXP> declared_ascii;
  bool any_declared_non_ascii = false;
  for (R_xlen_t j = 0; j < declared.size(); j++) {
    SEXP d = declared[j];
    if (d != NA_STRING) {
      if (bytes_are_ascii(CHAR(d), LENGTH(d))) {
        declared_ascii.push_back(d);
      } else {
        any_declared_non_ascii = true;
      }
    }
  }
  std::sort(declared_ascii.begin(), declared_ascii.end(), std::less<SEXP>());
  const bool any_declared = !declared_ascii.empty();
  // read the elements directly (STRING_ELT() is a function call per element)
  const SEXP* p = STRING_PTR_RO(chr_names);
  std::vector<int> found;
  for (R_xlen_t i = 0; i < n; i++) {
    SEXP s = p[i];
    if (s == NA_STRING) continue;
    int len = LENGTH(s);
    const char* c = CHAR(s);
    if ((len <= max_chars && ascii_is_recognised_chr(c, len)) ||
        (any_declared && std::binary_search(declared_ascii.begin(),
                                            declared_ascii.end(), s,
                                            std::less<SEXP>())) ||
        (any_declared_non_ascii && !bytes_are_ascii(c, len))) {
      found.push_back((int)(i + 1));
    }
  }
  return IntegerVector(found.begin(), found.end());
}

/******************************************************************************/
// Filter autosomal loci in C++ without allocating intermediate per-locus type
// or logical vectors (for .gt_autosomes_only()).
//
// `chr` holds the integer chromosome code of each locus (factor codes, integer
// chromosome codes, or indices from chromosome_index(); NA_INTEGER is treated
// as autosomal). `other_codes` and `other_types` list the (typically few)
// non-autosomal chromosome codes and their type codes (2 = X, 3 = Y, 4 = Z,
// 5 = W, 7 = MT). When `par_start` is non-empty, loci on X (type `x_code`)
// whose position falls in [par_start[j], par_end[j]] (and whose chromosome
// code matches `par_chr_code[j]`, or any X chromosome if NA_INTEGER) are kept
// as pseudo-autosomal.
//
// Pass 1 counts the loci left out and records which types occur (in a bitmask)
// without allocating anything; if none are left out, R_NilValue is returned.
// If all loci are left out, a list with n_keep = 0 is returned without
// allocating an index vector. Otherwise, Pass 2 allocates a single integer
// vector: either the kept `big_index` values directly (when `big_index_sexp`
// is an integer vector, for callers that only need FBM column indices), or
// the 1-based kept row indices `keep_idx`.

namespace {
struct OtherChrLookup {
  std::vector<int> codes;
  std::vector<int> types;
  int c_min;
  int c_max;
  int m;

  OtherChrLookup(const IntegerVector& other_codes,
                 const IntegerVector& other_types) {
    m = (int) other_codes.size();
    std::vector<std::pair<int, int>> pairs;
    pairs.reserve((size_t) m);
    for (int j = 0; j < m; j++) {
      pairs.push_back(std::make_pair(other_codes[j], other_types[j]));
    }
    std::sort(pairs.begin(), pairs.end());
    codes.resize((size_t) m);
    types.resize((size_t) m);
    for (int j = 0; j < m; j++) {
      codes[(size_t) j] = pairs[(size_t) j].first;
      types[(size_t) j] = pairs[(size_t) j].second;
    }
    c_min = m > 0 ? codes[0] : 0;
    c_max = m > 0 ? codes[(size_t)(m - 1)] : -1;
  }

  // returns 0 for autosomal (or NA_INTEGER), or the non-autosomal type code
  inline int lookup(int c) const {
    if (c == NA_INTEGER || c < c_min || c > c_max) return 0;
    if (m == 1) return types[0];
    if (m <= 8) {
      for (int j = 0; j < m; j++) {
        if (codes[(size_t) j] == c) return types[(size_t) j];
      }
      return 0;
    }
    auto it = std::lower_bound(codes.begin(), codes.end(), c);
    if (it != codes.end() && *it == c) {
      return types[(size_t)(it - codes.begin())];
    }
    return 0;
  }
};

struct ParLookup {
  const int* pos_int;
  const double* pos_dbl;
  const double* start;
  const double* end;
  const int* chr_code;
  int n_par;

  inline bool contains(int c, R_xlen_t i) const {
    double pos;
    if (pos_int != nullptr) {
      int p = pos_int[i];
      if (p == NA_INTEGER) return false;
      pos = (double) p;
    } else {
      pos = pos_dbl[i];
      if (R_IsNA(pos) || R_IsNaN(pos)) return false;
    }
    for (int j = 0; j < n_par; j++) {
      if ((chr_code[j] == NA_INTEGER || chr_code[j] == c) &&
          pos >= start[j] && pos <= end[j]) {
        return true;
      }
    }
    return false;
  }
};

} // namespace

// [[Rcpp::export]]
SEXP autosomal_filter_cpp(const IntegerVector& chr,
                          const IntegerVector& other_codes,
                          const IntegerVector& other_types,
                          int x_code,
                          SEXP position_sexp,
                          const NumericVector& par_start,
                          const NumericVector& par_end,
                          const IntegerVector& par_chr_code,
                          SEXP big_index_sexp) {
  const R_xlen_t n = chr.size();
  if (n == 0 || other_codes.size() == 0) {
    return R_NilValue;
  }
  if (other_codes.size() != other_types.size()) {
    Rcpp::stop("other_codes and other_types must have the same length");
  }
  OtherChrLookup other(other_codes, other_types);

  const int n_par = (int) par_start.size();
  const bool has_par = (n_par > 0);
  ParLookup par = {nullptr, nullptr, nullptr, nullptr, nullptr, 0};
  if (has_par) {
    if (par_end.size() != n_par || par_chr_code.size() != n_par) {
      Rcpp::stop("PAR vectors must have the same length");
    }
    if (TYPEOF(position_sexp) == INTSXP) {
      par.pos_int = INTEGER_RO(position_sexp);
    } else if (TYPEOF(position_sexp) == REALSXP) {
      par.pos_dbl = REAL_RO(position_sexp);
    } else {
      Rcpp::stop("position must be integer or numeric");
    }
    if (Rf_xlength(position_sexp) != n) {
      Rcpp::stop("position must have the same length as chr");
    }
    par.start = REAL_RO(par_start);
    par.end = REAL_RO(par_end);
    par.chr_code = INTEGER_RO(par_chr_code);
    par.n_par = n_par;
  }

  const int* p_chr = INTEGER_RO(chr);
  R_xlen_t n_left_out = 0;
  R_xlen_t first_left_out = n;
  R_xlen_t first_keep = -1;
  R_xlen_t last_keep = -1;
  uint32_t type_mask = 0;

  // Pass 1: count non-autosomal loci, record which types are left out, and
  // track first_keep/last_keep to detect a single contiguous autosomal block
  if (!has_par) {
    for (R_xlen_t i = 0; i < n; i++) {
      int t = other.lookup(p_chr[i]);
      if (t != 0) {
        if (n_left_out == 0) first_left_out = i;
        n_left_out++;
        type_mask |= (1u << t);
      } else {
        if (first_keep < 0) first_keep = i;
        last_keep = i;
      }
    }
  } else {
    for (R_xlen_t i = 0; i < n; i++) {
      int c = p_chr[i];
      int t = other.lookup(c);
      if (t != 0 && !(t == x_code && par.contains(c, i))) {
        if (n_left_out == 0) first_left_out = i;
        n_left_out++;
        type_mask |= (1u << t);
      } else {
        if (first_keep < 0) first_keep = i;
        last_keep = i;
      }
    }
  }

  if (n_left_out == 0) {
    return R_NilValue;
  }

  // sorted unique type codes left out (ascending, matching sort(unique(...)))
  std::vector<int> lo_types;
  for (int t = 1; t < 32; t++) {
    if (type_mask & (1u << t)) lo_types.push_back(t);
  }
  IntegerVector lo_vec(lo_types.begin(), lo_types.end());

  const R_xlen_t n_keep = n - n_left_out;
  // keep integer representation when <= INT_MAX so message() prints digits,
  // not scientific notation (e.g. "1000000", not "1e+06"); RObject keeps
  // the scalars protected across subsequent allocations
  RObject n_keep_obj = (n_keep <= INT_MAX)
    ? RObject(IntegerVector::create((int) n_keep))
    : RObject(NumericVector::create((double) n_keep));
  RObject n_left_out_obj = (n_left_out <= INT_MAX)
    ? RObject(IntegerVector::create((int) n_left_out))
    : RObject(NumericVector::create((double) n_left_out));

  if (n_keep == 0) {
    return List::create(
      Named("n_keep") = n_keep_obj,
      Named("n_left_out") = n_left_out_obj,
      Named("left_out_types") = lo_vec
    );
  }

  const bool keep_contiguous = (last_keep - first_keep + 1 == n_keep);

  // Pass 2a: direct big_index extraction (no intermediate index vector)
  if (big_index_sexp != R_NilValue) {
    if (TYPEOF(big_index_sexp) != INTSXP || Rf_xlength(big_index_sexp) != n) {
      Rcpp::stop("big_index must be an integer vector of length length(chr)");
    }
    const int* p_bi = INTEGER_RO(big_index_sexp);
    IntegerVector keep_bi = no_init(n_keep);
    int* p_out = INTEGER(keep_bi);
    if (keep_contiguous) {
      std::memcpy(p_out, p_bi + first_keep, (size_t) n_keep * sizeof(int));
    } else {
      if (first_left_out > 0) {
        std::memcpy(p_out, p_bi, (size_t) first_left_out * sizeof(int));
      }
      R_xlen_t out_j = first_left_out;
      if (!has_par) {
        for (R_xlen_t i = first_left_out; i < n; i++) {
          if (other.lookup(p_chr[i]) == 0) {
            p_out[out_j++] = p_bi[i];
          }
        }
      } else {
        for (R_xlen_t i = first_left_out; i < n; i++) {
          int c = p_chr[i];
          int t = other.lookup(c);
          if (t == 0 || (t == x_code && par.contains(c, i))) {
            p_out[out_j++] = p_bi[i];
          }
        }
      }
    }
    return List::create(
      Named("n_keep") = n_keep_obj,
      Named("n_left_out") = n_left_out_obj,
      Named("left_out_types") = lo_vec,
      Named("big_index") = keep_bi
    );
  }

  // Pass 2b: when the kept loci form a single contiguous range (e.g. SGDP
  // autosomes 1..22 before X/Y/MT, or RAD after dropping contig 1), return
  // just the 1-based start and length without allocating an index vector
  if (keep_contiguous) {
    RObject keep_start_obj = (first_keep + 1 <= INT_MAX)
      ? RObject(IntegerVector::create((int)(first_keep + 1)))
      : RObject(NumericVector::create((double)(first_keep + 1)));
    return List::create(
      Named("n_keep") = n_keep_obj,
      Named("n_left_out") = n_left_out_obj,
      Named("left_out_types") = lo_vec,
      Named("keep_start") = keep_start_obj
    );
  }

  if (n > INT_MAX) {
    Rcpp::stop("too many loci");
  }
  IntegerVector keep_idx = no_init(n_keep);
  int* p_out = INTEGER(keep_idx);
  for (R_xlen_t i = 0; i < first_left_out; i++) {
    p_out[i] = (int)(i + 1);
  }
  R_xlen_t out_j = first_left_out;
  if (!has_par) {
    for (R_xlen_t i = first_left_out; i < n; i++) {
      if (other.lookup(p_chr[i]) == 0) {
        p_out[out_j++] = (int)(i + 1);
      }
    }
  } else {
    for (R_xlen_t i = first_left_out; i < n; i++) {
      int c = p_chr[i];
      int t = other.lookup(c);
      if (t == 0 || (t == x_code && par.contains(c, i))) {
        p_out[out_j++] = (int)(i + 1);
      }
    }
  }
  return List::create(
    Named("n_keep") = n_keep_obj,
    Named("n_left_out") = n_left_out_obj,
    Named("left_out_types") = lo_vec,
    Named("keep_idx") = keep_idx
  );
}

/******************************************************************************/
// Fast slicing of plain atomic and factor columns of a loci table by either a
// contiguous 1-based range (when `idx_sexp` is R_NilValue, using `keep_start`
// and `keep_len`) or a strictly increasing 1-based integer vector `idx_sexp`
// (with no NAs, guaranteed in range by autosomal_filter_cpp()). Columns with
// custom classes or extra attributes are left as R_NilValue so the caller
// falls back to vctrs::vec_slice().

// [[Rcpp::export]]
List slice_loci_cols_cpp(const List& cols,
                         const IntegerVector& col_kind,
                         SEXP idx_sexp,
                         R_xlen_t keep_start = 1,
                         R_xlen_t keep_len = 0) {
  const bool contiguous = (idx_sexp == R_NilValue);
  const int* p_idx = nullptr;
  R_xlen_t m = keep_len;
  R_xlen_t off = keep_start - 1;
  if (!contiguous) {
    if (TYPEOF(idx_sexp) != INTSXP) {
      Rcpp::stop("idx must be an integer vector or NULL");
    }
    m = Rf_xlength(idx_sexp);
    p_idx = INTEGER_RO(idx_sexp);
  }

  const R_xlen_t n_cols = cols.size();
  if (col_kind.size() != n_cols) {
    Rcpp::stop("col_kind must match cols length");
  }
  const int* p_kind = INTEGER_RO(col_kind);
  List out_list(n_cols);

  for (R_xlen_t k = 0; k < n_cols; k++) {
    SEXP col = cols[k];
    const bool plain = (p_kind[k] == 1);
    const bool plain_fac = (p_kind[k] == 2) && (TYPEOF(col) == INTSXP);

    if ((plain && TYPEOF(col) == INTSXP) || plain_fac) {
      const int* p_in = INTEGER_RO(col);
      IntegerVector out = no_init(m);
      int* p_out = INTEGER(out);
      if (contiguous) {
        std::memcpy(p_out, p_in + off, (size_t) m * sizeof(int));
      } else {
        for (R_xlen_t j = 0; j < m; j++) {
          p_out[j] = p_in[p_idx[j] - 1];
        }
      }
      if (plain_fac) {
        Rf_setAttrib(out, R_LevelsSymbol, Rf_getAttrib(col, R_LevelsSymbol));
        Rf_setAttrib(out, R_ClassSymbol, Rf_getAttrib(col, R_ClassSymbol));
      }
      out_list[k] = out;
    } else if (plain && TYPEOF(col) == REALSXP) {
      const double* p_in = REAL_RO(col);
      NumericVector out = no_init(m);
      double* p_out = REAL(out);
      if (contiguous) {
        std::memcpy(p_out, p_in + off, (size_t) m * sizeof(double));
      } else {
        for (R_xlen_t j = 0; j < m; j++) {
          p_out[j] = p_in[p_idx[j] - 1];
        }
      }
      out_list[k] = out;
    } else if (plain && TYPEOF(col) == LGLSXP) {
      const int* p_in = LOGICAL_RO(col);
      LogicalVector out = no_init(m);
      int* p_out = LOGICAL(out);
      if (contiguous) {
        std::memcpy(p_out, p_in + off, (size_t) m * sizeof(int));
      } else {
        for (R_xlen_t j = 0; j < m; j++) {
          p_out[j] = p_in[p_idx[j] - 1];
        }
      }
      out_list[k] = out;
    } else if (plain && TYPEOF(col) == STRSXP) {
      const SEXP* p_in = STRING_PTR_RO(col);
      CharacterVector out(m);
      if (contiguous) {
        for (R_xlen_t j = 0; j < m; j++) {
          SET_STRING_ELT(out, j, p_in[off + j]);
        }
      } else {
        for (R_xlen_t j = 0; j < m; j++) {
          SET_STRING_ELT(out, j, p_in[p_idx[j] - 1]);
        }
      }
      out_list[k] = out;
    } else {
      // signal R caller to fall back to vctrs::vec_slice()
      out_list[k] = R_NilValue;
    }
  }
  return out_list;
}

/******************************************************************************/
// The alleles of the loci table as factors (see .alleles_as_factors() in
// R/loci_alleles.R).
//
// allele_ref and allele_alt are factors that share their levels. The strings
// of character columns are coded in a single pass each: the distinct CHARSXPs
// are found by their address in a small hash table (alleles take few distinct
// values, and consecutive loci often have the same allele), so no strings are
// compared. R then orders these distinct strings (a handful), and
// remap_allele_codes_cpp() gives each locus the code of its level.

// The distinct CHARSXPs of character columns (NA is one of them), and the
// index (1-based) of the CHARSXP of each element. `columns` is a list of
// character vectors, coded into the same distinct strings. Returns a list
// with `codes` (a list of integer vectors, one per column) and `levels` (a
// character vector, in order of first appearance).
// [[Rcpp::export]]
List encode_strings_cpp(const List& columns) {
  const int n_cols = columns.size();
  std::vector<SEXP> levels;
  // a hash table of 2^k slots, at most half full, holding the index + 1 of
  // each distinct CHARSXP (0 for an empty slot), grown as needed
  int k = 6;
  std::vector<uint32_t> slots((size_t) 1 << k, 0);
  List codes(n_cols);
  for (int c = 0; c < n_cols; c++) {
    SEXP col = columns[c];
    if (TYPEOF(col) != STRSXP) {
      stop("the alleles should be a character vector");
    }
    const R_xlen_t n = XLENGTH(col);
    const SEXP* p = STRING_PTR_RO(col);
    IntegerVector out(no_init(n));
    int* o = INTEGER(out);
    SEXP last = NULL;
    int last_code = 0;
    for (R_xlen_t i = 0; i < n; i++) {
      SEXP s = p[i];
      if (s == last) {
        o[i] = last_code;
        continue;
      }
      uint64_t mask = ((uint64_t) 1 << k) - 1;
      uint64_t h = string_address_hash(s) >> (64 - k);
      while (slots[h] != 0 && levels[slots[h] - 1] != s) {
        h = (h + 1) & mask;
      }
      if (slots[h] == 0) {
        // a new distinct string
        if (levels.size() >= (size_t) INT_MAX - 1) {
          stop("too many distinct alleles");
        }
        levels.push_back(s);
        slots[h] = (uint32_t) levels.size();
        if (levels.size() * 2 > slots.size()) {
          // grow the table, and insert the distinct strings again
          k++;
          std::vector<uint32_t>((size_t) 1 << k, 0).swap(slots);
          mask = ((uint64_t) 1 << k) - 1;
          for (size_t l = 0; l < levels.size(); l++) {
            uint64_t g = string_address_hash(levels[l]) >> (64 - k);
            while (slots[g] != 0) g = (g + 1) & mask;
            slots[g] = (uint32_t)(l + 1);
          }
          h = string_address_hash(s) >> (64 - k);
          while (levels[slots[h] - 1] != s) h = (h + 1) & mask;
        }
      }
      last = s;
      last_code = (int) slots[h];
      o[i] = last_code;
    }
    codes[c] = out;
  }
  // (each CHARSXP is protected by the columns it comes from)
  CharacterVector res_levels(levels.size());
  for (size_t l = 0; l < levels.size(); l++) {
    SET_STRING_ELT(res_levels, l, levels[l]);
  }
  return List::create(_["codes"] = codes, _["levels"] = res_levels);
}

// Recode integer codes (e.g. of a factor, whose attributes are ignored) with
// a lookup table: each code i (1-based) becomes lut[i] (which may be NA), and
// NA stays NA. Returns a factor with `levels` if they are given (setting the
// attributes here, as setting them in R would copy the vector), or an integer
// vector without attributes. With in_place, `codes` itself is recoded and
// returned (only for vectors that nothing else uses, e.g. the codes just made
// by encode_strings_cpp(), to save a copy); otherwise a new vector.
// [[Rcpp::export]]
SEXP remap_allele_codes_cpp(SEXP codes, const IntegerVector& lut,
                            Nullable<CharacterVector> levels = R_NilValue,
                            bool in_place = false) {
  if (TYPEOF(codes) != INTSXP) {
    stop("the allele codes should be an integer vector");
  }
  const R_xlen_t n = XLENGTH(codes);
  const int* x = INTEGER(codes);
  const int* l = lut.begin();
  const int n_lut = lut.size();
  const bool do_in_place = in_place && !ALTREP(codes) && !MAYBE_SHARED(codes);
  if (do_in_place) {
    for (R_xlen_t i = 0; i < n; i++) {
      const int code = x[i];
      if (code != NA_INTEGER && (code < 1 || code > n_lut)) {
        stop("invalid allele code");
      }
    }
  }
  // (in place, each code is read before it is written)
  IntegerVector out = do_in_place ? IntegerVector(codes) :
    IntegerVector(no_init(n));
  int* o = INTEGER(out);
  for (R_xlen_t i = 0; i < n; i++) {
    const int code = x[i];
    if (code == NA_INTEGER) {
      o[i] = NA_INTEGER;
    } else if (code >= 1 && code <= n_lut) {
      o[i] = l[code - 1];
    } else {
      stop("invalid allele code");
    }
  }
  if (levels.isNotNull()) {
    out.attr("levels") = levels;
    out.attr("class") = "factor";
  } else if (do_in_place) {
    // (the codes were made by encode_strings_cpp(), without attributes)
    out.attr("levels") = R_NilValue;
    out.attr("class") = R_NilValue;
  }
  return out;
}

/******************************************************************************/
