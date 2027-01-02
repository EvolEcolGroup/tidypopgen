/******************************************************************************/

#include <Rcpp.h>
#include <bigstatsr/BMCodeAcc.h>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

/******************************************************************************/

// RAII wrapper for buffered FILE* text output (4 MB buffer) so the file is
// always closed even on R errors or user interrupts.
class BufferedTextWriter {
public:
  BufferedTextWriter(const std::string& path, const char* mode)
    : path_(path), fp_(std::fopen(path.c_str(), mode)) {
    if (fp_ == nullptr) {
      stop("could not open the file " + path_);
    }
    buf_.reserve(flush_threshold_ + 65536);
  }

  ~BufferedTextWriter() {
    if (fp_ != nullptr) {
      std::fclose(fp_);
    }
  }

  inline void append(const char* s, size_t len) {
    if (len > 0) {
      buf_.insert(buf_.end(), s, s + len);
    }
  }

  inline void append(const std::string& s) {
    append(s.data(), s.size());
  }

  inline void append_char(char c) {
    buf_.push_back(c);
  }

  inline void append_int64(int64_t val) {
    char tmp[24];
    char* p = tmp + sizeof(tmp);
    uint64_t u;
    bool neg = val < 0;
    if (neg) {
      u = static_cast<uint64_t>(-(val + 1)) + 1ULL;
    } else {
      u = static_cast<uint64_t>(val);
    }
    do {
      *--p = static_cast<char>('0' + (u % 10));
      u /= 10;
    } while (u > 0);
    if (neg) *--p = '-';
    append(p, static_cast<size_t>((tmp + sizeof(tmp)) - p));
  }

  inline void maybe_flush() {
    if (buf_.size() >= flush_threshold_) {
      flush();
    }
  }

  void flush() {
    if (!buf_.empty()) {
      size_t written = std::fwrite(buf_.data(), 1, buf_.size(), fp_);
      if (written != buf_.size()) {
        stop("error when writing to the file " + path_);
      }
      buf_.clear();
    }
  }

  void close() {
    flush();
    if (fp_ != nullptr) {
      int rc = std::fclose(fp_);
      fp_ = nullptr;
      if (rc != 0) {
        stop("error when writing to the file " + path_);
      }
    }
  }

private:
  static const size_t flush_threshold_ = 1u << 22; // 4 MB
  std::string path_;
  std::FILE* fp_;
  std::vector<char> buf_;
};

// Helper to convert an element of a character vector into a std::string (NA
// is converted to "NA", as it would be by paste() in R)
inline std::string as_string_na(const CharacterVector& x, R_xlen_t i) {
  if (CharacterVector::is_na(x[i])) {
    return "NA";
  }
  return std::string(CHAR(STRING_ELT(x, i)));
}

// Helper to convert a character vector into a vector of std::string
inline std::vector<std::string> as_string_vector(const CharacterVector& x) {
  std::vector<std::string> res(x.size());
  for (R_xlen_t i = 0; i < x.size(); i++) {
    res[i] = as_string_na(x, i);
  }
  return res;
}

// Zero-copy append of an R character element (NA -> "NA")
inline void append_sexp_char_na(BufferedTextWriter& out, SEXP vec,
                                R_xlen_t idx) {
  SEXP s = STRING_ELT(vec, idx);
  if (s == NA_STRING) {
    out.append("NA", 2);
  } else {
    out.append(CHAR(s), static_cast<size_t>(LENGTH(s)));
  }
}

// Zero-copy append of an arbitrary VCF metadata column element (NA -> ".")
inline void append_vcf_field(BufferedTextWriter& out, SEXP col, SEXP levels,
                             int type, bool is_fac, R_xlen_t idx) {
  if (is_fac) {
    int code = INTEGER(col)[idx];
    if (code == NA_INTEGER || code < 1 || code > Rf_length(levels)) {
      out.append_char('.');
    } else {
      SEXP s = STRING_ELT(levels, code - 1);
      if (s == NA_STRING) {
        out.append_char('.');
      } else {
        out.append(CHAR(s), static_cast<size_t>(LENGTH(s)));
      }
    }
  } else if (type == STRSXP) {
    SEXP s = STRING_ELT(col, idx);
    if (s == NA_STRING) {
      out.append_char('.');
    } else {
      out.append(CHAR(s), static_cast<size_t>(LENGTH(s)));
    }
  } else if (type == INTSXP) {
    int v = INTEGER(col)[idx];
    if (v == NA_INTEGER) {
      out.append_char('.');
    } else {
      out.append_int64(static_cast<int64_t>(v));
    }
  } else if (type == REALSXP) {
    double v = REAL(col)[idx];
    if (ISNAN(v)) {
      out.append_char('.');
    } else if (std::isfinite(v) && v == std::floor(v) &&
               std::fabs(v) < 9007199254740992.0) {
      out.append_int64(static_cast<int64_t>(v));
    } else {
      char tmp[64];
      int n = std::snprintf(tmp, sizeof(tmp), "%.15g", v);
      if (n > 0) {
        out.append(tmp, static_cast<size_t>(
          std::min<int>(n, static_cast<int>(sizeof(tmp) - 1))));
      }
    }
  } else if (type == LGLSXP) {
    int v = LOGICAL(col)[idx];
    if (v == NA_LOGICAL) {
      out.append_char('.');
    } else if (v) {
      out.append("TRUE", 4);
    } else {
      out.append("FALSE", 5);
    }
  } else {
    stop("unsupported VCF metadata column type");
  }
}

/******************************************************************************/

/**
 * @brief Convert 1-based R indices into 0-based indices, checking their
 *   bounds
 * @details The writers index the raw bytes of the FBM directly, so an index
 *   that is NA, below 1 or above the size of the FBM would read outside it
 *   (or the wrong locus): this stops with an error instead.
 * @param ind the (1-based) rows or columns of the FBM
 * @param n_max the number of rows or columns of the FBM
 * @param what the name of the argument, for the error ("rowInd" or
 *   "colInd")
 * @return the 0-based indices
 */
inline std::vector<size_t> zero_based_indices(const IntegerVector& ind,
                                              size_t n_max,
                                              const std::string& what) {
  std::vector<size_t> res(ind.size());
  for (R_xlen_t i = 0; i < ind.size(); i++) {
    if ((ind[i] == NA_INTEGER) || (ind[i] < 1) || ((size_t) ind[i] > n_max)) {
      stop("'" + what + "' is out of the bounds of the FBM");
    }
    res[i] = ind[i] - 1;
  }
  return res;
}

/******************************************************************************/

/**
 * @brief Write the genotypes of a FBM.code256 to a text file, one line per
 *   locus
 * @details The genotypes are taken from the raw bytes of the FBM, and each
 *   byte is written as the corresponding element of `lut` (a vector of 256
 *   strings, built in R by decoding code256, so that the same function can
 *   write any text format). Each line starts with the matching element of
 *   `prefix` (if `prefix` is not empty), and the genotypes are separated by
 *   `sep`. Lines are appended to `file` (which is opened in text mode, as
 *   done by utils::write.table()).
 *
 *   Individuals can also use different sets of strings (e.g. to write the
 *   haploid genotypes of males on the X chromosome): `lut` then holds 256
 *   strings for each set, and `indiv_lut` gives the (0-based) set of each
 *   individual. Used by gt_as_vcf() and gt_as_geno_lea().
 * @param BM the FBM.code256
 * @param rowInd the (1-based) rows of the FBM (individuals) to write (an
 *   error if any is outside the FBM)
 * @param colInd the (1-based) columns of the FBM (loci) to write (an error
 *   if any is outside the FBM)
 * @param lut a vector of 256 strings for each set (one for each raw value)
 * @param prefix a vector of strings to start each line (one per locus), or
 *   an empty vector
 * @param sep the separator between genotypes
 * @param file the file to append to
 * @param indiv_lut the set of strings of each individual, or an empty vector
 *   (all individuals use the first set)
 * @param flag an empty vector, or a logical for each string of `lut`
 * @return the number of genotypes written with a string that is flagged
 */
// [[Rcpp::export]]
double gt_write_text_by_locus(Environment BM,
                              const IntegerVector& rowInd,
                              const IntegerVector& colInd,
                              const CharacterVector& lut,
                              const CharacterVector& prefix,
                              const std::string& sep,
                              const std::string& file,
                              const IntegerVector& indiv_lut =
                                IntegerVector::create(),
                              const LogicalVector& flag =
                                LogicalVector::create()) {
  XPtr<FBM> xpBM = BM["address"];
  const unsigned char* fbm_ptr =
    static_cast<const unsigned char*>(xpBM->matrix());
  size_t n_fbm = xpBM->nrow(); // number of rows in the full FBM

  size_t n = rowInd.size(); // number of individuals to write
  size_t m = colInd.size(); // number of loci to write
  bool has_prefix = prefix.size() > 0;
  if ((lut.size() == 0) || (lut.size() % 256 != 0)) {
    stop("'lut' should have 256 elements for each set of strings");
  }
  size_t n_sets = lut.size() / 256;
  bool by_indiv = indiv_lut.size() > 0;
  if (by_indiv && ((size_t) indiv_lut.size() != n)) {
    stop("'indiv_lut' should have one element per individual");
  }
  if (has_prefix && ((size_t) prefix.size() != m)) {
    stop("'prefix' should have one element per locus");
  }
  bool has_flag = flag.size() > 0;
  if (has_flag && (flag.size() != lut.size())) {
    stop("'flag' should have one element per string of 'lut'");
  }
  std::vector<std::string> lut_str = as_string_vector(lut);
  std::vector<std::string> lut_sep(lut_str.size());
  for (size_t k = 0; k < lut_str.size(); k++) {
    lut_sep[k] = sep + lut_str[k];
  }
  // convert the rows and columns to 0-based indices once (checking that
  // they are within the FBM), and find the offset of the set of strings of
  // each individual in lut
  std::vector<size_t> rows = zero_based_indices(rowInd, n_fbm, "rowInd");
  std::vector<size_t> cols = zero_based_indices(colInd, xpBM->ncol(),
                                                "colInd");
  std::vector<size_t> lut_offset(n, 0);
  for (size_t i = 0; i < n; i++) {
    if (by_indiv) {
      if ((indiv_lut[i] == NA_INTEGER) || (indiv_lut[i] < 0) ||
          ((size_t) indiv_lut[i] >= n_sets)) {
        stop("'indiv_lut' should give sets of strings of 'lut'");
      }
      lut_offset[i] = 256 * (size_t) indiv_lut[i];
    }
  }
  std::vector<char> flag_vec(lut.size(), 0);
  if (has_flag) {
    for (R_xlen_t k = 0; k < flag.size(); k++) {
      flag_vec[k] = (flag[k] == TRUE);
    }
  }
  double n_flagged = 0;

  BufferedTextWriter out(file, "a");
  SEXP prefix_sexp = prefix;
  for (size_t j = 0; j < m; j++) {
    const unsigned char* col_ptr = fbm_ptr + n_fbm * cols[j];
    if (has_prefix) {
      append_sexp_char_na(out, prefix_sexp, static_cast<R_xlen_t>(j));
      if (has_flag) {
        for (size_t i = 0; i < n; i++) {
          size_t k = lut_offset[i] + col_ptr[rows[i]];
          out.append(lut_sep[k]);
          n_flagged += flag_vec[k];
        }
      } else {
        for (size_t i = 0; i < n; i++) {
          size_t k = lut_offset[i] + col_ptr[rows[i]];
          out.append(lut_sep[k]);
        }
      }
    } else if (n > 0) {
      size_t k0 = lut_offset[0] + col_ptr[rows[0]];
      out.append(lut_str[k0]);
      if (has_flag) n_flagged += flag_vec[k0];
      if (has_flag) {
        for (size_t i = 1; i < n; i++) {
          size_t k = lut_offset[i] + col_ptr[rows[i]];
          out.append(lut_sep[k]);
          n_flagged += flag_vec[k];
        }
      } else {
        for (size_t i = 1; i < n; i++) {
          size_t k = lut_offset[i] + col_ptr[rows[i]];
          out.append(lut_sep[k]);
        }
      }
    }
    out.append_char('\n');
    out.maybe_flush();
    if ((j % 10000) == 0) {
      Rcpp::checkUserInterrupt();
    }
  }
  out.close();
  return n_flagged;
}

/******************************************************************************/

// Direct VCF body writer: formats CHROM\tPOS\tID\tREF\tALT\t.\t.\tPR\tGT and
// tab-separated genotypes straight from R metadata columns and the FBM into a
// 4 MB output buffer without creating R prefix strings.
// [[Rcpp::export]]
double gt_write_vcf_chunk_cpp(Environment BM,
                              const IntegerVector& rowInd,
                              const IntegerVector& colInd,
                              const IntegerVector& lociIdx,
                              SEXP chrom,
                              SEXP pos,
                              SEXP id,
                              SEXP ref,
                              SEXP alt,
                              const CharacterVector& lut,
                              const std::string& file,
                              const IntegerVector& indiv_lut =
                                IntegerVector::create(),
                              const LogicalVector& flag =
                                LogicalVector::create()) {
  XPtr<FBM> xpBM = BM["address"];
  const unsigned char* fbm_ptr =
    static_cast<const unsigned char*>(xpBM->matrix());
  size_t n_fbm = xpBM->nrow();

  size_t n = rowInd.size();
  size_t m = colInd.size();
  if ((size_t) lociIdx.size() != m) {
    stop("'lociIdx' should have one element per locus");
  }
  if ((lut.size() == 0) || (lut.size() % 256 != 0)) {
    stop("'lut' should have 256 elements for each set of strings");
  }
  size_t n_sets = lut.size() / 256;
  bool by_indiv = indiv_lut.size() > 0;
  if (by_indiv && ((size_t) indiv_lut.size() != n)) {
    stop("'indiv_lut' should have one element per individual");
  }
  bool has_flag = flag.size() > 0;
  if (has_flag && (flag.size() != lut.size())) {
    stop("'flag' should have one element per string of 'lut'");
  }
  R_xlen_t n_meta = Rf_xlength(chrom);
  if (Rf_xlength(pos) != n_meta || Rf_xlength(id) != n_meta ||
      Rf_xlength(ref) != n_meta || Rf_xlength(alt) != n_meta) {
    stop("VCF metadata columns must have equal lengths");
  }

  std::vector<std::string> lut_raw = as_string_vector(lut);
  std::vector<std::string> lut_tab(lut_raw.size());
  for (size_t k = 0; k < lut_raw.size(); k++) {
    lut_tab[k] = "\t" + lut_raw[k];
  }
  std::vector<size_t> rows = zero_based_indices(rowInd, n_fbm, "rowInd");
  std::vector<size_t> cols = zero_based_indices(colInd, xpBM->ncol(),
                                                "colInd");
  std::vector<size_t> meta_idx = zero_based_indices(
    lociIdx, static_cast<size_t>(n_meta), "lociIdx");
  std::vector<size_t> lut_offset(n, 0);
  for (size_t i = 0; i < n; i++) {
    if (by_indiv) {
      if ((indiv_lut[i] == NA_INTEGER) || (indiv_lut[i] < 0) ||
          ((size_t) indiv_lut[i] >= n_sets)) {
        stop("'indiv_lut' should give sets of strings of 'lut'");
      }
      lut_offset[i] = 256 * (size_t) indiv_lut[i];
    }
  }
  std::vector<char> flag_vec(lut.size(), 0);
  if (has_flag) {
    for (R_xlen_t k = 0; k < flag.size(); k++) {
      flag_vec[k] = (flag[k] == TRUE);
    }
  }

  const bool chrom_fac = Rf_isFactor(chrom);
  const bool pos_fac = Rf_isFactor(pos);
  const bool id_fac = Rf_isFactor(id);
  const bool ref_fac = Rf_isFactor(ref);
  const bool alt_fac = Rf_isFactor(alt);
  SEXP chrom_lev = chrom_fac ? Rf_getAttrib(chrom, R_LevelsSymbol) : R_NilValue;
  SEXP pos_lev = pos_fac ? Rf_getAttrib(pos, R_LevelsSymbol) : R_NilValue;
  SEXP id_lev = id_fac ? Rf_getAttrib(id, R_LevelsSymbol) : R_NilValue;
  SEXP ref_lev = ref_fac ? Rf_getAttrib(ref, R_LevelsSymbol) : R_NilValue;
  SEXP alt_lev = alt_fac ? Rf_getAttrib(alt, R_LevelsSymbol) : R_NilValue;
  const int chrom_type = TYPEOF(chrom);
  const int pos_type = TYPEOF(pos);
  const int id_type = TYPEOF(id);
  const int ref_type = TYPEOF(ref);
  const int alt_type = TYPEOF(alt);

  double n_flagged = 0;
  BufferedTextWriter out(file, "a");
  static const char fixed_cols[] = "\t.\t.\tPR\tGT";
  const size_t fixed_len = sizeof(fixed_cols) - 1;

  for (size_t j = 0; j < m; j++) {
    const R_xlen_t mj = static_cast<R_xlen_t>(meta_idx[j]);
    append_vcf_field(out, chrom, chrom_lev, chrom_type, chrom_fac, mj);
    out.append_char('\t');
    append_vcf_field(out, pos, pos_lev, pos_type, pos_fac, mj);
    out.append_char('\t');
    append_vcf_field(out, id, id_lev, id_type, id_fac, mj);
    out.append_char('\t');
    append_vcf_field(out, ref, ref_lev, ref_type, ref_fac, mj);
    out.append_char('\t');
    append_vcf_field(out, alt, alt_lev, alt_type, alt_fac, mj);
    out.append(fixed_cols, fixed_len);

    const unsigned char* col_ptr = fbm_ptr + n_fbm * cols[j];
    if (has_flag) {
      for (size_t i = 0; i < n; i++) {
        size_t k = lut_offset[i] + col_ptr[rows[i]];
        out.append(lut_tab[k]);
        n_flagged += flag_vec[k];
      }
    } else {
      for (size_t i = 0; i < n; i++) {
        size_t k = lut_offset[i] + col_ptr[rows[i]];
        out.append(lut_tab[k]);
      }
    }
    out.append_char('\n');
    out.maybe_flush();
    if ((j % 10000) == 0) {
      Rcpp::checkUserInterrupt();
    }
  }
  out.close();
  return n_flagged;
}

/******************************************************************************/

/**
 * @brief Write the genotypes of a FBM.code256 to a text file, one line per
 *   individual
 * @details Each raw byte of the FBM is first mapped to a category with
 *   `byte_cat` (from 0 to n_cat - 1), and the genotype is written as the
 *   string in `lut` for that category. `lut` holds n_cat strings for each set
 *   of strings: if `locus_lut` is empty, all loci use the first set of
 *   strings; otherwise, `locus_lut` gives the (0-based) set of strings to use
 *   for each locus (this allows writing genotypes as alleles, e.g. "A G",
 *   with the alleles of each locus, without creating strings for every
 *   locus). Each line starts with the matching element of `prefix` (one per
 *   individual), and genotypes are separated by `sep`. Lines are appended to
 *   `file` (which is opened in text mode, as done by utils::write.table()).
 *   Used by gt_as_plink(type = "ped").
 *
 *   As the FBM is stored by column (locus), individuals are processed in
 *   blocks whose lines are built in memory (up to about `block_bytes`
 *   bytes), so that each block only needs a single pass through the FBM.
 * @param BM the FBM.code256
 * @param rowInd the (1-based) rows of the FBM (individuals) to write (an
 *   error if any is outside the FBM)
 * @param colInd the (1-based) columns of the FBM (loci) to write (an error
 *   if any is outside the FBM)
 * @param byte_cat a vector of 256 integers giving the category of each raw
 *   value
 * @param lut a vector of strings, with n_cat strings for each set (its
 *   length must be a positive multiple of n_cat)
 * @param n_cat the number of categories (positive)
 * @param locus_lut the set of strings used by each locus, or an empty vector
 * @param prefix a vector of strings to start each line (one per individual)
 * @param sep the separator between genotypes (and after the prefix)
 * @param file the file to append to
 * @param block_bytes the approximate memory (in bytes) used to store lines
 */
// [[Rcpp::export]]
void gt_write_text_by_indiv(Environment BM,
                            const IntegerVector& rowInd,
                            const IntegerVector& colInd,
                            const IntegerVector& byte_cat,
                            const CharacterVector& lut,
                            const int n_cat,
                            const IntegerVector& locus_lut,
                            const CharacterVector& prefix,
                            const std::string& sep,
                            const std::string& file,
                            const double block_bytes = 256e6) {
  XPtr<FBM> xpBM = BM["address"];
  const unsigned char* fbm_ptr =
    static_cast<const unsigned char*>(xpBM->matrix());
  size_t n_fbm = xpBM->nrow(); // number of rows in the full FBM

  size_t n = rowInd.size(); // number of individuals to write
  size_t m = colInd.size(); // number of loci to write
  bool by_locus = locus_lut.size() > 0;
  if (byte_cat.size() != 256) {
    stop("'byte_cat' should have 256 elements");
  }
  if (by_locus && ((size_t) locus_lut.size() != m)) {
    stop("'locus_lut' should have one element per locus");
  }
  if ((size_t) prefix.size() != n) {
    stop("'prefix' should have one element per individual");
  }
  // (lut holds n_cat strings for each set: a lut that is not a whole number
  // of sets would be read beyond its end)
  if (n_cat < 1) {
    stop("'n_cat' should be a positive integer");
  }
  if ((lut.size() == 0) || (lut.size() % n_cat != 0)) {
    stop("'lut' should have n_cat elements for each set of strings");
  }
  std::vector<std::string> lut_raw = as_string_vector(lut);
  std::vector<std::string> lut_sep(lut_raw.size());
  for (size_t k = 0; k < lut_raw.size(); k++) {
    lut_sep[k] = sep + lut_raw[k];
  }
  std::vector<std::string> prefix_str = as_string_vector(prefix);
  size_t n_sets = lut_sep.size() / n_cat;
  // the 0-based rows and columns (checking that they are within the FBM)
  std::vector<size_t> rows = zero_based_indices(rowInd, n_fbm, "rowInd");
  std::vector<size_t> cols = zero_based_indices(colInd, xpBM->ncol(),
                                                "colInd");
  // check that all categories and sets of strings are valid
  int bcat[256];
  for (int b = 0; b < 256; b++) {
    if ((byte_cat[b] < 0) || (byte_cat[b] >= n_cat)) {
      stop("'byte_cat' should be between 0 and n_cat - 1");
    }
    bcat[b] = byte_cat[b];
  }
  for (size_t j = 0; by_locus && (j < m); j++) {
    if ((locus_lut[j] < 0) || ((size_t) locus_lut[j] >= n_sets)) {
      stop("'locus_lut' refers to a set of strings that does not exist");
    }
  }

  // estimate the maximum length of a line, to decide how many individuals
  // to process at once
  size_t max_width = 0;
  for (size_t k = 0; k < lut_sep.size(); k++) {
    max_width = std::max(max_width, lut_sep[k].size());
  }
  double line_bytes = (double) m * max_width + 1;
  size_t block_n = std::max(1.0, std::floor(block_bytes / line_bytes));
  block_n = std::min(block_n, std::max(n, (size_t) 1));

  BufferedTextWriter out(file, "a");
  std::vector<std::string> lines(block_n);
  for (size_t first = 0; first < n; first += block_n) {
    size_t last = std::min(first + block_n, n);
    // start each line with the information on the individual
    for (size_t i = first; i < last; i++) {
      std::string& line = lines[i - first];
      line.clear();
      line.reserve(static_cast<size_t>(line_bytes) + prefix_str[i].size());
      line += prefix_str[i];
    }
    // move through the loci, adding the genotypes of the individuals in
    // this block (which are contiguous in the column of the FBM)
    for (size_t j = 0; j < m; j++) {
      const unsigned char* col_ptr = fbm_ptr + n_fbm * cols[j];
      const std::string* this_lut =
        &lut_sep[by_locus ? (size_t) n_cat * locus_lut[j] : 0];
      for (size_t i = first; i < last; i++) {
        lines[i - first] += this_lut[bcat[col_ptr[rows[i]]]];
      }
    }
    // write the lines of this block
    for (size_t i = first; i < last; i++) {
      out.append(lines[i - first]);
      out.append_char('\n');
      out.maybe_flush();
    }
    Rcpp::checkUserInterrupt();
  }
  out.close();
}

/******************************************************************************/

// Direct FBM-to-SNPbin bit-packing for gt_as_genlight(): packs raw FBM bytes
// directly into bits_two and bits_any (8 loci per byte, LSB first, matching
// R's packBits()) along with has_two, n_called, and per-individual 1-based
// NA.posi vectors in a single OpenMP pass.
// [[Rcpp::export]]
List gt_as_snpbin_cpp(Environment BM,
                      const IntegerVector& rowInd,
                      const IntegerVector& colInd,
                      int ncores = 1) {
  XPtr<FBM> xpBM = BM["address"];
  const unsigned char* fbm_ptr =
    static_cast<const unsigned char*>(xpBM->matrix());
  const size_t n_fbm = xpBM->nrow();
  const NumericVector code256 = BM["code256"];
  if (code256.size() != 256) {
    stop("FBM code256 must have 256 entries");
  }

  const size_t n = rowInd.size();
  const size_t m = colInd.size();
  const std::vector<size_t> rows = zero_based_indices(rowInd, n_fbm, "rowInd");
  const std::vector<size_t> cols = zero_based_indices(colInd, xpBM->ncol(),
                                                      "colInd");

  // Match storage.mode(geno) <- "integer" truncation semantics of R:
  // 0: missing (NA or out of 32-bit int range), 1: g <= 0, 2: g >= 1 & g != 2,
  // 3: g == 2
  uint8_t bclass[256];
  for (int b = 0; b < 256; b++) {
    double c = code256[b];
    if (ISNAN(c) || !std::isfinite(c) ||
        c <= static_cast<double>(INT_MIN) ||
        c > static_cast<double>(INT_MAX)) {
      bclass[b] = 0;
    } else {
      int g = static_cast<int>(c);
      if (g == 2) {
        bclass[b] = 3;
      } else if (g >= 1) {
        bclass[b] = 2;
      } else {
        bclass[b] = 1;
      }
    }
  }

  const size_t n_bytes = (m + 7) / 8;
  RawMatrix bits_two(n_bytes, n);
  RawMatrix bits_any(n_bytes, n);
  unsigned char* p_two = RAW(bits_two);
  unsigned char* p_any = RAW(bits_any);
  LogicalVector has_two(n, FALSE);
  NumericVector n_called(n, 0.0);
  int* p_has_two = LOGICAL(has_two);
  double* p_called = REAL(n_called);
  std::vector<std::vector<int>> na_vecs(n);

  if (n > 0 && m > 0) {
#ifdef _OPENMP
    const int n_threads = std::max(1, ncores);
#else
    (void) ncores;
#endif
    const std::ptrdiff_t n_p = static_cast<std::ptrdiff_t>(n);
#ifdef _OPENMP
#pragma omp parallel for num_threads(n_threads) schedule(dynamic, 16)
#endif
    for (std::ptrdiff_t ii = 0; ii < n_p; ii++) {
      const size_t i = static_cast<size_t>(ii);
      const size_t row_i = rows[i];
      unsigned char* dst_two = p_two + i * n_bytes;
      unsigned char* dst_any = p_any + i * n_bytes;
      std::vector<int>& na_i = na_vecs[i];
      bool found_two = false;
      size_t called_i = 0;

      for (size_t bi = 0; bi < n_bytes; bi++) {
        const size_t j0 = bi * 8;
        const size_t j_lim = std::min<size_t>(8, m - j0);
        unsigned char b_two = 0;
        unsigned char b_any = 0;
        for (size_t bit = 0; bit < j_lim; bit++) {
          const uint8_t cls =
            bclass[fbm_ptr[n_fbm * cols[j0 + bit] + row_i]];
          if (cls == 0) {
            na_i.push_back(static_cast<int>(j0 + bit + 1));
          } else {
            called_i++;
            if (cls >= 2) {
              b_any |= static_cast<unsigned char>(1u << bit);
              if (cls == 3) {
                b_two |= static_cast<unsigned char>(1u << bit);
                found_two = true;
              }
            }
          }
        }
        dst_two[bi] = b_two;
        dst_any[bi] = b_any;
      }
      p_has_two[i] = found_two ? TRUE : FALSE;
      p_called[i] = static_cast<double>(called_i);
    }
  }

  List na_posi(n);
  for (size_t i = 0; i < n; i++) {
    na_posi[i] = IntegerVector(na_vecs[i].begin(), na_vecs[i].end());
  }
  return List::create(
    _["bits_two"] = bits_two,
    _["bits_any"] = bits_any,
    _["has_two"] = has_two,
    _["n_called"] = n_called,
    _["na_posi"] = na_posi
  );
}

/******************************************************************************/

// Direct FBM-to-hierfstat column builder: decodes raw bytes through a 256-entry
// LUT (0 -> 11, 1 -> 12, 2 -> 22, NA -> NA_REAL) directly into the list of
// locus NumericVectors, checking for invalid fractional dosages only when
// code256 contains non-{0, 1, 2, NA} entries.
// [[Rcpp::export]]
List gt_as_hierfstat_cols_cpp(Environment BM,
                              const IntegerVector& rowInd,
                              const IntegerVector& colInd) {
  XPtr<FBM> xpBM = BM["address"];
  const unsigned char* fbm_ptr =
    static_cast<const unsigned char*>(xpBM->matrix());
  const size_t n_fbm = xpBM->nrow();
  const NumericVector code256 = BM["code256"];
  if (code256.size() != 256) {
    stop("FBM code256 must have 256 entries");
  }

  const size_t n = rowInd.size();
  const size_t m = colInd.size();
  const std::vector<size_t> rows = zero_based_indices(rowInd, n_fbm, "rowInd");
  const std::vector<size_t> cols = zero_based_indices(colInd, xpBM->ncol(),
                                                      "colInd");

  double lut[256];
  uint8_t bad_byte[256];
  bool any_bad_code = false;
  for (int b = 0; b < 256; b++) {
    double c = code256[b];
    if (ISNAN(c)) {
      lut[b] = NA_REAL;
      bad_byte[b] = 0;
    } else if (c == 0.0) {
      lut[b] = 11.0;
      bad_byte[b] = 0;
    } else if (c == 1.0) {
      lut[b] = 12.0;
      bad_byte[b] = 0;
    } else if (c == 2.0) {
      lut[b] = 22.0;
      bad_byte[b] = 0;
    } else {
      lut[b] = NA_REAL;
      bad_byte[b] = 1;
      any_bad_code = true;
    }
  }

  bool contig = (n > 0);
  for (size_t i = 1; i < n; i++) {
    if (rows[i] != rows[0] + i) {
      contig = false;
      break;
    }
  }

  List out(m);
  const size_t* p_rows = rows.data();
  for (size_t j = 0; j < m; j++) {
    const unsigned char* col_ptr = fbm_ptr + n_fbm * cols[j];
    NumericVector col_vec(no_init(n));
    double* dst = REAL(col_vec);
    if (any_bad_code) {
      uint8_t saw_bad = 0;
      if (contig) {
        const unsigned char* src = col_ptr + p_rows[0];
        for (size_t i = 0; i < n; i++) {
          unsigned char b = src[i];
          saw_bad |= bad_byte[b];
          dst[i] = lut[b];
        }
      } else {
        for (size_t i = 0; i < n; i++) {
          unsigned char b = col_ptr[p_rows[i]];
          saw_bad |= bad_byte[b];
          dst[i] = lut[b];
        }
      }
      if (saw_bad) {
        stop("gt_as_hierfstat() needs integer diploid genotype calls (0, 1, 2), "
             "not fractional dosages");
      }
    } else if (contig) {
      const unsigned char* src = col_ptr + p_rows[0];
      for (size_t i = 0; i < n; i++) {
        dst[i] = lut[src[i]];
      }
    } else {
      for (size_t i = 0; i < n; i++) {
        dst[i] = lut[col_ptr[p_rows[i]]];
      }
    }
    out[j] = col_vec;
    if ((j % 16384) == 0) {
      Rcpp::checkUserInterrupt();
    }
  }
  return out;
}

/******************************************************************************/
