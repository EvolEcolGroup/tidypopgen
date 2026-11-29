/******************************************************************************/

#include <Rcpp.h>
#include <bigstatsr/BMCodeAcc.h>
#include <fstream>
#include <string>
#include <vector>

using namespace Rcpp;

/******************************************************************************/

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

  std::ofstream out(file.c_str(), std::ios::out | std::ios::app);
  if (!out.is_open()) {
    stop("could not open the file " + file);
  }
  std::string line;
  for (size_t j = 0; j < m; j++) {
    // pointer to the start of the column of this locus in the FBM
    const unsigned char* col_ptr = fbm_ptr + n_fbm * cols[j];
    line.clear();
    if (has_prefix) {
      line += as_string_na(prefix, j);
    }
    for (size_t i = 0; i < n; i++) {
      // the first genotype only needs a separator after a prefix
      if ((i > 0) || has_prefix) {
        line += sep;
      }
      size_t k = lut_offset[i] + col_ptr[rows[i]];
      line += lut_str[k];
      n_flagged += flag_vec[k];
    }
    line += '\n';
    out.write(line.data(), line.size());
    // check for user interrupts every so often
    if ((j % 10000) == 0) {
      Rcpp::checkUserInterrupt();
    }
  }
  out.close();
  if (out.fail()) {
    stop("error when writing to the file " + file);
  }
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
  std::vector<std::string> lut_str = as_string_vector(lut);
  std::vector<std::string> prefix_str = as_string_vector(prefix);
  size_t n_sets = lut_str.size() / n_cat;
  // the 0-based rows and columns (checking that they are within the FBM)
  std::vector<size_t> rows = zero_based_indices(rowInd, n_fbm, "rowInd");
  std::vector<size_t> cols = zero_based_indices(colInd, xpBM->ncol(),
                                                "colInd");
  // check that all categories and sets of strings are valid
  for (int b = 0; b < 256; b++) {
    if ((byte_cat[b] < 0) || (byte_cat[b] >= n_cat)) {
      stop("'byte_cat' should be between 0 and n_cat - 1");
    }
  }
  for (size_t j = 0; by_locus && (j < m); j++) {
    if ((locus_lut[j] < 0) || ((size_t) locus_lut[j] >= n_sets)) {
      stop("'locus_lut' refers to a set of strings that does not exist");
    }
  }

  // estimate the maximum length of a line, to decide how many individuals
  // to process at once
  size_t max_width = 0;
  for (size_t k = 0; k < lut_str.size(); k++) {
    max_width = std::max(max_width, lut_str[k].size());
  }
  double line_bytes = (double) m * (sep.size() + max_width) + 1;
  size_t block_n = std::max(1.0, std::floor(block_bytes / line_bytes));
  block_n = std::min(block_n, std::max(n, (size_t) 1));

  std::ofstream out(file.c_str(), std::ios::out | std::ios::app);
  if (!out.is_open()) {
    stop("could not open the file " + file);
  }
  std::vector<std::string> lines(block_n);
  for (size_t first = 0; first < n; first += block_n) {
    size_t last = std::min(first + block_n, n);
    // start each line with the information on the individual
    for (size_t i = first; i < last; i++) {
      std::string& line = lines[i - first];
      line.clear();
      line.reserve(line_bytes + prefix_str[i].size());
      line += prefix_str[i];
    }
    // move through the loci, adding the genotypes of the individuals in
    // this block (which are contiguous in the column of the FBM)
    for (size_t j = 0; j < m; j++) {
      const unsigned char* col_ptr = fbm_ptr + n_fbm * cols[j];
      const std::string* this_lut =
        &lut_str[by_locus ? (size_t) n_cat * locus_lut[j] : 0];
      for (size_t i = first; i < last; i++) {
        std::string& line = lines[i - first];
        line += sep;
        line += this_lut[byte_cat[col_ptr[rows[i]]]];
      }
    }
    // write the lines of this block
    for (size_t i = first; i < last; i++) {
      std::string& line = lines[i - first];
      line += '\n';
      out.write(line.data(), line.size());
    }
    Rcpp::checkUserInterrupt();
  }
  out.close();
  if (out.fail()) {
    stop("error when writing to the file " + file);
  }
}

/******************************************************************************/
