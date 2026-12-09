#include <Rcpp.h>
#include <cstdlib>
#include <string>
#include <vector>
#include "line_reader.h"

using namespace Rcpp;

/******************************************************************************
 * Read a column of numbers from a text file, converting them with strtod()
 *
 * strtod() returns the nearest double to each decimal number. R's own
 * conversion (used by utils::read.table() and as.numeric()) and that of
 * data.table::fread() are not always correctly rounded: they convert through
 * an 80-bit long double and then round to a double, and for numbers that fall
 * almost exactly halfway between two doubles, this double rounding returns
 * the farther one. This happens to about 0.03% of the genetic positions of a
 * genetic map interpolated to 10 decimal places, so that genetic distances
 * read by R differ, in their last bit, from those read from the same file by
 * programs written in C or C++ (PLINK, selscan).
 *
 * The file (plain or gzipped) is read a chunk of lines at a time (see
 * LineReader in line_reader.h), without creating a string per line. Fields
 * are separated by runs of spaces and tabs (leading ones are skipped, as in
 * .snp files); blank lines are skipped, as by fread() and read.table(). A
 * field that is not a number as a whole (e.g. "NA"), or a line with fewer
 * fields than `column`, gives NA.
 ******************************************************************************/

namespace {

// whether a character separates the fields of a line (a carriage return,
// from CRLF line endings, is removed by LineReader, but is also skipped here)
inline bool is_field_sep(char c) {
  return (c == ' ') || (c == '\t') || (c == '\r') || (c == '\f') ||
    (c == '\v');
}

} // namespace

// [[Rcpp::export]]
NumericVector read_column_doubles_cpp(std::string filename, int column) {
  if (column == NA_INTEGER || column < 1) {
    stop("'column' should be a positive integer");
  }
  LineReader reader(filename, 1, 1 << 23, true);
  std::vector<char*> line_start;
  std::vector<size_t> line_len;
  std::vector<double> values;
  while (reader.next_chunk(line_start, line_len)) {
    for (size_t l = 0; l < line_start.size(); l++) {
      const char* p = line_start[l];
      const char* end = p + line_len[l];
      // find the field `column` of the line, counting the fields up to it
      int n_fields = 0;
      const char* field = NULL;
      const char* field_end = NULL;
      while (p < end) {
        while (p < end && is_field_sep(*p)) {
          p++;
        }
        if (p == end) {
          break;
        }
        const char* start = p;
        while (p < end && !is_field_sep(*p)) {
          p++;
        }
        n_fields++;
        if (n_fields == column) {
          field = start;
          field_end = p;
          break;
        }
      }
      // a blank line is not a row
      if (n_fields == 0) {
        continue;
      }
      if (field == NULL) {
        values.push_back(NA_REAL);
        continue;
      }
      // the field ends at a separator or at the '\0' that LineReader puts at
      // the end of each line, where strtod() stops: it must convert the
      // whole field (strtod() also accepts hexadecimal numbers, "inf" and
      // "nan", as R does)
      char* parsed_end = NULL;
      double x = std::strtod(field, &parsed_end);
      values.push_back(parsed_end == field_end ? x : NA_REAL);
    }
  }
  return wrap(values);
}
