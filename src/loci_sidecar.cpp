// Readers of the sidecar files (see loci_sidecar.h for their format): the
// sparse index of a file, the lines of some keys, all the lines of a file,
// and the copy of the lines of some keys into a new file.
//
// To fetch a few keys from a large file, a sparse index records the key and
// the byte offset of every block-th line (sidecar_index()); a lookup then
// finds the last indexed line at or before the key, seeks there, and reads
// forward. The index is built once per session by R (see R/loci_sidecar.R),
// which keeps it in a cache.

#include "loci_sidecar.h"
#include <vector>
#include <algorithm>
#include <cstring>
#include <climits>

using namespace Rcpp;

// move a file to a byte offset (64-bit, so that files over 2 GB also work on
// Windows, where long has 32 bits)
inline int sidecar_seek(std::FILE* fp, int64_t offset) {
#ifdef _WIN32
  return _fseeki64(fp, (__int64) offset, SEEK_SET);
#else
  return fseeko(fp, (off_t) offset, SEEK_SET);
#endif
}

// A buffered reader of the lines of a sidecar file, which can move to the
// start of any line (given its byte offset). Lookups seek to a block of 1024
// lines (about 50 KB) and read a few lines from it, so after a seek the
// reader reads a small chunk (64 KB), doubling the size of each read while it
// keeps reading on (up to 1 MB, for streaming through the file); a seek to a
// line that is already in the buffer does not read the file again
class SidecarReader {
public:
  explicit SidecarReader(const std::string &filename)
    : filename(filename), buf(max_read), start(0), end(0), buf_offset(0),
      at_eof(false), read_size(max_read) {
    fp = std::fopen(filename.c_str(), "rb");
    if (fp == NULL) {
      stop("could not open the file " + filename);
    }
  }
  ~SidecarReader() {
    if (fp != NULL) {
      std::fclose(fp);
    }
  }
  // move to the line that starts at byte offset
  void seek(int64_t offset) {
    // (a line already in the buffer)
    if ((offset >= buf_offset) && (offset < buf_offset + (int64_t) end)) {
      start = offset - buf_offset;
      return;
    }
    if (sidecar_seek(fp, offset) != 0) {
      stop("error reading the file " + filename);
    }
    start = 0;
    end = 0;
    buf_offset = offset;
    at_eof = false;
    read_size = min_read;
  }
  // the next line (without its "\n", or "\r\n"; valid until the next call),
  // and the byte offset of its start in the file; false at the end of the
  // file
  bool next_line(const char* &line, size_t &len, int64_t &offset) {
    while (true) {
      const char* nl = static_cast<const char*>(
        std::memchr(buf.data() + start, '\n', end - start));
      if (nl != NULL) {
        line = buf.data() + start;
        len = nl - line;
        offset = buf_offset + start;
        start += len + 1;
        // (lines ended by "\r\n", e.g. in a sidecar edited on Windows, or
        // written there by writeLines())
        if ((len > 0) && (line[len - 1] == '\r')) {
          len--;
        }
        return true;
      }
      if (at_eof) {
        // our files always end with "\n": a last line without it is a sign
        // that the file was cut short (e.g. a full disk, or a copy that was
        // interrupted)
        if (start < end) {
          stop("the file " + filename + " is truncated (its last line does " +
               "not end with a newline)");
        }
        return false;
      }
      // move the incomplete line to the start of the buffer, and read more
      // (growing the buffer if a single line fills it)
      if (start > 0) {
        std::memmove(buf.data(), buf.data() + start, end - start);
        buf_offset += start;
        end -= start;
        start = 0;
      }
      if (end == buf.size()) {
        buf.resize(buf.size() * 2);
      }
      size_t n = std::fread(buf.data() + end, 1,
                            std::min(buf.size() - end, read_size), fp);
      read_size = std::min(read_size * 2, (size_t) max_read);
      if (n == 0) {
        if (std::ferror(fp)) {
          stop("error reading the file " + filename);
        }
        at_eof = true;
      }
      end += n;
    }
  }
  // read the first line, and stop if it is not the expected header
  void check_header(const std::string &header) {
    const char* line;
    size_t len;
    int64_t offset;
    if (!next_line(line, len, offset) ||
        (len != header.size()) ||
        (std::memcmp(line, header.data(), len) != 0)) {
      stop("the file " + filename + " is not a sidecar file of tidypopgen " +
           "of the expected type (its first line is not the expected header)");
    }
  }

private:
  static const size_t min_read = 1 << 16;
  static const size_t max_read = 1 << 20;
  std::string filename;
  std::FILE* fp;
  std::vector<char> buf;
  size_t start; // the start of the unread data in buf
  size_t end; // the end of the data in buf
  int64_t buf_offset; // the offset in the file of buf[0]
  bool at_eof;
  size_t read_size; // the size of the next read
};

// the integer key of a line (its first field), stopping if it is not a
// positive integer
inline int parse_key(const char* line, size_t len, const std::string &path) {
  size_t i = 0;
  int64_t key = 0;
  while ((i < len) && (line[i] >= '0') && (line[i] <= '9') &&
         (key <= INT_MAX)) {
    key = key * 10 + (line[i] - '0');
    i++;
  }
  if ((i == 0) || (key < 1) || (key > INT_MAX) ||
      ((i < len) && (line[i] != '\t'))) {
    stop("the file " + path + " has a line whose first field is not a " +
         "positive integer key");
  }
  return (int) key;
}

/**
 * @brief A cursor over the keyed lines of a sidecar file
 * @details The two ways the readers move through a sidecar (see the top of
 *   loci_sidecar.h for its format), shared by sidecar_index(),
 *   sidecar_fetch(), sidecar_subset() and sidecar_gather():
 *   - next_keyed_line() reads the lines in order, checking that their keys
 *     are positive integers that strictly increase;
 *   - find() moves to the line of a key, seeking with the sparse index of
 *     the file to the last indexed line at or before the key if the cursor
 *     is before it (or has not started), then reading forward. Keys looked
 *     up in increasing order read each block of the file at most once.
 *   The current line (`line`, `len`, its byte `offset` and its `key`) is
 *   valid until the next move.
 */
class SidecarCursor {
public:
  const char* line; // the current line (not null terminated)
  size_t len; // its length
  int64_t offset; // the byte offset of its start in the file
  int key; // its key

  /**
   * @param reader the reader of the file (positioned after its header, for
   *   next_keyed_line())
   * @param path the file, named by errors
   */
  SidecarCursor(SidecarReader &reader, const std::string &path)
    : line(NULL), len(0), offset(0), key(0), reader(reader), path(path),
      previous(0), n_lines(0), started(false), at_end(false) {}

  /**
   * @brief Read the next line, in order, checking that its key is larger
   *   than that of the previous line
   * @param name_line whether the error of a key that does not increase
   *   names its line (as sidecar_index() does)
   * @return false at the end of the file
   */
  bool next_keyed_line(bool name_line = false) {
    if (!reader.next_line(line, len, offset)) {
      return false;
    }
    key = parse_key(line, len, path);
    n_lines++;
    if (key <= previous) {
      // (the header is line 1)
      stop("the keys of the file " + path + " are not strictly increasing" +
           (name_line ? " (line " + std::to_string(n_lines + 1) + ")" :
              std::string("")));
    }
    previous = key;
    return true;
  }

  /**
   * @brief Move to the line of a key, with the sparse index of the file
   * @details If the cursor has not started, or is before the indexed block
   *   of the key (the last indexed line at or before it), it seeks to that
   *   block; it then reads forward to the first line whose key is at least
   *   the key. Keys before the first indexed key are not found.
   * @param target the key to find
   * @param index_keys,index_offsets the sparse index (from sidecar_index())
   * @return whether the line of the key was found (it is then the current
   *   line)
   */
  bool find(int target, const IntegerVector &index_keys,
            const NumericVector &index_offsets) {
    // the block of the key: the last indexed line at or before it
    IntegerVector::const_iterator block = std::upper_bound(
      index_keys.begin(), index_keys.end(), target);
    if (block == index_keys.begin()) {
      return false;
    }
    size_t b = (block - index_keys.begin()) - 1;
    // seek to the block if the cursor is before it
    if (!started || (!at_end && (key < index_keys[b]))) {
      reader.seek((int64_t) index_offsets[b]);
      at_end = false;
      started = true;
      read_line();
    }
    while (!at_end && (key < target)) {
      read_line();
    }
    return !at_end && (key == target);
  }

  /**
   * @brief Start the lookups again (the next find() seeks to its block)
   */
  void restart() {
    started = false;
    at_end = false;
    key = 0;
  }

private:
  SidecarReader &reader;
  const std::string &path;
  int previous; // the key of the previous line (next_keyed_line())
  int64_t n_lines; // the number of lines read (next_keyed_line())
  bool started; // whether a lookup has moved the reader (find())
  bool at_end; // whether a lookup reached the end of the file (find())
  // read the next line for find(), parsing its key (in any order)
  void read_line() {
    if (reader.next_line(line, len, offset)) {
      key = parse_key(line, len, path);
    } else {
      at_end = true;
    }
  }
};

// an integer field (of length len), or NA for a missing value "."; it stops
// if the field is not an integer
inline int parse_int_field(const char* p, size_t len, const std::string &path) {
  if ((len == 0) || ((len == 1) && (p[0] == '.'))) {
    return NA_INTEGER;
  }
  size_t i = 0;
  bool negative = (p[0] == '-');
  if (negative) {
    i++;
  }
  int64_t x = 0;
  size_t first_digit = i;
  while ((i < len) && (p[i] >= '0') && (p[i] <= '9') && (x <= INT_MAX)) {
    x = x * 10 + (p[i] - '0');
    i++;
  }
  if ((i == first_digit) || (i != len) || (x > INT_MAX)) {
    stop("the file " + path + " has a value that is not an integer");
  }
  return (int) (negative ? -x : x);
}

// split a line into its first n_fields fields (1-based: field 1 is the key);
// missing fields (a line with fewer fields) get a NULL start
inline void split_fields(const char* line, size_t len, size_t n_fields,
                         std::vector<const char*> &starts,
                         std::vector<size_t> &lens) {
  const char* p = line;
  const char* line_end = line + len;
  for (size_t f = 1; f <= n_fields; f++) {
    if (p == NULL) {
      starts[f] = NULL;
      lens[f] = 0;
      continue;
    }
    const char* tab = static_cast<const char*>(
      std::memchr(p, '\t', line_end - p));
    starts[f] = p;
    lens[f] = (tab == NULL) ? (size_t) (line_end - p) : (size_t) (tab - p);
    p = (tab == NULL) ? NULL : tab + 1;
  }
}

// the columns requested from a sidecar file (fields, 1-based, with their
// types), to be filled for n items
struct SidecarColumns {
  std::vector<int> fields;
  std::vector<bool> is_int;
  std::vector<SEXP> cols;
  List out;
  size_t max_field;
  SidecarColumns(IntegerVector fields_r, CharacterVector types, size_t n)
    : out(fields_r.size()), max_field(1) {
    if (fields_r.size() != types.size()) {
      stop("fields and types must have the same length");
    }
    for (R_xlen_t j = 0; j < fields_r.size(); j++) {
      if ((fields_r[j] == NA_INTEGER) || (fields_r[j] < 1)) {
        stop("fields must be positive integers");
      }
      fields.push_back(fields_r[j]);
      max_field = std::max(max_field, (size_t) fields_r[j]);
      std::string type = as<std::string>(types[j]);
      if ((type != "integer") && (type != "character")) {
        stop("types must be 'integer' or 'character'");
      }
      is_int.push_back(type == "integer");
      if (is_int[j]) {
        out[j] = IntegerVector(n, NA_INTEGER);
      } else {
        CharacterVector col(n);
        for (size_t i = 0; i < n; i++) {
          SET_STRING_ELT(col, i, NA_STRING);
        }
        out[j] = col;
      }
      // (the columns are protected by out)
      cols.push_back(out[j]);
    }
  }
  // store the fields of a line as item i
  void set(size_t i, const std::vector<const char*> &starts,
           const std::vector<size_t> &lens, const std::string &path) {
    for (size_t j = 0; j < fields.size(); j++) {
      const char* p = starts[fields[j]];
      size_t len = lens[fields[j]];
      if (is_int[j]) {
        INTEGER(cols[j])[i] = (p == NULL) ? NA_INTEGER :
          parse_int_field(p, len, path);
      } else if ((p != NULL) && !((len == 1) && (p[0] == '.'))) {
        SET_STRING_ELT(cols[j], i, Rf_mkCharLen(p, len));
      }
    }
  }
  // copy item i_from to item i
  void copy(size_t i, size_t i_from) {
    for (size_t j = 0; j < fields.size(); j++) {
      if (is_int[j]) {
        INTEGER(cols[j])[i] = INTEGER(cols[j])[i_from];
      } else {
        SET_STRING_ELT(cols[j], i, STRING_ELT(cols[j], i_from));
      }
    }
  }
};

/******************************************************************************/

/**
 * @brief Build the sparse index of a sidecar file
 * @details It reads the file once, checking its header and that its keys are
 *   positive integers that strictly increase, and records the key and the byte
 *   offset of every block-th line (the first line of each block of lines).
 * @param path the file
 * @param header its expected first line
 * @param block the number of lines per block
 * @return a list with the `keys` and `offsets` (as doubles, which hold any
 *   offset of a file below 8 PB exactly) of the first line of each block,
 *   and `n`, the number of lines (without the header)
 */
// [[Rcpp::export]]
List sidecar_index(std::string path, std::string header, int block) {
  if (block < 1) {
    stop("block must be a positive integer");
  }
  SidecarReader reader(path);
  reader.check_header(header);
  SidecarCursor cursor(reader, path);
  std::vector<int> keys;
  std::vector<double> offsets;
  int64_t n = 0;
  // (the keys must strictly increase; an error names the line)
  while (cursor.next_keyed_line(true)) {
    if (n % block == 0) {
      keys.push_back(cursor.key);
      offsets.push_back((double) cursor.offset);
    }
    n++;
    if ((n & 0xFFFFF) == 0) {
      checkUserInterrupt();
    }
  }
  return List::create(_["keys"] = IntegerVector(keys.begin(), keys.end()),
                      _["offsets"] = NumericVector(offsets.begin(),
                                                   offsets.end()),
                      _["n"] = (double) n);
}

/******************************************************************************/

/**
 * @brief Fetch the lines of some keys from a sidecar file
 * @details The keys can be in any order, with repeats and NAs. They are looked
 *   up in increasing order, so that each block of the file is read at most
 *   once: for each key, if the reader is before the block of the key (the last
 *   indexed line at or before it), it seeks to the block, then reads forward
 *   to the key. Keys in increasing order (e.g. all the loci of a gen_tibble
 *   read from a VCF) are read in a single pass through the file.
 *
 *   Optionally, an integer field is compared with expected values (the
 *   positions of the loci in the gen_tibble, to check that the file belongs to
 *   it): NAs are equal to each other.
 * @param path the file
 * @param keys the keys to fetch
 * @param index_keys,index_offsets the sparse index (from sidecar_index())
 * @param fields the fields to return (1-based; field 1 is the key)
 * @param types the type of each field ("character" or "integer")
 * @param check_field the field to compare with check_values (0 for none)
 * @param check_values the expected value of check_field for each key
 * @return a list with a vector for each field (NA for keys that are not
 *   found, and for missing values "."), `found` (whether each key was
 *   found), `n_mismatch` (the number of keys whose check_field differs from
 *   check_values), and `first_mismatch` (the index, 1-based, of such a key,
 *   or NA) with the value of its check_field in the file
 *   (`first_mismatch_value`)
 */
// [[Rcpp::export]]
List sidecar_fetch(std::string path, IntegerVector keys,
                   IntegerVector index_keys, NumericVector index_offsets,
                   IntegerVector fields, CharacterVector types,
                   int check_field, IntegerVector check_values) {
  size_t n = keys.size();
  SidecarColumns columns(fields, types, n);
  LogicalVector found(n, false);
  bool check = (check_field > 0);
  if (check && ((size_t) check_values.size() != n)) {
    stop("check_values must have one value per key");
  }
  size_t n_split = std::max(columns.max_field, (size_t) check_field);
  std::vector<const char*> starts(n_split + 1);
  std::vector<size_t> lens(n_split + 1);

  // the keys to look up (not NA), in increasing order (sorting is skipped if
  // they already are)
  std::vector<int> order;
  order.reserve(n);
  bool sorted = true;
  for (size_t i = 0; i < n; i++) {
    if (keys[i] != NA_INTEGER) {
      if (!order.empty() && (keys[i] < keys[order.back()])) {
        sorted = false;
      }
      order.push_back(i);
    }
  }
  if (!sorted) {
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
      return keys[a] < keys[b];
    });
  }

  SidecarReader reader(path);
  // the lookups move through the file with the sparse index (see
  // SidecarCursor::find())
  SidecarCursor cursor(reader, path);

  double n_mismatch = 0;
  int first_mismatch = NA_INTEGER;
  int first_mismatch_value = NA_INTEGER;
  int previous_key = NA_INTEGER; // the previous key looked up
  int previous_i = -1; // its index
  int previous_value = NA_INTEGER; // the value of its check_field
  for (size_t k = 0; k < order.size(); k++) {
    size_t i = order[k];
    int key = keys[i];
    int value = NA_INTEGER; // the value of check_field in the file
    if ((previous_i >= 0) && (key == previous_key)) {
      // a repeated key: copy what we found for it
      if (found[previous_i]) {
        columns.copy(i, previous_i);
        found[i] = true;
        value = previous_value;
      }
    } else if (cursor.find(key, index_keys, index_offsets)) {
      // the line of the key
      split_fields(cursor.line, cursor.len, n_split, starts, lens);
      columns.set(i, starts, lens, path);
      found[i] = true;
      if (check) {
        value = (starts[check_field] == NULL) ? NA_INTEGER :
          parse_int_field(starts[check_field], lens[check_field], path);
      }
    }
    if (check && found[i] && (value != check_values[i])) {
      n_mismatch++;
      if ((first_mismatch == NA_INTEGER) || ((int) i + 1 < first_mismatch)) {
        first_mismatch = i + 1;
        first_mismatch_value = value;
      }
    }
    previous_key = key;
    previous_i = i;
    previous_value = value;
    if ((k & 0xFFFFF) == 0) {
      checkUserInterrupt();
    }
  }
  List res = columns.out;
  res.push_back(found, "found");
  res.push_back(n_mismatch, "n_mismatch");
  res.push_back(first_mismatch, "first_mismatch");
  res.push_back(first_mismatch_value, "first_mismatch_value");
  return res;
}

/******************************************************************************/

/**
 * @brief Read all the lines of a sidecar file
 * @param path the file
 * @param header its expected first line
 * @param fields the fields to return (1-based; field 1 is the key)
 * @param types the type of each field ("character" or "integer")
 * @param n the number of lines (without the header), e.g. from
 *   sidecar_index(), or -1 to count them first (with an extra pass through
 *   the file)
 * @return a list with a vector for each field
 */
// [[Rcpp::export]]
List sidecar_read(std::string path, std::string header, IntegerVector fields,
                  CharacterVector types, double n = -1) {
  const char* line;
  size_t len;
  int64_t offset;
  if (n < 0) {
    SidecarReader counter(path);
    counter.check_header(header);
    n = 0;
    while (counter.next_line(line, len, offset)) {
      n++;
    }
  }
  SidecarColumns columns(fields, types, (size_t) n);
  std::vector<const char*> starts(columns.max_field + 1);
  std::vector<size_t> lens(columns.max_field + 1);
  SidecarReader reader(path);
  reader.check_header(header);
  size_t i = 0;
  while (reader.next_line(line, len, offset)) {
    if (i >= (size_t) n) {
      stop("the file " + path + " has more lines than expected");
    }
    split_fields(line, len, columns.max_field, starts, lens);
    columns.set(i, starts, lens, path);
    i++;
    if ((i & 0xFFFFF) == 0) {
      checkUserInterrupt();
    }
  }
  if (i != (size_t) n) {
    stop("the file " + path + " has fewer lines than expected");
  }
  return columns.out;
}

/******************************************************************************/

/**
 * @brief Copy the lines of some keys of a sidecar file into a new file
 * @details This writes the sidecar of a new backing file (e.g. from
 *   gt_update_backingfile() or rbind()), with the lines of the loci that it
 *   keeps. The keys to keep are held in a bitset (one bit per possible key, so
 *   N/8 bytes), and the file is streamed once, in the order of its keys
 *   (whatever the order of the loci in the gen_tibble). The new file is
 *   removed if an error stops the copy.
 * @param path_in the sidecar to copy from
 * @param path_out the new sidecar
 * @param header the expected first line of path_in (copied to path_out)
 * @param keys the keys to keep (positive integers, in any order)
 * @return a list with `n_keys`, the number of distinct keys, and
 *   `n_written`, the number of lines written (fewer than n_keys if some keys
 *   are not in path_in)
 */
// [[Rcpp::export]]
List sidecar_subset(std::string path_in, std::string path_out,
                    std::string header, IntegerVector keys) {
  int max_key = 0;
  for (R_xlen_t i = 0; i < keys.size(); i++) {
    if ((keys[i] == NA_INTEGER) || (keys[i] < 1)) {
      stop("keys must be positive integers");
    }
    max_key = std::max(max_key, keys[i]);
  }
  SidecarReader reader(path_in);
  reader.check_header(header);
  SidecarCursor cursor(reader, path_in);
  SidecarWriter writer(path_out);
  writer.add(header);
  writer.end_line();
  double n_keys = 0;
  double n_written = 0;
  if (keys.size() == 0) {
    writer.finish();
    return List::create(_["n_keys"] = n_keys, _["n_written"] = n_written);
  }
  // use a bitset when max_key is dense relative to the number of keys; when
  // keys are sparse (e.g. a few loci with large keys), sort and deduplicate
  // the keys and stream-merge in O(k log k + lines) without allocating up to
  // 256 MB for the bitset
  const size_t n_in = static_cast<size_t>(keys.size());
  const size_t bitset_limit = 64 * std::max<size_t>(n_in, 1024);
  if (static_cast<size_t>(max_key) <= bitset_limit) {
    std::vector<uint64_t> keep((static_cast<size_t>(max_key) >> 6) + 1, 0);
    for (R_xlen_t i = 0; i < keys.size(); i++) {
      uint64_t bit = static_cast<uint64_t>(1) << (keys[i] & 63);
      uint64_t &word = keep[static_cast<size_t>(keys[i]) >> 6];
      if (!(word & bit)) {
        word |= bit;
        n_keys++;
      }
    }
    // (the keys must strictly increase)
    while (cursor.next_keyed_line()) {
      int key = cursor.key;
      // the keys increase, so there is nothing more to copy
      if (key > max_key) {
        break;
      }
      if ((keep[static_cast<size_t>(key) >> 6] >> (key & 63)) & 1) {
        writer.add(cursor.line, cursor.len);
        writer.end_line();
        n_written++;
      }
    }
  } else {
    std::vector<int> sorted_keys(keys.begin(), keys.end());
    std::sort(sorted_keys.begin(), sorted_keys.end());
    sorted_keys.erase(
      std::unique(sorted_keys.begin(), sorted_keys.end()),
      sorted_keys.end()
    );
    n_keys = static_cast<double>(sorted_keys.size());
    size_t pos = 0;
    while (cursor.next_keyed_line()) {
      int key = cursor.key;
      if (key > max_key) {
        break;
      }
      while (pos < sorted_keys.size() && sorted_keys[pos] < key) {
        pos++;
      }
      if (pos == sorted_keys.size()) {
        break;
      }
      if (sorted_keys[pos] == key) {
        writer.add(cursor.line, cursor.len);
        writer.end_line();
        n_written++;
        pos++;
        if (pos == sorted_keys.size()) {
          break;
        }
      }
    }
  }
  writer.finish();
  return List::create(_["n_keys"] = n_keys, _["n_written"] = n_written);
}

/******************************************************************************/

/**
 * @brief The integer codes of chromosomes, from R
 * @details The rule of chromosome_int_codes() (see loci_sidecar.h), for
 *   chromosome names held in R (e.g. by gt_merge_vcfs() and gt_concat_vcfs(),
 *   which match loci across files by the names of their chromosomes).
 * @param names the names of the chromosomes, unique and in order of first
 *   appearance ("." for a missing chromosome)
 * @return the code of each chromosome (NA for ".")
 */
// [[Rcpp::export]]
IntegerVector chromosome_int_codes_cpp(CharacterVector names) {
  auto name_of = [&](size_t k, const char* &start, size_t &len) {
    SEXP name = STRING_ELT(names, k);
    if (name == NA_STRING) {
      start = ".";
      len = 1;
    } else {
      start = CHAR(name);
      len = LENGTH(name);
    }
  };
  std::vector<int> codes = chromosome_int_codes(names.size(), name_of);
  return IntegerVector(codes.begin(), codes.end());
}

/******************************************************************************/

/**
 * @brief Write a chromosome sidecar from R
 * @param path the new sidecar
 * @param codes the code of each chromosome (as given by
 *   chromosome_int_codes_cpp(); chromosomes coded NA are left out)
 * @param names the name of each chromosome
 */
// [[Rcpp::export]]
void write_chromosome_sidecar_cpp(std::string path, IntegerVector codes,
                                  CharacterVector names) {
  if (codes.size() != names.size()) {
    stop("codes and names must have the same length");
  }
  std::vector<int> codes_cpp(codes.begin(), codes.end());
  auto name_of = [&](size_t k, const char* &start, size_t &len) {
    start = CHAR(STRING_ELT(names, k));
    len = LENGTH(STRING_ELT(names, k));
  };
  write_chromosome_sidecar(path, codes_cpp, name_of);
}

/******************************************************************************/

/**
 * @brief Gather the lines of some keys of a sidecar file, in a given order,
 *   with new keys
 * @details This builds the sidecars of gt_merge_vcfs() and gt_concat_vcfs():
 *   e.g. the loci of a VCF that create new sites are appended to a sidecar of
 *   the sites (keyed by site), and the sites that are kept are then gathered
 *   in the order of the merged loci, keyed 1..n. The output is in the order of
 *   `keys`, which need not be sorted: the keys are taken a chunk at a time,
 *   and the lines of each chunk are found in increasing order of key (as in
 *   sidecar_fetch(), seeking with the sparse index), kept in memory, and
 *   written in the order of the chunk. Memory is bounded by the chunk; when
 *   the keys are in nearly increasing order (as usual), each chunk reads its
 *   own part of the file, so the file is read about once.
 * @param path_in the sidecar to read
 * @param header its expected first line
 * @param index_keys,index_offsets the sparse index of path_in (from
 *   sidecar_index()); ignored if keys is empty. Keys in increasing order
 *   need no index (empty vectors): the file is then read once, in order
 * @param keys the keys to gather, in the order of the output (it stops if a
 *   key is not in path_in); empty for all the lines of path_in, in order
 * @param path_out the sidecar to write
 * @param first_new_key the new key of the first line written (the next lines
 *   get the next keys)
 * @param append whether to add the lines at the end of path_out (which must
 *   exist, with its header), rather than create it with the header
 * @param chunk_size the number of keys gathered at a time
 * @return the number of lines written
 */
// [[Rcpp::export]]
double sidecar_gather(std::string path_in, std::string header,
                      IntegerVector index_keys, NumericVector index_offsets,
                      IntegerVector keys, std::string path_out,
                      double first_new_key, bool append,
                      int chunk_size = 1048576) {
  if (chunk_size < 1) {
    stop("chunk_size must be a positive integer");
  }
  SidecarReader reader(path_in);
  reader.check_header(header);
  SidecarCursor cursor(reader, path_in);
  SidecarWriter writer(path_out, append);
  if (!append) {
    writer.add(header);
    writer.end_line();
  }
  int64_t new_key = (int64_t) first_new_key;
  // the part of the current line after its key (and its tab)
  auto rest_of_line = [&](const char* &start, size_t &rest_len) {
    const char* tab = static_cast<const char*>(
      std::memchr(cursor.line, '\t', cursor.len));
    start = (tab == NULL) ? cursor.line + cursor.len : tab + 1;
    rest_len = (cursor.line + cursor.len) - start;
  };

  // all the lines, in order (the keys must strictly increase)
  if (keys.size() == 0) {
    double n_written = 0;
    while (cursor.next_keyed_line()) {
      const char* start;
      size_t rest_len;
      rest_of_line(start, rest_len);
      writer.add_int(new_key++);
      writer.tab();
      writer.add(start, rest_len);
      writer.end_line();
      n_written++;
    }
    writer.finish();
    return n_written;
  }

  size_t n = keys.size();
  bool increasing = true;
  for (size_t i = 0; i < n; i++) {
    if ((keys[i] == NA_INTEGER) || (keys[i] < 1)) {
      stop("keys must be positive integers");
    }
    increasing = increasing && ((i == 0) || (keys[i] > keys[i - 1]));
  }

  // keys in increasing order, without an index (e.g. the loci of a VCF that
  // create new sites, see gt_merge_vcfs()): the file is read once, in order
  if (increasing && (index_keys.size() == 0)) {
    size_t i = 0;
    while ((i < n) && cursor.next_keyed_line()) {
      int key = cursor.key;
      if (key > keys[i]) {
        break;
      }
      if (key == keys[i]) {
        const char* start;
        size_t rest_len;
        rest_of_line(start, rest_len);
        writer.add_int(new_key++);
        writer.tab();
        writer.add(start, rest_len);
        writer.end_line();
        i++;
      }
    }
    if (i < n) {
      stop("the file " + path_in + " has no line for the key " +
           std::to_string(keys[i]));
    }
    writer.finish();
    return (double) n;
  }

  std::vector<std::pair<int, size_t> > chunk_keys;
  std::string arena; // the lines of the chunk (after their keys)
  std::vector<size_t> line_start;
  std::vector<size_t> line_len;
  for (size_t c0 = 0; c0 < n; c0 += chunk_size) {
    size_t c1 = std::min(n, c0 + (size_t) chunk_size);
    // the keys of the chunk, sorted, with their slot in the chunk
    chunk_keys.clear();
    for (size_t i = c0; i < c1; i++) {
      chunk_keys.push_back(std::make_pair((int) keys[i], i - c0));
    }
    std::sort(chunk_keys.begin(), chunk_keys.end());
    arena.clear();
    line_start.assign(c1 - c0, 0);
    line_len.assign(c1 - c0, 0);
    // the reader starts again from the block of the first key of the chunk
    cursor.restart();
    for (size_t j = 0; j < chunk_keys.size(); j++) {
      int key = chunk_keys[j].first;
      size_t slot = chunk_keys[j].second;
      if ((j > 0) && (key == chunk_keys[j - 1].first)) {
        // a repeated key: the same line
        line_start[slot] = line_start[chunk_keys[j - 1].second];
        line_len[slot] = line_len[chunk_keys[j - 1].second];
        continue;
      }
      if (!cursor.find(key, index_keys, index_offsets)) {
        stop("the file " + path_in + " has no line for the key " +
             std::to_string(key));
      }
      const char* start;
      size_t rest_len;
      rest_of_line(start, rest_len);
      line_start[slot] = arena.size();
      line_len[slot] = rest_len;
      arena.append(start, rest_len);
    }
    // write the lines of the chunk in their order, with their new keys
    for (size_t slot = 0; slot < c1 - c0; slot++) {
      writer.add_int(new_key++);
      writer.tab();
      writer.add(arena.data() + line_start[slot], line_len[slot]);
      writer.end_line();
    }
    checkUserInterrupt();
  }
  writer.finish();
  return (double) n;
}
