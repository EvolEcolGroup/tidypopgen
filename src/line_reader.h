#ifndef TIDYPOPGEN_LINE_READER_H
#define TIDYPOPGEN_LINE_READER_H

// The reader of the lines of a text file (plain, gzipped, or bgzipped and
// decompressed in parallel) used by the VCF parser (vcf_parser_fast.cpp) and
// by the PLINK .ped reader (ped_to_fbm.cpp), a chunk of whole lines at a time,
// and a buffer of strings (StringBuffer) used by both to collect names

#include <Rcpp.h>
#include <vector>
#include <string>
#include <algorithm>
#include <cctype>
#include <cstring>
#include <cstdio>
#include <cstdint>
#include <zlib.h>

using Rcpp::stop;

// Strings stored one after the other in a single buffer, with the offset of
// the start of each (and of the end of the last). With tens of millions of
// loci names, this takes much less memory than a std::vector<std::string>
// (32 bytes per string, plus a separate allocation for strings longer than
// 15 characters, and copies of all of them whenever the vector grows)
struct StringBuffer {
  std::string chars;
  std::vector<size_t> starts;
  StringBuffer() { starts.push_back(0); }
  void reserve(size_t n_strings, size_t n_chars) {
    starts.reserve(n_strings + 1);
    chars.reserve(n_chars);
  }
  void push_back(const std::string &x) {
    chars.append(x);
    starts.push_back(chars.size());
  }
  void push_back(const char* x, size_t len) {
    chars.append(x, len);
    starts.push_back(chars.size());
  }
  size_t size() const { return starts.size() - 1; }
  // convert to an R character vector (freeing the buffer)
  Rcpp::CharacterVector to_r() {
    Rcpp::CharacterVector res(size());
    for (size_t i = 0; i < size(); i++) {
      SET_STRING_ELT(res, i, Rf_mkCharLen(chars.data() + starts[i],
                                          starts[i + 1] - starts[i]));
    }
    std::string().swap(chars);
    std::vector<size_t>().swap(starts);
    return res;
  }
};

// Function to check whether a file name ends in .gz (ignoring case)
inline bool is_gz_file(const std::string &filename) {
  if (filename.size() < 3) {
    return false;
  }
  std::string ext = filename.substr(filename.size() - 3);
  std::transform(ext.begin(), ext.end(), ext.begin(), ::tolower);
  return ext == ".gz";
}

// Function to check whether the first 18 bytes of a file are the header of a
// BGZF block (the blocked gzip format of bgzip and htslib, as checked by
// htslib): a gzip member with a 6-byte extra field "BC" holding the size of
// the block
inline bool is_bgzf_header(const unsigned char* h) {
  return (h[0] == 31) && (h[1] == 139) && (h[2] == 8) && ((h[3] & 4) != 0) &&
    (h[10] == 6) && (h[11] == 0) && (h[12] == 'B') && (h[13] == 'C') &&
    (h[14] == 2) && (h[15] == 0);
}

// Function to read a little-endian unsigned integer of n bytes
inline size_t read_le(const unsigned char* p, int n) {
  size_t x = 0;
  for (int i = n - 1; i >= 0; i--) {
    x = (x << 8) | p[i];
  }
  return x;
}

// Function to check whether a file starts with the two magic bytes of gzip
// (31, 139), as R's gzfile() does to decide whether to decompress a file
inline bool has_gz_magic(const std::string &filename) {
  std::FILE* f = std::fopen(filename.c_str(), "rb");
  if (f == NULL) {
    return false;
  }
  unsigned char magic[2];
  bool is_gz = (std::fread(magic, 1, 2, f) == 2) && (magic[0] == 31) &&
    (magic[1] == 139);
  std::fclose(f);
  return is_gz;
}

// The CRC32 of the blocks of a BGZF file is computed with PCLMULQDQ on x86
// processors that have it (compiled with GCC or clang)
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
#define TIDYPOPGEN_CRC32_PCLMUL 1
#include <immintrin.h>
#include <cpuid.h>
#endif

#ifdef TIDYPOPGEN_CRC32_PCLMUL
/**
 * @brief The CRC32 of gzip, with the carry-less multiplications of PCLMULQDQ
 * @details The folding algorithm of Gopal et al. (2009), as implemented by
 *   Intel for Chromium's zlib (crc32_simd.c, crc32_sse42_simd_()) and by the
 *   Linux kernel (crc32-pclmul_asm.S), whose constants (for the bit-reflected
 *   polynomial 0xEDB88320 of gzip) are used here. It computes the CRC32 of
 *   bytes 5 to 6 times as fast as zlib 1.3.1 (which took 12% of the cycles
 *   of reading a bgzipped VCF of phased genotypes). It is compiled for
 *   processors with PCLMULQDQ and SSE4.1 (all x86-64 processors since about
 *   2010), and only called on those (see crc32_has_pclmul()).
 * @references Gopal V, Ozturk E, Guilford J, Wolrich G, Feghali W, Dixon M,
 *   Karakoyunlu D (2009) Fast CRC computation for generic polynomials using
 *   PCLMULQDQ instruction. Intel white paper 323102.
 * @param buf the bytes
 * @param len their number (a multiple of 16, at least 64)
 * @param crc the complement of the CRC32 of the bytes before them (~0 for
 *   none)
 * @return the complement of the CRC32 of all the bytes
 */
__attribute__((target("pclmul,sse4.1")))
inline uint32_t crc32_pclmul_fold(const unsigned char* buf, size_t len,
                                  uint32_t crc) {
  const __m128i k1k2 = _mm_set_epi64x(0x01c6e41596LL, 0x0154442bd4LL);
  const __m128i k3k4 = _mm_set_epi64x(0x00ccaa009eLL, 0x01751997d0LL);
  const __m128i k5k0 = _mm_set_epi64x(0, 0x0163cd6124LL);
  const __m128i poly = _mm_set_epi64x(0x01f7011641LL, 0x01db710641LL);
  __m128i x0, x1, x2, x3, x4, x5, x6, x7, x8, y5, y6, y7, y8;
  x1 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x00));
  x2 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x10));
  x3 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x20));
  x4 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x30));
  x1 = _mm_xor_si128(x1, _mm_cvtsi32_si128((int) crc));
  x0 = k1k2;
  buf += 64;
  len -= 64;
  // fold 4 x 128 bits, 64 bytes at a time
  while (len >= 64) {
    x5 = _mm_clmulepi64_si128(x1, x0, 0x00);
    x6 = _mm_clmulepi64_si128(x2, x0, 0x00);
    x7 = _mm_clmulepi64_si128(x3, x0, 0x00);
    x8 = _mm_clmulepi64_si128(x4, x0, 0x00);
    x1 = _mm_clmulepi64_si128(x1, x0, 0x11);
    x2 = _mm_clmulepi64_si128(x2, x0, 0x11);
    x3 = _mm_clmulepi64_si128(x3, x0, 0x11);
    x4 = _mm_clmulepi64_si128(x4, x0, 0x11);
    y5 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x00));
    y6 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x10));
    y7 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x20));
    y8 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x30));
    x1 = _mm_xor_si128(_mm_xor_si128(x1, x5), y5);
    x2 = _mm_xor_si128(_mm_xor_si128(x2, x6), y6);
    x3 = _mm_xor_si128(_mm_xor_si128(x3, x7), y7);
    x4 = _mm_xor_si128(_mm_xor_si128(x4, x8), y8);
    buf += 64;
    len -= 64;
  }
  // fold them into 128 bits
  x0 = k3k4;
  x5 = _mm_clmulepi64_si128(x1, x0, 0x00);
  x1 = _mm_clmulepi64_si128(x1, x0, 0x11);
  x1 = _mm_xor_si128(_mm_xor_si128(x1, x2), x5);
  x5 = _mm_clmulepi64_si128(x1, x0, 0x00);
  x1 = _mm_clmulepi64_si128(x1, x0, 0x11);
  x1 = _mm_xor_si128(_mm_xor_si128(x1, x3), x5);
  x5 = _mm_clmulepi64_si128(x1, x0, 0x00);
  x1 = _mm_clmulepi64_si128(x1, x0, 0x11);
  x1 = _mm_xor_si128(_mm_xor_si128(x1, x4), x5);
  // fold the remaining blocks of 16 bytes
  while (len >= 16) {
    x2 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf));
    x5 = _mm_clmulepi64_si128(x1, x0, 0x00);
    x1 = _mm_clmulepi64_si128(x1, x0, 0x11);
    x1 = _mm_xor_si128(_mm_xor_si128(x1, x2), x5);
    buf += 16;
    len -= 16;
  }
  // fold 128 bits into 64
  x2 = _mm_clmulepi64_si128(x1, x0, 0x10);
  x3 = _mm_setr_epi32(~0, 0, ~0, 0);
  x1 = _mm_srli_si128(x1, 8);
  x1 = _mm_xor_si128(x1, x2);
  x0 = k5k0;
  x2 = _mm_srli_si128(x1, 4);
  x1 = _mm_and_si128(x1, x3);
  x1 = _mm_clmulepi64_si128(x1, x0, 0x00);
  x1 = _mm_xor_si128(x1, x2);
  // Barrett reduction to 32 bits
  x0 = poly;
  x2 = _mm_and_si128(x1, x3);
  x2 = _mm_clmulepi64_si128(x2, x0, 0x10);
  x2 = _mm_and_si128(x2, x3);
  x2 = _mm_clmulepi64_si128(x2, x0, 0x00);
  x1 = _mm_xor_si128(x1, x2);
  return (uint32_t) _mm_extract_epi32(x1, 1);
}

// whether the processor has PCLMULQDQ and SSE4.1 (checked once, with the
// CPUID instruction: bits 1 and 19 of ECX for its leaf 1)
inline bool crc32_has_pclmul() {
  static const bool has = []() {
    unsigned int eax, ebx, ecx, edx;
    if (__get_cpuid(1, &eax, &ebx, &ecx, &edx) == 0) {
      return false;
    }
    return ((ecx & (1u << 1)) != 0) && ((ecx & (1u << 19)) != 0);
  }();
  return has;
}
#endif

// The CRC32 (of gzip) of the len bytes of buf: with PCLMULQDQ (if the
// processor has it) for the largest multiple of 16 bytes, and with zlib for
// the rest (and on other processors)
inline uint32_t crc32_fast(const unsigned char* buf, size_t len) {
  uint32_t crc = 0;
#ifdef TIDYPOPGEN_CRC32_PCLMUL
  if ((len >= 64) && crc32_has_pclmul()) {
    size_t n = len & ~(size_t) 15;
    crc = ~crc32_pclmul_fold(buf, n, ~crc);
    buf += n;
    len -= n;
  }
#endif
  if (len > 0) {
    crc = (uint32_t) crc32(crc, buf, (uInt) len);
  }
  return crc;
}

/**
 * @brief A reader of the lines of a text file, a chunk at a time
 * @details The file is a VCF, or a PLINK .ped file, plain or gzipped. Each
 *   chunk holds whole lines, each ended by '\0' (written in place of the
 *   newline, and of a carriage return before it), so that they can be parsed
 *   as C strings. The lines of a chunk are valid until the next chunk is
 *   read. Files compressed with bgzip (BGZF, made of independent blocks of at
 *   most 64 KB) are read a batch of blocks at a time, and the blocks of a
 *   batch are decompressed in parallel (with n_threads threads); other
 *   gzipped files are decompressed sequentially with zlib.
 */
class LineReader {
public:
  /**
   * @param filename the file
   * @param n_threads the number of threads (positive)
   * @param chunk_bytes the size of a chunk (larger chunks hold more lines to
   *   parse in parallel)
   * @param sniff_gz with true (the default, used by all the readers), a file
   *   is read as gzipped if it starts with the gzip magic bytes, whatever its
   *   extension (as R's gzfile() does); with false, only if its name ends in
   *   .gz
   */
  LineReader(const std::string &filename, int n_threads,
             size_t chunk_bytes = 1 << 23, bool sniff_gz = true)
    : fp(NULL), gz(NULL), is_bgzf(false), n_threads(n_threads),
      chunk_bytes(chunk_bytes), buffer(chunk_bytes), carry_start(0),
      n_carry(0), at_eof(false) {
    // (a thread count that is not positive, e.g. NA, would make OpenMP
    // fail, or try to start a huge number of threads)
    if (n_threads < 1) {
      stop("'n_threads' should be a positive integer");
    }
    if (is_gz_file(filename) || (sniff_gz && has_gz_magic(filename))) {
      // check whether the file is in BGZF format
      fp = std::fopen(filename.c_str(), "rb");
      if (fp == NULL) {
        stop("Error opening gzipped file");
      }
      unsigned char header[18];
      is_bgzf = (std::fread(header, 1, 18, fp) == 18) &&
        is_bgzf_header(header);
      if (is_bgzf) {
        std::rewind(fp);
      } else {
        std::fclose(fp);
        fp = NULL;
        gz = gzopen(filename.c_str(), "rb");
        if (gz == NULL) {
          stop("Error opening gzipped file");
        }
        gzbuffer(gz, 1 << 20);
      }
    } else {
      fp = std::fopen(filename.c_str(), "rb");
      if (fp == NULL) {
        stop("Error opening file");
      }
    }
  }
  ~LineReader() {
    if (gz != NULL) {
      gzclose(gz);
    }
    if (fp != NULL) {
      std::fclose(fp);
    }
  }

  // read chunks of at least n bytes from now on (e.g. enough for several
  // records per thread when a VCF has many samples)
  void set_min_chunk_bytes(size_t n) {
    if (n > chunk_bytes) {
      chunk_bytes = n;
    }
  }

  // read the next chunk of lines, storing the start and length of each line;
  // returns false at the end of the file
  bool next_chunk(std::vector<char*> &line_start,
                  std::vector<size_t> &line_len) {
    line_start.clear();
    line_len.clear();
    // move the incomplete line left over from the previous chunk to the
    // start of the buffer
    if (n_carry > 0) {
      std::memmove(&buffer[0], &buffer[carry_start], n_carry);
    }
    // (BGZF grows buffer to the exact decompressed batch size in read_bgzf())
    if (!is_bgzf && (buffer.size() < chunk_bytes)) {
      buffer.resize(chunk_bytes);
    }
    size_t n_data = n_carry;
    n_carry = 0;
    // (the incomplete line carried over has no newline)
    newlines.clear();
    // read until the buffer holds at least one whole line (growing the
    // buffer if a line is longer than it) or the end of the file
    size_t last_newline = 0;
    bool found_newline = false;
    while (true) {
      if (!at_eof && is_bgzf) {
        // (at least 1 MB, if the buffer is already full of a long line)
        size_t min_bytes = (n_data < chunk_bytes) ? chunk_bytes - n_data :
          (1 << 20);
        n_data += read_bgzf(n_data, min_bytes);
      } else if (!at_eof && (n_data < buffer.size())) {
        size_t n_read = read(&buffer[n_data], buffer.size() - n_data);
        if (n_read == 0) {
          at_eof = true;
        }
        n_data += n_read;
      }
      // the last newline in the buffer (with BGZF, the newlines were found
      // while decompressing the blocks)
      if (is_bgzf) {
        if (!newlines.empty()) {
          last_newline = newlines.back();
          found_newline = true;
        }
      } else {
        for (size_t i = n_data; i > 0; i--) {
          if (buffer[i - 1] == '\n') {
            last_newline = i - 1;
            found_newline = true;
            break;
          }
        }
      }
      if (found_newline || at_eof) {
        break;
      }
      // grow the buffer once it is full of a line longer than it (a batch of
      // BGZF blocks grows the buffer as needed)
      if (!is_bgzf && (n_data == buffer.size())) {
        buffer.resize(buffer.size() * 2);
      }
    }
    if (n_data == 0) {
      return false;
    }
    // the end of the lines of this chunk: after the last newline, or (at the
    // end of the file) the end of the data, after which we add a '\0'
    size_t chunk_end;
    if (at_eof && (!found_newline || (last_newline + 1 < n_data))) {
      if (n_data == buffer.size()) {
        buffer.resize(buffer.size() + 1);
      }
      buffer[n_data] = '\n';
      chunk_end = n_data + 1;
      if (is_bgzf) {
        newlines.push_back(n_data);
      }
    } else {
      chunk_end = last_newline + 1;
      // keep the incomplete line for the next chunk
      carry_start = chunk_end;
      n_carry = n_data - chunk_end;
    }
    // split the lines, ending each with '\0' (with BGZF, at the newlines
    // found while decompressing the blocks, all before chunk_end; otherwise
    // looking for them here)
    char* p = &buffer[0];
    if (is_bgzf) {
      line_start.reserve(newlines.size());
      line_len.reserve(newlines.size());
      for (size_t k = 0; k < newlines.size(); k++) {
        char* newline = &buffer[0] + newlines[k];
        add_line(p, newline, line_start, line_len);
        p = newline + 1;
      }
    } else {
      char* end = &buffer[0] + chunk_end;
      while (p < end) {
        char* newline = static_cast<char*>(std::memchr(p, '\n', end - p));
        add_line(p, newline, line_start, line_len);
        p = newline + 1;
      }
    }
    return true;
  }

private:
  std::FILE* fp;
  gzFile gz;
  bool is_bgzf;
  int n_threads;
  size_t chunk_bytes;
  std::vector<char> buffer;
  size_t carry_start;
  size_t n_carry;
  bool at_eof;
  // BGZF blocks of the current batch (compressed), and the offset of the
  // uncompressed data of each in the batch
  std::vector<std::vector<unsigned char> > blocks;
  std::vector<size_t> block_offset;
  // (BGZF only) the offsets of the newlines in each block of the current
  // batch (found by the thread that decompressed it, while the block is in
  // its cache; offsets are < 65536), and the positions in the buffer of the
  // newlines of the chunk being read (in order)
  std::vector<std::vector<uint16_t> > block_newlines;
  std::vector<size_t> newlines;

  // add the line from p to its newline to the lines of a chunk, ending it
  // with '\0' (in place of the newline, and of a carriage return before it)
  static void add_line(char* p, char* newline, std::vector<char*> &line_start,
                       std::vector<size_t> &line_len) {
    *newline = '\0';
    size_t len = newline - p;
    // remove the carriage return of CRLF line endings
    if ((len > 0) && (p[len - 1] == '\r')) {
      len--;
      p[len] = '\0';
    }
    line_start.push_back(p);
    line_len.push_back(len);
  }

  // read the next BGZF block into block (returning false at the end of the
  // file), checking its header
  bool read_bgzf_block(std::vector<unsigned char> &block) {
    unsigned char header[18];
    size_t n_read = std::fread(header, 1, 18, fp);
    if (n_read == 0) {
      if (std::ferror(fp)) {
        stop("error reading the file");
      }
      return false;
    }
    if ((n_read < 18) || !is_bgzf_header(header)) {
      stop("the gzipped file is not a valid BGZF file (as made by bgzip)");
    }
    size_t block_size = read_le(header + 16, 2) + 1;
    if (block_size < 26) {
      stop("the gzipped file is not a valid BGZF file (as made by bgzip)");
    }
    block.resize(block_size);
    std::memcpy(&block[0], header, 18);
    if (std::fread(&block[18], 1, block_size - 18, fp) != block_size - 18) {
      stop("the BGZF file is truncated");
    }
    return true;
  }

  // read BGZF blocks with at least min_bytes of uncompressed data (or until
  // the end of the file), and decompress them in parallel, appending them to
  // the buffer at n_data; returns the number of bytes appended.
  // libdeflate (https://github.com/ebiggers/libdeflate; R packages can link
  // to the static library built by the CRAN package libdeflate, located
  // with system.file() in a configure script) is not used, to avoid a
  // dependency. In November 2026 (on a 3.4 GB VCF of 2.3 million variants
  // and 56 samples), it inflated BGZF blocks about 2.2 times as fast as
  // zlib and computed their CRC32 about 3.5 times as fast, which would have
  // saved about 3 s of 16.8 s on one core. Since the CRC32 is computed with
  // PCLMULQDQ (see crc32_fast(), as libdeflate computes it), libdeflate 1.23
  // (Ubuntu's) gave no gain on a large panel: inflating the blocks of chr19
  // of the 1000 Genomes high-coverage panel (3202 phased samples, GT only)
  // took 1.3% more cycles than with zlib 1.3.1 on one core (68.2e9 against
  // 67.3e9 for the whole gen_tibble() call, laptop, December 2026), despite
  // 36% fewer instructions. Most of such data comes from short overlapping
  // matches ("0|0\t" repeated), which both libraries copy byte by byte.
  // gensel (which shares this design) found two remedies, which together
  // cut its decompression cycles by about half on the same file: libdeflate
  // 1.27, which copies these matches a word at a time, and giving
  // libdeflate each block's 8-byte footer and some zero padding after the
  // deflate data (it decodes its last ~24 input bytes on a slow path, and
  // these held a quarter of each 64 KB block of such data). zlib's slow
  // path covers only its last 6 input bytes, so the padding does not help
  // it. Whether to use libdeflate here is left open (December 2026).
  // libdeflate only decompresses whole buffers of known size, which suits
  // BGZF blocks (their size is in their header, and the uncompressed size
  // in their footer), but not other gzipped files.
  size_t read_bgzf(size_t n_data, size_t min_bytes) {
    size_t n_blocks = 0;
    size_t total = 0;
    block_offset.assign(1, 0);
    while (total < min_bytes) {
      if (n_blocks == blocks.size()) {
        blocks.resize(n_blocks + 64);
      }
      if (!read_bgzf_block(blocks[n_blocks])) {
        at_eof = true;
        break;
      }
      // the uncompressed size of the block is in its last 4 bytes (at most
      // 64 KB; a larger size, from a corrupted block, would make us allocate
      // up to 4 GB before failing to decompress it)
      const std::vector<unsigned char> &block = blocks[n_blocks];
      size_t block_output_size = read_le(&block[block.size() - 4], 4);
      if (block_output_size > 65536) {
        stop("error decompressing the BGZF file (it may be corrupted)");
      }
      total += block_output_size;
      block_offset.push_back(total);
      n_blocks++;
    }
    if (n_blocks == 0) {
      return 0;
    }
    if (buffer.size() < n_data + total) {
      buffer.resize(n_data + total);
    }
    // decompress the blocks (raw deflate data between the 18-byte header
    // and the 8-byte footer, CRC32 and size), checking their CRC32, and
    // find the newlines of each (which a serial pass over the whole chunk
    // would do afterwards, from memory rather than from the cache)
    std::vector<char> block_ok(n_blocks, 1);
    if (block_newlines.size() < n_blocks) {
      block_newlines.resize(n_blocks);
    }
    char* out = (total > 0) ? (&buffer[0] + n_data) : NULL;
    auto inflate_one = [&](z_stream &zs, bool zs_ok, size_t i) {
      const std::vector<unsigned char> &block = blocks[i];
      size_t out_size = block_offset[i + 1] - block_offset[i];
      Bytef* this_out = (out_size > 0) ?
        reinterpret_cast<Bytef*>(out + block_offset[i]) : NULL;
      if (out_size > 0) {
        if (!zs_ok || (inflateReset(&zs) != Z_OK)) {
          block_ok[i] = 0;
          return;
        }
        zs.next_in = const_cast<Bytef*>(&block[18]);
        zs.avail_in = block.size() - 26;
        zs.next_out = this_out;
        zs.avail_out = out_size;
        if ((inflate(&zs, Z_FINISH) != Z_STREAM_END) ||
            (zs.avail_out != 0)) {
          block_ok[i] = 0;
          return;
        }
      }
      uint32_t crc = (out_size > 0) ? crc32_fast(this_out, out_size) : 0;
      if (crc != read_le(&block[block.size() - 8], 4)) {
        block_ok[i] = 0;
        return;
      }
      // the offsets of the newlines of the block (< 65536)
      std::vector<uint16_t> &nl = block_newlines[i];
      nl.clear();
      if (out_size == 0) {
        return;
      }
      const char* block_start = out + block_offset[i];
      const char* block_end = block_start + out_size;
      const char* q = block_start;
      while ((q < block_end) &&
             ((q = static_cast<const char*>(
               std::memchr(q, '\n', block_end - q))) != NULL)) {
        nl.push_back((uint16_t) (q - block_start));
        q++;
      }
    };
    if ((n_threads > 1) && (n_blocks > 1)) {
#pragma omp parallel num_threads(n_threads)
      {
        z_stream zs;
        std::memset(&zs, 0, sizeof(zs));
        bool zs_ok = (inflateInit2(&zs, -15) == Z_OK);
#pragma omp for schedule(dynamic, 4)
        for (long i = 0; i < (long) n_blocks; i++) {
          inflate_one(zs, zs_ok, (size_t) i);
        }
        if (zs_ok) {
          inflateEnd(&zs);
        }
      }
    } else {
      z_stream zs;
      std::memset(&zs, 0, sizeof(zs));
      bool zs_ok = (inflateInit2(&zs, -15) == Z_OK);
      for (size_t i = 0; i < n_blocks; i++) {
        inflate_one(zs, zs_ok, i);
      }
      if (zs_ok) {
        inflateEnd(&zs);
      }
    }
    for (size_t i = 0; i < n_blocks; i++) {
      if (!block_ok[i]) {
        stop("error decompressing the BGZF file (it may be corrupted)");
      }
    }
    // the positions of the newlines in the buffer, in order
    for (size_t i = 0; i < n_blocks; i++) {
      const std::vector<uint16_t> &nl = block_newlines[i];
      const size_t block_start = n_data + block_offset[i];
      for (size_t k = 0; k < nl.size(); k++) {
        newlines.push_back(block_start + nl[k]);
      }
    }
    return total;
  }

  // read n bytes into dest (fewer only at the end of the file), returning
  // the number of bytes read (0 at the end of the file)
  size_t read(char* dest, size_t n) {
    if (gz != NULL) {
      // gzread() reads at most INT_MAX bytes at a time (larger requests are
      // an error, and its length is an unsigned int), so a large buffer
      // (e.g. the chunks of a .ped file with millions of loci, read on many
      // threads) is filled 1 GB at a time, until it is full or the file ends
      const size_t max_gz_read = (size_t) 1 << 30;
      size_t n_total = 0;
      while (n_total < n) {
        unsigned int n_request =
          (unsigned int) std::min(n - n_total, max_gz_read);
        int n_read = gzread(gz, dest + n_total, n_request);
        if (n_read < 0) {
          int err;
          stop(std::string("error reading the gzipped file: ") +
            gzerror(gz, &err));
        }
        n_total += n_read;
        // gzread() reads fewer bytes than requested only at the end of the
        // file or on an error. If the file ends in the middle of a gzip
        // stream, it returns the data decompressed so far (not an error),
        // and gzerror() gives Z_BUF_ERROR, so a truncated file would be read
        // as a shorter one. From zlib 1.3.1.2, gzread() also returns the
        // data decompressed before any other error (e.g. a wrong CRC, which
        // gives Z_DATA_ERROR), rather than -1, so check the error code here
        if ((unsigned int) n_read < n_request) {
          int err;
          const char* msg = gzerror(gz, &err);
          if (err == Z_BUF_ERROR) {
            stop("the gzipped file is truncated (it ends in the middle of "
                   "a gzip stream)");
          }
          if (err != Z_OK) {
            stop(std::string("error reading the gzipped file: ") + msg);
          }
          break;
        }
      }
      return n_total;
    }
    size_t n_read = std::fread(dest, 1, n, fp);
    if ((n_read < n) && std::ferror(fp)) {
      stop("error reading the file");
    }
    return n_read;
  }
};

#endif // TIDYPOPGEN_LINE_READER_H
