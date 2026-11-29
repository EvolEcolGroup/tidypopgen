/******************************************************************************/

/**
 * @file packed2bit.h
 * @brief The reader shared by the SNP-major files of packed 2-bit genotypes:
 *   PLINK .bed files (read_bed.cpp) and packedancestrymap GENO files
 *   (read_packedancestry.cpp)
 *
 * @details Both formats hold one record per locus, with the genotypes of all
 * the individuals, 4 per byte (2 bits each); they differ only in the order
 * of the genotypes within a byte (the first individual in the lowest bits in
 * a .bed file, in the highest bits in a GENO file), in their header and in
 * the size of a record, which the callers handle. The order of the bits is
 * absorbed by the code table built in R (getCode() of bigsnpr for .bed files,
 * get_packedancestry_code() for GENO files), which gives the 4 bytes of the
 * FBM for each of the 256 values of a byte: each byte of a record is then
 * decoded with a lookup and a 4-byte copy.
 *
 * The reading is adapted from readbina() in src/read-plink.cpp of the R
 * package bigsnpr (https://github.com/privefl/bigsnpr), copyright (C) Florian
 * Prive, released under the GNU General Public License version 3 (GPL-3),
 * which reads a .bed file one locus at a time, on a single core: here the
 * file is read in large chunks, and each chunk is decoded in parallel while
 * the next one is read.
 */

#ifndef TIDYPOPGEN_PACKED2BIT_H
#define TIDYPOPGEN_PACKED2BIT_H

#include <bigstatsr/BMCodeAcc.h>
#include <fstream>
#include <string>
#include <vector>
#include <cstring>
#include <cstdint>
#include <algorithm>

/******************************************************************************/

/**
 * @brief Build the lookup table of a code table of packed 2-bit genotypes
 * @details Column b of the code table (4 rows, 256 columns, built in R)
 *   holds the 4 bytes of the FBM for the 4 genotypes packed in a byte of
 *   value b; the lookup table holds them as lut[b][0..3], so that a byte is
 *   decoded with a single 4-byte copy (the same table serves the
 *   transposition of TGENO files, which reads its bytes one by one).
 * @param tab the code table (stops with an error if it is not 4 x 256)
 * @param lut the lookup table to fill (256 x 4 bytes)
 */
inline void make_packed2bit_lut(const Rcpp::RawMatrix& tab,
                                unsigned char lut[256][4]) {
  if ((tab.nrow() != 4) || (tab.ncol() != 256)) {
    Rcpp::stop("the code table should have 4 rows and 256 columns");
  }
  for (int b = 0; b < 256; b++) {
    std::memcpy(lut[b], &tab(0, b), 4);
  }
}

/******************************************************************************/

/**
 * @brief Decode loci of a chunk of a SNP-major file of packed 2-bit
 *   genotypes into their columns of the FBM
 * @details This is the inner loop of the readers of .bed and GENO files:
 *   each byte of a record holds the genotypes of 4 individuals, decoded with
 *   a lookup and a 4-byte copy; the padding bits of the last byte of a
 *   record (and any padding bytes after it, as in GENO records of at least
 *   48 bytes) are ignored.
 * @param chunk the bytes of the chunk (whose first locus is chunk_j0)
 * @param chunk_j0 the (0-based) first locus of the chunk
 * @param j0,j1 the loci to decode, [j0, j1)
 * @param n the number of individuals (rows of the FBM)
 * @param bytes_per_locus the number of bytes of a record
 * @param lut the lookup table (see make_packed2bit_lut())
 * @param fbm the raw bytes of the FBM (column-major)
 */
static inline void decode_packed2bit_loci(const unsigned char* chunk,
                                          std::size_t chunk_j0,
                                          std::size_t j0, std::size_t j1,
                                          std::size_t n,
                                          std::size_t bytes_per_locus,
                                          const unsigned char (*lut)[4],
                                          unsigned char* fbm) {
  const std::size_t n_full = n / 4;         // bytes with 4 individuals
  const std::size_t extra = n - 4 * n_full; // individuals in the last byte
  for (std::size_t j = j0; j < j1; j++) {
    const unsigned char* src = chunk + (j - chunk_j0) * bytes_per_locus;
    unsigned char* dst = fbm + j * n;
    for (std::size_t k = 0; k < n_full; k++) {
      std::memcpy(dst + 4 * k, lut[src[k]], 4);
    }
    if (extra) {
      // (the padding bits of the last byte are ignored)
      std::memcpy(dst + 4 * n_full, lut[src[n_full]], extra);
    }
  }
}

/******************************************************************************/

/**
 * @brief Read the records of a SNP-major file of packed 2-bit genotypes into
 *   an FBM, in parallel
 * @details The file (positioned at its first record) is read in chunks of
 *   loci (of ~64MB); while the threads decode a chunk into the FBM, one of
 *   them reads the next chunk into a second buffer (and then joins the
 *   decoding), so that reading from the disk overlaps with decoding. The loci
 *   of a chunk are decoded in blocks (of ~1MB in the FBM), handed out to the
 *   threads in order, so that the FBM is written roughly from start to end.
 *   The callers check the size of the file first, so a short read is an
 *   error.
 * @param in the file, positioned at its first record
 * @param what the file named by the error of a short read (e.g. ".bed file
 *   foo.bed": "error reading the <what>")
 * @param n the number of individuals (rows of the FBM)
 * @param m the number of loci (records, and columns of the FBM)
 * @param bytes_per_locus the number of bytes of a record
 * @param lut the lookup table (see make_packed2bit_lut())
 * @param fbm the raw bytes of the FBM (column-major)
 * @param n_threads the number of threads
 */
inline void read_packed2bit_records(std::ifstream& in, const std::string& what,
                                    std::size_t n, std::size_t m,
                                    std::size_t bytes_per_locus,
                                    const unsigned char (*lut)[4],
                                    unsigned char* fbm, int n_threads) {
  // nothing to decode (with records of no bytes, from no individuals in a
  // .bed file, the size of the chunks below would divide by 0; bigstatsr can
  // not map the empty backing file of such an FBM, so this is only a guard)
  if ((m == 0) || (bytes_per_locus == 0)) {
    return;
  }
  // loci per chunk (~64MB of the file) and per block (~1MB of the FBM)
  const std::size_t chunk_loci = std::max<std::size_t>(
    1, std::min<std::size_t>(m, (64u << 20) / bytes_per_locus));
  const std::size_t block_loci =
    std::max<std::size_t>(1, (1u << 20) / std::max<std::size_t>(n, 1));
  const std::size_t n_chunks = (m + chunk_loci - 1) / chunk_loci;

  // two buffers: one being decoded, and one being read
  std::vector<unsigned char> buf[2];
  buf[0].resize(chunk_loci * bytes_per_locus);
  if (n_chunks > 1) {
    buf[1].resize(chunk_loci * bytes_per_locus);
  }

  // read chunk c into its buffer (returns false on a short read)
  auto read_chunk = [&](std::size_t c) -> bool {
    std::size_t j0 = c * chunk_loci;
    std::size_t n_loci = std::min(chunk_loci, m - j0);
    std::vector<unsigned char>& b = buf[c & 1];
    in.read(reinterpret_cast<char*>(b.data()),
            static_cast<std::streamsize>(n_loci * bytes_per_locus));
    return static_cast<bool>(in);
  };

  if (!read_chunk(0)) {
    Rcpp::stop("error reading the " + what);
  }
  for (std::size_t c = 0; c < n_chunks; c++) {
    const std::size_t chunk_j0 = c * chunk_loci;
    const std::size_t chunk_j1 = std::min(m, chunk_j0 + chunk_loci);
    const std::size_t n_blocks =
      (chunk_j1 - chunk_j0 + block_loci - 1) / block_loci;
    const unsigned char* chunk = buf[c & 1].data();
    bool read_ok = true;
#pragma omp parallel num_threads(n_threads)
    {
      // one thread reads the next chunk (into the other buffer), and then
      // joins the others in decoding this one
#pragma omp single nowait
      {
        if (c + 1 < n_chunks) {
          read_ok = read_chunk(c + 1);
        }
      }
      // the blocks of this chunk, in order
#pragma omp for schedule(dynamic, 1)
      for (long blk = 0; blk < static_cast<long>(n_blocks); blk++) {
        std::size_t j0 = chunk_j0 + blk * block_loci;
        std::size_t j1 = std::min(chunk_j1, j0 + block_loci);
        decode_packed2bit_loci(chunk, chunk_j0, j0, j1, n, bytes_per_locus,
                               lut, fbm);
      }
    }
    if (!read_ok) {
      Rcpp::stop("error reading the " + what);
    }
    Rcpp::checkUserInterrupt();
  }
}

#endif // TIDYPOPGEN_PACKED2BIT_H
