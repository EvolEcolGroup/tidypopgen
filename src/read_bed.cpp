/******************************************************************************/

// read_bed_to_fbm() is adapted from readbina() in src/read-plink.cpp of the R
// package bigsnpr (https://github.com/privefl/bigsnpr), copyright (C) Florian
// Prive, released under the GNU General Public License version 3 (GPL-3).
// readbina() reads a PLINK .bed file into an FBM.code256 one locus at a time,
// on a single core; here the file is read in large chunks, each chunk is
// decoded in parallel (while the next chunk is read), the size of the file is
// checked before reading it, and all three bytes of its magic number are
// checked.

#include "packed2bit.h"
#include <fstream>
#include <string>

using namespace Rcpp;

/******************************************************************************/

/**
 * @brief Read a PLINK .bed file (SNP-major) into an FBM.code256, in parallel
 * @details The FBM has as many rows as individuals and as many columns as
 *   loci. The file must hold exactly the bytes of the magic number and of the
 *   loci (as PLINK requires): a smaller file is truncated, and a larger one
 *   does not match the .bim and .fam files (e.g. one of them is truncated).
 *   The caller (fbm_read_bed()) checks this before creating the FBM, so that
 *   a bad file leaves no backing file behind; the checks are repeated here in
 *   case the file changed in between. The records are then read and decoded
 *   by read_packed2bit_records() (see packed2bit.h), shared with the reader
 *   of packedancestrymap GENO files.
 * @param filename the .bed file
 * @param BM the FBM.code256 to fill
 * @param tab the code table (4 x 256, getCode() of bigsnpr)
 * @param n_threads the number of threads (at least 1)
 */
// [[Rcpp::export]]
void read_bed_to_fbm(std::string filename, Environment BM,
                     const RawMatrix& tab, int n_threads) {

  XPtr<FBM_RW> xpBM = BM["address_rw"];
  unsigned char* fbm = static_cast<unsigned char*>(xpBM->matrix());
  const std::size_t n = xpBM->nrow();  // individuals
  const std::size_t m = xpBM->ncol();  // loci
  const std::size_t bytes_per_locus = (n + 3) / 4;

  // the 4 bytes of the FBM for each value of a byte of the .bed (column b of
  // tab holds the codes of the 4 individuals of byte b)
  unsigned char lut[256][4];
  make_packed2bit_lut(tab, lut);
  if (n_threads < 1) {
    n_threads = 1;
  }

  std::ifstream bed(filename.c_str(), std::ios::in | std::ios::binary);
  if (!bed) {
    stop("could not open the .bed file " + filename);
  }
  // the size of the file must be that of the magic number and of the loci
  bed.seekg(0, std::ios::end);
  const unsigned long long file_size =
    static_cast<unsigned long long>(bed.tellg());
  const unsigned long long needed =
    3ULL + static_cast<unsigned long long>(m) * bytes_per_locus;
  if (file_size < needed) {
    stop("the .bed file " + filename + " is smaller than expected for the " +
         "number of individuals in the .fam file and of loci in the .bim " +
         "file; it might be truncated or corrupted");
  }
  if (file_size > needed) {
    stop("the .bed file " + filename + " is larger than expected for the " +
         "number of individuals in the .fam file and of loci in the .bim " +
         "file; the .bim or .fam file might be truncated, or the files " +
         "might not belong together");
  }
  bed.seekg(0, std::ios::beg);
  // magic number: 0x6C 0x1B, then 0x01 for a SNP-major file
  unsigned char magic[3];
  bed.read(reinterpret_cast<char*>(magic), 3);
  if (!bed || (magic[0] != 0x6C) || (magic[1] != 0x1B)) {
    stop("the file " + filename + " is not a PLINK .bed file (wrong magic " +
         "number)");
  }
  if (magic[2] != 0x01) {
    stop("the .bed file " + filename + " is in individual-major mode, which " +
         "is not supported; convert it to SNP-major mode with PLINK (e.g. " +
         "plink --bfile <prefix> --make-bed --out <new prefix>)");
  }

  // read and decode the loci, in parallel
  read_packed2bit_records(bed, ".bed file " + filename, n, m, bytes_per_locus,
                          lut, fbm, n_threads);
}

/******************************************************************************/
