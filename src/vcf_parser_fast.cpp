#include <Rcpp.h>
#include <vector>
#include <string>
#include <memory>
#include <utility>
#include <thread>
#include <algorithm>
#include <cctype>
#include <cstring>
#include <cstdlib>
#include <cerrno>
#include <climits>
#include <cstdint>
#include <zlib.h>
#ifdef __SSE2__
#include <emmintrin.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif
#include <bigstatsr/BMCodeAcc.h>
#include "loci_sidecar.h"
#include "line_reader.h"
#include "shared_helpers.h"

using namespace Rcpp;
using namespace std;


// Function to move a pointer from the start of a field to the start of the
// field n_fields further along a tab separated line (it returns NULL if the
// line has fewer fields)
inline const char* skip_fields(const char* p, size_t n_fields) {
  for (size_t i = 0; (i < n_fields) && (p != NULL); i++) {
    p = std::strchr(p, '\t');
    if (p != NULL) {
      p++;
    }
  }
  return p;
}

/**
 * @brief The number of variants after the first in which the ploidy of an
 *   individual is looked for
 * @details The ploidy of each individual comes from its genotype at the
 *   first variant; individuals whose genotype there gives no information on
 *   ploidy (missing, or haploid on a sex chromosome or mtDNA) get it from
 *   their first informative genotype in the next ploidy_search_variants
 *   variants (or else the largest ploidy of the other individuals, or 2).
 *   10,000 variants, so that e.g. the mtDNA at the start of a whole-genome
 *   VCF is skipped, while the search (during which the lines are read one
 *   at a time) stays short. The vcfR parser uses the same window
 *   (ploidy_search_variants in R/vcf_to_fbm_vcfR.R): change both together.
 */
const int ploidy_search_variants = 10000;

// Function to get the ploidy of a genotype (the number of alleles before the
// first ':' or tab), without splitting the line. A missing genotype "." gives
// no information on ploidy, so it returns 0
inline int genotype_ploidy(const char* p) {
  if ((*p == '\0') || (*p == '\t') || (*p == ':')) {
    return 0;
  }
  if ((p[0] == '.') && ((p[1] == ':') || (p[1] == '\t') || (p[1] == '\0'))) {
    return 0;
  }
  int n_alleles = 1;
  for (; (*p != ':') && (*p != '\t') && (*p != '\0'); p++) {
    // count the genotype delimiters (unphased or phased)
    if ((*p == '/') || (*p == '|')) {
      n_alleles++;
    }
  }
  return n_alleles;
}

/**
 * @brief Tell whether a chromosome is a sex chromosome or the mitochondrial
 *   genome
 * @details These are the chromosomes on which males (or females) are
 *   hemizygous, as recognised by tidypopgen (see
 *   chromosome_name_type_index() in R): "X", "Y", "Z", "W", "MT", "M" or
 *   "0M", in any case, after removing a prefix "chromosome_", "chr_",
 *   "chromosome" or "chr" (in any case, see chromosome_prefix_length() in
 *   loci_sidecar.h). Haploid genotypes on these chromosomes give no
 *   information on the ploidy of an individual (e.g. the X of a male). The
 *   name is compared in place, without a copy.
 * @param name the name of the chromosome (not null terminated)
 * @param len the length of the name
 * @return whether it is a sex chromosome or mtDNA
 */
inline bool is_hemizygous_chromosome(const char* name, size_t len) {
  // the name without its prefix
  const size_t prefix = chromosome_prefix_length(name, len);
  const char* s = name + prefix;
  const size_t n = len - prefix;
  if (n == 1) {
    // X, Y, Z, W or M
    const char c = (char) std::toupper((unsigned char) s[0]);
    return (c == 'X') || (c == 'Y') || (c == 'Z') || (c == 'W') ||
      (c == 'M');
  }
  if (n == 2) {
    // MT or 0M
    const char c0 = (char) std::toupper((unsigned char) s[0]);
    const char c1 = (char) std::toupper((unsigned char) s[1]);
    return ((c0 == 'M') && (c1 == 'T')) || ((c0 == '0') && (c1 == 'M'));
  }
  return false;
}


// The names of the chromosomes, in order of appearance, with a hash table to
// find the index of a name. The names are kept in a StringBuffer, and the
// hash table (open addressing, with linear probing) only holds their indices,
// so that nothing is allocated for each chromosome: with millions of
// chromosomes (e.g. RAD loci assembled de novo, one per locus), allocating
// (and then freeing) a std::string and a node of a std::unordered_map for
// each took much of the time (and memory) of reading the VCF
class ChromosomeTable {
public:
  StringBuffer names;
  ChromosomeTable() : slots(1 << 10, -1) {}
  // whether the name of chromosome k is the string name (of length len)
  bool is(int k, const char* name, size_t len) const {
    return (names.starts[k + 1] - names.starts[k] == len) &&
      (std::memcmp(names.chars.data() + names.starts[k], name, len) == 0);
  }
  // the index of the chromosome called name, adding it if it is new
  int find_or_add(const char* name, size_t len) {
    uint32_t h = hash(name, len);
    size_t mask = slots.size() - 1;
    size_t i = h & mask;
    while (slots[i] >= 0) {
      int k = slots[i];
      if ((hashes[k] == h) && is(k, name, len)) {
        return k;
      }
      i = (i + 1) & mask;
    }
    int k = names.size();
    names.push_back(name, len);
    hashes.push_back(h);
    slots[i] = k;
    // keep the table less than 70% full (so that probes stay short)
    if (10 * hashes.size() > 7 * slots.size()) {
      grow();
    }
    return k;
  }

private:
  std::vector<int> slots; // the chromosome in each slot (-1 if empty)
  std::vector<uint32_t> hashes; // the hash of the name of each chromosome
  // FNV-1a hash of a string, with the first round of the final mix of
  // MurmurHash3 (mix64(), so that all its bits, and so the slot, depend on
  // all the characters)
  static uint32_t hash(const char* s, size_t len) {
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < len; i++) {
      h = (h ^ (unsigned char) s[i]) * 1099511628211ULL;
    }
    return (uint32_t) mix64<1>(h);
  }
  // double the size of the hash table, and put back the chromosomes
  void grow() {
    slots.assign(slots.size() * 2, -1);
    size_t mask = slots.size() - 1;
    for (size_t k = 0; k < hashes.size(); k++) {
      size_t i = hashes[k] & mask;
      while (slots[i] >= 0) {
        i = (i + 1) & mask;
      }
      slots[i] = k;
    }
  }
};

/**
 * @brief Split a string by multiple delimiters into a vector of tokens
 * @details Consecutive delimiters are a single separator, and delimiters at
 *   the start or end of the string are ignored (so there are no empty
 *   tokens), unlike skip_fields(), for which each tab starts a new field. It
 *   is used for the header line with the sample names.
 * @param s the string
 * @param delimiters the characters that separate tokens
 * @return the tokens
 */
inline std::vector<std::string> split_line(const std::string &s,
                                           const std::string &delimiters) {
  std::vector<std::string> tokens;
  size_t start = s.find_first_not_of(delimiters), end = 0;

  while ((end = s.find_first_of(delimiters, start)) != std::string::npos) {
    tokens.push_back(s.substr(start, end - start));
    start = s.find_first_not_of(delimiters, end);
  }
  if (start != std::string::npos) {
    tokens.push_back(s.substr(start));
  }
  return tokens;
}

// Function to find the metadata of a locus (its first 5 fields: CHROM, POS,
// ID, REF and ALT) in a line of length len, without copying them: it stores
// the start and the length of each field, and returns false if the line has
// fewer than 5 fields. As when splitting the line on tabs, consecutive tabs
// are a single separator.
inline bool find_locus_meta(const char* line, size_t len,
                            const char** field_start,
                            size_t* field_len) {
  const char* p = line;
  const char* line_end = line + len;
  // skip leading tabs
  while ((p < line_end) && (*p == '\t')) {
    p++;
  }
  for (int i = 0; i < 5; i++) {
    if (p >= line_end) {
      return false;
    }
    const char* field_end = static_cast<const char*>(
      std::memchr(p, '\t', line_end - p));
    if (field_end == NULL) {
      field_end = line_end;
    }
    field_start[i] = p;
    field_len[i] = field_end - p;
    // move to the start of the next field
    p = field_end;
    while ((p < line_end) && (*p == '\t')) {
      p++;
    }
  }
  return true;
}

// Function to check whether a variant is a biallelic SNP (its REF and ALT
// alleles are a single character each), given the lengths of its first 5
// fields (as found by find_locus_meta()). Only these variants are read; the
// two passes of gt_merge_vcfs() use the same test, so that they number the
// SNPs of a file in the same way
inline bool is_biallelic_snp(const size_t* field_len) {
  return (field_len[3] == 1) && (field_len[4] == 1);
}

// Function to read a position (a 32 bit integer, as in std::stoi) from its
// field (of length len), stopping with an error if the field is not a number
// (e.g. "12junk", which would otherwise be read as 12)
// (parse_position_ok() is the same, without stopping: it returns whether
// the field is a valid position, so that it can be called from a parallel
// region)
inline bool parse_position_ok(const char* p, size_t len, int32_t &position) {
  // the usual case, a field of 1 to 9 digits (which can not overflow), is
  // read without strtol(), which is slower (it handles locales, bases and
  // white space)
  if ((len > 0) && (len < 10)) {
    int32_t value = 0;
    size_t i = 0;
    for (; i < len; i++) {
      unsigned int digit = (unsigned char) p[i] - '0';
      if (digit > 9) {
        break;
      }
      value = value * 10 + (int32_t) digit;
    }
    if (i == len) {
      position = value;
      return true;
    }
  }
  // any other field, as std::stoi would read it
  char* end;
  errno = 0;
  long value = std::strtol(p, &end, 10);
  if ((end == p) || (end != p + len) || (errno == ERANGE) ||
      (value > INT_MAX) || (value < INT_MIN)) {
    return false;
  }
  position = static_cast<int32_t>(value);
  return true;
}
inline int32_t parse_position(const char* p, size_t len) {
  int32_t position;
  if (!parse_position_ok(p, len, position)) {
    stop("the position of a variant is not a valid integer");
  }
  return position;
}

// the outcome of count_alt_alleles() and phased_genotype_bytes(). Any value
// other than GENOTYPES_OK is an error. The parallel loops over the lines of a
// chunk reduce the statuses of the lines with max(), which only tells
// whether the chunk has an error (GENOTYPES_OK must stay 0, below the
// others); the error reported is then that of the first bad line, found by
// parsing the lines again in order (stop_unphased_genotypes(),
// stop_phased_genotypes()), so the order of the other codes does not matter
enum GenotypeStatus {
  GENOTYPES_OK = 0,
  // the line has fewer genotypes than individuals
  TOO_FEW_GENOTYPES = 1,
  // a genotype is not valid for a biallelic SNP (e.g. "2/1", "a/1", "0/12",
  // or an empty field)
  INVALID_GENOTYPE = 2,
  // the FORMAT of the line does not start with GT
  NO_GT_FORMAT = 3,
  // (phased genotypes only) a genotype is unphased (with '/', e.g. "0/1",
  // "0/0" or "./.")
  UNPHASED_GENOTYPE = 4,
  // (phased genotypes only) a genotype is neither diploid nor haploid (e.g.
  // "0|1|1")
  NOT_DIPLOID = 5,
  // the line has more genotypes than individuals, or a tab after its last
  // genotype (an empty field)
  TOO_MANY_GENOTYPES = 6,
  // a genotype has more alleles than the ploidy of its individual
  EXCEEDS_INDIV_PLOIDY = 7
};

// the provisional value of a haploid ALT allele, stored by
// count_alt_alleles() before the ploidies are known (no genotype has that
// many alleles)
const unsigned char haploid_alt_provisional = 254;

/**
 * @brief Find the genotype of the first individual of a variant line
 * @details The prologue shared by count_alt_alleles() and
 *   phased_genotype_bytes(): it skips the 8 fields before FORMAT, checks that
 *   FORMAT starts with GT (the genotype must be the first value of each
 *   sample, as the VCF specification requires), and moves to the start of
 *   the 10th field, the genotype of the first individual (NULL if the line
 *   has no 10th field, which the callers report as too few genotypes). It
 *   runs once per line (it is inlined in the parsers).
 * @param line the line (a C string)
 * @param line_end the end of the line (line + its length)
 * @param p set to the start of the 10th field
 * @return GENOTYPES_OK, or TOO_FEW_GENOTYPES if the line has no FORMAT, or
 *   NO_GT_FORMAT if its FORMAT does not start with GT
 */
inline int first_genotype(const char* line, const char* line_end,
                          const char* &p) {
  // the FORMAT field (the 9th) must start with GT
  p = skip_fields(line, 8);
  if ((p == NULL) || (p >= line_end)) {
    return TOO_FEW_GENOTYPES;
  }
  if ((p[0] != 'G') || (p[1] != 'T') ||
      ((p[2] != ':') && (p[2] != '\t') && (p[2] != '\0'))) {
    return NO_GT_FORMAT;
  }
  // the start of the 10th field
  p = skip_fields(p, 1);
  return GENOTYPES_OK;
}

/**
 * @brief Tell whether the genotypes of a line may all have 3 characters
 * @details In most VCFs that only hold GT (e.g. phased panels), every
 *   genotype has 3 characters ("0|1", "1/1", "./."): genotype i then starts
 *   at p + 4 i, and the n genotypes fill exactly 4 n - 1 characters, to the
 *   end of the line. Such lines are first decoded in a single pass
 *   (phased_fixed_width(), unphased_fixed_width()), which does not look for
 *   the end of each field; any other line (or a line of this length whose
 *   fields turn out not to be 3-character genotypes) is decoded genotype by
 *   genotype, which also reports the errors.
 * @param p the start of the genotypes (the 10th field), or NULL
 * @param line_end the end of the line
 * @param n the number of individuals (positive)
 * @return whether the genotypes fill 4 n - 1 characters
 */
inline bool is_fixed_width(const char* p, const char* line_end, size_t n) {
  return (p != NULL) && (p <= line_end) &&
    ((size_t) (line_end - p) == 4 * n - 1);
}

// The genotypes i0 to i1 - 1 of a line of 3-character genotypes (see
// phased_fixed_width()), one at a time; returns a non-zero value if any of
// them is not a|b with a and b in '0' or '1', followed by a tab (except the
// last genotype of the line, genotype n - 1, which ends the line)
inline unsigned int phased_fixed_width_scalar(const unsigned char* g,
                                              unsigned char* bytes,
                                              size_t i0, size_t i1, size_t n,
                                              const unsigned char* phased_lut) {
  unsigned int bad = 0;
  g += 4 * i0;
  for (size_t i = i0; i < i1; i++, g += 4) {
    // (characters below '0' wrap around to large values)
    const unsigned int a = (unsigned int) g[0] - '0';
    const unsigned int b = (unsigned int) g[2] - '0';
    bad |= (unsigned int) (a > 1) | (unsigned int) (b > 1) |
      (unsigned int) (g[1] != '|');
    // (the last genotype ends the line, which ends with '\0')
    bad |= (unsigned int) ((i + 1 < n) && (g[3] != '\t'));
    // (masked, so that an invalid allele does not read outside the table)
    bytes[i] = phased_lut[((a << 1) | b) & 3];
  }
  return bad;
}

#ifdef __SSE2__
// (SSE2) the 32-bit lanes of x where mask is set, and those of y elsewhere
inline __m128i sse2_select(__m128i mask, __m128i x, __m128i y) {
  return _mm_xor_si128(y, _mm_and_si128(mask, _mm_xor_si128(x, y)));
}
// (SSE2) the 16 bytes of 16 32-bit lanes (4 vectors) of values 0 to 255
inline __m128i sse2_pack_bytes(__m128i v0, __m128i v1, __m128i v2,
                               __m128i v3) {
  return _mm_packus_epi16(_mm_packs_epi32(v0, v1), _mm_packs_epi32(v2, v3));
}
#endif

/**
 * @brief Store the phased bytes of a line of 3-character genotypes, in a
 *   single pass
 * @details For a line that passed is_fixed_width(): genotype i is
 *   p[4 i] p[4 i + 1] p[4 i + 2], followed by a tab (except the last, which
 *   ends the line). The genotypes are stored as phased_genotype_bytes()
 *   would if they are all a|b with a and b in '0' or '1' (and the tabs are
 *   where they should be); otherwise (a missing or unphased genotype, an
 *   invalid allele, another FORMAT field) it returns false, having written
 *   some of the bytes, and the line must be decoded genotype by genotype.
 *   With SSE2 (all x86-64 processors), 16 genotypes are decoded at a time:
 *   each genotype and the tab after it are a 32-bit lane (a, '|', b, tab,
 *   from the lowest byte, as x86 is little-endian), which is valid if its
 *   bits other than the lowest bit of each allele are those of "0|0\t", and
 *   whose byte is chosen among those of phased_lut by these two bits.
 *   Otherwise (and for the last genotypes), they are decoded one at a time,
 *   with a single branch per genotype (the loop).
 * @param p the start of the genotypes (the 10th field)
 * @param bytes the array to store the bytes of the n individuals
 * @param n the number of individuals (positive)
 * @param phased_lut the bytes of the genotypes 0|0, 0|1, 1|0 and 1|1
 * @return whether all the genotypes were stored
 */
inline bool phased_fixed_width(const char* p, unsigned char* bytes, size_t n,
                               const unsigned char* phased_lut) {
  const unsigned char* g = reinterpret_cast<const unsigned char*>(p);
  size_t i = 0;
#ifdef __SSE2__
  if (n > 16) {
    // (the lanes of "0|0\t" and "1|1\t" differ only in the lowest bit of their
    // first and third bytes)
    const __m128i mask = _mm_set1_epi32((int) 0xFFFEFFFEu);
    const __m128i expected = _mm_set1_epi32(
      (int) ((uint32_t) '0' | ((uint32_t) '|' << 8) | ((uint32_t) '0' << 16) |
        ((uint32_t) '\t' << 24)));
    const __m128i one = _mm_set1_epi32(1);
    // validity is accumulated across the line and checked once after the loop
    // (on failure, the caller overwrites bytes in the per-sample fallback)
    __m128i ok = _mm_set1_epi32(-1);
    // fast arithmetic path for tidypopgen's standard phased bytes {0, 1, 4, 2}:
    // b + 4 a - 3 a b avoids mask construction and extra LUT registers
    if ((phased_lut[0] == 0) && (phased_lut[1] == 1) &&
        (phased_lut[2] == 4) && (phased_lut[3] == 2)) {
      // (blocks that end before the last genotype, which has no tab)
      for (; i + 16 < n; i += 16) {
        const unsigned char* gi = g + 4 * i;
        __m128i out[4];
        for (int k = 0; k < 4; k++) {
          const __m128i v = _mm_loadu_si128(
            reinterpret_cast<const __m128i*>(gi + 16 * k));
          ok = _mm_and_si128(ok, _mm_cmpeq_epi32(_mm_and_si128(v, mask),
                                                 expected));
          const __m128i a = _mm_and_si128(v, one);
          const __m128i b = _mm_and_si128(_mm_srli_epi32(v, 16), one);
          const __m128i ab = _mm_and_si128(a, b);
          out[k] = _mm_sub_epi32(
            _mm_add_epi32(b, _mm_slli_epi32(a, 2)),
            _mm_add_epi32(ab, _mm_slli_epi32(ab, 1)));
        }
        _mm_storeu_si128(reinterpret_cast<__m128i*>(bytes + i),
                         sse2_pack_bytes(out[0], out[1], out[2], out[3]));
      }
    } else {
      const __m128i zero = _mm_setzero_si128();
      const __m128i lut00 = _mm_set1_epi32(phased_lut[0]);
      const __m128i lut01 = _mm_set1_epi32(phased_lut[1]);
      const __m128i lut10 = _mm_set1_epi32(phased_lut[2]);
      const __m128i lut11 = _mm_set1_epi32(phased_lut[3]);
      // (blocks that end before the last genotype, which has no tab)
      for (; i + 16 < n; i += 16) {
        const unsigned char* gi = g + 4 * i;
        __m128i out[4];
        for (int k = 0; k < 4; k++) {
          const __m128i v = _mm_loadu_si128(
            reinterpret_cast<const __m128i*>(gi + 16 * k));
          ok = _mm_and_si128(ok, _mm_cmpeq_epi32(_mm_and_si128(v, mask),
                                                 expected));
          // all ones where the first (a) or the second (b) allele is 1
          const __m128i a = _mm_sub_epi32(zero, _mm_and_si128(v, one));
          const __m128i b = _mm_sub_epi32(
            zero, _mm_and_si128(_mm_srli_epi32(v, 16), one));
          out[k] = sse2_select(a, sse2_select(b, lut11, lut10),
                               sse2_select(b, lut01, lut00));
        }
        _mm_storeu_si128(reinterpret_cast<__m128i*>(bytes + i),
                         sse2_pack_bytes(out[0], out[1], out[2], out[3]));
      }
    }
    if (_mm_movemask_epi8(ok) != 0xFFFF) {
      // (a genotype that is not a|b of alleles 0 and 1)
      return false;
    }
  }
#endif
  return phased_fixed_width_scalar(g, bytes, i, n, n, phased_lut) == 0;
}

// The genotypes i0 to i1 - 1 of a line of 3-character genotypes (see
// unphased_fixed_width()), one at a time; returns a non-zero value if any of
// them is not a/b or a|b with a and b in '0', '1' or '.', followed by a tab
// (except the last genotype of the line, genotype n - 1, which ends the
// line), and sets called if any of them is not missing
inline unsigned int unphased_fixed_width_scalar(const unsigned char* g,
                                                unsigned char* alt_counts,
                                                size_t i0, size_t i1, size_t n,
                                                unsigned char missing_value,
                                                char alt_allele,
                                                unsigned int &called) {
  unsigned int bad = 0;
  g += 4 * i0;
  for (size_t i = i0; i < i1; i++, g += 4) {
    const char a = (char) g[0];
    const char b = (char) g[2];
    const char sep = (char) g[1];
    const unsigned int a_missing = (a == '.');
    const unsigned int b_missing = (b == '.');
    bad |= (unsigned int) ((a != '0') & (a != '1') & !a_missing) |
      (unsigned int) ((b != '0') & (b != '1') & !b_missing) |
      (unsigned int) ((sep != '/') & (sep != '|'));
    // (the last genotype ends the line, which ends with '\0')
    bad |= (unsigned int) ((i + 1 < n) && (g[3] != '\t'));
    const unsigned int missing = a_missing | b_missing;
    called |= !missing;
    const unsigned char n_alt = (unsigned char) ((a == alt_allele) +
      (b == alt_allele));
    alt_counts[i] = missing ? missing_value : n_alt;
  }
  return bad;
}

/**
 * @brief Count the alternate alleles of a line of 3-character genotypes, in
 *   a single pass
 * @details As phased_fixed_width(), for count_alt_alleles(): the genotypes
 *   are stored as count_alt_alleles() would if they are all a/b or a|b with
 *   a and b in '0', '1' or '.' (missing); otherwise it returns false, having
 *   written some of the counts, and the line must be decoded genotype by
 *   genotype. All these genotypes are diploid, so the ploidies (only used
 *   for haploid genotypes) are not needed. With SSE2, blocks of 16 genotypes
 *   without missing alleles are decoded at a time (as in
 *   phased_fixed_width(), with either separator), and the other blocks one
 *   genotype at a time.
 * @param p the start of the genotypes (the 10th field)
 * @param alt_counts the array to store the counts of the n individuals
 * @param n the number of individuals (positive)
 * @param missing_value the value stored for missing genotypes
 * @param alt_allele the allele that is counted ('1', or '0' when the alleles
 *   are swapped)
 * @param any_called set to whether any genotype is not missing
 * @return whether all the genotypes were stored
 */
inline bool unphased_fixed_width(const char* p, unsigned char* alt_counts,
                                 size_t n, unsigned char missing_value,
                                 char alt_allele, bool &any_called) {
  const unsigned char* g = reinterpret_cast<const unsigned char*>(p);
  unsigned int bad = 0;
  unsigned int called = 0;
  size_t i = 0;
#ifdef __SSE2__
  if ((n > 16) && ((alt_allele == '0') || (alt_allele == '1'))) {
    const __m128i mask = _mm_set1_epi32((int) 0xFFFEFFFEu);
    const __m128i expected_unphased = _mm_set1_epi32(
      (int) ((uint32_t) '0' | ((uint32_t) '/' << 8) |
        ((uint32_t) '0' << 16) | ((uint32_t) '\t' << 24)));
    const __m128i expected_phased = _mm_set1_epi32(
      (int) ((uint32_t) '0' | ((uint32_t) '|' << 8) |
        ((uint32_t) '0' << 16) | ((uint32_t) '\t' << 24)));
    const __m128i miss_unphased = _mm_set1_epi32(
      (int) ((uint32_t) '.' | ((uint32_t) '/' << 8) |
        ((uint32_t) '.' << 16) | ((uint32_t) '\t' << 24)));
    const __m128i miss_phased = _mm_set1_epi32(
      (int) ((uint32_t) '.' | ((uint32_t) '|' << 8) |
        ((uint32_t) '.' << 16) | ((uint32_t) '\t' << 24)));
    const __m128i v_miss_val = _mm_set1_epi32((int) missing_value);
    const __m128i one = _mm_set1_epi32(1);
    // (with alt_allele '0', the count of the REF allele: 2 - the count of
    // the ALT allele)
    const bool count_ref = (alt_allele == '0');
    const __m128i two = _mm_set1_epi32(2);
    // (blocks that end before the last genotype, which has no tab)
    for (; i + 16 < n; i += 16) {
      const unsigned char* gi = g + 4 * i;
      __m128i v[4];
      __m128i miss_k[4];
      __m128i ok = _mm_set1_epi32(-1);
      __m128i any_valid = _mm_setzero_si128();
      for (int k = 0; k < 4; k++) {
        v[k] = _mm_loadu_si128(reinterpret_cast<const __m128i*>(gi + 16 * k));
        const __m128i masked = _mm_and_si128(v[k], mask);
        const __m128i valid_k = _mm_or_si128(
          _mm_cmpeq_epi32(masked, expected_unphased),
          _mm_cmpeq_epi32(masked, expected_phased));
        miss_k[k] = _mm_or_si128(
          _mm_cmpeq_epi32(v[k], miss_unphased),
          _mm_cmpeq_epi32(v[k], miss_phased));
        ok = _mm_and_si128(ok, _mm_or_si128(valid_k, miss_k[k]));
        any_valid = _mm_or_si128(any_valid, valid_k);
      }
      if (_mm_movemask_epi8(ok) != 0xFFFF) {
        // (a partially missing genotype, or one that is not valid)
        bad |= unphased_fixed_width_scalar(g, alt_counts, i, i + 16, n,
                                           missing_value, alt_allele,
                                           called);
        continue;
      }
      __m128i out[4];
      for (int k = 0; k < 4; k++) {
        // the number of ALT alleles (the lowest bit of each allele)
        out[k] = _mm_add_epi32(_mm_and_si128(v[k], one), _mm_and_si128(
          _mm_srli_epi32(v[k], 16), one));
        if (count_ref) {
          out[k] = _mm_sub_epi32(two, out[k]);
        }
        // select missing_value AFTER count_ref so missing lanes are preserved
        out[k] = _mm_or_si128(
          _mm_and_si128(miss_k[k], v_miss_val),
          _mm_andnot_si128(miss_k[k], out[k]));
      }
      _mm_storeu_si128(reinterpret_cast<__m128i*>(alt_counts + i),
                       sse2_pack_bytes(out[0], out[1], out[2], out[3]));
      if (_mm_movemask_epi8(any_valid) != 0) {
        called = 1;
      }
    }
  }
#endif
  bad |= unphased_fixed_width_scalar(g, alt_counts, i, n, n, missing_value,
                                     alt_allele, called);
  any_called = (called != 0);
  return bad == 0;
}

/******************************************************************************/

/**
 * @brief Count the number of alternate alleles of each genotype of a line
 * @details The genotypes start at the 10th field of the line (of length len),
 *   and the genotype (GT) must be the first value of each field (as the VCF
 *   specification requires, which we check in the FORMAT field). Each allele
 *   of a biallelic SNP is a single character ('0', '1' or '.'), and alleles
 *   are delimited by '/' or '|' (unphased or phased), so we jump from one
 *   allele to the next, until we reach the end of the genotype section (':' or
 *   the end of the field). A genotype with any missing allele is missing.
 *   For speed, a line whose genotypes all have 3 characters is first decoded
 *   in a single pass (unphased_fixed_width()), and, on other lines, a
 *   3-character genotype ("0/1", "./.") is read without looking for the end
 *   of its field first; both give the same results as the general case.
 * @param line the line (a C string)
 * @param len the length of the line
 * @param alt_counts the array to store the counts of the n individuals
 * @param n the number of individuals
 * @param missing_value the value stored for missing genotypes
 * @param alt_allele the allele that is counted: '1' (the ALT allele), or
 *   '0' to count the REF allele (when the alleles of the SNP are swapped to
 *   match another file, the REF allele becomes the alternate allele)
 * @param max_alleles the largest number of alleles of a genotype so far
 *   (updated)
 * @param min_alleles the smallest number of alleles of a genotype that is
 *   not missing so far (updated)
 * @param ploidy the ploidy of each individual, or NULL if it is not known
 *   yet: a haploid genotype (e.g. "1", the X of a male) in an individual of
 *   higher ploidy is stored as a homozygote (0 or its ploidy, as PLINK stores
 *   hemizygous genotypes), or, without ploidy, a haploid ALT allele is
 *   stored as haploid_alt_provisional (replaced once the ploidies are known)
 * @return a GenotypeStatus (GENOTYPES_OK if the genotypes are valid;
 *   TOO_MANY_GENOTYPES if the line goes on after the genotype of the last
 *   individual, with more fields or a tab at its end)
 */
template <bool MixedPloidy = false, bool TrackIndivMax = false>
inline int count_alt_alleles(const char* line, size_t len,
                             unsigned char* alt_counts, size_t n,
                             unsigned char missing_value, char alt_allele,
                             size_t &max_alleles, size_t &min_alleles,
                             const int* ploidy,
                             size_t min_ploidy = 0,
                             size_t* indiv_max_alleles = NULL) {
  if (n == 0) {
    return GENOTYPES_OK;
  }
  const char* line_end = line + len;
  // the start of the genotypes (checking the FORMAT)
  const char* p;
  int format_status = first_genotype(line, line_end, p);
  if (format_status != GENOTYPES_OK) {
    return format_status;
  }
  // a line of 3-character genotypes (e.g. "0/1", "./."), decoded in a
  // single pass if they are all valid diploid genotypes (skipped on mixed-
  // ploidy files containing haploid individuals, where any 2-allele call
  // exceeds a haploid individual's ploidy)
  if ((!MixedPloidy || (min_ploidy >= 2)) && is_fixed_width(p, line_end, n)) {
    bool any_called = false;
    if (unphased_fixed_width(p, alt_counts, n, missing_value, alt_allele,
                             any_called)) {
      // (all the genotypes have 2 alleles)
      if (max_alleles < 2) {
        max_alleles = 2;
      }
      if (any_called && (min_alleles > 2)) {
        min_alleles = 2;
      }
      if (TrackIndivMax) {
        for (size_t i = 0; i < n; i++) {
          if (indiv_max_alleles[i] < 2) {
            indiv_max_alleles[i] = 2;
          }
        }
      }
      return GENOTYPES_OK;
    }
  }
  bool invalid = false;
  bool exceeds_ploidy = false;
  for (size_t i = 0; i < n; i++) {
    if ((p == NULL) || (p > line_end)) {
      return TOO_FEW_GENOTYPES;
    }
    // the usual genotype, a/b or a|b with a and b in '0', '1' or '.',
    // followed by the end of its field (a tab, or the end of the line) or by
    // ':' (other values of the sample), is read without looking for the end
    // of its field first (the end of the line ends with '\0', so p[3] can be
    // read when p + 3 is the end of the line)
    if (line_end - p >= 3) {
      const char a = p[0];
      const char sep = p[1];
      const char b = p[2];
      const char next = p[3];
      if (((a == '0') || (a == '1') || (a == '.')) &&
          ((b == '0') || (b == '1') || (b == '.')) &&
          ((sep == '/') || (sep == '|')) &&
          ((next == '\t') || (next == ':') ||
           ((next == '\0') && (p + 3 == line_end)))) {
        if (max_alleles < 2) {
          max_alleles = 2;
        }
        if (TrackIndivMax && (indiv_max_alleles[i] < 2)) {
          indiv_max_alleles[i] = 2;
        }
        if (MixedPloidy && (ploidy != NULL) && (ploidy[i] < 2)) {
          exceeds_ploidy = true;
        }
        if ((a == '.') || (b == '.')) {
          alt_counts[i] = missing_value;
        } else {
          if (min_alleles > 2) {
            min_alleles = 2;
          }
          alt_counts[i] = (unsigned char) ((a == alt_allele) +
            (b == alt_allele));
        }
        // move to the next field (with other values, after the next tab)
        if (next == ':') {
          const char* field_end = static_cast<const char*>(
            std::memchr(p + 3, '\t', line_end - (p + 3)));
          p = (field_end == NULL) ? line_end + 1 : field_end + 1;
        } else {
          p += 4;
        }
        continue;
      }
    }
    const char* field_end = static_cast<const char*>(
      std::memchr(p, '\t', line_end - p));
    if (field_end == NULL) {
      field_end = line_end;
    }
    size_t n_alt = 0;
    size_t n_alleles = 0;
    bool is_missing = false;
    while (true) {
      char allele = p[0];
      n_alt += (allele == alt_allele);
      // if any allele is missing, the genotype is missing
      is_missing |= (allele == '.');
      // any other allele (or an empty genotype) is not valid
      invalid |= (allele != '0') & (allele != '1') & (allele != '.');
      n_alleles++;
      if ((p + 1 >= field_end) || ((p[1] != '/') && (p[1] != '|'))) {
        break;
      }
      p += 2;
    }
    // the genotype ends with its field, or with ':' (an allele has a single
    // character, e.g. not "0/12")
    invalid |= (p + 1 < field_end) && (p[1] != ':');
    if (n_alleles > max_alleles) {
      max_alleles = n_alleles;
    }
    if (TrackIndivMax && (n_alleles > indiv_max_alleles[i])) {
      indiv_max_alleles[i] = n_alleles;
    }
    if (MixedPloidy && (ploidy != NULL) &&
        (n_alleles > (size_t) ploidy[i])) {
      exceeds_ploidy = true;
    }
    if (!is_missing && (n_alleles < min_alleles)) {
      min_alleles = n_alleles;
    }
    if (is_missing) {
      alt_counts[i] = missing_value;
    } else if ((n_alleles == 1) && (n_alt == 1)) {
      // a haploid ALT allele: as many ALT alleles as the ploidy of its
      // individual (a haploid REF allele has none, whatever the ploidy)
      alt_counts[i] = (ploidy != NULL) ? (unsigned char) ploidy[i] :
        haploid_alt_provisional;
    } else {
      alt_counts[i] = n_alt;
    }
    // move to the next field
    p = field_end + 1;
  }
  if (invalid) {
    return INVALID_GENOTYPE;
  }
  // the last genotype must end the line (p is then past the end of the
  // line): otherwise there are more fields, or a tab at the end of the line
  // (checked once per line, after the loop over the genotypes)
  if (p <= line_end) {
    return TOO_MANY_GENOTYPES;
  }
  if (MixedPloidy && exceeds_ploidy) {
    return EXCEEDS_INDIV_PLOIDY;
  }
  return GENOTYPES_OK;
}

/******************************************************************************/

/**
 * @brief The phased bytes of the genotypes of a line
 * @details As count_alt_alleles(), but for phased diploid genotypes (see
 *   `?code_phased` in R): for each individual, this stores phased_lut[2 * a +
 *   b] for a genotype a|b (with a and b equal to 0 for the reference allele
 *   and 1 for the alternate allele), or missing_value if any of its alleles is
 *   missing (e.g. ".|.", "0|."), or if it is a single missing allele ("."). A
 *   haploid genotype ('0' or '1', e.g. the X of a male) is stored as a
 *   homozygote (0|0 or 1|1), as PLINK stores hemizygous genotypes. For
 *   speed, a line whose genotypes all have 3 characters is first decoded in a
 *   single pass (phased_fixed_width()), and, on other lines, a genotype a|b
 *   of alleles 0 and 1 is read without looking for the end of its field
 *   first; both give the same results as the general case.
 * @param line the line (a C string)
 * @param len the length of the line
 * @param bytes the array to store the bytes of the n individuals
 * @param n the number of individuals
 * @param missing_value the value stored for missing genotypes
 * @param phased_lut the bytes of the genotypes 0|0, 0|1, 1|0 and 1|1
 * @param bad_indiv set to the (0-based) index of the individual whose
 *   genotype could not be read, if the status is not GENOTYPES_OK
 * @return a GenotypeStatus: any unphased genotype (with '/') is
 *   UNPHASED_GENOTYPE, a genotype with valid alleles that is neither
 *   diploid nor haploid is NOT_DIPLOID, and a line that goes on after the
 *   genotype of the last individual is TOO_MANY_GENOTYPES
 */
inline int phased_genotype_bytes(const char* line, size_t len,
                                 unsigned char* bytes, size_t n,
                                 unsigned char missing_value,
                                 const unsigned char* phased_lut,
                                 size_t &bad_indiv) {
  bad_indiv = 0;
  if (n == 0) {
    return GENOTYPES_OK;
  }
  const char* line_end = line + len;
  // the start of the genotypes (checking the FORMAT)
  const char* p;
  int format_status = first_genotype(line, line_end, p);
  if (format_status != GENOTYPES_OK) {
    return format_status;
  }
  // a line of 3-character genotypes (e.g. "0|1"), decoded in a single pass
  // if they are all phased genotypes of alleles 0 and 1 (bad_indiv is then
  // the last individual, as below)
  if (is_fixed_width(p, line_end, n) &&
      phased_fixed_width(p, bytes, n, phased_lut)) {
    bad_indiv = n - 1;
    return GENOTYPES_OK;
  }
  for (size_t i = 0; i < n; i++) {
    bad_indiv = i;
    if ((p == NULL) || (p > line_end)) {
      return TOO_FEW_GENOTYPES;
    }
    // the usual genotype, a|b with a and b in '0' or '1', followed by the
    // end of its field (a tab, or the end of the line) or by ':' (other
    // values of the sample), is stored without looking for the end of its
    // field first (the end of the line ends with '\0', so p[3] can be read
    // when p + 3 is the end of the line)
    if ((line_end - p >= 3) && (p[1] == '|')) {
      const unsigned int a = (unsigned int) (unsigned char) p[0] - '0';
      const unsigned int b = (unsigned int) (unsigned char) p[2] - '0';
      const char next = p[3];
      if ((a <= 1) && (b <= 1) &&
          ((next == '\t') || (next == ':') ||
           ((next == '\0') && (p + 3 == line_end)))) {
        bytes[i] = phased_lut[2 * a + b];
        // move to the next field (with other values, after the next tab)
        if (next == ':') {
          const char* field_end = static_cast<const char*>(
            std::memchr(p + 3, '\t', line_end - (p + 3)));
          p = (field_end == NULL) ? line_end + 1 : field_end + 1;
        } else {
          p += 4;
        }
        continue;
      }
    }
    const char* field_end = static_cast<const char*>(
      std::memchr(p, '\t', line_end - p));
    if (field_end == NULL) {
      field_end = line_end;
    }
    // the genotype ends with its field, or with ':'
    const char* gt_end = static_cast<const char*>(
      std::memchr(p, ':', field_end - p));
    if (gt_end == NULL) {
      gt_end = field_end;
    }
    size_t gt_len = gt_end - p;
    if ((gt_len == 1) && (p[0] == '.')) {
      bytes[i] = missing_value;
    } else if ((gt_len == 1) && ((p[0] == '0') || (p[0] == '1'))) {
      // a haploid genotype, stored as a homozygote (0|0 or 1|1)
      bytes[i] = phased_lut[3 * (p[0] == '1')];
    } else if ((gt_len == 3) && ((p[1] == '|') || (p[1] == '/'))) {
      char a = p[0];
      char b = p[2];
      if (((a != '0') && (a != '1') && (a != '.')) ||
          ((b != '0') && (b != '1') && (b != '.'))) {
        return INVALID_GENOTYPE;
      }
      if (p[1] == '/') {
        return UNPHASED_GENOTYPE;
      }
      bytes[i] = ((a == '.') || (b == '.')) ? missing_value :
        phased_lut[2 * (a == '1') + (b == '1')];
    } else {
      // not a diploid genotype: it is valid (and so not diploid) if its
      // alleles are single characters ('0', '1' or '.') separated by '/' or
      // '|'
      bool valid = (gt_len % 2 == 1);
      for (size_t k = 0; valid && (k < gt_len); k++) {
        valid = (k % 2 == 1) ? ((p[k] == '/') || (p[k] == '|')) :
          ((p[k] == '0') || (p[k] == '1') || (p[k] == '.'));
      }
      return valid ? NOT_DIPLOID : INVALID_GENOTYPE;
    }
    // move to the next field
    p = field_end + 1;
  }
  // the last genotype must end the line (as in count_alt_alleles())
  return (p <= line_end) ? TOO_MANY_GENOTYPES : GENOTYPES_OK;
}

/**
 * @brief Stop with the error of a GenotypeStatus (other than GENOTYPES_OK)
 * @param status the GenotypeStatus
 * @param what the VCF named in the error (e.g. "the VCF" or "the VCF
 *   <file>")
 */
inline void stop_genotype_status(int status, const std::string &what) {
  if (status == TOO_FEW_GENOTYPES) {
    stop("a variant line of " + what +
         " has fewer genotypes than individuals");
  }
  if (status == INVALID_GENOTYPE) {
    stop("a genotype of " + what + " is not valid: the alleles of a " +
         "biallelic SNP should be 0, 1 or . (missing), separated by / or |");
  }
  if (status == NO_GT_FORMAT) {
    stop("the FORMAT of a variant of " + what + " does not start with GT " +
         "(the genotype should be the first value of each sample)");
  }
  if (status == TOO_MANY_GENOTYPES) {
    stop("a variant line of " + what + " has more genotypes than " +
         "individuals (or a tab at its end)");
  }
  if (status == EXCEEDS_INDIV_PLOIDY) {
    stop("a genotype of " + what + " has more alleles than the ploidy of " +
         "its individual. We estimate each individual's ploidy from the " +
         "first informative variant in the vcf file; make sure that variant " +
         "is representative of ploidy (e.g. it is not on an unrecognised " +
         "sex chromosome)");
  }
}

/******************************************************************************/

/**
 * @brief Stop with the error of the first line of unphased genotypes that
 *   could not be read
 * @details The genotypes of the lines of a chunk are counted in parallel, and
 *   the parallel loop only tells whether any line has an error (with a max
 *   reduction of the GenotypeStatus of the lines, which would report the
 *   largest status code of the chunk rather than its first error). So, once
 *   there is an error, the lines are parsed again in order (as
 *   stop_phased_genotypes() does for phased genotypes), and this stops with
 *   the error of the first line that can not be read, as a serial reading
 *   would. This is only done on the error path, so it costs nothing when the
 *   genotypes are valid.
 * @param line_start,line_len the lines of the chunk (start and length)
 * @param snp_lines the lines of the chunk that are biallelic snps, in order
 * @param n the number of individuals
 * @param what the VCF named in the error ("the VCF" or "the VCF <file>")
 * @param ploidy per-individual ploidies (non-NULL when mixed_ploidy is true)
 * @param min_ploidy,max_ploidy minimum and maximum ploidy across individuals
 * @param mixed_ploidy whether to check per-individual ploidy limits
 */
inline void stop_unphased_genotypes(const std::vector<char*> &line_start,
                                    const std::vector<size_t> &line_len,
                                    const std::vector<size_t> &snp_lines,
                                    size_t n, const std::string &what,
                                    const int* ploidy = NULL,
                                    size_t min_ploidy = 0,
                                    size_t max_ploidy = 0,
                                    bool mixed_ploidy = false) {
  std::vector<unsigned char> counts(n);
  for (size_t k = 0; k < snp_lines.size(); k++) {
    size_t l = snp_lines[k];
    size_t line_max_alleles = 0;
    size_t line_min_alleles = SIZE_MAX;
    int status = mixed_ploidy ?
      count_alt_alleles<true, false>(line_start[l], line_len[l], counts.data(),
                                     n, 0, '1', line_max_alleles,
                                     line_min_alleles, ploidy, min_ploidy) :
      count_alt_alleles<false, false>(line_start[l], line_len[l],
                                      counts.data(), n, 0, '1',
                                      line_max_alleles, line_min_alleles,
                                      NULL);
    if (status != GENOTYPES_OK) {
      if ((status == EXCEEDS_INDIV_PLOIDY) && (max_ploidy > 0) &&
          (line_max_alleles > max_ploidy)) {
        std::string prefix = (what == "the VCF") ? "a genotype" :
          ("a genotype of " + what);
        stop(prefix + " has more than max_ploidy alleles. " +
             "We estimate max_ploidy from the first variant in the vcf " +
             "file, make sure that variant is representative of ploidy " +
             "(e.g. it is not on a sex chromosome)");
      }
      stop_genotype_status(status, what);
    }
  }
}

/**
 * @brief Stop with the error of the first phased genotype that could not be
 *   read
 * @details The lines of a chunk are parsed in parallel, so the first error
 *   of the file is found by parsing them again in order (which is only done
 *   when there is an error); the error names the individual and the locus
 *   (chromosome:position), and the VCF `file` (if not "").
 * @param line_start,line_len the lines of the chunk (start and length)
 * @param snp_lines the lines of the chunk that are biallelic snps, in order
 * @param n the number of individuals
 * @param phased_lut the bytes of the genotypes 0|0, 0|1, 1|0 and 1|1
 * @param samples the names of the individuals
 * @param file the VCF named in the error, or ""
 */
inline void stop_phased_genotypes(const std::vector<char*> &line_start,
                                  const std::vector<size_t> &line_len,
                                  const std::vector<size_t> &snp_lines,
                                  size_t n,
                                  const unsigned char* phased_lut,
                                  const std::vector<std::string> &samples,
                                  const std::string &file = "") {
  std::vector<unsigned char> bytes(n);
  for (size_t k = 0; k < snp_lines.size(); k++) {
    size_t l = snp_lines[k];
    size_t bad_indiv = 0;
    int status = phased_genotype_bytes(line_start[l], line_len[l],
                                       bytes.data(), n, 0, phased_lut,
                                       bad_indiv);
    if (status == GENOTYPES_OK) {
      continue;
    }
    // (the locus metadata of this line were found when it was read)
    const char* field_start[5];
    size_t field_len[5];
    find_locus_meta(line_start[l], line_len[l], field_start, field_len);
    std::string locus = std::string(field_start[0], field_len[0]) + ":" +
      std::string(field_start[1], field_len[1]);
    if (!file.empty()) {
      locus += " of the VCF " + file;
    }
    std::string indiv = (bad_indiv < samples.size()) ? samples[bad_indiv] :
      ("number " + std::to_string(bad_indiv + 1));
    std::string where = "individual " + indiv + " at locus " + locus;
    if (status == TOO_FEW_GENOTYPES) {
      stop("the line of locus " + locus +
           " has fewer genotypes than individuals");
    } else if (status == TOO_MANY_GENOTYPES) {
      stop("the line of locus " + locus +
           " has more genotypes than individuals (or a tab at its end)");
    } else if (status == UNPHASED_GENOTYPE) {
      stop("the genotype of " + where + " is unphased (with '/'): phased " +
           "genotypes need '|' between their alleles (use phased = FALSE " +
           "to read the genotypes without their phase)");
    } else if (status == NOT_DIPLOID) {
      stop("the genotype of " + where + " is not diploid: phased " +
           "genotypes can only be read for diploid individuals");
    }
    stop_genotype_status(status, file.empty() ? "the VCF" :
                           "the VCF " + file);
  }
}

// Function to check the bytes of phased genotypes (phased_lut, see
// vcf_to_bk()), copying them into `bytes` (4 values); returns whether the
// genotypes are phased (phased_lut is not empty)
inline bool read_phased_lut(const IntegerVector &phased_lut,
                            unsigned char* bytes) {
  if (phased_lut.size() == 0) {
    return false;
  }
  if (phased_lut.size() != 4) {
    stop("'phased_lut' should be empty or have 4 elements");
  }
  for (int k = 0; k < 4; k++) {
    if ((phased_lut[k] == NA_INTEGER) || (phased_lut[k] < 0) ||
        (phased_lut[k] > 255)) {
      stop("'phased_lut' should contain bytes (0 to 255)");
    }
    bytes[k] = static_cast<unsigned char>(phased_lut[k]);
  }
  return true;
}


/**
 * @brief Append the name of a biallelic snp to a sink
 * @details The name is the ID of the snp, or, for a missing ID ".", its
 *   chromosome and position joined by "_" (e.g. "1_752566"), with "NA" for a
 *   missing chromosome "." (as vcfR fills missing IDs). This is the only
 *   place where the rule is written: the names kept in memory
 *   (add_locus_name(), names_as_int = FALSE) and those of the locus sidecar
 *   (write_locus_line(), names_as_int = TRUE) must agree, so that the
 *   sidecar gives back the names that names_as_int = FALSE gives.
 * @param sink a sink with add(const char*, size_t) and add_int(int64_t)
 * @param field_start,field_len the start and length of the first fields of
 *   the line of the snp (CHROM, POS and ID; see find_locus_meta())
 * @param position the position of the snp
 */
template <class Sink>
inline void append_locus_name(Sink &sink, const char* const* field_start,
                              const size_t* field_len, int32_t position) {
  if ((field_len[2] == 1) && (field_start[2][0] == '.')) {
    // a missing ID: the chromosome (or "NA") and the position
    if ((field_len[0] == 1) && (field_start[0][0] == '.')) {
      sink.add("NA", 2);
    } else {
      sink.add(field_start[0], field_len[0]);
    }
    sink.add("_", 1);
    sink.add_int(position);
  } else {
    sink.add(field_start[2], field_len[2]);
  }
}

/**
 * @brief Write the line of a biallelic snp to the locus sidecar
 * @details The line (see loci_sidecar.h) holds its key (its integer name,
 *   the index of the snp among the biallelic snps of the file), its name (as
 *   given by append_locus_name()), its chromosome and its position.
 * @param writer a SidecarWriter, or a StringSink (the lines of the snps
 *   parsed by a thread)
 * @param key the key of the snp
 * @param field_start,field_len the start and length of the first fields of
 *   the line of the snp (CHROM, POS and ID)
 * @param position the position of the snp
 */
template <class Sink>
inline void write_locus_line(Sink &writer, size_t key,
                             const char* const* field_start,
                             const size_t* field_len, int32_t position) {
  writer.add_int(key);
  writer.tab();
  append_locus_name(writer, field_start, field_len, position);
  writer.tab();
  writer.add(field_start[0], field_len[0]);
  writer.tab();
  writer.add_int(position);
  writer.end_line();
}

/**
 * @brief A sink for write_locus_line() that appends to a string
 * @details It holds the lines of the locus sidecar of the loci parsed by a
 *   thread (see vcf_to_bk()), which are then added to the sidecar in order.
 */
struct StringSink {
  std::string buffer;
  void add(const char* x, size_t len) { buffer.append(x, len); }
  void add_int(int64_t x) { append_int(buffer, x); }
  void tab() { buffer.push_back('\t'); }
  void end_line() { buffer.push_back('\n'); }
};

/**
 * @brief Add the name of a biallelic snp to the names read into memory
 * @details The name (see append_locus_name()) is appended to the characters
 *   of the StringBuffer, without a temporary string, and then ended as a new
 *   string of the buffer.
 * @param names the names of the loci (a StringBuffer)
 * @param field_start,field_len the start and length of the first fields of
 *   the line of the snp (CHROM, POS and ID)
 * @param position the position of the snp
 */
inline void add_locus_name(StringBuffer &names,
                           const char* const* field_start,
                           const size_t* field_len, int32_t position) {
  // (a sink for append_locus_name() that appends to the characters of the
  // buffer)
  struct NameSink {
    std::string &chars;
    void add(const char* x, size_t len) { chars.append(x, len); }
    void add_int(int64_t x) { append_int(chars, x); }
  };
  NameSink sink = {names.chars};
  append_locus_name(sink, field_start, field_len, position);
  names.starts.push_back(names.chars.size());
}

/**
 * @brief The metadata of a biallelic snp of a VCF
 * @details Found by the serial phase or by a thread of vcf_to_bk(), which
 *   adds it to the loci with add_snp(): its chromosome and ID are pointers
 *   into its line (valid while the chunk of lines is), with its position,
 *   its alleles and its line in the chunk.
 */
struct SnpMeta {
  const char* field_start[3]; // the start of CHROM, POS and ID in the line
  size_t field_len[3]; // their lengths
  int32_t position; // the position (POS)
  char ref; // the REF allele
  char alt; // the ALT allele
  size_t line; // the line of the snp in the chunk
};

/**
 * @brief The biallelic snps of a range of lines of a chunk, parsed by a
 *   thread of vcf_to_bk()
 * @details With their lines of the locus sidecar (if one is written), and
 *   the first error of the range: its line, and its type (1 for a line with
 *   fewer than 5 fields, 2 for a position that is not a valid integer; 0 for
 *   none).
 */
struct ParsedLines {
  std::vector<SnpMeta> snps; // the biallelic snps, in order
  StringSink sidecar; // their lines of the locus sidecar
  int error; // the type of the first error (0 for none)
  size_t error_line; // its line in the chunk
};

/**
 * @brief An allocator that leaves the new elements of a vector uninitialised
 * @details resize() then does not set the new elements to zero (a memset of
 *   every genotype, run serially between the parallel loops of vcf_to_bk(),
 *   which then overwrite them all). Used for the buffer of genotypes of
 *   vcf_to_bk(), whose elements are all written before they are read.
 */
template <class T>
struct uninitialised_allocator : std::allocator<T> {
  template <class U>
  struct rebind {
    typedef uninitialised_allocator<U> other;
  };
  uninitialised_allocator() = default;
  template <class U>
  uninitialised_allocator(const uninitialised_allocator<U> &) {}
  // (default initialisation, which leaves a char uninitialised)
  template <class U>
  void construct(U* p) {
    ::new (static_cast<void*>(p)) U;
  }
  template <class U, class... Args>
  void construct(U* p, Args &&... args) {
    ::new (static_cast<void*>(p)) U(std::forward<Args>(args)...);
  }
};

/**
 * @brief A writer that appends bytes to a new backing file, in the background
 * @details The bytes are written by a thread of their own (write_async()),
 *   while the next chunks of the VCF are parsed: writing the genotypes
 *   (gigabytes for a whole chromosome of a large panel, copied by the kernel
 *   into its page cache) otherwise stopped the parsing, on all its threads.
 *   The thread only calls fwrite() (not the R API); its errors are reported
 *   (with stop()) by the main thread, at the next write or at finish(). The
 *   file is removed if the writer is destroyed before finish() (e.g. when an
 *   error stops the parsing; see TempFileWriter in loci_sidecar.h), once the
 *   thread has finished writing.
 */
class BkWriter : public TempFileWriter {
public:
  // a buffer of bytes (see uninitialised_allocator)
  typedef std::vector<unsigned char, uninitialised_allocator<unsigned char> >
    Buffer;
  explicit BkWriter(const std::string &filename)
    : TempFileWriter(filename, "the backing file "), write_ok(true) {}
  ~BkWriter() {
    join();
  }
  // append the bytes of x to the file, in the background (after the
  // previous bytes): x is swapped with the buffer of the previous write,
  // which is emptied (keeping its memory), so that it can be filled again
  void write_async(Buffer &x) {
    wait();
    pending.swap(x);
    x.clear();
    if (!pending.empty()) {
      writer_thread = std::thread(&BkWriter::write_pending, this);
    }
  }
  // close the file (once its bytes are written), which keeps it
  void finish() {
    wait();
    Buffer().swap(pending);
    close_file();
  }

private:
  Buffer pending; // the bytes being written by the thread
  std::thread writer_thread;
  bool write_ok; // whether the last write succeeded
  // (run by the thread)
  void write_pending() {
    write_ok = (std::fwrite(pending.data(), 1, pending.size(), fp) ==
      pending.size());
  }
  // wait for the thread to finish writing
  void join() {
    if (writer_thread.joinable()) {
      writer_thread.join();
    }
  }
  // (and stop if it could not write)
  void wait() {
    join();
    if (!write_ok) {
      Rcpp::stop("error writing " + what + filename);
    }
  }
};

/******************************************************************************/

// Minimum chunk size in bytes for a VCF with n_individuals samples: at least
// 4 records per thread (about 4 characters per genotype), capped at 256 MB,
// so that VCFs with very many samples (e.g. 250,000 samples, ~1 MB per line)
// still hold enough lines per chunk to decode in parallel without inflating
// peak memory or delaying background writes
inline size_t vcf_min_chunk_bytes(size_t n_individuals, int n_threads) {
  if ((n_threads <= 1) || (n_individuals == 0)) {
    return 0;
  }
  const size_t max_chunk = (size_t) 1 << 28;
  const size_t record_bytes = 4 * n_individuals + 256;
  const size_t target_records = 4 * (size_t) n_threads;
  if (record_bytes > max_chunk / target_records) {
    return max_chunk;
  }
  return record_bytes * target_records;
}

/**
 * @brief Read a VCF into a loci table and a backing file of genotypes
 * @details This function reads the VCF once: it creates a loci table with the
 *   information on the biallelic snps, finds the sample names and the ploidy
 *   of each individual, and writes the number of alternate alleles of each
 *   individual at each biallelic snp to the backing file of an FBM (one byte
 *   per genotype, the genotypes of a locus one after the other, with
 *   max_ploidy + 1 for missing genotypes).
 *
 *   The ploidy of each individual is the number of alleles of its genotype in
 *   the first variant; for individuals whose genotype is missing (".") there,
 *   we use their first genotype that is not "." in the next 10,000 variants
 *   (ploidy_search_variants; or else the largest ploidy of the other
 *   individuals, or 2). Haploid genotypes on sex chromosomes and mtDNA (e.g.
 *   the X of a male) count as missing here; individuals that only have
 *   those, in a file where no individual has a known ploidy (e.g. a VCF of
 *   mtDNA), are flagged in `ploidy_hemizygous`.
 *   Until those ploidies are known, the genotypes are kept in memory, with
 *   provisional values: 255 for missing genotypes (provisional_missing), and
 *   254 for haploid ALT alleles (haploid_alt_provisional), whose dosage is the
 *   ploidy of their individual; both are replaced once the ploidies are known.
 *
 *   To limit memory use with many loci, chromosomes are returned as an integer
 *   index (1-based) into a vector of chromosome names (in order of
 *   appearance), alleles (a single character for biallelic snps) are stored as
 *   characters, and locus names are only read if they are needed.
 *
 *   The lines are read a chunk at a time: the metadata of the loci are read in
 *   order, and the genotypes of the biallelic snps of a chunk are then counted
 *   in parallel (with n_threads threads), as are the blocks of a BGZF file
 *   decompressed.
 *
 *   With read_genotypes = false, only the loci, the samples and their ploidy
 *   are read (no backing file is created): this is the first pass of
 *   gt_merge_vcfs() and gt_concat_vcfs(), whose second pass
 *   (vcf_merge_genotypes()) reads the genotypes.
 * @param filename The name of the VCF file to parse
 * @param bk_file The name of the backing file to create (ignored if
 *   read_genotypes is false)
 * @param read_names Whether to read the names (IDs) of the loci
 * @param n_threads The number of threads
 * @param read_genotypes Whether to read the genotypes (into bk_file)
 * @param loci_file The locus sidecar to write (with the key, name,
 *   chromosome and position of each biallelic snp; see loci_sidecar.h), or
 *   "" for none. It is written while the file is read, so the names are
 *   kept on disk even when they are not read into memory (read_names =
 *   false); it is removed if an error stops the parsing
 * @param chromosomes_as_int Whether to give the chromosomes as integer codes
 *   (see chromosome_int_codes() in loci_sidecar.h) rather than as an index
 *   into their names; their names are then not returned (with millions of
 *   chromosomes, e.g. RAD loci assembled de novo, R does not have to create
 *   them), but written to chromosomes_file, if it is not ""
 * @param chromosomes_file The chromosome sidecar to write (with the code and
 *   name of each chromosome), or "" for none (only with chromosomes_as_int)
 * @param alleles_as_raw Whether to return the alleles as raw vectors (of
 *   their characters) rather than character vectors
 * @param phased_lut An empty vector to store the number of alternate alleles
 *   of each genotype, or, to store phased diploid genotypes (see
 *   gen_tibble(phased = TRUE) in R), the bytes of the genotypes 0|0, 0|1,
 *   1|0 and 1|1 (in this order; see phased_genotype_bytes()). Phased
 *   genotypes must
 *   all be diploid and phased (any '/' is an error), and missing genotypes
 *   are stored as max_ploidy + 1, as for unphased data
 * @param name_file Whether errors on genotypes name the VCF (as when several
 *   files are read by gt_merge_vcfs() and gt_concat_vcfs())
 * Missing IDs (".") are replaced by the chromosome and position (e.g.
 * "1_752566", or "NA_752566" for a missing chromosome ".", as vcfR does), so
 * that the names do not depend on how the chromosomes are returned.
 *
 * @return a list with the loci table (`loci_tbl`), `chromosome_names`,
 *   `sample_names`, the `ploidy` of each individual, `ploidy_guessed`,
 *   whether its ploidy was guessed (its genotypes were all missing in the
 *   first variants), `ploidy_hemizygous`, whether its ploidy was set to 2
 *   because no individual had a known ploidy and its only genotypes in the
 *   first variants were haploid on sex chromosomes or mtDNA (so that R can
 *   warn about it), and the smallest number of alleles of a genotype that
 *   is not missing (`min_alleles`, NA if none) and the largest number of
 *   alleles of a genotype (`max_alleles`), if the genotypes were read
 *   (unphased)
 */
// [[Rcpp::export]]
List vcf_to_bk(std::string filename, std::string bk_file,
               bool read_names = true, int n_threads = 1,
               bool read_genotypes = true, std::string loci_file = "",
               bool chromosomes_as_int = false,
               std::string chromosomes_file = "",
               IntegerVector phased_lut = IntegerVector::create(),
               bool alleles_as_raw = false, bool name_file = false) {
  // the VCF named by errors on genotypes
  const std::string error_file = name_file ? filename : "";
  // are we storing phased genotypes? (as bytes of phased_lut)
  unsigned char phased_bytes[4] = {0, 0, 0, 0};
  const bool phased = read_phased_lut(phased_lut, phased_bytes);
  LineReader reader(filename, n_threads);
  // the locus sidecar, written in order as the metadata of the loci are read
  std::unique_ptr<SidecarWriter> loci_writer;
  if (!loci_file.empty()) {
    loci_writer.reset(new SidecarWriter(loci_file));
    loci_writer->add("int_name\tname\tchromosome\tposition");
    loci_writer->end_line();
  }
  // (the backing file is only created if we read the genotypes)
  std::unique_ptr<BkWriter> writer;
  if (read_genotypes) {
    writer.reset(new BkWriter(bk_file));
  }

  // loci metadata (start modest so small VCFs do not allocate ~280 MB upfront)
  // chromosomes are stored as an index into the table of their names
  const size_t init_cap = 65536;
  std::vector<int> chromosome_index;
  chromosome_index.reserve(init_cap);
  ChromosomeTable chromosomes;
  int this_chromosome = -1; // index of the chromosome of the previous locus
  StringBuffer marker_id;
  if (read_names) {
    marker_id.reserve(init_cap, init_cap * 10);
  }
  std::vector<int32_t> physical_pos;
  physical_pos.reserve(init_cap);
  // alleles of biallelic snps are a single character
  std::vector<char> allele1;
  allele1.reserve(init_cap);
  std::vector<char> allele2;
  allele2.reserve(init_cap);
  // individual metadata (and whether the ploidy of each individual was
  // guessed, because its genotypes were all missing in the first variants)
  std::vector<int> ploidy;
  std::vector<int> ploidy_guessed;
  // whether each individual had a haploid genotype on a sex chromosome or
  // mtDNA while its ploidy was unknown (which gives no information on its
  // ploidy), and whether its ploidy was then set to 2 only because no
  // individual had a known ploidy (e.g. a VCF of mtDNA, or of the Y)
  std::vector<char> hemizygous_call;
  std::vector<int> ploidy_hemizygous;
  std::vector<std::string> sample_names;
  std::string last_header_line; // the last line of the header has the samples
  bool header_parsed = false;
  bool first_variant = true;

  // individuals whose genotypes have all been missing (".") so far, and the
  // number of variants in which we still look for their ploidy (we only look
  // in the first variants, see ploidy_search_variants, so that the search
  // does not slow down parsing)
  std::vector<size_t> unknown_ploidy;
  int ploidy_lines_left = ploidy_search_variants;
  // whether the ploidies are known (and so the value for missing genotypes)
  bool ploidy_known = false;
  const unsigned char provisional_missing = 255;
  unsigned char missing_value = provisional_missing;
  size_t min_ploidy = SIZE_MAX;
  size_t max_ploidy = 0;
  bool mixed_ploidy = false;
  // per-individual maximum allele count recorded only while !ploidy_known
  // across multi-chunk ploidy discovery (empty on normal files)
  std::vector<size_t> indiv_max_alleles;
  // largest number of alleles of a genotype, which can not exceed max_ploidy
  size_t max_alleles = 0;
  // smallest number of alleles of a genotype that is not missing (SIZE_MAX if
  // none): with max_alleles, it tells whether all the genotypes have as many
  // alleles as the ploidy of their individual (see gt_merge_vcfs(), whose
  // first pass keeps the genotypes of each file to swap them later)
  size_t min_alleles = SIZE_MAX;

  // genotypes not yet written to the backing file
  // (resize() leaves the genotypes of a new chunk uninitialised: they are
  // all written by the parsers, or the parsing stops with an error)
  BkWriter::Buffer genotypes;
  const size_t genotypes_flush_size = 1 << 24;
  size_t n_individuals = 0;

  // once the ploidies are known: give the remaining unknown ploidies the
  // largest ploidy of the other individuals (or 2 if no ploidy could be
  // estimated), set the value for missing genotypes, check the genotypes so
  // far, and replace the provisional value for missing genotypes
  auto set_ploidy = [&]() {
    ploidy_guessed.assign(ploidy.size(), 0);
    ploidy_hemizygous.assign(ploidy.size(), 0);
    if (!unknown_ploidy.empty()) {
      int default_ploidy = 0;
      int min_known = INT_MAX;
      for (size_t i = 0; i < ploidy.size(); ++i) {
        if (ploidy[i] > 0) {
          default_ploidy = std::max(default_ploidy, ploidy[i]);
          min_known = std::min(min_known, ploidy[i]);
        }
      }
      // (no individual has a known ploidy, or known individuals have mixed
      // ploidies: those with haploid genotypes on sex chromosomes or mtDNA
      // are flagged, as their assigned ploidy is only a guess)
      const bool no_ploidy_known = (default_ploidy == 0);
      const bool mixed_known = !no_ploidy_known && (min_known < default_ploidy);
      if (no_ploidy_known) {
        default_ploidy = 2;
      }
      for (size_t i = 0; i < ploidy.size(); ++i) {
        if (ploidy[i] == 0) {
          ploidy[i] = default_ploidy;
          ploidy_guessed[i] = 1;
          ploidy_hemizygous[i] =
            (no_ploidy_known || mixed_known) && hemizygous_call[i];
        }
      }
      unknown_ploidy.clear();
    }
    min_ploidy = SIZE_MAX;
    max_ploidy = 0;
    for (size_t i = 0; i < ploidy.size(); ++i) {
      min_ploidy = std::min(min_ploidy, (size_t) ploidy[i]);
      max_ploidy = std::max(max_ploidy, (size_t) ploidy[i]);
    }
    mixed_ploidy = !ploidy.empty() && (min_ploidy < max_ploidy);
    if (max_ploidy > 253) {
      stop("ploidy larger than 253 is not supported");
    }
    missing_value = max_ploidy + 1;
    std::replace(genotypes.begin(), genotypes.end(), provisional_missing,
                 missing_value);
    // haploid ALT alleles read so far: as many ALT alleles as the ploidy of
    // their individual (the genotypes of a locus are one after the other,
    // and phased genotypes never have this value)
    if (!phased && (n_individuals > 0)) {
      for (size_t g = 0; g < genotypes.size(); g++) {
        if (genotypes[g] == haploid_alt_provisional) {
          genotypes[g] = (unsigned char) ploidy[g % n_individuals];
        }
      }
    }
    ploidy_known = true;
  };
  // a genotype can not have more alleles than max_ploidy (or more alleles
  // than the ploidy of its individual on mixed-ploidy files)
  auto check_alleles = [&]() {
    if (!ploidy_known) {
      return;
    }
    if (max_alleles > max_ploidy) {
      stop("a genotype has more than max_ploidy alleles. We estimate max_ploidy from the first variant in the vcf file, make sure that variant is representative of ploidy (e.g. it is not on a sex chromosome)");
    }
    if (!indiv_max_alleles.empty()) {
      if (mixed_ploidy) {
        for (size_t i = 0; i < ploidy.size(); ++i) {
          if (indiv_max_alleles[i] > (size_t) ploidy[i]) {
            stop_genotype_status(EXCEEDS_INDIV_PLOIDY,
                                 error_file.empty() ? "the VCF" :
                                   "the VCF " + error_file);
          }
        }
      }
      std::vector<size_t>().swap(indiv_max_alleles);
    }
  };

  std::vector<char*> line_start;
  std::vector<size_t> line_len;
  // the lines of a chunk that are biallelic snps
  std::vector<size_t> snp_lines;
  // the snps parsed by each thread (see below)
  std::vector<ParsedLines> parts;
  // add a biallelic snp to the loci metadata (in order), and its line to
  // the lines whose genotypes are read
  auto add_snp = [&](const SnpMeta &snp) {
    // find the index of the chromosome (loci are usually sorted by
    // chromosome, so we only need a lookup when the chromosome changes)
    if ((this_chromosome < 0) ||
        !chromosomes.is(this_chromosome, snp.field_start[0],
                        snp.field_len[0])) {
      this_chromosome = chromosomes.find_or_add(snp.field_start[0],
                                                snp.field_len[0]);
    }
    chromosome_index.push_back(this_chromosome + 1);
    physical_pos.push_back(snp.position);
    if (read_names) {
      add_locus_name(marker_id, snp.field_start, snp.field_len,
                     snp.position);
    }
    allele1.push_back(snp.alt);
    allele2.push_back(snp.ref);
    snp_lines.push_back(snp.line);
  };
  while (reader.next_chunk(line_start, line_len)) {
    snp_lines.clear();
    const size_t n_lines = line_start.size();
    size_t l = 0;
    // the lines are read one at a time until the ploidies are known (from
    // the first biallelic SNP variants), and then in parallel (below)
    for (; (l < n_lines) && !ploidy_known; l++) {
      char* line = line_start[l];
      size_t len = line_len[l];
      // skip empty lines
      if (len == 0) {
        continue;
      }
      // skip header lines (saving the last one, with the sample names)
      if (line[0] == '#') {
        if (!header_parsed) {
          last_header_line.assign(line, len);
        }
        continue;
      }

      if (!header_parsed) {
        // get the sample names, from the last line of the header
        std::vector<std::string> fields = split_line(last_header_line, "\t");
        for (unsigned int i = 9; i < fields.size(); ++i) {
          sample_names.push_back(fields[i]);
        }
        header_parsed = true;
      }

      // Find chromosome, position, ID, REF and ALT (the first 5 fields) in
      // the line, without copying them
      const char* field_start[5];
      size_t field_len[5];
      if (!find_locus_meta(line, len, field_start, field_len)) {
        stop("a variant line of the VCF has fewer than 5 fields");
      }

      // Skip records that are not biallelic SNPs before ploidy discovery,
      // so indels/CNVs (or records without GT FORMAT) cannot distort ploidy
      if (!is_biallelic_snp(field_len)) {
        continue;
      }

      const char* p_gt = NULL;
      if (!sample_names.empty()) {
        int fmt_st = first_genotype(line, line + len, p_gt);
        if (fmt_st != GENOTYPES_OK) {
          stop_genotype_status(fmt_st, error_file.empty() ? "the VCF" :
                               "the VCF " + error_file);
        }
      } else {
        p_gt = skip_fields(line, 9);
      }

      if (first_variant) {
        // get the ploidy of each individual from its genotype (the genotypes
        // start at the 10th field; a missing genotype "." gives no
        // information on ploidy, nor does a haploid genotype on a sex
        // chromosome or mtDNA, e.g. the X of a male, so for those
        // individuals we use their first genotype that is informative)
        const bool hemizygous_line =
          is_hemizygous_chromosome(field_start[0], field_len[0]);
        const char* p = p_gt;
        while (p != NULL) {
          int this_ploidy = genotype_ploidy(p);
          const bool hemizygous = hemizygous_line && (this_ploidy == 1);
          if (hemizygous) {
            this_ploidy = 0;
          }
          if (this_ploidy == 0) {
            unknown_ploidy.push_back(ploidy.size());
          }
          ploidy.push_back(this_ploidy);
          hemizygous_call.push_back(hemizygous);
          p = skip_fields(p, 1);
        }
        n_individuals = ploidy.size();
        // a tab at the end of the line would be read as an extra (empty)
        // genotype, and give the confusing error below
        if ((n_individuals > 0) && (line[len - 1] == '\t')) {
          stop("the first variant line of the VCF ends with a tab (an " +
               std::string("empty genotype field)"));
        }
        // each sample in the header needs a genotype (otherwise the error
        // would only come once the FBM is created, from its number of rows)
        if (n_individuals != sample_names.size()) {
          stop("the first variant line of the VCF has " +
               std::to_string(n_individuals) + " genotypes, but the header " +
               "line (#CHROM) has " + std::to_string(sample_names.size()) +
               " samples");
        }
        first_variant = false;
        reader.set_min_chunk_bytes(
          vcf_min_chunk_bytes(n_individuals, n_threads));
        if (unknown_ploidy.empty()) {
          set_ploidy();
        }
      } else if (!ploidy_known) {
        // look for the ploidy of the individuals with unknown ploidy
        ploidy_lines_left--;
        const bool hemizygous_line =
          is_hemizygous_chromosome(field_start[0], field_len[0]);
        const char* p = p_gt;
        size_t field = 9; // the field that p points to
        size_t n_unknown = 0; // individuals still with unknown ploidy
        for (size_t k = 0; k < unknown_ploidy.size(); k++) {
          size_t i = unknown_ploidy[k];
          // move to the genotype of this individual (the field 9 + i)
          if (p != NULL) {
            p = skip_fields(p, i + 9 - field);
            field = i + 9;
          }
          int this_ploidy = (p != NULL) ? genotype_ploidy(p) : 0;
          if (hemizygous_line && (this_ploidy == 1)) {
            this_ploidy = 0;
            hemizygous_call[i] = 1;
          }
          if (this_ploidy > 0) {
            ploidy[i] = this_ploidy;
          } else {
            unknown_ploidy[n_unknown++] = i;
          }
        }
        unknown_ploidy.resize(n_unknown);
        if (unknown_ploidy.empty() || (ploidy_lines_left == 0)) {
          set_ploidy();
          check_alleles();
        }
      }

      // Add the metadata and genotypes of this biallelic SNP
      SnpMeta snp;
      for (int f = 0; f < 3; f++) {
        snp.field_start[f] = field_start[f];
        snp.field_len[f] = field_len[f];
      }
      snp.position = parse_position(field_start[1], field_len[1]);
      snp.ref = field_start[3][0];
      snp.alt = field_start[4][0];
      snp.line = l;
      add_snp(snp);
      // (its line of the locus sidecar, keyed by its index among the
      // biallelic snps)
      if (loci_writer) {
        write_locus_line(*loci_writer, physical_pos.size(),
                         snp.field_start, snp.field_len, snp.position);
      }
    }
    if (l < n_lines) {
      // the other lines of the chunk, in parallel: each thread finds the
      // biallelic snps of a range of lines, with their metadata (and their
      // lines of the locus sidecar), which are then added in order
      int n_parts = (int) std::min((size_t) n_threads,
                                   (n_lines - l) / 4096 + 1);
      if ((int) parts.size() < n_parts) {
        parts.resize(n_parts);
      }
      const size_t first_line = l;
      // the key of the first snp of the chunk in the locus sidecar is the
      // number of snps so far + 1; that of each range is only known once
      // the snps of the ranges before it are counted
#pragma omp parallel for num_threads(n_parts) schedule(static, 1)
      for (int t = 0; t < n_parts; t++) {
        ParsedLines &part = parts[t];
        part.snps.clear();
        part.sidecar.buffer.clear();
        part.error = 0;
        size_t from = first_line + (n_lines - first_line) * t / n_parts;
        size_t to = first_line + (n_lines - first_line) * (t + 1) / n_parts;
        for (size_t j = from; j < to; j++) {
          const char* line = line_start[j];
          size_t len = line_len[j];
          // (empty lines and header lines are skipped)
          if ((len == 0) || (line[0] == '#')) {
            continue;
          }
          const char* field_start[5];
          size_t field_len[5];
          if (!find_locus_meta(line, len, field_start, field_len)) {
            part.error = 1;
            part.error_line = j;
            break;
          }
          if (!is_biallelic_snp(field_len)) {
            continue;
          }
          SnpMeta snp;
          if (!parse_position_ok(field_start[1], field_len[1],
                                 snp.position)) {
            part.error = 2;
            part.error_line = j;
            break;
          }
          for (int f = 0; f < 3; f++) {
            snp.field_start[f] = field_start[f];
            snp.field_len[f] = field_len[f];
          }
          snp.ref = field_start[3][0];
          snp.alt = field_start[4][0];
          snp.line = j;
          part.snps.push_back(snp);
        }
      }
      // stop at the first error of the chunk (the one a serial reading would
      // find)
      int error = 0;
      size_t error_line = n_lines;
      for (int t = 0; t < n_parts; t++) {
        if ((parts[t].error != 0) && (parts[t].error_line < error_line)) {
          error = parts[t].error;
          error_line = parts[t].error_line;
        }
      }
      if (error == 1) {
        stop("a variant line of the VCF has fewer than 5 fields");
      } else if (error == 2) {
        stop("the position of a variant is not a valid integer");
      }
      // the lines of the locus sidecar, in parallel (keyed by the index of
      // each snp among the biallelic snps of the file)
      if (loci_writer) {
        std::vector<size_t> first_key(n_parts, physical_pos.size() + 1);
        for (int t = 1; t < n_parts; t++) {
          first_key[t] = first_key[t - 1] + parts[t - 1].snps.size();
        }
#pragma omp parallel for num_threads(n_parts) schedule(static, 1)
        for (int t = 0; t < n_parts; t++) {
          ParsedLines &part = parts[t];
          for (size_t k = 0; k < part.snps.size(); k++) {
            const SnpMeta &snp = part.snps[k];
            write_locus_line(part.sidecar, first_key[t] + k, snp.field_start,
                             snp.field_len, snp.position);
          }
        }
      }
      // add the snps in order
      for (int t = 0; t < n_parts; t++) {
        const ParsedLines &part = parts[t];
        for (size_t k = 0; k < part.snps.size(); k++) {
          add_snp(part.snps[k]);
        }
        if (loci_writer) {
          loci_writer->add_lines(part.sidecar.buffer);
        }
      }
    }
    if (!read_genotypes) {
      Rcpp::checkUserInterrupt();
      continue;
    }
    // count the alternate alleles of each individual at the biallelic snps
    // of this chunk (or store their phased genotypes), in parallel (with the
    // provisional value for missing genotypes if the ploidies are not yet
    // known)
    size_t offset = genotypes.size();
    genotypes.resize(offset + snp_lines.size() * n_individuals);
    // (a pointer, not genotypes[offset], which is out of bounds when there
    // are no individuals and the vector is empty)
    unsigned char* chunk_genotypes = genotypes.data() + offset;
    unsigned char this_missing = ploidy_known ? missing_value :
      provisional_missing;
    // (haploid ALT alleles get a provisional value until the ploidies are
    // known)
    const int* this_ploidy = ploidy_known ? ploidy.data() : NULL;
    long n_snp_lines = snp_lines.size();
    size_t chunk_max_alleles = 0;
    size_t chunk_min_alleles = SIZE_MAX;
    int status = GENOTYPES_OK;
    if (phased) {
      // (phased genotypes are diploid, so they never have more alleles than
      // max_ploidy)
#pragma omp parallel for num_threads(n_threads) schedule(static) \
      reduction(max:status)
      for (long k = 0; k < n_snp_lines; k++) {
        size_t l = snp_lines[k];
        size_t bad_indiv;
        int line_status = phased_genotype_bytes(
          line_start[l], line_len[l], chunk_genotypes + k * n_individuals,
          n_individuals, this_missing, phased_bytes, bad_indiv);
        status = std::max(status, line_status);
      }
      if (status != GENOTYPES_OK) {
        stop_phased_genotypes(line_start, line_len, snp_lines, n_individuals,
                              phased_bytes, sample_names, error_file);
      }
    } else if (ploidy_known && !mixed_ploidy) {
      // uniform-ploidy fast path: zero per-individual ploidy checks in loop
#ifdef _OPENMP
#pragma omp parallel for num_threads(n_threads) schedule(static) \
      reduction(max:chunk_max_alleles) reduction(min:chunk_min_alleles) \
      reduction(max:status)
#endif
      for (long k = 0; k < n_snp_lines; k++) {
        size_t l = snp_lines[k];
        int line_status = count_alt_alleles<false, false>(
          line_start[l], line_len[l], chunk_genotypes + k * n_individuals,
          n_individuals, this_missing, '1', chunk_max_alleles,
          chunk_min_alleles, this_ploidy);
        status = std::max(status, line_status);
      }
      // (the first error of the chunk, found by parsing its lines again)
      if (status != GENOTYPES_OK) {
        stop_unphased_genotypes(line_start, line_len, snp_lines,
                                n_individuals,
                                error_file.empty() ? "the VCF" :
                                  "the VCF " + error_file);
      }
    } else if (ploidy_known) {
      // mixed-ploidy path: enforce n_alleles <= ploidy[i] per individual
#ifdef _OPENMP
#pragma omp parallel for num_threads(n_threads) schedule(static) \
      reduction(max:chunk_max_alleles) reduction(min:chunk_min_alleles) \
      reduction(max:status)
#endif
      for (long k = 0; k < n_snp_lines; k++) {
        size_t l = snp_lines[k];
        int line_status = count_alt_alleles<true, false>(
          line_start[l], line_len[l], chunk_genotypes + k * n_individuals,
          n_individuals, this_missing, '1', chunk_max_alleles,
          chunk_min_alleles, this_ploidy, min_ploidy);
        status = std::max(status, line_status);
      }
      if (status != GENOTYPES_OK) {
        stop_unphased_genotypes(line_start, line_len, snp_lines,
                                n_individuals,
                                error_file.empty() ? "the VCF" :
                                  "the VCF " + error_file,
                                this_ploidy, min_ploidy, max_ploidy, true);
      }
    } else {
      // delayed ploidy discovery across chunks: record per-individual max
      // allele counts to verify once set_ploidy() resolves all ploidies
      if (n_individuals > 0) {
        if (indiv_max_alleles.empty()) {
          indiv_max_alleles.assign(n_individuals, 0);
        }
#ifdef _OPENMP
        const int n_t = std::max(1, n_threads);
#else
        const int n_t = 1;
#endif
        const size_t indiv_stride = ((n_individuals + 15) / 16 + 1) * 16;
        std::vector<size_t> t_max((size_t) n_t * indiv_stride, 0);
#ifdef _OPENMP
#pragma omp parallel num_threads(n_t) \
        reduction(max:chunk_max_alleles) reduction(min:chunk_min_alleles) \
        reduction(max:status)
#endif
        {
#ifdef _OPENMP
          const size_t tid = (size_t) omp_get_thread_num();
#else
          const size_t tid = 0;
#endif
          size_t* local_max = t_max.data() + tid * indiv_stride;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
          for (long k = 0; k < n_snp_lines; k++) {
            size_t l = snp_lines[k];
            int line_status = count_alt_alleles<false, true>(
              line_start[l], line_len[l], chunk_genotypes + k * n_individuals,
              n_individuals, this_missing, '1', chunk_max_alleles,
              chunk_min_alleles, NULL, 0, local_max);
            status = std::max(status, line_status);
          }
        }
        for (int t = 0; t < n_t; t++) {
          const size_t* local_max = t_max.data() + (size_t) t * indiv_stride;
          for (size_t i = 0; i < n_individuals; i++) {
            if (local_max[i] > indiv_max_alleles[i]) {
              indiv_max_alleles[i] = local_max[i];
            }
          }
        }
      } else {
        for (long k = 0; k < n_snp_lines; k++) {
          size_t l = snp_lines[k];
          int line_status = count_alt_alleles<false, false>(
            line_start[l], line_len[l], chunk_genotypes,
            0, this_missing, '1', chunk_max_alleles, chunk_min_alleles, NULL);
          status = std::max(status, line_status);
        }
      }
      if (status != GENOTYPES_OK) {
        stop_unphased_genotypes(line_start, line_len, snp_lines,
                                n_individuals,
                                error_file.empty() ? "the VCF" :
                                  "the VCF " + error_file);
      }
    }
    if (status != GENOTYPES_OK) {
      stop_genotype_status(status, error_file.empty() ? "the VCF" :
                             "the VCF " + error_file);
    }
    max_alleles = std::max(max_alleles, chunk_max_alleles);
    min_alleles = std::min(min_alleles, chunk_min_alleles);
    check_alleles();
    // write the genotypes to the backing file (once the value for missing
    // genotypes is known), in the background, while the next chunks are
    // read (genotypes is then the empty buffer of the previous write)
    if (ploidy_known && (genotypes.size() >= genotypes_flush_size)) {
      writer->write_async(genotypes);
    }
    Rcpp::checkUserInterrupt();
  }
  if (!header_parsed && !last_header_line.empty()) {
    std::vector<std::string> fields = split_line(last_header_line, "\t");
    for (unsigned int i = 9; i < fields.size(); ++i) {
      sample_names.push_back(fields[i]);
    }
    header_parsed = true;
  }
  if (!ploidy_known) {
    if (first_variant && !sample_names.empty()) {
      ploidy.assign(sample_names.size(), 0);
      hemizygous_call.assign(sample_names.size(), 0);
      unknown_ploidy.resize(sample_names.size());
      for (size_t i = 0; i < sample_names.size(); ++i) {
        unknown_ploidy[i] = i;
      }
      n_individuals = sample_names.size();
    }
    if (!first_variant || !sample_names.empty()) {
      set_ploidy();
      check_alleles();
    }
  }
  if (read_genotypes) {
    writer->write_async(genotypes);
    genotypes.shrink_to_fit();
    writer->finish();
  }
  if (loci_writer) {
    loci_writer->finish();
  }

  // with integer chromosomes, replace the index of the chromosome of each
  // locus by its code, and write the names to the chromosome sidecar
  if (chromosomes_as_int) {
    const StringBuffer &names = chromosomes.names;
    auto name_of = [&](size_t k, const char* &start, size_t &len) {
      start = names.chars.data() + names.starts[k];
      len = names.starts[k + 1] - names.starts[k];
    };
    std::vector<int> codes = chromosome_int_codes(names.size(), name_of);
    for (size_t i = 0; i < chromosome_index.size(); i++) {
      chromosome_index[i] = codes[chromosome_index[i] - 1];
    }
    if (!chromosomes_file.empty()) {
      write_chromosome_sidecar(chromosomes_file, codes, name_of);
    }
  }

  // create the loci table; alleles are converted to strings reusing a single
  // R string for each character, and the C++ vectors are freed as soon as
  // they have been copied into R
  IntegerVector chromosome_r(chromosome_index.begin(), chromosome_index.end());
  std::vector<int>().swap(chromosome_index);
  IntegerVector physical_pos_r(physical_pos.begin(), physical_pos.end());
  std::vector<int32_t>().swap(physical_pos);
  // (as raw vectors, with alleles_as_raw, for gt_merge_vcfs(), which matches
  // them in C++: this avoids a string for each allele)
  SEXP allele1_r = alleles_as_raw ?
    (SEXP) RawVector(allele1.begin(), allele1.end()) :
    (SEXP) chars_to_strings(allele1);
  std::vector<char>().swap(allele1);
  Shield<SEXP> allele1_protect(allele1_r);
  SEXP allele2_r = alleles_as_raw ?
    (SEXP) RawVector(allele2.begin(), allele2.end()) :
    (SEXP) chars_to_strings(allele2);
  std::vector<char>().swap(allele2);
  Shield<SEXP> allele2_protect(allele2_r);
  List loci_table = List::create(Named("chromosome") = chromosome_r,
                                 _["physical.pos"] = physical_pos_r,
                                 _["allele1"] = allele1_r,
                                 _["allele2"] = allele2_r);
  if (read_names) {
    loci_table["marker.ID"] = marker_id.to_r();
  }

  // Return a list containing the loci table and the ploidy vector (with
  // whether each ploidy was guessed)
  return (List::create(Named("loci_tbl") = loci_table,
                       Named("chromosome_names") = chromosomes_as_int ?
                         CharacterVector(0) : chromosomes.names.to_r(),
                       Named("sample_names") = sample_names,
                       Named("ploidy") = ploidy,
                       Named("ploidy_guessed") = LogicalVector(
                         ploidy_guessed.begin(), ploidy_guessed.end()),
                       Named("ploidy_hemizygous") = LogicalVector(
                         ploidy_hemizygous.begin(), ploidy_hemizygous.end()),
                       Named("min_alleles") = (min_alleles == SIZE_MAX) ?
                         NA_INTEGER : (int) min_alleles,
                       Named("max_alleles") = (int) max_alleles));
}

/******************************************************************************/

/**
 * @brief The targets of the genotypes of a file in the FBM of several merged
 *   files
 * @details The rows and columns of the merged FBM where vcf_merge_genotypes()
 *   and bk_merge_genotypes() write the genotypes of a file, with the alleles
 *   to swap and the ploidy of its individuals, checked by
 *   check_merge_targets() and copied into C++ vectors (so that the parallel
 *   loops do not touch R objects).
 */
struct MergeTargets {
  unsigned char* bm; // the raw bytes of the merged FBM (column-major)
  size_t n_rows; // number of rows of the merged FBM
  size_t n_cols; // number of columns of the merged FBM
  size_t n_individuals; // number of individuals of the file
  long n_snps; // number of biallelic snps of the file
  bool any_swap; // whether `swap` was given (not empty)
  bool reorder; // whether the rows are given by `row` (not row_offset)
  std::vector<size_t> row_vec; // the row of each individual (with reorder)
  std::vector<int> col_vec; // the column of each snp (-1 if not kept)
  std::vector<char> swap_vec; // whether the alleles of each snp are swapped
  std::vector<int> ploidy_vec; // the ploidy of each individual
};

/**
 * @brief Check where the genotypes of a file go in the FBM of several merged
 *   files
 * @details The checks shared by vcf_merge_genotypes() and
 *   bk_merge_genotypes(): the rows of the file (row_offset onwards, or
 *   `row`) and the columns of its snps must be within the FBM, and `swap`
 *   must be empty or have one value per snp.
 * @param BM the merged FBM.code256
 * @param row_offset the (0-based) row of the first individual of the file
 *   (ignored if `row` is not empty)
 * @param row the (0-based) row of each individual, or an empty vector
 * @param col the (0-based) column of each biallelic snp (-1 or NA if not
 *   kept)
 * @param swap whether the alleles of each snp are swapped, or an empty vector
 * @param ploidy the ploidy of each individual of the file
 * @return the checked targets (see MergeTargets)
 */
inline MergeTargets check_merge_targets(Environment BM, int row_offset,
                                        const IntegerVector& row,
                                        const IntegerVector& col,
                                        const LogicalVector& swap,
                                        const IntegerVector& ploidy) {
  MergeTargets t;
  XPtr<FBM_RW> xp_bm = BM["address_rw"];
  t.bm = static_cast<unsigned char*>(xp_bm->matrix());
  t.n_rows = xp_bm->nrow();
  t.n_cols = xp_bm->ncol();
  t.n_individuals = ploidy.size();
  t.n_snps = col.size();
  t.any_swap = swap.size() > 0;
  t.reorder = row.size() > 0;
  // check that the rows and columns of this file are within the FBM
  if (t.reorder) {
    if ((size_t) row.size() != t.n_individuals) {
      stop("'row' should have one value per individual");
    }
    t.row_vec.resize(t.n_individuals);
    for (size_t i = 0; i < t.n_individuals; i++) {
      if ((row[i] == NA_INTEGER) || (row[i] < 0) ||
          ((size_t) row[i] >= t.n_rows)) {
        stop("'row' is out of the bounds of the merged FBM");
      }
      t.row_vec[i] = row[i];
    }
  } else if ((row_offset < 0) ||
             ((size_t) row_offset + t.n_individuals > t.n_rows)) {
    stop("the merged FBM does not have enough rows for this file");
  }
  for (long k = 0; k < t.n_snps; k++) {
    if ((col[k] != NA_INTEGER) && (col[k] >= 0) &&
        ((size_t) col[k] >= t.n_cols)) {
      stop("'col' is out of the bounds of the merged FBM");
    }
  }
  if (t.any_swap && (swap.size() != t.n_snps)) {
    stop("'swap' should have one value per biallelic snp");
  }
  // (copies, so that the parallel loops do not touch R objects)
  t.col_vec.assign(col.begin(), col.end());
  t.swap_vec.assign(t.n_snps, 0);
  if (t.any_swap) {
    for (long k = 0; k < t.n_snps; k++) {
      t.swap_vec[k] = (swap[k] == TRUE);
    }
  }
  t.ploidy_vec.resize(t.n_individuals);
  for (size_t i = 0; i < t.n_individuals; i++) {
    if ((ploidy[i] == NA_INTEGER) || (ploidy[i] <= 0)) {
      stop("'ploidy' must contain positive integers");
    }
    t.ploidy_vec[i] = ploidy[i];
  }
  return t;
}

/******************************************************************************/

/**
 * @brief Write the genotypes of a VCF into the FBM of several merged VCFs
 * @details This is the second pass of gt_merge_vcfs() and gt_concat_vcfs():
 *   their first pass read the loci of each VCF (with vcf_to_bk(read_genotypes
 *   = false)) and matched them across files, giving the column of the merged
 *   FBM of each biallelic snp of this file. This function reads the VCF again,
 *   and writes the number of alternate alleles of each of its individuals at
 *   each of its biallelic snps that is kept straight into its column of the
 *   merged FBM, in the rows of this file (row_offset onwards, or the rows
 *   given by `row`). The FBM is column-major, so each snp is a contiguous
 *   block of n_individuals bytes (unless the rows are given by `row`, in which
 *   case the genotypes of a snp are counted in a buffer, then copied to their
 *   rows); the snps of a chunk of lines go to different columns, so they are
 *   written in parallel (with n_threads threads), as are the blocks of a BGZF
 *   file decompressed.
 *
 *   The snps are numbered as in the first pass (in the order of the file, with
 *   the same test, is_biallelic_snp()), so the file must not change between
 *   the two passes (we check that it has the same number of biallelic snps).
 * @param filename The name of the VCF file to read
 * @param BM The merged FBM.code256 (with at least row_offset +
 *   length(ploidy) rows)
 * @param row_offset The (0-based) row of the first individual of this file
 *   (ignored if `row` is not empty)
 * @param row The (0-based) row of each individual of this file in the merged
 *   FBM (e.g. to put the individuals of the file in the order of the FBM), or
 *   an empty vector (rows row_offset onwards)
 * @param col The (0-based) column of each biallelic snp of the file in the
 *   merged FBM, or -1 for snps that are not kept
 * @param swap Whether the alleles of each snp are swapped to match the merged
 *   locus (its REF alleles are counted, rather than its ALT alleles), or an
 *   empty vector (no swapping)
 * @param ploidy The ploidy of each individual of the file (from the first
 *   pass)
 * @param missing_value The value of missing genotypes in the merged FBM
 *   (its largest ploidy + 1)
 * @param n_threads The number of threads
 * @param alleles_as_raw Whether to return the alleles as raw vectors (of
 *   their characters) rather than character vectors
 * @param phased_lut An empty vector to store the number of alternate alleles
 *   of each genotype, or the bytes of phased genotypes (see vcf_to_bk(); the
 *   alleles of phased genotypes are never swapped)
 * @param sample_names The names of the individuals of the file (used in the
 *   errors of phased genotypes)
 */
// [[Rcpp::export]]
void vcf_merge_genotypes(std::string filename, Environment BM, int row_offset,
                         const IntegerVector& row, const IntegerVector& col,
                         const LogicalVector& swap,
                         const IntegerVector& ploidy, int missing_value,
                         int n_threads = 1,
                         IntegerVector phased_lut = IntegerVector::create(),
                         CharacterVector sample_names =
                           CharacterVector::create()) {
  // are we storing phased genotypes? (as bytes of phased_lut; their alleles
  // are never swapped)
  unsigned char phased_bytes[4] = {0, 0, 0, 0};
  const bool phased = read_phased_lut(phased_lut, phased_bytes);
  std::vector<std::string> samples;
  if (phased) {
    for (long k = 0; k < swap.size(); k++) {
      if (swap[k] == TRUE) {
        stop("the alleles of phased genotypes can not be swapped");
      }
    }
    samples = Rcpp::as<std::vector<std::string> >(sample_names);
  }
  // check where the genotypes go in the merged FBM (see
  // check_merge_targets()), and move the checked targets into local
  // variables, which the parallel loop below uses as before
  MergeTargets targets = check_merge_targets(BM, row_offset, row, col, swap,
                                             ploidy);
  unsigned char* bm = targets.bm;
  size_t n_rows = targets.n_rows; // number of rows of the merged FBM
  size_t n_individuals = targets.n_individuals;
  long n_snps = targets.n_snps;
  bool reorder = targets.reorder;
  std::vector<size_t> row_vec = std::move(targets.row_vec);
  std::vector<int> col_vec = std::move(targets.col_vec);
  std::vector<char> swap_vec = std::move(targets.swap_vec);
  std::vector<int> ploidy_vec = std::move(targets.ploidy_vec);
  if ((missing_value < 1) || (missing_value > 255)) {
    stop("'missing_value' should be between 1 and 255");
  }
  // a genotype can not have more alleles than the largest ploidy of the file
  // (or more alleles than the ploidy of its individual on mixed-ploidy files)
  size_t min_ploidy = SIZE_MAX;
  size_t max_ploidy = 0;
  for (size_t i = 0; i < n_individuals; i++) {
    min_ploidy = std::min(min_ploidy, (size_t) ploidy_vec[i]);
    max_ploidy = std::max(max_ploidy, (size_t) ploidy_vec[i]);
  }
  const bool mixed_ploidy = (n_individuals > 0) && (min_ploidy < max_ploidy);
  const unsigned char missing = (unsigned char) missing_value;

  LineReader reader(filename, n_threads);
  reader.set_min_chunk_bytes(vcf_min_chunk_bytes(n_individuals, n_threads));
  std::vector<char*> line_start;
  std::vector<size_t> line_len;
  // the lines of a chunk that are biallelic snps kept in the merge, and the
  // number (in the file) of each of these snps
  std::vector<size_t> snp_lines;
  std::vector<long> snp_number;
  // with reordered rows, the genotypes of the snps of a chunk (one slice of
  // n_individuals per snp, so that the threads write to different slices;
  // uninitialised because every slice is overwritten before being copied)
  BkWriter::Buffer scratch;
  long k = 0; // number of biallelic snps read so far
  while (reader.next_chunk(line_start, line_len)) {
    snp_lines.clear();
    snp_number.clear();
    for (size_t l = 0; l < line_start.size(); l++) {
      // skip empty lines and header lines
      if ((line_len[l] == 0) || (line_start[l][0] == '#')) {
        continue;
      }
      const char* field_start[5];
      size_t field_len[5];
      if (!find_locus_meta(line_start[l], line_len[l], field_start,
                           field_len)) {
        stop("a variant line of the VCF has fewer than 5 fields");
      }
      if (!is_biallelic_snp(field_len)) {
        continue;
      }
      if (k >= n_snps) {
        stop("the VCF " + filename + " has more biallelic SNPs than when " +
             "its loci were read (it changed while being merged)");
      }
      if ((col_vec[k] != NA_INTEGER) && (col_vec[k] >= 0)) {
        snp_lines.push_back(l);
        snp_number.push_back(k);
      }
      k++;
    }
    // count the alternate alleles of each individual at the kept snps of
    // this chunk, in parallel, straight into their columns of the FBM (or,
    // with reordered rows, into the scratch buffer, and then into their rows)
    long n_snp_lines = snp_lines.size();
    if (reorder) {
      scratch.resize((size_t) n_snp_lines * n_individuals);
    }
    size_t chunk_max_alleles = 0;
    size_t chunk_min_alleles = SIZE_MAX; // (not used here)
    int status = GENOTYPES_OK;
    if (phased) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(n_threads) schedule(static) \
      reduction(max:status)
#endif
      for (long s = 0; s < n_snp_lines; s++) {
        size_t l = snp_lines[s];
        long snp = snp_number[s];
        unsigned char* col_start = bm + n_rows * (size_t) col_vec[snp];
        unsigned char* dest = reorder ?
          scratch.data() + (size_t) s * n_individuals : col_start + row_offset;
        size_t bad_indiv;
        int line_status = phased_genotype_bytes(
          line_start[l], line_len[l], dest, n_individuals, missing,
          phased_bytes, bad_indiv);
        if (line_status != GENOTYPES_OK) {
          status = std::max(status, line_status);
          continue;
        }
        if (reorder) {
          for (size_t i = 0; i < n_individuals; i++) {
            col_start[row_vec[i]] = dest[i];
          }
        }
      }
    } else if (!mixed_ploidy) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(n_threads) schedule(static) \
      reduction(max:chunk_max_alleles) reduction(min:chunk_min_alleles) \
      reduction(max:status)
#endif
      for (long s = 0; s < n_snp_lines; s++) {
        size_t l = snp_lines[s];
        long snp = snp_number[s];
        unsigned char* col_start = bm + n_rows * (size_t) col_vec[snp];
        unsigned char* dest = reorder ?
          scratch.data() + (size_t) s * n_individuals : col_start + row_offset;
        int line_status = count_alt_alleles<false, false>(
          line_start[l], line_len[l], dest, n_individuals, missing,
          swap_vec[snp] ? '0' : '1', chunk_max_alleles, chunk_min_alleles,
          ploidy_vec.data());
        if (line_status != GENOTYPES_OK) {
          status = std::max(status, line_status);
          continue;
        }
        if (reorder) {
          for (size_t i = 0; i < n_individuals; i++) {
            col_start[row_vec[i]] = dest[i];
          }
        }
      }
    } else {
#ifdef _OPENMP
#pragma omp parallel for num_threads(n_threads) schedule(static) \
      reduction(max:chunk_max_alleles) reduction(min:chunk_min_alleles) \
      reduction(max:status)
#endif
      for (long s = 0; s < n_snp_lines; s++) {
        size_t l = snp_lines[s];
        long snp = snp_number[s];
        unsigned char* col_start = bm + n_rows * (size_t) col_vec[snp];
        unsigned char* dest = reorder ?
          scratch.data() + (size_t) s * n_individuals : col_start + row_offset;
        int line_status = count_alt_alleles<true, false>(
          line_start[l], line_len[l], dest, n_individuals, missing,
          swap_vec[snp] ? '0' : '1', chunk_max_alleles, chunk_min_alleles,
          ploidy_vec.data(), min_ploidy);
        if (line_status != GENOTYPES_OK) {
          status = std::max(status, line_status);
          continue;
        }
        if (reorder) {
          for (size_t i = 0; i < n_individuals; i++) {
            col_start[row_vec[i]] = dest[i];
          }
        }
      }
    }
    if (status != GENOTYPES_OK) {
      // (the first error of the chunk, found by parsing its lines again)
      if (phased) {
        stop_phased_genotypes(line_start, line_len, snp_lines, n_individuals,
                              phased_bytes, samples, filename);
      } else {
        stop_unphased_genotypes(line_start, line_len, snp_lines,
                                n_individuals, "the VCF " + filename,
                                ploidy_vec.data(), min_ploidy, max_ploidy,
                                mixed_ploidy);
      }
      stop_genotype_status(status, "the VCF " + filename);
    }
    if (chunk_max_alleles > max_ploidy) {
      stop("a genotype of the VCF " + filename + " has more than max_ploidy " +
           "alleles. We estimate max_ploidy from the first variant in the " +
           "vcf file, make sure that variant is representative of ploidy " +
           "(e.g. it is not on a sex chromosome)");
    }
    Rcpp::checkUserInterrupt();
  }
  if (k != n_snps) {
    stop("the VCF " + filename + " has fewer biallelic SNPs than when its " +
         "loci were read (it changed while being merged)");
  }
}

/******************************************************************************/

/**
 * @brief Copy the genotypes of a VCF, kept in a backing file, into the FBM of
 *   several merged VCFs
 * @details This is the second pass of gt_merge_vcfs() when its first pass kept
 *   the genotypes of each VCF in a temporary backing file (as vcf_to_bk()
 *   writes it, one byte per genotype, the genotypes of a biallelic snp one
 *   after the other): as vcf_merge_genotypes(), but the genotypes of each snp
 *   are copied from that file instead of being read again from the VCF. The
 *   file is read a chunk of snps at a time, and the snps of a chunk (which go
 *   to different columns of the merged FBM) are copied in parallel.
 *
 *   Swapped alleles are only possible when every genotype that is not missing
 *   has as many alleles as the ploidy of its individual (which gt_merge_vcfs()
 *   checks), so that the number of REF alleles is the ploidy minus the number
 *   of ALT alleles.
 * @param cache_file The backing file with the genotypes of the VCF
 * @param BM,row_offset,row,col,swap,ploidy,missing_value,n_threads As in
 *   vcf_merge_genotypes()
 * @param cache_missing The value of missing genotypes in cache_file
 */
// [[Rcpp::export]]
void bk_merge_genotypes(std::string cache_file, Environment BM, int row_offset,
                        const IntegerVector& row, const IntegerVector& col,
                        const LogicalVector& swap,
                        const IntegerVector& ploidy, int cache_missing,
                        int missing_value, int n_threads = 1) {
  if (n_threads < 1) {
    stop("'n_threads' should be a positive integer");
  }
  // check where the genotypes go in the merged FBM (see
  // check_merge_targets()), and move the checked targets into local
  // variables, which the parallel loop below uses as before
  MergeTargets targets = check_merge_targets(BM, row_offset, row, col, swap,
                                             ploidy);
  unsigned char* bm = targets.bm;
  size_t n_rows = targets.n_rows; // number of rows of the merged FBM
  size_t n_individuals = targets.n_individuals;
  long n_snps = targets.n_snps;
  bool reorder = targets.reorder;
  std::vector<size_t> row_vec = std::move(targets.row_vec);
  std::vector<int> col_vec = std::move(targets.col_vec);
  std::vector<char> swap_vec = std::move(targets.swap_vec);
  std::vector<int> ploidy_vec = std::move(targets.ploidy_vec);
  if ((missing_value < 1) || (missing_value > 255) || (cache_missing < 1) ||
      (cache_missing > 255)) {
    stop("'missing_value' and 'cache_missing' should be between 1 and 255");
  }
  if (n_individuals == 0) {
    return;
  }
  const unsigned char missing = (unsigned char) missing_value;
  const unsigned char c_missing = (unsigned char) cache_missing;
  // genotypes are copied as they are when the missing values are the same
  const bool plain_copy = (missing == c_missing) && !reorder;

  // (closed when we return or stop)
  std::unique_ptr<std::FILE, int (*)(std::FILE*)> file(
    std::fopen(cache_file.c_str(), "rb"), std::fclose);
  std::FILE* fp = file.get();
  if (fp == NULL) {
    stop("could not open the genotypes of a VCF (" + cache_file + ")");
  }
  // a chunk of about 16 MB of genotypes
  long chunk_snps = std::max((long) 1,
                             (long) ((1 << 24) / n_individuals));
  std::vector<unsigned char> buffer;
  bool bad_swap = false;
  for (long k0 = 0; k0 < n_snps; k0 += chunk_snps) {
    long n_chunk = std::min(chunk_snps, n_snps - k0);
    size_t n_bytes = (size_t) n_chunk * n_individuals;
    buffer.resize(n_bytes);
    if (std::fread(buffer.data(), 1, n_bytes, fp) != n_bytes) {
      stop("the genotypes of a VCF (" + cache_file + ") are truncated");
    }
    int chunk_bad_swap = 0;
#pragma omp parallel for num_threads(n_threads) schedule(static) \
    reduction(max:chunk_bad_swap)
    for (long s = 0; s < n_chunk; s++) {
      long k = k0 + s;
      if ((col_vec[k] == NA_INTEGER) || (col_vec[k] < 0)) {
        continue;
      }
      const unsigned char* src = buffer.data() + (size_t) s * n_individuals;
      unsigned char* col_start = bm + n_rows * (size_t) col_vec[k];
      if (plain_copy && !swap_vec[k]) {
        std::memcpy(col_start + row_offset, src, n_individuals);
        continue;
      }
      for (size_t i = 0; i < n_individuals; i++) {
        unsigned char v = src[i];
        unsigned char out;
        if (v == c_missing) {
          out = missing;
        } else if (swap_vec[k]) {
          // the number of REF alleles
          int ref = ploidy_vec[i] - (int) v;
          chunk_bad_swap = std::max(chunk_bad_swap, (int) (ref < 0));
          out = (unsigned char) std::max(ref, 0);
        } else {
          out = v;
        }
        if (reorder) {
          col_start[row_vec[i]] = out;
        } else {
          col_start[row_offset + i] = out;
        }
      }
    }
    bad_swap = bad_swap || (chunk_bad_swap > 0);
    Rcpp::checkUserInterrupt();
  }
  // the file should hold the genotypes of n_snps snps, and no more
  if (std::fgetc(fp) != EOF) {
    stop("the genotypes of a VCF (" + cache_file + ") have more snps than " +
         "its loci");
  }
  if (bad_swap) {
    stop("a genotype has more alleles than the ploidy of its individual, " +
         std::string("so its alleles can not be swapped"));
  }
}
