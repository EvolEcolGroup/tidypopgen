/******************************************************************************/

/**
 * @file shared_helpers.h
 * @brief Small helpers shared by several C++ files: the final mix of the hash
 *   functions of the hash tables, and R strings of single characters
 *
 * @details
 * - mix64() is the finaliser of MurmurHash3 (fmix64), used by the hash
 *   functions of the three hash tables of the package (the chromosomes of
 *   the VCF parser, vcf_parser_fast.cpp; the sites of gt_merge_vcfs(),
 *   vcf_merge_sites.cpp; the addresses of strings of
 *   any_duplicated_strings_cpp(), strings_in_cpp.cpp), so that all the bits
 *   of the slot of a key depend on all the bits of the key. The tables
 *   themselves stay separate (their keys and probing differ).
 * - chars_to_strings() turns single characters (the alleles of biallelic
 *   SNPs) into an R character vector, creating one R string per distinct
 *   character.
 */

#ifndef TIDYPOPGEN_SHARED_HELPERS_H
#define TIDYPOPGEN_SHARED_HELPERS_H

#include <Rcpp.h>
#include <cstdint>
#include <vector>

/**
 * @brief The finaliser of MurmurHash3 (fmix64), or its first round only
 * @details Each round multiplies by an odd constant, between xor-shifts by
 *   33 bits, so that each bit of the result depends on all the bits of the
 *   input (Appleby 2011, MurmurHash3, https://github.com/aappleby/smhasher).
 *   The sites of gt_merge_vcfs() use both rounds (the full fmix64); the
 *   chromosomes of the VCF parser and the addresses of strings use the first
 *   round only, which is enough for their keys (and is what they used before
 *   this helper, so that their hash values, and so the layout of their
 *   tables, are unchanged).
 * @tparam rounds the number of rounds: 2 (fmix64) or 1
 * @param h the value to mix
 * @return the mixed value
 */
template <int rounds = 2>
inline uint64_t mix64(uint64_t h) {
  h ^= h >> 33;
  h *= 0xff51afd7ed558ccdULL;
  h ^= h >> 33;
  if (rounds == 2) {
    h *= 0xc4ceb9fe1a85ec53ULL;
    h ^= h >> 33;
  }
  return h;
}

/**
 * @brief Convert single characters into an R character vector
 * @details A single R string (CHARSXP) is created for each distinct
 *   character, and reused for all its elements (rather than creating a
 *   string for each element), so that the alleles of millions of loci are
 *   converted quickly. With na_for_zero, the character 0 (a missing allele)
 *   gives NA; otherwise the characters must not be 0.
 * @param x the characters
 * @param na_for_zero whether the character 0 gives NA
 * @return a character vector with a string of one character per element
 */
inline Rcpp::CharacterVector chars_to_strings(const std::vector<char> &x,
                                              bool na_for_zero = false) {
  Rcpp::CharacterVector res(x.size());
  // the R string of each of the 256 possible characters (created when first
  // needed; each is protected by being stored in res)
  std::vector<SEXP> char_strings(256, R_NilValue);
  for (size_t i = 0; i < x.size(); i++) {
    unsigned char c = x[i];
    if (na_for_zero && (c == 0)) {
      SET_STRING_ELT(res, i, NA_STRING);
      continue;
    }
    if (char_strings[c] == R_NilValue) {
      char_strings[c] = Rf_mkCharLen(&x[i], 1);
    }
    SET_STRING_ELT(res, i, char_strings[c]);
  }
  return res;
}

#endif // TIDYPOPGEN_SHARED_HELPERS_H
