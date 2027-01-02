#include <Rcpp.h>
#include <vector>
#include <string>
#include <cstdint>
#include "shared_helpers.h"

using namespace Rcpp;

// A site of several merged VCFs: its chromosome (code), position and alleles
// (a character, 0 if missing), the file (0-based) and the locus of that file
// (0-based) where it was first found, the number of files that have it, the
// last file that has it (a site gets at most one locus of each file: loci of
// the same file are never merged, as in bcftools merge), the next site at the
// same position (-1 if none), and its status: 0 if the site is kept; 1 if it
// is dropped because its alleles can not form a biallelic SNP (bcftools would
// make it multiallelic); 2 if it is dropped because the REF alleles of the
// loci at its position differ (then all the sites at its position are). The
// fields of a site are stored together (32 bytes), so that looking up a site
// touches a single cache line.
struct MergedSite {
  int chromosome;
  int position;
  int first_file;
  int first_locus;
  int n_files;
  int last_file;
  int next_at_pos;
  char allele_ref;
  char allele_alt;
  char status;
};

// The sites of several merged VCFs, to which the loci of the files are added
// one file at a time (see merge_sites_new() below), with a hash table to find
// the sites at a given chromosome and position. The table (open addressing,
// with linear probing) holds the first site at each position; further sites
// at the same position (from loci that could not be merged into a biallelic
// SNP, or that are at the same position in a file) follow it in a chain
// (next_at_pos). For each file, it keeps the site of each locus, and whether
// its alleles are swapped (5 bytes per locus), until they are used to write
// the genotypes of the file (see merge_sites_file_cols()).
class MergedSites {
public:
  std::vector<MergedSite> sites;
  // the site (0-based) of each locus of each file, and whether its alleles
  // are swapped
  std::vector<std::vector<int> > site_of_locus;
  std::vector<std::vector<char> > swap_of_locus;
  std::vector<bool> released; // whether the loci of a file were released
  // the first REF mismatches: site, file and locus (0-based), and the alleles
  // of the site and of the locus; and the number of mismatches
  static const size_t max_mismatches = 5;
  std::vector<int> mismatch_site, mismatch_file, mismatch_locus;
  std::vector<char> mismatch_site_ref, mismatch_site_alt;
  std::vector<char> mismatch_locus_ref, mismatch_locus_alt;
  double n_mismatches;
  double n_swapped;

  MergedSites(bool split_alt, int ref_rule,
              const CharacterVector& missing_alleles)
    : n_mismatches(0), n_swapped(0), split_alt(split_alt),
      ref_rule(ref_rule), slots(1 << 10, -1), n_positions(0) {
    // missing alleles of a single character (alleles of biallelic SNPs are a
    // single character)
    for (int i = 0; i < 256; i++) {
      missing[i] = false;
    }
    for (R_xlen_t i = 0; i < missing_alleles.size(); i++) {
      SEXP a = STRING_ELT(missing_alleles, i);
      if ((a != NA_STRING) && (LENGTH(a) == 1)) {
        missing[(unsigned char) CHAR(a)[0]] = true;
      }
    }
  }

  // add the loci of the next file, matching them with the sites so far;
  // returns the (1-based) loci of the file that created new sites (in the
  // order of the sites)
  IntegerVector add_file(const IntegerVector& chr, const IntegerVector& pos,
                         SEXP ref_r, SEXP alt_r) {
    R_xlen_t n_loci = chr.size();
    if ((Rf_xlength(pos) != n_loci) || (Rf_xlength(ref_r) != n_loci) ||
        (Rf_xlength(alt_r) != n_loci)) {
      stop("the loci of each file should have a chromosome, a position and "
           "two alleles");
    }
    // the alleles as characters (0 if missing), from character vectors (of
    // single characters) or raw vectors (of the characters)
    std::vector<char> ref = allele_codes(ref_r);
    std::vector<char> alt = allele_codes(alt_r);
    int f = site_of_locus.size();
    if (f == 0 && sites.empty() && n_loci > 0) {
      const size_t n_u = static_cast<size_t>(n_loci);
      sites.reserve(n_u);
      size_t target_slots = 1024;
      while (target_slots < n_u * 2 && target_slots < (size_t(1) << 30)) {
        target_slots <<= 1;
      }
      if (target_slots > slots.size()) {
        slots.assign(target_slots, -1);
      }
    }
    std::vector<int> site(n_loci, -1);
    std::vector<char> swap(n_loci, 0);
    std::vector<int> new_loci;
    if (f == 0 && n_loci > 0) {
      new_loci.reserve(static_cast<size_t>(n_loci));
    }
    const int* chr_ptr = chr.begin();
    const int* pos_ptr = pos.begin();
    R_xlen_t k = 0;
    while (k < n_loci) {
      // with millions of sites, finding the site of a locus is dominated by
      // two cache misses (its slot in the hash table, then the site), so we
      // prefetch the slot of a locus a few loci ahead, and then its first
      // site (prefetching is only a hint: it does not change the results).
      // (This is written here rather than in a helper function, which GCC
      // drops as if it had no effect.)
#if defined(__GNUC__) || defined(__clang__)
      size_t mask = slots.size() - 1;
      if (k + 2 * prefetch_distance < n_loci) {
        R_xlen_t ahead = k + 2 * prefetch_distance;
        __builtin_prefetch(slots.data() +
                           (hash(chr_ptr[ahead], pos_ptr[ahead]) & mask));
      }
      if (k + prefetch_distance < n_loci) {
        R_xlen_t ahead = k + prefetch_distance;
        int s_ahead = slots[hash(chr_ptr[ahead], pos_ptr[ahead]) & mask];
        if (s_ahead >= 0) {
          __builtin_prefetch(sites.data() + s_ahead);
        }
      }
#endif
      int this_chr = chr_ptr[k];
      int this_pos = pos_ptr[k];
      int head = find(this_chr, this_pos);
      // the loci of the file at this position (consecutive loci, e.g. a
      // multiallelic site split into biallelic records). Only consecutive
      // loci are grouped: loci at the same position elsewhere in the file
      // (e.g. in a VCF that is not sorted by position) are added one at a
      // time, in the order of the file, so they do not get the two-step
      // matching below (see gt_merge_vcfs())
      R_xlen_t group_end = k + 1;
      while ((group_end < n_loci) && (chr_ptr[group_end] == this_chr) &&
             (pos_ptr[group_end] == this_pos)) {
        group_end++;
      }
      if (group_end == k + 1) {
        // a single locus (the usual case)
        if (!match_locus(k, f, head, false, ref, alt, site, swap)) {
          place_locus(k, f, this_chr, this_pos, head, ref, alt, site,
                      new_loci);
        }
      } else {
        // several loci: they are first merged with the sites with the same
        // alleles, then with the sites whose alleles agree with theirs, and
        // only then can the others conflict with a site (so that e.g. the
        // records A/C and A/G of a file are not dropped because A/C
        // conflicts with the site A/G of an earlier file, before A/G is
        // merged with it)
        for (int exact = 1; exact >= 0; exact--) {
          for (R_xlen_t j = k; j < group_end; j++) {
            if (site[j] < 0) {
              match_locus(j, f, head, exact == 1, ref, alt, site, swap);
            }
          }
        }
        for (R_xlen_t j = k; j < group_end; j++) {
          if (site[j] < 0) {
            // (the first site at the position may be new)
            place_locus(j, f, this_chr, this_pos, find(this_chr, this_pos),
                        ref, alt, site, new_loci);
          }
        }
      }
      k = group_end;
    }
    site_of_locus.push_back(std::vector<int>());
    site_of_locus.back().swap(site);
    swap_of_locus.push_back(std::vector<char>());
    swap_of_locus.back().swap(swap);
    released.push_back(false);
    return IntegerVector(new_loci.begin(), new_loci.end());
  }

private:
  bool split_alt;
  int ref_rule;
  bool missing[256];
  std::vector<int> slots; // the first site at each position (-1 if empty)
  size_t n_positions; // the number of positions in the table

  // the alleles of a character vector (of single characters) or of a raw
  // vector (of characters) as characters, 0 if missing (NA or a missing
  // allele)
  std::vector<char> allele_codes(SEXP x) const {
    R_xlen_t n = Rf_xlength(x);
    std::vector<char> codes(n);
    if (TYPEOF(x) == RAWSXP) {
      const Rbyte* bytes = RAW(x);
      for (R_xlen_t i = 0; i < n; i++) {
        codes[i] = missing[bytes[i]] ? 0 : (char) bytes[i];
      }
    } else if (TYPEOF(x) == STRSXP) {
      for (R_xlen_t i = 0; i < n; i++) {
        SEXP a = STRING_ELT(x, i);
        unsigned char c = (a == NA_STRING) ? 0 : CHAR(a)[0];
        codes[i] = missing[c] ? 0 : (char) c;
      }
    } else {
      stop("the alleles should be a character or a raw vector");
    }
    return codes;
  }

  // whether two alleles agree: they are the same, or either is missing (an
  // unobserved allele, e.g. the ALT "." of a monomorphic locus, can be any)
  static bool alleles_agree(char a, char b) {
    return (a == b) || (a == 0) || (b == 0);
  }

  // merge locus k of file f with a site at its position (head is the first
  // site there, -1 if none) that is kept and has no locus of this file, and
  // whose alleles agree with those of the locus, filling in the missing
  // alleles of the site; returns whether such a site was found. A site with
  // the same alleles is preferred to one with the same alleles once swapped
  // (with ref_rule 2), and these to a site whose alleles only agree because
  // some are missing (e.g. a monomorphic A/.), and, if exact, only a site
  // with the same alleles (or swapped) is used
  bool match_locus(R_xlen_t k, int f, int head, bool exact,
                   const std::vector<char>& ref, const std::vector<char>& alt,
                   std::vector<int>& site, std::vector<char>& swap) {
    char this_ref = ref[k];
    char this_alt = alt[k];
    // the best site so far, and its rank (0 is the best)
    int match = -1;
    int match_rank = 4;
    for (int s = head; s >= 0; s = sites[s].next_at_pos) {
      const MergedSite &site_s = sites[s];
      if ((site_s.last_file == f) || (site_s.status != 0)) {
        continue;
      }
      int rank = 4;
      if ((this_ref == site_s.allele_ref) && (this_alt == site_s.allele_alt)) {
        rank = 0;
      } else if ((ref_rule == 2) && (this_ref == site_s.allele_alt) &&
                 (this_alt == site_s.allele_ref)) {
        rank = 1;
      } else if (exact) {
        continue;
      } else if (alleles_agree(this_ref, site_s.allele_ref) &&
                 alleles_agree(this_alt, site_s.allele_alt)) {
        rank = 2;
      } else if ((ref_rule == 2) &&
                 alleles_agree(this_ref, site_s.allele_alt) &&
                 alleles_agree(this_alt, site_s.allele_ref)) {
        rank = 3;
      }
      if (rank < match_rank) {
        match = s;
        match_rank = rank;
        if (rank == 0) {
          break;
        }
      }
    }
    if (match < 0) {
      return false;
    }
    bool swapped = (match_rank == 1) || (match_rank == 3);
    MergedSite &site_s = sites[match];
    if (site_s.allele_ref == 0) {
      site_s.allele_ref = swapped ? this_alt : this_ref;
    }
    if (site_s.allele_alt == 0) {
      site_s.allele_alt = swapped ? this_ref : this_alt;
    }
    site_s.last_file = f;
    site_s.n_files++;
    site[k] = match;
    if (swapped) {
      swap[k] = 1;
      n_swapped++;
    }
    return true;
  }

  /**
   * @brief Place a locus that could not be merged with a site
   * @details Locus k of file f could not be merged with a site at its
   *   position (see match_locus()). With ref_rule 0 or 1, its REF is
   *   compared with that of every site at its position: if it differs from
   *   any (both known), it is a REF mismatch, and every site at the position
   *   is dropped (status 2, also those already dropped because their ALT
   *   alleles differ), the mismatch is recorded (with ref_rule 0, to stop
   *   with an error; once per position), and the locus joins the first site
   *   at the position that has no locus of this file (or else becomes a new
   *   site, dropped as well). Comparing with every site, rather than only
   *   with the conflicting site, makes the sites kept independent of the
   *   order of the files: a position with any REF mismatch keeps no site
   *   (e.g. A/C, G/T and A/G with split_alt: A/G was kept as its own site
   *   in the order A/C, A/G, G/T, as G/T was only compared with A/C). Loci
   *   with a missing REF allele ("." or "0", which VCF does not allow) are
   *   the exception: such a locus leaves the REF of its site missing, and
   *   match_locus() merges a later locus whose alleles agree with that
   *   site, filling in its REF without comparing it with the other sites
   *   at the position, so the sites kept (and whether a mismatch is found)
   *   can then depend on the order of the files (e.g.
   *   A/G, ./C and T/C keep both A/G and T/C, with split_alt, in the order
   *   A/G, ./C, T/C, but not in the order A/G, T/C, ./C).
   *   Otherwise (or with ref_rule 2, whose REF mismatches are handled as
   *   below), the locus conflicts with the first site at its position that
   *   has no locus of this file, if any: a kept site is dropped as
   *   multiallelic (status 1), or, with split_alt, the locus becomes a new
   *   site at the same position, and a dropped site takes the locus as it
   *   is. With no such site, the locus becomes a new site (dropped if the
   *   sites at its position were dropped for a REF mismatch). This is only
   *   called for loci that could not be merged with a site, so the loop
   *   over the sites at the position adds no cost to the usual loci.
   * @param k the locus (0-based) of file f
   * @param f the file (0-based)
   * @param chr the chromosome (code) of the locus
   * @param pos the position of the locus
   * @param head the first site at the position (-1 if none)
   * @param ref,alt the REF and ALT alleles of the loci of the file
   * @param site the site of each locus of the file (updated)
   * @param new_loci the loci of the file that created new sites (updated)
   */
  void place_locus(R_xlen_t k, int f, int chr, int pos, int head,
                   const std::vector<char>& ref, const std::vector<char>& alt,
                   std::vector<int>& site, std::vector<int>& new_loci) {
    char this_ref = ref[k];
    char this_alt = alt[k];
    // the first site at the position that has no locus of this file (-1 if
    // none); with ref_rule 0 or 1, the first site whose REF differs from that
    // of the locus (both known; -1 if none), and whether the sites at the
    // position were dropped for a REF mismatch (they all are, if any is)
    int conflict = -1;
    int ref_site = -1;
    bool ref_dropped = false;
    for (int s = head; s >= 0; s = sites[s].next_at_pos) {
      const MergedSite &site_s = sites[s];
      if ((conflict < 0) && (site_s.last_file != f)) {
        conflict = s;
      }
      if (ref_rule == 2) {
        // REF mismatches are handled as other mismatches: only the
        // conflicting site matters
        if (conflict >= 0) {
          break;
        }
        continue;
      }
      if ((ref_site < 0) && (this_ref != 0) && (site_s.allele_ref != 0) &&
          (this_ref != site_s.allele_ref)) {
        ref_site = s;
      }
      ref_dropped = ref_dropped || (site_s.status == 2);
    }
    int s = conflict;
    if (ref_site >= 0) {
      // a REF mismatch: record it (to stop with an error if ref_rule is 0),
      // unless the position was already dropped for one
      if ((ref_rule == 0) && !ref_dropped) {
        if (mismatch_site.size() < max_mismatches) {
          mismatch_site.push_back(ref_site);
          mismatch_file.push_back(f);
          mismatch_locus.push_back(k);
          mismatch_site_ref.push_back(sites[ref_site].allele_ref);
          mismatch_site_alt.push_back(sites[ref_site].allele_alt);
          mismatch_locus_ref.push_back(this_ref);
          mismatch_locus_alt.push_back(this_alt);
        }
        n_mismatches++;
      }
      // and drop every site at the position, also those already dropped
      // because their ALT alleles differ (the locus joins the conflicting
      // site, if any, below)
      for (int t = head; t >= 0; t = sites[t].next_at_pos) {
        sites[t].status = 2;
      }
      ref_dropped = true;
    } else if ((conflict >= 0) && (sites[s].status == 0)) {
      if (split_alt) {
        // alleles that can not be merged into a biallelic SNP: a new site
        // at the same position
        s = -1;
      } else {
        // a multiallelic site: drop it
        sites[s].status = 1;
      }
    }
    // (otherwise, a site that is already dropped takes the locus as it is)
    if (s < 0) {
      // a new site (which already counts this file), dropped if the sites at
      // its position were dropped for a REF mismatch (so that the position
      // keeps no site)
      s = add(chr, pos, this_ref, this_alt, f, k, head);
      if (ref_dropped) {
        sites[s].status = 2;
      }
      new_loci.push_back(k + 1);
    } else if (sites[s].last_file != f) {
      sites[s].last_file = f;
      sites[s].n_files++;
    }
    site[k] = s;
  }

  // how many loci ahead we prefetch the first site at a position (and twice
  // as many for its slot in the hash table)
  static const R_xlen_t prefetch_distance = 8;


  // the first site at a chromosome and position (-1 if none)
  int find(int chr, int pos) const {
    size_t mask = slots.size() - 1;
    size_t i = hash(chr, pos) & mask;
    while (slots[i] >= 0) {
      const MergedSite &site_s = sites[slots[i]];
      if ((site_s.chromosome == chr) && (site_s.position == pos)) {
        return slots[i];
      }
      i = (i + 1) & mask;
    }
    return -1;
  }

  // add a new site, found at locus `locus` of file `file`, after the last
  // site at its position (head is the first site at that position, -1 if
  // none); returns its index
  int add(int chr, int pos, char ref, char alt, int file, int locus,
          int head) {
    int s = sites.size();
    MergedSite site_s = {chr, pos, file, locus, 1, file, -1, ref, alt, 0};
    sites.push_back(site_s);
    if (head >= 0) {
      // append the site to the chain of its position (in order of creation)
      int tail = head;
      while (sites[tail].next_at_pos >= 0) {
        tail = sites[tail].next_at_pos;
      }
      sites[tail].next_at_pos = s;
    } else {
      // a new position: put it in the hash table
      size_t mask = slots.size() - 1;
      size_t i = hash(chr, pos) & mask;
      while (slots[i] >= 0) {
        i = (i + 1) & mask;
      }
      slots[i] = s;
      n_positions++;
      // keep the table less than 70% full (so that probes stay short)
      if (10 * n_positions > 7 * slots.size()) {
        grow();
      }
    }
    return s;
  }

  // hash of a chromosome and a position (the final mix of MurmurHash3,
  // mix64(), so that all the bits of the slot depend on both)
  static uint32_t hash(int chr, int pos) {
    uint64_t h = ((uint64_t) (uint32_t) chr << 32) | (uint32_t) pos;
    return (uint32_t) mix64<2>(h);
  }

  // double the size of the hash table, and put back the first site of each
  // position
  void grow() {
    std::vector<int> old_slots(slots.size() * 2, -1);
    old_slots.swap(slots);
    size_t mask = slots.size() - 1;
    for (size_t j = 0; j < old_slots.size(); j++) {
      int s = old_slots[j];
      if (s < 0) {
        continue;
      }
      size_t i = hash(sites[s].chromosome, sites[s].position) & mask;
      while (slots[i] >= 0) {
        i = (i + 1) & mask;
      }
      slots[i] = s;
    }
  }
};

/**
 * @brief Convert the alleles of the merged sites into an R character vector
 * @details Missing alleles, coded 0, give NA (see chars_to_strings() in
 *   shared_helpers.h).
 * @param x the alleles (single characters, 0 if missing)
 * @return a character vector of single characters (or NA)
 */
inline CharacterVector alleles_to_r(const std::vector<char> &x) {
  return chars_to_strings(x, true);
}

// the sites of an external pointer created by merge_sites_new()
MergedSites* get_merged_sites(SEXP sites) {
  XPtr<MergedSites> ptr(sites);
  if (ptr.get() == NULL) {
    stop("the merged sites are no longer valid");
  }
  return ptr.get();
}

/******************************************************************************/

/**
 * @brief Match the biallelic SNPs of several VCFs into merged sites
 * @details The loci of the files are added one file at a time (with
 *   merge_sites_add_file(), all the loci of the first file, then of the
 *   second, ...), and each locus is merged with a site at the same chromosome
 *   and position, as in bcftools merge:
 *   - a locus whose alleles agree with those of a site (the same REF and ALT,
 *     or a missing allele, which can be any) is merged with it (a missing
 *     allele of the site is then filled in from the locus);
 *   - with ref_rule 2 ("swap"), a locus whose alleles agree with those of a
 *     site once swapped (its REF is the ALT of the site, and vice versa) is
 *     merged with it, and its genotypes will be swapped;
 *   - a locus with a different REF from that of any site at its position (both
 *     known) is a REF mismatch, which bcftools does not allow: with ref_rule 0
 *     ("error") it is recorded (and gt_merge_vcfs() stops), with ref_rule 1
 *     ("drop") every site at the position is dropped (and the locus merged
 *     with one of them, or added as a dropped site, so that later loci at the
 *     same position are dropped as well), so that a position with any REF
 *     mismatch keeps no site, whatever the order of the files (see
 *     place_locus(); loci with a missing REF allele, which VCF does not
 *     allow, are the exception); with ref_rule 2 it is treated as below.
 *     This holds also for sites already dropped for a different ALT (below);
 *   - other loci (the same REF, a different ALT: the merged site would be
 *     multiallelic, which a gen_tibble can not store) drop the site (as
 *     above), or, with split_alt (bcftools merge -m none), become a new site
 *     at the same position.
 *   A site with the same alleles as the locus is preferred to one whose
 *   alleles only agree because some are missing. A locus is never merged with
 *   a site that already has a locus of the same file (so loci at the same
 *   position in a file stay apart, as in bcftools); the loci of a file at the
 *   same position (e.g. a multiallelic site split into biallelic records) are
 *   all merged with the sites whose alleles agree with theirs before any of
 *   them conflicts with a site (only if they are consecutive in the file, as
 *   in a VCF sorted by position). A locus with no site at its position becomes
 *   a new site.
 *
 *   Only the sites, and the site of each locus (with whether its alleles are
 *   swapped), are kept: the loci of each file can be dropped once they have
 *   been added, so that the memory used does not grow with the loci of all the
 *   files at once.
 * @param split_alt whether loci with different alleles become separate sites
 *   (rather than dropping their site)
 * @param ref_rule what to do with REF mismatches: 0 (record them, to stop
 *   with an error), 1 (drop the site), 2 (swap the alleles if they match)
 * @param missing_alleles the alleles that are missing (besides NA)
 * @return an external pointer to the merged sites
 */
// [[Rcpp::export]]
SEXP merge_sites_new(bool split_alt, int ref_rule,
                     const CharacterVector& missing_alleles) {
  if ((ref_rule < 0) || (ref_rule > 2)) {
    stop("ref_rule should be 0, 1 or 2");
  }
  XPtr<MergedSites> ptr(new MergedSites(split_alt, ref_rule, missing_alleles),
                        true);
  return ptr;
}

/**
 * @brief Add the biallelic SNPs of the next file to the merged sites
 * @param sites the merged sites (from merge_sites_new())
 * @param chromosome the chromosome (an integer code, the same in all files)
 *   of each biallelic SNP of the file
 * @param position the position of each SNP
 * @param allele_ref the REF allele of each SNP (a character vector of single
 *   characters, or a raw vector of the characters)
 * @param allele_alt as allele_ref, for the ALT allele
 * @return the (1-based) SNPs of the file that created new sites, in the order
 *   of the sites (so that the sites can take the names of these SNPs)
 */
// [[Rcpp::export]]
IntegerVector merge_sites_add_file(SEXP sites, const IntegerVector& chromosome,
                                   const IntegerVector& position,
                                   SEXP allele_ref, SEXP allele_alt) {
  return get_merged_sites(sites)->add_file(chromosome, position, allele_ref,
                                           allele_alt);
}

/**
 * @brief The merged sites
 * @param sites the merged sites (from merge_sites_new())
 * @return a list with the vectors of each site (`chromosome`, `position`,
 *   `allele_ref`, `allele_alt`, `first_file` and `first_locus` (1-based),
 *   `n_files`, `status`), `n_swapped`, the number of loci whose alleles are
 *   swapped, and `ref_mismatch`, the (1-based) site, file and locus of the
 *   first REF mismatches (with ref_rule 0), with the alleles of the site and
 *   of the locus, and their number
 */
// [[Rcpp::export]]
List merge_sites_result(SEXP sites) {
  MergedSites* ms = get_merged_sites(sites);
  size_t n_sites = ms->sites.size();
  IntegerVector chromosome(n_sites), position(n_sites);
  IntegerVector first_file(n_sites), first_locus(n_sites);
  IntegerVector n_files(n_sites), status(n_sites);
  std::vector<char> allele_ref(n_sites), allele_alt(n_sites);
  for (size_t s = 0; s < n_sites; s++) {
    const MergedSite &site_s = ms->sites[s];
    chromosome[s] = site_s.chromosome;
    position[s] = site_s.position;
    first_file[s] = site_s.first_file + 1;
    first_locus[s] = site_s.first_locus + 1;
    n_files[s] = site_s.n_files;
    status[s] = site_s.status;
    allele_ref[s] = site_s.allele_ref;
    allele_alt[s] = site_s.allele_alt;
  }
  IntegerVector mismatch_site(ms->mismatch_site.begin(),
                              ms->mismatch_site.end());
  IntegerVector mismatch_file(ms->mismatch_file.begin(),
                              ms->mismatch_file.end());
  IntegerVector mismatch_locus(ms->mismatch_locus.begin(),
                               ms->mismatch_locus.end());
  return List::create(
    Named("chromosome") = chromosome,
    Named("position") = position,
    Named("allele_ref") = alleles_to_r(allele_ref),
    Named("allele_alt") = alleles_to_r(allele_alt),
    Named("first_file") = first_file,
    Named("first_locus") = first_locus,
    Named("n_files") = n_files,
    Named("status") = status,
    Named("n_swapped") = ms->n_swapped,
    Named("ref_mismatch") = List::create(
      Named("site") = mismatch_site + 1,
      Named("file") = mismatch_file + 1,
      Named("locus") = mismatch_locus + 1,
      Named("site_ref") = alleles_to_r(ms->mismatch_site_ref),
      Named("site_alt") = alleles_to_r(ms->mismatch_site_alt),
      Named("locus_ref") = alleles_to_r(ms->mismatch_locus_ref),
      Named("locus_alt") = alleles_to_r(ms->mismatch_locus_alt),
      Named("n") = ms->n_mismatches
    )
  );
}

/**
 * @brief The columns of the merged FBM of the biallelic SNPs of a file
 * @details The sites of the SNPs of the file are then released (each file
 *   is used once, to write its genotypes).
 * @param sites the merged sites (from merge_sites_new())
 * @param file the (1-based) file
 * @param site_col the (0-based) column of each site in the merged FBM (-1 if
 *   the site is not kept)
 * @return a list with `col`, the column of each SNP of the file, and `swap`,
 *   whether its alleles are swapped (an empty vector if none is)
 */
// [[Rcpp::export]]
List merge_sites_file_cols(SEXP sites, int file,
                           const IntegerVector& site_col) {
  MergedSites* ms = get_merged_sites(sites);
  if ((file < 1) || ((size_t) file > ms->site_of_locus.size()) ||
      ms->released[file - 1]) {
    stop("the sites of this file are not available");
  }
  if ((size_t) site_col.size() != ms->sites.size()) {
    stop("'site_col' should have one value per site");
  }
  std::vector<int> &site = ms->site_of_locus[file - 1];
  std::vector<char> &swap = ms->swap_of_locus[file - 1];
  IntegerVector col(site.size());
  bool any_swap = false;
  for (size_t k = 0; k < site.size(); k++) {
    col[k] = site_col[site[k]];
    any_swap = any_swap || swap[k];
  }
  LogicalVector swap_r(any_swap ? swap.size() : 0);
  if (any_swap) {
    for (size_t k = 0; k < swap.size(); k++) {
      swap_r[k] = swap[k];
    }
  }
  // release the sites of the loci of this file
  std::vector<int>().swap(site);
  std::vector<char>().swap(swap);
  ms->released[file - 1] = true;
  return List::create(Named("col") = col, Named("swap") = swap_r);
}
