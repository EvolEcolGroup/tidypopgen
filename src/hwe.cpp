#define STRICT_R_HEADERS
#include <Rcpp.h>
using namespace Rcpp;

#include "fbm_byte_acc.h"


// The functions below are used for HWE. They come from PLINK 1.90 under GPL3, based on
// #3848a39 on https://github.com/chrchang/plink-ng/1.9/plink_stats.c
// Full credit goes to the original authors of these functions (see below for details)

// This file is part of PLINK 1.90, copyright (C) 2005-2023 Shaun Purcell,
// Christopher Chang.
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.


#define SMALL_EPSILON 0.00000000000005684341886080801486968994140625
#define EXACT_TEST_BIAS 0.00000000000000000000000010339757656912845935892608650874535669572651386260986328125

/**
 * @brief Exact test of Hardy-Weinberg equilibrium at a biallelic locus.
 *
 * @details PLINK 1.90's SNPHWE2() (see the licence above), used by
 *   gt_grouped_hwe() (loci_hwe()) and loci_qc_cpp() (qc_report_loci()):
 *   the exact test of Wigginton, Cutler & Abecasis (2005), with the mid-p
 *   variant of Graffelman & Moreno (2013). Details from the original
 *   comments follow in the body.
 *
 *   References: Wigginton JE, Cutler DJ, Abecasis GR (2005) A note on exact
 *   tests of Hardy-Weinberg equilibrium. Am J Hum Genet 76:887-893.
 *   Graffelman J, Moreno V (2013) The mid p-value in exact tests for
 *   Hardy-Weinberg equilibrium. Stat Appl Genet Mol Biol 12:433-448.
 * @param obs_hets the number of heterozygotes
 * @param obs_hom1 the number of homozygotes for the first allele
 * @param obs_hom2 the number of homozygotes for the second allele
 * @param midp if non-zero, the mid-p value is returned
 * @return the p-value
 */
double SNPHWE2(int32_t obs_hets, int32_t obs_hom1, int32_t obs_hom2, uint32_t midp) {
  // This function implements an exact SNP test of Hardy-Weinberg
  // Equilibrium as described in Wigginton, JE, Cutler, DJ, and
  // Abecasis, GR (2005) A Note on Exact Tests of Hardy-Weinberg
  // Equilibrium. American Journal of Human Genetics. 76: 000 - 000.
  //
  // The original version was written by Jan Wigginton.
  //
  // This version was written by Christopher Chang.  It contains the following
  // improvements over the original SNPHWE():
  // - Proper handling of >64k genotypes.  Previously, there was a potential
  //   integer overflow.
  // - Detection and efficient handling of floating point overflow and
  //   underflow.  E.g. instead of summing a tail all the way down, the loop
  //   stops once the latest increment underflows the partial sum's 53-bit
  //   precision; this results in a large speedup when max heterozygote count
  //   >1k.
  // - No malloc() call.  It's only necessary to keep track of a few partial
  //   sums.
  // - Support for the mid-p variant of this test.  See Graffelman J, Moreno V
  //   (2013) The mid p-value in exact tests for Hardy-Weinberg equilibrium.
  //
  // Note that the SNPHWE_t() function below is a lot more efficient for
  // testing against a p-value inclusion threshold.  SNPHWE2() should only be
  // used if you need the actual p-value.
  intptr_t obs_homc;
  intptr_t obs_homr;
  if (obs_hom1 < obs_hom2) {
    obs_homc = obs_hom2;
    obs_homr = obs_hom1;
  } else {
    obs_homc = obs_hom1;
    obs_homr = obs_hom2;
  }
  int64_t rare_copies = 2LL * obs_homr + obs_hets;
  int64_t genotypes2 = (obs_hets + obs_homc + obs_homr) * 2LL;
  int32_t tie_ct = 1;
  double curr_hets_t2 = obs_hets;
  double curr_homr_t2 = obs_homr;
  double curr_homc_t2 = obs_homc;
  double tailp = (1 - SMALL_EPSILON) * EXACT_TEST_BIAS;
  double centerp = 0;
  double lastp2 = tailp;
  double lastp1 = tailp;
  double curr_hets_t1;
  double curr_homr_t1;
  double curr_homc_t1;
  double preaddp;
  if (!genotypes2) {
    if (midp) {
      return 0.5;
    } else {
      return 1;
    }
  }

  if (obs_hets * genotypes2 > rare_copies * (genotypes2 - rare_copies)) {
    // tail 1 = upper
    while (curr_hets_t2 > 1.5) {
      // het_probs[curr_hets] = 1
      // het_probs[curr_hets - 2] = het_probs[curr_hets] * curr_hets * (curr_hets - 1.0)
      curr_homr_t2 += 1;
      curr_homc_t2 += 1;
      lastp2 *= (curr_hets_t2 * (curr_hets_t2 - 1)) / (4 * curr_homr_t2 * curr_homc_t2);
      curr_hets_t2 -= 2;
      if (lastp2 < EXACT_TEST_BIAS) {
        if (lastp2 > (1 - 2 * SMALL_EPSILON) * EXACT_TEST_BIAS) {
          tie_ct++;
        }
        tailp += lastp2;
        break;
      }
      centerp += lastp2;
      if (centerp == INFINITY) {
        return 0;
      }
    }
    if ((centerp == 0) && (!midp)) {
      return 1;
    }
    while (curr_hets_t2 > 1.5) {
      curr_homr_t2 += 1;
      curr_homc_t2 += 1;
      lastp2 *= (curr_hets_t2 * (curr_hets_t2 - 1)) / (4 * curr_homr_t2 * curr_homc_t2);
      curr_hets_t2 -= 2;
      preaddp = tailp;
      tailp += lastp2;
      if (tailp <= preaddp) {
        break;
      }
    }
    curr_hets_t1 = obs_hets + 2;
    curr_homr_t1 = obs_homr;
    curr_homc_t1 = obs_homc;
    while (curr_homr_t1 > 0.5) {
      // het_probs[curr_hets + 2] = het_probs[curr_hets] * 4 * curr_homr * curr_homc / ((curr_hets + 2) * (curr_hets + 1))
      lastp1 *= (4 * curr_homr_t1 * curr_homc_t1) / (curr_hets_t1 * (curr_hets_t1 - 1));
      preaddp = tailp;
      tailp += lastp1;
      if (tailp <= preaddp) {
        break;
      }
      curr_hets_t1 += 2;
      curr_homr_t1 -= 1;
      curr_homc_t1 -= 1;
    }
  } else {
    // tail 1 = lower
    while (curr_homr_t2 > 0.5) {
      curr_hets_t2 += 2;
      lastp2 *= (4 * curr_homr_t2 * curr_homc_t2) / (curr_hets_t2 * (curr_hets_t2 - 1));
      curr_homr_t2 -= 1;
      curr_homc_t2 -= 1;
      if (lastp2 < EXACT_TEST_BIAS) {
        if (lastp2 > (1 - 2 * SMALL_EPSILON) * EXACT_TEST_BIAS) {
          tie_ct++;
        }
        tailp += lastp2;
        break;
      }
      centerp += lastp2;
      if (centerp == INFINITY) {
        return 0;
      }
    }
    if ((centerp == 0) && (!midp)) {
      return 1;
    }
    while (curr_homr_t2 > 0.5) {
      curr_hets_t2 += 2;
      lastp2 *= (4 * curr_homr_t2 * curr_homc_t2) / (curr_hets_t2 * (curr_hets_t2 - 1));
      curr_homr_t2 -= 1;
      curr_homc_t2 -= 1;
      preaddp = tailp;
      tailp += lastp2;
      if (tailp <= preaddp) {
        break;
      }
    }
    curr_hets_t1 = obs_hets;
    curr_homr_t1 = obs_homr;
    curr_homc_t1 = obs_homc;
    while (curr_hets_t1 > 1.5) {
      curr_homr_t1 += 1;
      curr_homc_t1 += 1;
      lastp1 *= (curr_hets_t1 * (curr_hets_t1 - 1)) / (4 * curr_homr_t1 * curr_homc_t1);
      preaddp = tailp;
      tailp += lastp1;
      if (tailp <= preaddp) {
        break;
      }
      curr_hets_t1 -= 2;
    }
  }
  if (!midp) {
    return tailp / (tailp + centerp);
  } else {
    return (tailp - ((1 - SMALL_EPSILON) * EXACT_TEST_BIAS * 0.5) * tie_ct) / (tailp + centerp);
  }
}

/******************************************************************************/

/**
 * @brief Lookup table to count genotypes by class.
 *
 * @details Each of the 256 entries (one per byte value of the FBM) packs
 *   four 16-bit counters: dosage 0, 1 and 2 (counters 0 to 2) and missing
 *   genotypes (counter 3). As in the original implementation, non-integer
 *   dosages are truncated; dosages above 2 (which only occur for non-diploid
 *   data) are not counted. Used by gt_grouped_hwe() and loci_qc_cpp(), with
 *   LutSums<4>.
 * @param acc the accessor, which gives the decoded value of each byte
 * @return the 256 packed entries
 */
std::vector<uint64_t> genotype_count_lut(const FBMByteAcc& acc) {
  std::vector<uint64_t> lut(256, 0);
  for (int b = 0; b < 256; b++) {
    double x = acc.code(b);
    if (x > -1) {
      size_t geno_class = static_cast<size_t>(x);
      if (geno_class <= 2) lut[b] = uint64_t(1) << (16 * geno_class);
    } else {
      lut[b] = uint64_t(1) << 48;
    }
  }
  return lut;
}

/******************************************************************************/

/**
 * @brief HWE exact test p-values at each locus, for each group.
 *
 * @details Counts the genotypes with dosage 0, 1 and 2 of each group at each
 *   locus (with genotype_count_lut() and LutSums<4>), and runs SNPHWE2() on
 *   them, within the parallel loop over loci. This only works for diploid
 *   data: the R caller, loci_hwe(), stops on other data with
 *   stopifnot_diploid() (which also refuses pseudohaploid data that include
 *   individuals of ploidy 1). Ungrouped data are a single group. Loci are
 *   processed in blocks of block_size, checking for user interrupts between
 *   blocks.
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param groupIds the (0-based) group of each individual
 * @param ngroups the number of groups
 * @param midp if non-zero, mid-p values are returned
 * @param ncores the number of OpenMP threads
 * @param block_size the number of loci in each block
 * @param by_locus if TRUE, the p-values are returned as a plain vector
 *   (without dimensions) with the groups of each locus next to each other
 *   (element j * ngroups + g), the order of the rows of the tidy output of
 *   grouped loci_hwe(), which can then use it as its value column directly,
 *   rather than transposing a copy of the matrix
 * @return a loci x groups matrix of p-values (or, if by_locus, a vector in
 *   the order of the tidy output)
 */
// [[Rcpp::export]]
NumericVector gt_grouped_hwe(Environment BM,
                                     const IntegerVector& rowInd,
                                     const IntegerVector& colInd,
                                     const IntegerVector& groupIds,
                                     size_t ngroups,
                                     uint32_t midp,
                                     int ncores = 1,
                                     int block_size = 100000,
                                     bool by_locus = false) {
  // midp: if true, use mid-p method

  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow(); // number of individuals
  size_t m = acc.ncol(); // number of loci

  std::vector<size_t> group_ids = check_group_ids(groupIds, n, ngroups);
  // count the genotypes of each class in each group, using the same lookup
  // table for all individuals
  std::vector<uint64_t> lut = genotype_count_lut(acc);
  GroupedRows grouped(acc.rows(), group_ids, std::vector<size_t>(n, 0),
                      max_run_length<4>(lut));

  // a loci x groups matrix or, with by_locus, a plain vector (in the order
  // of the tidy output: the groups of each locus next to each other)
  NumericVector hwe_p = by_locus ? NumericVector(m * ngroups) :
    NumericVector(NumericMatrix(m, ngroups));
  double* out = hwe_p.begin();
  // the positions of locus j and group g in the output
  size_t step_locus = by_locus ? ngroups : 1;
  size_t step_group = by_locus ? 1 : m;

  // the HWE test (pure C++) is run within the parallel loop
  lut_sums<4>(acc, grouped, lut, ngroups, ncores, block_size,
              [&](size_t j, const uint64_t* tot) {
                for (size_t group_i = 0; group_i < ngroups; group_i++) {
                  const uint64_t* genotypes = tot + 4 * group_i;
                  out[j * step_locus + group_i * step_group] =
                    SNPHWE2(genotypes[1], genotypes[0], genotypes[2], midp);
                }
              });

  return hwe_p;
}

/******************************************************************************/
