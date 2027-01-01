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
    if (x == 0.0) {
      lut[b] = uint64_t(1);
    } else if (x == 1.0) {
      lut[b] = uint64_t(1) << 16;
    } else if (x == 2.0) {
      lut[b] = uint64_t(1) << 32;
    } else if (ISNAN(x)) {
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
                                     int ngroups,
                                     uint32_t midp,
                                     int ncores = 1,
                                     double block_size = 100000,
                                     bool by_locus = false) {
  // midp: if true, use mid-p method

  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow(); // number of individuals
  size_t m = acc.ncol(); // number of loci
  size_t n_grp = check_ngroups(ngroups);
  size_t bs = sanitize_block_size(block_size, m);

  std::vector<size_t> group_ids = check_group_ids(groupIds, n, n_grp);
  // count the genotypes of each class in each group, using the same lookup
  // table for all individuals
  std::vector<uint64_t> lut = genotype_count_lut(acc);
  GroupedRows grouped(acc.rows(), group_ids, std::vector<size_t>(n, 0),
                      max_run_length<4>(lut));

  // a loci x groups matrix or, with by_locus, a plain vector (in the order
  // of the tidy output: the groups of each locus next to each other)
  NumericVector hwe_p = by_locus ? NumericVector(m * n_grp) :
    NumericVector(NumericMatrix(m, n_grp));
  double* out = hwe_p.begin();
  // the positions of locus j and group g in the output
  size_t step_locus = by_locus ? n_grp : 1;
  size_t step_group = by_locus ? 1 : m;

  // the HWE test (pure C++) is run within the parallel loop
  lut_sums<4>(acc, grouped, lut, n_grp, ncores, bs,
              [&](size_t j, const uint64_t* tot) {
                for (size_t group_i = 0; group_i < n_grp; group_i++) {
                  const uint64_t* genotypes = tot + 4 * group_i;
                  out[j * step_locus + group_i * step_group] =
                    SNPHWE2(genotypes[1], genotypes[0], genotypes[2], midp);
                }
              });

  return hwe_p;
}

/******************************************************************************/

/**
 * @brief Exact HWE test for X/Z-linked biallelic markers (Graffelman & Weir
 *   2016), with optional mid-p value.
 *
 * @details Tests HWE jointly across homogametic diploid genotypes (f0, f1, f2)
 *   and heterogametic hemizygous allele counts (m0, m2), conditioning on
 *   (nf, nm, nA). Under the null, the probability of (mA, f1) is proportional
 *   to 2^f1 / (mA! mB! fAA! f1! fBB!). Computed by exact rational ratio
 *   stepping along the ridge of the 2D distribution (no lgamma calls and no
 *   heap allocations), stopping each direction once increments fall below the
 *   double precision of the tail (not of the total, whose center can be many
 *   orders of magnitude larger than the tail). Reduces identically to
 *   SNPHWE2() when nm == 0.
 *
 *   Reference: Graffelman J, Weir BS (2016) Testing for Hardy-Weinberg
 *   equilibrium at biallelic genetic markers on the X chromosome. Heredity
 *   116:558-568. doi:10.1038/hdy.2016.20
 */
double SNPHWE_X(int32_t f0, int32_t f1, int32_t f2,
                int32_t m0, int32_t m2, uint32_t midp) {
  int64_t nf = static_cast<int64_t>(f0) + f1 + f2;
  int64_t nm = static_cast<int64_t>(m0) + m2;
  // without homogametic genotypes (also if all the genotypes are missing)
  // there are no diploid genotypes to test
  if (nf == 0) {
    return NA_REAL;
  }
  if (nm == 0) {
    return SNPHWE2(f1, f0, f2, midp);
  }
  int64_t nA = 2LL * f0 + f1 + m0;
  int64_t nB = 2LL * f2 + f1 + m2;
  if (nA == 0 || nB == 0) {
    return midp ? 0.5 : 1.0;
  }
  int64_t obs_mA = m0;
  int64_t obs_f1 = f1;
  // by symmetry, work with the rarer allele as A (nA <= nB)
  if (nA > nB) {
    std::swap(nA, nB);
    obs_mA = m2;
  }
  const int64_t nt = nA + nB;
  const int64_t mA_min = std::max<int64_t>(0, nA - 2LL * nf);
  const int64_t mA_max = std::min<int64_t>(nm, nA);
  // mode of the marginal hypergeometric distribution of mA
  const int64_t mA_mode = std::max(
    mA_min,
    std::min(mA_max, static_cast<int64_t>(
      (static_cast<double>(nA + 1) * static_cast<double>(nm + 1)) /
      static_cast<double>(nt + 2)
    ))
  );

  const double obs_val = EXACT_TEST_BIAS;
  const double tie_eps = 1e-11;
  const double lo_tie = (1.0 - tie_eps) * obs_val;
  const double hi_tie = (1.0 + tie_eps) * obs_val;

  double tailp = 0.0;
  double centerp = 0.0;
  double tie_p = 0.0;

  auto accum = [&](double p) {
    if (p <= hi_tie) {
      tailp += p;
      if (p >= lo_tie) {
        tie_p += p;
      }
    } else {
      centerp += p;
    }
  };

  auto slice_mode_f1 = [&](int64_t mA) -> int64_t {
    int64_t nfA = nA - mA;
    int64_t nfB = 2LL * nf - nfA;
    int64_t f1_min = nfA & 1LL;
    int64_t f1_max = std::min(nfA, nfB);
    int64_t m = static_cast<int64_t>(
      (static_cast<double>(nfA) * static_cast<double>(nfB)) /
      (2.0 * static_cast<double>(nf))
    );
    if ((m & 1LL) != f1_min) m--;
    if (m < f1_min) m = f1_min;
    if (m > f1_max) m = f1_max;
    while (m + 2 <= f1_max) {
      int64_t fAA = (nfA - m) >> 1;
      int64_t fBB = nf - fAA - m;
      if (4.0 * fAA * fBB > static_cast<double>(m + 2) * (m + 1)) {
        m += 2;
      } else {
        break;
      }
    }
    while (m - 2 >= f1_min) {
      int64_t fAA = (nfA - m) >> 1;
      int64_t fBB = nf - fAA - m;
      if (static_cast<double>(m) * (m - 1) > 4.0 * (fAA + 1) * (fBB + 1)) {
        m -= 2;
      } else {
        break;
      }
    }
    return m;
  };

  auto step_f1_up = [&](int64_t nfA, int64_t& cur_f1, double& p) {
    int64_t fAA = (nfA - cur_f1) >> 1;
    int64_t fBB = nf - fAA - cur_f1;
    p *= (4.0 * static_cast<double>(fAA) * static_cast<double>(fBB)) /
         (static_cast<double>(cur_f1 + 2) * static_cast<double>(cur_f1 + 1));
    cur_f1 += 2;
  };

  auto step_f1_down = [&](int64_t nfA, int64_t& cur_f1, double& p) {
    int64_t fAA = (nfA - cur_f1) >> 1;
    int64_t fBB = nf - fAA - cur_f1;
    p *= (static_cast<double>(cur_f1) * static_cast<double>(cur_f1 - 1)) /
         (4.0 * static_cast<double>(fAA + 1) * static_cast<double>(fBB + 1));
    cur_f1 -= 2;
  };

  // Sum an entire mA slice starting from its mode (f1_mode, p_mode).
  // Returns false if centerp overflows to INFINITY (p-value == 0).
  auto sum_slice_from_mode = [&](int64_t mA, int64_t f1_mode,
                                 double p_mode) -> bool {
    if (!std::isfinite(p_mode)) return false;
    accum(p_mode);
    if (!std::isfinite(centerp)) return false;
    int64_t nfA = nA - mA;
    int64_t nfB = 2LL * nf - nfA;
    int64_t f1_min = nfA & 1LL;
    int64_t f1_max = std::min(nfA, nfB);

    // step downward from mode
    int64_t cur_f1 = f1_mode;
    double p = p_mode;
    while (cur_f1 - 2 >= f1_min) {
      step_f1_down(nfA, cur_f1, p);
      double prev = tailp;
      accum(p);
      if (p <= hi_tie && tailp <= prev) break;
    }
    // step upward from mode
    cur_f1 = f1_mode;
    p = p_mode;
    while (cur_f1 + 2 <= f1_max) {
      step_f1_up(nfA, cur_f1, p);
      double prev = tailp;
      accum(p);
      if (p <= hi_tie && tailp <= prev) break;
    }
    return std::isfinite(centerp);
  };

  // First, walk from (obs_mA, obs_f1) to the mode of slice obs_mA so we
  // obtain the exact ridge probability p_obs_mode (strictly increasing path)
  const int64_t obs_nfA = nA - obs_mA;
  const int64_t obs_mode_f1 = slice_mode_f1(obs_mA);
  int64_t cur_f1 = obs_f1;
  double p_obs_mode = obs_val;
  while (cur_f1 < obs_mode_f1) {
    step_f1_up(obs_nfA, cur_f1, p_obs_mode);
    if (!std::isfinite(p_obs_mode)) return 0.0;
  }
  while (cur_f1 > obs_mode_f1) {
    step_f1_down(obs_nfA, cur_f1, p_obs_mode);
    if (!std::isfinite(p_obs_mode)) return 0.0;
  }
  if (!sum_slice_from_mode(obs_mA, obs_mode_f1, p_obs_mode)) {
    return 0.0;
  }

  // Move ridge anchor from (mA, f1) to (mA + 1, target_f1)
  auto advance_mA_up = [&](int64_t& mA, int64_t& rf1, double& rp) -> bool {
    int64_t mB = nm - mA;
    int64_t nfA = nA - mA;
    int64_t fAA = (nfA - rf1) >> 1;
    int64_t fBB = nf - fAA - rf1;
    if (rf1 >= 1) {
      rp *= (static_cast<double>(mB) * static_cast<double>(rf1)) /
            (2.0 * static_cast<double>(mA + 1) * static_cast<double>(fBB + 1));
      mA += 1;
      rf1 -= 1;
    } else {
      rp *= (2.0 * static_cast<double>(mB) * static_cast<double>(fAA)) /
            (static_cast<double>(mA + 1) * static_cast<double>(rf1 + 1));
      mA += 1;
      rf1 += 1;
    }
    if (!std::isfinite(rp)) return false;
    int64_t target = slice_mode_f1(mA);
    int64_t new_nfA = nA - mA;
    while (rf1 < target) {
      step_f1_up(new_nfA, rf1, rp);
      if (!std::isfinite(rp)) return false;
    }
    while (rf1 > target) {
      step_f1_down(new_nfA, rf1, rp);
      if (!std::isfinite(rp)) return false;
    }
    return true;
  };

  // Move ridge anchor from (mA, f1) to (mA - 1, target_f1)
  auto advance_mA_down = [&](int64_t& mA, int64_t& rf1, double& rp) -> bool {
    int64_t mB = nm - mA;
    int64_t nfA = nA - mA;
    int64_t fAA = (nfA - rf1) >> 1;
    int64_t fBB = nf - fAA - rf1;
    if (rf1 >= 1) {
      rp *= (static_cast<double>(mA) * static_cast<double>(rf1)) /
            (2.0 * static_cast<double>(mB + 1) * static_cast<double>(fAA + 1));
      mA -= 1;
      rf1 -= 1;
    } else {
      rp *= (2.0 * static_cast<double>(mA) * static_cast<double>(fBB)) /
            (static_cast<double>(mB + 1) * static_cast<double>(rf1 + 1));
      mA -= 1;
      rf1 += 1;
    }
    if (!std::isfinite(rp)) return false;
    int64_t target = slice_mode_f1(mA);
    int64_t new_nfA = nA - mA;
    while (rf1 < target) {
      step_f1_up(new_nfA, rf1, rp);
      if (!std::isfinite(rp)) return false;
    }
    while (rf1 > target) {
      step_f1_down(new_nfA, rf1, rp);
      if (!std::isfinite(rp)) return false;
    }
    return true;
  };

  // Sweep upward: mA = obs_mA + 1 .. mA_max
  {
    int64_t mA = obs_mA;
    int64_t rf1 = obs_mode_f1;
    double rp = p_obs_mode;
    while (mA < mA_max) {
      if (!advance_mA_up(mA, rf1, rp)) return 0.0;
      double prev = tailp;
      if (!sum_slice_from_mode(mA, rf1, rp)) return 0.0;
      if (mA > mA_mode && rp <= hi_tie && tailp <= prev) break;
    }
  }

  // Sweep downward: mA = obs_mA - 1 .. mA_min
  {
    int64_t mA = obs_mA;
    int64_t rf1 = obs_mode_f1;
    double rp = p_obs_mode;
    while (mA > mA_min) {
      if (!advance_mA_down(mA, rf1, rp)) return 0.0;
      double prev = tailp;
      if (!sum_slice_from_mode(mA, rf1, rp)) return 0.0;
      if (mA < mA_mode && rp <= hi_tie && tailp <= prev) break;
    }
  }

  double total = tailp + centerp;
  if (total <= 0.0 || !std::isfinite(total)) return 0.0;
  double pval = midp ? (tailp - 0.5 * tie_p) / total : tailp / total;
  if (pval < 0.0) pval = 0.0;
  if (pval > 1.0) pval = 1.0;
  return pval;
}

/******************************************************************************/

/**
 * @brief Class-aware HWE exact test p-values at each locus, for each group.
 *
 * @details Partitions loci by chromosome class (0 = autosome/PAR, 1 = X/Z,
 *   2 = Y/W, 3 = MT):
 *   - Class 0 (autosome/PAR): diploid exact test SNPHWE2() across all
 *     individuals in each group.
 *   - Class 1 (X/Z): Graffelman & Weir (2016) exact test SNPHWE_X() using
 *     homogametic diploid genotypes (indivMode > 0) and heterogametic
 *     hemizygous homozygotes (indivMode <= -2; hets treated as missing),
 *     excluding unknown-sex individuals (indivMode == 0). Groups with 0
 *     eligible individuals receive NA.
 *   - Classes 2 (Y/W) and 3 (MT): NA (haploid non-recombining loci).
 */
// [[Rcpp::export]]
NumericVector gt_grouped_hwe_classes_cpp(Environment BM,
                                         const IntegerVector& rowInd,
                                         const IntegerVector& colInd,
                                         const IntegerVector& groupIds,
                                         int ngroups,
                                         const IntegerVector& locusClass,
                                         const IntegerMatrix& indivMode,
                                         uint32_t midp,
                                         int ncores = 1,
                                         double block_size = 100000,
                                         bool by_locus = false) {
  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow();
  size_t m = acc.ncol();
  size_t n_grp = check_ngroups(ngroups);
  size_t bs = sanitize_block_size(block_size, m);
  if (static_cast<size_t>(indivMode.nrow()) != n || indivMode.ncol() < 4) {
    stop("indivMode must have nrow == length(rowInd) and 4 columns");
  }
  std::vector<size_t> group_ids = check_group_ids(groupIds, n, n_grp);

  std::vector<std::vector<size_t>> class_loci =
    partition_loci_by_class(locusClass, m, 4);

  NumericVector hwe_p = by_locus ? NumericVector(m * n_grp, NA_REAL) :
    NumericVector(NumericMatrix(m, n_grp));
  if (!by_locus) {
    std::fill(hwe_p.begin(), hwe_p.end(), NA_REAL);
  }
  double* out = hwe_p.begin();
  size_t step_locus = by_locus ? n_grp : 1;
  size_t step_group = by_locus ? 1 : m;

  std::vector<uint64_t> lut = genotype_count_lut(acc);
  size_t run_cap = max_run_length<4>(lut);
  const std::vector<size_t>& all_rows = acc.rows();

  // Class 0: autosomes and PAR (standard diploid SNPHWE2)
  if (!class_loci[0].empty()) {
    std::vector<size_t> grp_elig(n_grp, 0);
    std::vector<size_t> active_rows, active_groups;
    active_rows.reserve(n);
    active_groups.reserve(n);
    for (size_t i = 0; i < n; i++) {
      int mode = indivMode(i, 0);
      if (mode == NA_INTEGER) {
        Rcpp::stop("indivMode cannot contain missing values.");
      }
      if (mode != 0) {
        active_rows.push_back(all_rows[i]);
        active_groups.push_back(group_ids[i]);
        grp_elig[group_ids[i]]++;
      }
    }
    if (!active_rows.empty()) {
      GroupedRows grouped(active_rows, active_groups,
                          std::vector<size_t>(active_rows.size(), 0), run_cap);
      lut_sums_indexed<4>(
        acc, class_loci[0], grouped, lut, n_grp, ncores, bs,
        [&](size_t j, const uint64_t* tot) {
          for (size_t g = 0; g < n_grp; g++) {
            if (grp_elig[g] == 0) continue;
            const uint64_t* cnt = tot + 4 * g;
            out[j * step_locus + g * step_group] =
              SNPHWE2(static_cast<int32_t>(cnt[1]),
                      static_cast<int32_t>(cnt[0]),
                      static_cast<int32_t>(cnt[2]), midp);
          }
        });
    }
  }

  // Class 1: X/Z (Graffelman & Weir exact test: sub 0 = homogametic diploid,
  // sub 1 = heterogametic hemizygous)
  if (!class_loci[1].empty()) {
    std::vector<size_t> grp_elig(n_grp, 0);
    std::vector<size_t> active_rows, active_counts;
    active_rows.reserve(n);
    active_counts.reserve(n);
    for (size_t i = 0; i < n; i++) {
      int mode = indivMode(i, 1);
      if (mode == NA_INTEGER) {
        Rcpp::stop("indivMode cannot contain missing values.");
      }
      if (mode == 0) continue;
      size_t sub = (mode > 0) ? 0 : 1; // 0 = homogametic, 1 = heterogametic
      active_rows.push_back(all_rows[i]);
      active_counts.push_back(group_ids[i] * 2 + sub);
      grp_elig[group_ids[i]]++;
    }
    if (!active_rows.empty()) {
      GroupedRows grouped(active_rows, active_counts,
                          std::vector<size_t>(active_rows.size(), 0), run_cap);
      lut_sums_indexed<4>(
        acc, class_loci[1], grouped, lut, n_grp * 2, ncores, bs,
        [&](size_t j, const uint64_t* tot) {
          for (size_t g = 0; g < n_grp; g++) {
            if (grp_elig[g] == 0) continue;
            const uint64_t* hom = tot + 4 * (g * 2);
            const uint64_t* hem = tot + 4 * (g * 2 + 1);
            out[j * step_locus + g * step_group] = SNPHWE_X(
              static_cast<int32_t>(hom[0]),
              static_cast<int32_t>(hom[1]),
              static_cast<int32_t>(hom[2]),
              static_cast<int32_t>(hem[0]),
              static_cast<int32_t>(hem[2]),
              midp
            );
          }
        });
    }
  }

  // Classes 2 (Y/W) and 3 (MT) remain NA_REAL
  return hwe_p;
}

/******************************************************************************/
