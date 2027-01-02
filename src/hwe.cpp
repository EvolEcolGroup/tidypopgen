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
 *   genotypes (counter 3). Exact integer dosages 0, 1 and 2 are counted;
 *   fractional dosages and dosages above 2 (which only occur for non-diploid
 *   data) are ignored. Used by gt_grouped_hwe() and loci_qc_cpp(), with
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

  // count individuals per group so empty groups receive NA_REAL directly in C++
  std::vector<size_t> grp_size(n_grp, 0);
  for (size_t i = 0; i < n; i++) {
    grp_size[group_ids[i]]++;
  }

  // a loci x groups matrix or, with by_locus, a plain vector (in the order
  // of the tidy output: the groups of each locus next to each other)
  NumericVector hwe_p = by_locus ? NumericVector(m * n_grp) :
    NumericVector(NumericMatrix(m, n_grp));
  double* out = hwe_p.begin();
  // the positions of locus j and group g in the output
  size_t step_locus = by_locus ? n_grp : 1;
  size_t step_group = by_locus ? 1 : m;

  // the HWE test (pure C++) is run within the parallel loop with guided
  // scheduling to balance rare vs common loci
  lut_sums_dynamic<4>(acc, grouped, lut, n_grp, ncores, bs,
                      [&](size_t j, const uint64_t* tot) {
                        for (size_t group_i = 0; group_i < n_grp; group_i++) {
                          if (grp_size[group_i] == 0) {
                            out[j * step_locus + group_i * step_group] =
                              NA_REAL;
                            continue;
                          }
                          const uint64_t* genotypes = tot + 4 * group_i;
                          out[j * step_locus + group_i * step_group] =
                            SNPHWE2(genotypes[1], genotypes[0], genotypes[2],
                                    midp);
                        }
                      });

  return hwe_p;
}

/******************************************************************************/

namespace {

// Mantissa + binary exponent pair (value = m * 2^e, m >= 0) so extreme tail
// probabilities (down to 1e-308 and beyond) never underflow or overflow during
// ratio stepping in SNPHWE_X().
struct ScaledProb {
  double m;
  int e;

  ScaledProb() : m(0.0), e(0) {}
  ScaledProb(double val, int exp2 = 0) : m(val), e(exp2) { renorm(); }

  inline void renorm() {
    if (m <= 0.0 || !std::isfinite(m)) {
      if (m <= 0.0) {
        m = 0.0;
        e = 0;
      }
      return;
    }
    int de = 0;
    m = std::frexp(m, &de);
    e += de;
  }

  inline void mul(double factor) {
    if (m == 0.0 || factor <= 0.0) {
      m = 0.0;
      e = 0;
      return;
    }
    m *= factor;
    renorm();
  }

  inline ScaledProb scaled(double factor) const {
    if (m == 0.0 || factor <= 0.0) return ScaledProb();
    return ScaledProb(m * factor, e);
  }

  inline double ratio_to(const ScaledProb& denom) const {
    if (m == 0.0) return 0.0;
    int de = e - denom.e;
    if (de < -1080) return 0.0;
    if (de > 1024) return R_PosInf;
    return std::ldexp(m / denom.m, de);
  }

  inline void add(const ScaledProb& other) {
    if (other.m == 0.0) return;
    if (m == 0.0) {
      m = other.m;
      e = other.e;
      return;
    }
    if (e >= other.e) {
      int diff = other.e - e;
      if (diff >= -60) {
        m += std::ldexp(other.m, diff);
        renorm();
      }
    } else {
      int diff = e - other.e;
      if (diff >= -60) {
        m = other.m + std::ldexp(m, diff);
        e = other.e;
        renorm();
      } else {
        m = other.m;
        e = other.e;
      }
    }
  }

  inline double to_double() const {
    if (m == 0.0) return 0.0;
    if (e < -1080) return 0.0;
    if (e > 1024) return R_PosInf;
    return std::ldexp(m, e);
  }

  inline double log2_approx() const {
    if (m <= 0.0) return -1e30;
    return std::log2(m) + static_cast<double>(e);
  }
};

} // namespace

/**
 * @brief Exact HWE test for X/Z-linked biallelic markers (Graffelman & Weir
 *   2016), with optional mid-p value.
 *
 * @details Tests HWE jointly across homogametic diploid genotypes (f0, f1, f2)
 *   and heterogametic hemizygous allele counts (m0, m2), conditioning on
 *   (nf, nm, nA). Factorises P(mA, f1) = P_marg(mA) * P_cond(f1 | nfA), where
 *   P_marg is exact hypergeometric and P_cond is exact autosomal HWE summing
 *   to 1 on every mA slice. Sweeps away from mA_mode in O(sqrt(n)) total work
 *   using exact O(1) telescoping CDF updates across adjacent slices (with
 *   cancellation guards on outward steps and ScaledProb underflow protection
 *   down to 1e-308). Reduces identically to SNPHWE2() when nm == 0.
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
  const int64_t mA_span = mA_max - mA_min + 1;
  // mode of the marginal hypergeometric distribution of mA
  int64_t mA_mode = std::max(
    mA_min,
    std::min(mA_max, static_cast<int64_t>(
      (static_cast<double>(nA + 1) * static_cast<double>(nm + 1)) /
      static_cast<double>(nt + 2)
    ))
  );
  // polish mA_mode to exact discrete maximum of P_marg(mA)
  while (mA_mode < mA_max) {
    double num = static_cast<double>(nm - mA_mode) *
      static_cast<double>(nA - mA_mode);
    double den = static_cast<double>(mA_mode + 1) *
      static_cast<double>(2LL * nf - nA + mA_mode + 1);
    if (num > den) mA_mode++; else break;
  }
  while (mA_mode > mA_min) {
    double num = static_cast<double>(mA_mode) *
      static_cast<double>(2LL * nf - nA + mA_mode);
    double den = static_cast<double>(nm - mA_mode + 1) *
      static_cast<double>(nA - mA_mode + 1);
    if (num > den) mA_mode--; else break;
  }

  auto slice_mode_f1 = [&](int64_t nfA) -> int64_t {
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
      if (4.0 * static_cast<double>(fAA) * static_cast<double>(fBB) >
          static_cast<double>(m + 2) * static_cast<double>(m + 1)) {
        m += 2;
      } else {
        break;
      }
    }
    while (m - 2 >= f1_min) {
      int64_t fAA = (nfA - m) >> 1;
      int64_t fBB = nf - fAA - m;
      if (static_cast<double>(m) * static_cast<double>(m - 1) >
          4.0 * static_cast<double>(fAA + 1) * static_cast<double>(fBB + 1)) {
        m -= 2;
      } else {
        break;
      }
    }
    return m;
  };

  auto ratio_f1_up = [&](int64_t nfA, int64_t cur_f1) -> double {
    int64_t fAA = (nfA - cur_f1) >> 1;
    int64_t fBB = nf - fAA - cur_f1;
    return (4.0 * static_cast<double>(fAA) * static_cast<double>(fBB)) /
           (static_cast<double>(cur_f1 + 2) * static_cast<double>(cur_f1 + 1));
  };

  auto ratio_f1_down = [&](int64_t nfA, int64_t cur_f1) -> double {
    int64_t fAA = (nfA - cur_f1) >> 1;
    int64_t fBB = nf - fAA - cur_f1;
    return (static_cast<double>(cur_f1) * static_cast<double>(cur_f1 - 1)) /
           (4.0 * static_cast<double>(fAA + 1) * static_cast<double>(fBB + 1));
  };

  // Compute P_cond(f1_mode | nfA) = 1 / Z_cond in O(sqrt(nf))
  auto slice_norm_mode = [&](int64_t nfA, int64_t f1_mode) -> double {
    int64_t nfB = 2LL * nf - nfA;
    int64_t f1_min = nfA & 1LL;
    int64_t f1_max = std::min(nfA, nfB);
    double z = 1.0;
    double w = 1.0;
    for (int64_t f = f1_mode; f - 2 >= f1_min; f -= 2) {
      w *= ratio_f1_down(nfA, f);
      double prev = z;
      z += w;
      if (z <= prev) break;
    }
    w = 1.0;
    for (int64_t f = f1_mode; f + 2 <= f1_max; f += 2) {
      w *= ratio_f1_up(nfA, f);
      double prev = z;
      z += w;
      if (z <= prev) break;
    }
    return 1.0 / z;
  };

  // 1. Exact normalization of marginal hypergeometric P_marg(mA) around mA_mode
  double z_marg = 1.0;
  {
    double w = 1.0;
    for (int64_t mA = mA_mode; mA < mA_max; mA++) {
      w *= (static_cast<double>(nm - mA) * static_cast<double>(nA - mA)) /
           (static_cast<double>(mA + 1) *
            static_cast<double>(2LL * nf - nA + mA + 1));
      double prev = z_marg;
      z_marg += w;
      if (z_marg <= prev) break;
    }
    w = 1.0;
    for (int64_t mA = mA_mode; mA > mA_min; mA--) {
      w *= (static_cast<double>(mA) * static_cast<double>(2LL * nf - nA + mA)) /
           (static_cast<double>(nm - mA + 1) *
            static_cast<double>(nA - mA + 1));
      double prev = z_marg;
      z_marg += w;
      if (z_marg <= prev) break;
    }
  }
  const ScaledProb p_marg_mode(1.0 / z_marg, 0);

  // Provable underflow cutoff: if max_cells * P_obs < 2^-1080 (~1e-325),
  // the exact p-value is strictly below IEEE 754 subnormal min -> exact 0.0
  const double underflow_log2 =
    -1082.0 - std::log2(static_cast<double>(mA_span) *
                        static_cast<double>(nf + 1));

  // 2. Compute exact P_marg(obs_mA) by walking from mA_mode to obs_mA
  ScaledProb p_marg_obs = p_marg_mode;
  if (obs_mA > mA_mode) {
    for (int64_t mA = mA_mode; mA < obs_mA; mA++) {
      p_marg_obs.mul(
        (static_cast<double>(nm - mA) * static_cast<double>(nA - mA)) /
        (static_cast<double>(mA + 1) *
         static_cast<double>(2LL * nf - nA + mA + 1))
      );
      if (p_marg_obs.log2_approx() < underflow_log2) return 0.0;
    }
  } else if (obs_mA < mA_mode) {
    for (int64_t mA = mA_mode; mA > obs_mA; mA--) {
      p_marg_obs.mul(
        (static_cast<double>(mA) * static_cast<double>(2LL * nf - nA + mA)) /
        (static_cast<double>(nm - mA + 1) *
         static_cast<double>(nA - mA + 1))
      );
      if (p_marg_obs.log2_approx() < underflow_log2) return 0.0;
    }
  }

  // 3. Compute exact P_cond(obs_f1 | obs_nfA) and joint P_obs
  const int64_t obs_nfA = nA - obs_mA;
  const int64_t obs_mode_f1 = slice_mode_f1(obs_nfA);
  const double p_obs_cond_mode = slice_norm_mode(obs_nfA, obs_mode_f1);
  ScaledProb p_obs_cond(p_obs_cond_mode, 0);
  if (obs_f1 < obs_mode_f1) {
    for (int64_t f = obs_mode_f1; f > obs_f1; f -= 2) {
      p_obs_cond.mul(ratio_f1_down(obs_nfA, f));
      if (p_marg_obs.log2_approx() + p_obs_cond.log2_approx() < underflow_log2) {
        return 0.0;
      }
    }
  } else if (obs_f1 > obs_mode_f1) {
    for (int64_t f = obs_mode_f1; f < obs_f1; f += 2) {
      p_obs_cond.mul(ratio_f1_up(obs_nfA, f));
      if (p_marg_obs.log2_approx() + p_obs_cond.log2_approx() < underflow_log2) {
        return 0.0;
      }
    }
  }
  const ScaledProb p_obs(p_marg_obs.m * p_obs_cond.m,
                         p_marg_obs.e + p_obs_cond.e);
  if (p_obs.log2_approx() < underflow_log2) {
    return 0.0;
  }

  const double tie_eps = 1e-11;
  ScaledProb tailp;
  ScaledProb tie_p;
  bool any_above = false;

  // Direct exact summation of a single slice using ScaledProb (used for tiny
  // slices with <= 65 states or extreme tails where hi_tie < 1e-260)
  auto eval_slice_direct = [&](int64_t nfA, int64_t f1_mode, double p_mode,
                               const ScaledProb& p_marg) {
    int64_t nfB = 2LL * nf - nfA;
    int64_t f1_min = nfA & 1LL;
    int64_t f1_max = std::min(nfA, nfB);
    const ScaledProb hi_t(p_obs.m * (1.0 + tie_eps), p_obs.e);
    const ScaledProb lo_t(p_obs.m * (1.0 - tie_eps), p_obs.e);
    // threshold in conditional probability space: p_obs / p_marg
    ScaledProb thresh_hi(hi_t.m / p_marg.m, hi_t.e - p_marg.e);
    ScaledProb thresh_lo(lo_t.m / p_marg.m, lo_t.e - p_marg.e);

    auto leq = [](const ScaledProb& a, const ScaledProb& b) -> bool {
      return a.ratio_to(b) <= 1.0;
    };
    auto geq = [](const ScaledProb& a, const ScaledProb& b) -> bool {
      return a.ratio_to(b) >= 1.0;
    };

    ScaledProb slice_tail, slice_tie;
    ScaledProb pm(p_mode, 0);
    if (leq(pm, thresh_hi)) {
      // entire slice is in the tail
      tailp.add(p_marg);
      if (midp && geq(pm, thresh_lo)) {
        slice_tie.add(pm);
        ScaledProb p = pm;
        for (int64_t f = f1_mode; f - 2 >= f1_min; f -= 2) {
          p.mul(ratio_f1_down(nfA, f));
          if (!geq(p, thresh_lo)) break;
          slice_tie.add(p);
        }
        p = pm;
        for (int64_t f = f1_mode; f + 2 <= f1_max; f += 2) {
          p.mul(ratio_f1_up(nfA, f));
          if (!geq(p, thresh_lo)) break;
          slice_tie.add(p);
        }
        tie_p.add(ScaledProb(p_marg.m * slice_tie.m, p_marg.e + slice_tie.e));
      }
      return;
    }

    any_above = true;
    // step down from f1_mode
    {
      ScaledProb p = pm;
      for (int64_t f = f1_mode; f - 2 >= f1_min; f -= 2) {
        p.mul(ratio_f1_down(nfA, f));
        if (leq(p, thresh_hi)) {
          slice_tail.add(p);
          if (midp && geq(p, thresh_lo)) slice_tie.add(p);
          if (p.ratio_to(slice_tail) < 1e-17) break;
        }
      }
    }
    // step up from f1_mode
    {
      ScaledProb p = pm;
      for (int64_t f = f1_mode; f + 2 <= f1_max; f += 2) {
        p.mul(ratio_f1_up(nfA, f));
        if (leq(p, thresh_hi)) {
          slice_tail.add(p);
          if (midp && geq(p, thresh_lo)) slice_tie.add(p);
          if (p.ratio_to(slice_tail) < 1e-17) break;
        }
      }
    }
    if (slice_tail.m > 0.0) {
      tailp.add(ScaledProb(p_marg.m * slice_tail.m, p_marg.e + slice_tail.e));
    }
    if (midp && slice_tie.m > 0.0) {
      tie_p.add(ScaledProb(p_marg.m * slice_tie.m, p_marg.e + slice_tie.e));
    }
  };

  // Advance (f1_mode, p_mode) when nfA changes by delta (+1 or -1) in O(1)
  auto advance_mode = [&](int64_t nfA_old, int delta,
                          int64_t& f1_m, double& p_m) {
    int64_t nfB_old = 2LL * nf - nfA_old;
    int64_t fAA = (nfA_old - f1_m) >> 1;
    int64_t fBB = nf - fAA - f1_m;
    if (delta == -1) {
      // nfA -> nfA - 1, nfB -> nfB + 1
      if (f1_m >= 1) {
        p_m *= (static_cast<double>(f1_m) * static_cast<double>(nfB_old + 1)) /
               (2.0 * static_cast<double>(fBB + 1) *
                static_cast<double>(nfA_old));
        f1_m -= 1;
      } else {
        p_m *= static_cast<double>(nfB_old + 1);
        f1_m = 1;
      }
    } else {
      // nfA -> nfA + 1, nfB -> nfB - 1
      if (f1_m >= 1) {
        p_m *= (static_cast<double>(f1_m) * static_cast<double>(nfA_old + 1)) /
               (2.0 * static_cast<double>(fAA + 1) *
                static_cast<double>(nfB_old));
        f1_m -= 1;
      } else {
        p_m *= static_cast<double>(nfA_old + 1);
        f1_m = 1;
      }
    }
    int64_t nfA_new = nfA_old + delta;
    int64_t target = slice_mode_f1(nfA_new);
    while (f1_m < target) {
      p_m *= ratio_f1_up(nfA_new, f1_m);
      f1_m += 2;
    }
    while (f1_m > target) {
      p_m *= ratio_f1_down(nfA_new, f1_m);
      f1_m -= 2;
    }
  };

  // Sweep helper: dir = +1 sweeps mA = mA_mode .. mA_max (nfA decreases by 1);
  // dir = -1 sweeps mA = mA_mode - 1 .. mA_min (nfA increases by 1).
  auto sweep_dir = [&](int dir, int64_t start_mA, const ScaledProb& start_pmarg,
                       int64_t start_f1m, double start_pmode) {
    int64_t mA = start_mA;
    ScaledProb p_marg = start_pmarg;
    int64_t f1_mode = start_f1m;
    double p_mode = start_pmode;

    // Telescoping CDF tracker state on large normal-range crossing slices
    bool has_tracker = false;
    int64_t tr_nfA = 0;
    bool lo_empty = true, hi_empty = true;
    int64_t f_lo = 0, f_hi = 0;
    double p_lo = 0.0, F_lo = 0.0, F_peak = 0.0;
    double p_hi = 0.0, U_hi = 0.0, U_peak = 0.0;

    auto resum_lo = [&](int64_t nfA_cur) {
      int64_t f1_min = nfA_cur & 1LL;
      double s = p_lo;
      double q = p_lo;
      for (int64_t f = f_lo; f - 2 >= f1_min; f -= 2) {
        q *= ratio_f1_down(nfA_cur, f);
        double prev = s;
        s += q;
        if (s <= prev) break;
      }
      F_lo = s;
      F_peak = s;
    };

    auto resum_hi = [&](int64_t nfA_cur) {
      int64_t nfB_cur = 2LL * nf - nfA_cur;
      int64_t f1_max = std::min(nfA_cur, nfB_cur);
      double s = p_hi;
      double q = p_hi;
      for (int64_t f = f_hi; f + 2 <= f1_max; f += 2) {
        q *= ratio_f1_up(nfA_cur, f);
        double prev = s;
        s += q;
        if (s <= prev) break;
      }
      U_hi = s;
      U_peak = s;
    };

    int64_t steps_since_reanchor = 0;

    while (true) {
      const int64_t nfA = nA - mA;
      const int64_t nfB = 2LL * nf - nfA;
      const int64_t f1_min = nfA & 1LL;
      const int64_t f1_max = std::min(nfA, nfB);

      const double thresh = p_obs.ratio_to(p_marg);
      const double hi_tie = (1.0 + tie_eps) * thresh;
      const double lo_tie = (1.0 - tie_eps) * thresh;

      // Periodically re-anchor p_mode and force a clean cold-start tracker
      // re-anchor (p_lo, p_hi, F_lo, U_hi) every 2048 slices to prevent any
      // long-range floating-point drift on huge n (> 1e6).
      if (steps_since_reanchor >= 2048) {
        p_mode = slice_norm_mode(nfA, f1_mode);
        has_tracker = false;
        steps_since_reanchor = 0;
      }

      if (hi_tie >= p_mode) {
        // Entire slice is in the tail: conditional tail probability = 1.0
        tailp.add(p_marg);
        if (midp && p_mode >= lo_tie) {
          double cond_tie = p_mode;
          double q = p_mode;
          for (int64_t f = f1_mode; f - 2 >= f1_min; f -= 2) {
            q *= ratio_f1_down(nfA, f);
            if (q < lo_tie) break;
            cond_tie += q;
          }
          q = p_mode;
          for (int64_t f = f1_mode; f + 2 <= f1_max; f += 2) {
            q *= ratio_f1_up(nfA, f);
            if (q < lo_tie) break;
            cond_tie += q;
          }
          tie_p.add(p_marg.scaled(cond_tie));
        }
        has_tracker = false;
      } else if ((f1_max - f1_min) <= 128 || hi_tie < 1e-260) {
        // Small slice or extreme-underflow threshold: direct ScaledProb walk
        eval_slice_direct(nfA, f1_mode, p_mode, p_marg);
        has_tracker = false;
      } else {
        any_above = true;
        if (!has_tracker) {
          // Initialize lower tail tracker from (f1_mode, p_mode)
          lo_empty = true;
          double q = p_mode;
          int64_t f = f1_mode;
          while (f - 2 >= f1_min) {
            q *= ratio_f1_down(nfA, f);
            f -= 2;
            if (q <= hi_tie) {
              lo_empty = false;
              f_lo = f;
              p_lo = q;
              resum_lo(nfA);
              break;
            }
          }
          if (lo_empty) {
            f_lo = f1_min;
            p_lo = q;
            F_lo = 0.0;
            F_peak = 0.0;
          }
          // Initialize upper tail tracker from (f1_mode, p_mode)
          hi_empty = true;
          q = p_mode;
          f = f1_mode;
          while (f + 2 <= f1_max) {
            q *= ratio_f1_up(nfA, f);
            f += 2;
            if (q <= hi_tie) {
              hi_empty = false;
              f_hi = f;
              p_hi = q;
              resum_hi(nfA);
              break;
            }
          }
          if (hi_empty) {
            f_hi = f1_max;
            p_hi = q;
            U_hi = 0.0;
            U_peak = 0.0;
          }
          has_tracker = true;
          tr_nfA = nfA;
          steps_since_reanchor = 0;
        } else {
          // Exact O(1) telescoping CDF update from tr_nfA -> nfA (= tr_nfA + d)
          const int d = static_cast<int>(nfA - tr_nfA); // -1 (dir=+1) or +1
          const int64_t nfA_old = tr_nfA;
          const int64_t nfB_old = 2LL * nf - nfA_old;
          const double denom = static_cast<double>(d == 1 ? nfB_old : nfA_old);
          auto hom_old = [&](int64_t fv) -> double {
            return static_cast<double>(
              ((d == 1 ? nfB_old : nfA_old) - fv) >> 1
            );
          };

          // --- Lower tail O(1) slice shift ---
          if (lo_empty) {
            int64_t old_min = nfA_old & 1LL;
            if (old_min == 0) {
              double p2 = p_lo * ratio_f1_up(nfA_old, 0);
              p_lo = (2.0 * hom_old(0) * p_lo + 2.0 * p2) / denom;
              f_lo = 1;
            } else {
              p_lo = p_lo / denom;
              f_lo = 0;
            }
            F_lo = 0.0;
            F_peak = 0.0;
            if (p_lo <= hi_tie) {
              lo_empty = false;
              F_lo = p_lo;
              F_peak = p_lo;
            }
          } else {
            int64_t k = f_lo + 2;
            double p_k = p_lo * ratio_f1_up(nfA_old, f_lo);
            F_lo += (static_cast<double>(k) / denom) * p_k;
            p_lo = (static_cast<double>(k) * p_k +
                    2.0 * hom_old(f_lo) * p_lo) / denom;
            f_lo += 1;
            if (F_lo > F_peak) F_peak = F_lo;
          }

          // Adjust f_lo to exact hi_tie boundary on slice nfA (strictly < f1_mode)
          if (!lo_empty) {
            while (f_lo >= f1_mode || p_lo > hi_tie) {
              F_lo -= p_lo;
              if (f_lo == f1_min) {
                lo_empty = true;
                F_lo = 0.0;
                F_peak = 0.0;
                break;
              }
              p_lo *= ratio_f1_down(nfA, f_lo);
              f_lo -= 2;
            }
            if (!lo_empty) {
              while (f_lo + 2 < f1_mode) {
                double p_next = p_lo * ratio_f1_up(nfA, f_lo);
                if (p_next <= hi_tie) {
                  f_lo += 2;
                  p_lo = p_next;
                  F_lo += p_lo;
                  if (F_lo > F_peak) F_peak = F_lo;
                } else {
                  break;
                }
              }
              // Cancellation guard on outward steps
              if (F_lo < 0.25 * F_peak || F_lo < p_lo) {
                resum_lo(nfA);
              }
            }
          }

          // --- Upper tail O(1) slice shift ---
          if (hi_empty) {
            int64_t old_max = std::min(nfA_old, nfB_old);
            if (f1_max == old_max + 1) {
              p_hi = (2.0 * hom_old(old_max) * p_hi) / denom;
            } else {
              double pm2 = p_hi * ratio_f1_down(nfA_old, old_max);
              p_hi = (static_cast<double>(old_max) * p_hi +
                      2.0 * hom_old(old_max - 2) * pm2) / denom;
            }
            f_hi = f1_max;
            U_hi = 0.0;
            U_peak = 0.0;
            if (p_hi <= hi_tie) {
              hi_empty = false;
              U_hi = p_hi;
              U_peak = p_hi;
            }
          } else {
            int64_t km2 = f_hi - 2;
            double pm2 = p_hi * ratio_f1_down(nfA_old, f_hi);
            U_hi += (2.0 * hom_old(km2) / denom) * pm2;
            p_hi = (static_cast<double>(f_hi) * p_hi +
                    2.0 * hom_old(km2) * pm2) / denom;
            f_hi -= 1;
            if (U_hi > U_peak) U_peak = U_hi;
          }

          // Adjust f_hi to exact hi_tie boundary on slice nfA (strictly > f1_mode)
          if (!hi_empty) {
            while (f_hi <= f1_mode || p_hi > hi_tie) {
              U_hi -= p_hi;
              if (f_hi == f1_max) {
                hi_empty = true;
                U_hi = 0.0;
                U_peak = 0.0;
                break;
              }
              p_hi *= ratio_f1_up(nfA, f_hi);
              f_hi += 2;
            }
            if (!hi_empty) {
              while (f_hi - 2 > f1_mode) {
                double p_prev = p_hi * ratio_f1_down(nfA, f_hi);
                if (p_prev <= hi_tie) {
                  f_hi -= 2;
                  p_hi = p_prev;
                  U_hi += p_hi;
                  if (U_hi > U_peak) U_peak = U_hi;
                } else {
                  break;
                }
              }
              // Cancellation guard on outward steps
              if (U_hi < 0.25 * U_peak || U_hi < p_hi) {
                resum_hi(nfA);
              }
            }
          }

          tr_nfA = nfA;
          steps_since_reanchor++;
        }

        double cond_tail = (lo_empty ? 0.0 : F_lo) + (hi_empty ? 0.0 : U_hi);
        if (cond_tail > 0.0) {
          tailp.add(p_marg.scaled(cond_tail));
        }
        if (midp) {
          double cond_tie = 0.0;
          if (!lo_empty && p_lo >= lo_tie) {
            double q = p_lo;
            cond_tie += q;
            for (int64_t f = f_lo; f - 2 >= f1_min; f -= 2) {
              q *= ratio_f1_down(nfA, f);
              if (q < lo_tie) break;
              cond_tie += q;
            }
          }
          if (!hi_empty && p_hi >= lo_tie) {
            double q = p_hi;
            cond_tie += q;
            for (int64_t f = f_hi; f + 2 <= f1_max; f += 2) {
              q *= ratio_f1_up(nfA, f);
              if (q < lo_tie) break;
              cond_tie += q;
            }
          }
          if (cond_tie > 0.0) {
            tie_p.add(p_marg.scaled(cond_tie));
          }
        }
      }

      // Advance mA in direction `dir`
      if (dir == 1) {
        if (mA >= mA_max) break;
        int64_t rem = mA_max - mA;
        if (tailp.m > 0.0 && mA >= obs_mA &&
            p_marg.ratio_to(tailp) * static_cast<double>(rem) < 1e-16) {
          break;
        }
        p_marg.mul(
          (static_cast<double>(nm - mA) * static_cast<double>(nA - mA)) /
          (static_cast<double>(mA + 1) *
           static_cast<double>(2LL * nf - nA + mA + 1))
        );
        if (p_marg.log2_approx() < underflow_log2) break;
        advance_mode(nfA, -1, f1_mode, p_mode);
        mA += 1;
      } else {
        if (mA <= mA_min) break;
        int64_t rem = mA - mA_min;
        if (tailp.m > 0.0 && mA <= obs_mA &&
            p_marg.ratio_to(tailp) * static_cast<double>(rem) < 1e-16) {
          break;
        }
        p_marg.mul(
          (static_cast<double>(mA) * static_cast<double>(2LL * nf - nA + mA)) /
          (static_cast<double>(nm - mA + 1) *
           static_cast<double>(nA - mA + 1))
        );
        if (p_marg.log2_approx() < underflow_log2) break;
        advance_mode(nfA, 1, f1_mode, p_mode);
        mA -= 1;
      }
    }
  };

  // Start both sweeps from mA_mode
  const int64_t mode_nfA = nA - mA_mode;
  const int64_t mode_f1 = slice_mode_f1(mode_nfA);
  const double mode_p_cond = slice_norm_mode(mode_nfA, mode_f1);

  sweep_dir(1, mA_mode, p_marg_mode, mode_f1, mode_p_cond);
  if (mA_mode > mA_min) {
    ScaledProb p_marg_dn = p_marg_mode;
    p_marg_dn.mul(
      (static_cast<double>(mA_mode) *
       static_cast<double>(2LL * nf - nA + mA_mode)) /
      (static_cast<double>(nm - mA_mode + 1) *
       static_cast<double>(nA - mA_mode + 1))
    );
    if (p_marg_dn.log2_approx() >= underflow_log2) {
      int64_t dn_f1 = mode_f1;
      double dn_pm = mode_p_cond;
      advance_mode(mode_nfA, 1, dn_f1, dn_pm);
      sweep_dir(-1, mA_mode - 1, p_marg_dn, dn_f1, dn_pm);
    }
  }

  if (!any_above && !midp) {
    return 1.0;
  }
  double tp = tailp.to_double();
  double pval = midp ? (tp - 0.5 * tie_p.to_double()) : tp;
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
      lut_sums_indexed_dynamic<4>(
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
      lut_sums_indexed_dynamic<4>(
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
