/******************************************************************************/

#include "fbm_byte_acc.h"

/******************************************************************************/

// defined in hwe.cpp
double SNPHWE2(int32_t obs_hets, int32_t obs_hom1, int32_t obs_hom2,
               uint32_t midp);
std::vector<uint64_t> genotype_count_lut(const FBMByteAcc& acc);

/******************************************************************************/

/**
 * @brief The statistics of qc_report_loci() in a single pass over the
 *   genotypes.
 *
 * @details Computes the minor allele frequency, the missingness and the HWE
 *   exact test p-value of each locus, rather than reading the genotypes once
 *   for each statistic. For each locus, we count the genotypes with dosage
 *   0, 1 and 2 and the missing genotypes (genotype_count_lut() and
 *   LutSums<4>), separately for each group and ploidy class (ploidy 1 for
 *   pseudohaploid individuals, which store their allele as a 0/2 dosage and
 *   are weighted by allele_weight()), and derive:
 *   - maf: the minor allele frequency over all individuals, as loci_maf();
 *   - missingness: the proportion of missing genotypes, as
 *     loci_missingness();
 *   - hwe_p: the smallest HWE p-value across groups (SNPHWE2(), computed
 *     only if hwe is TRUE, otherwise NA), as loci_hwe().
 *   Since counts are exact, results are identical to those functions. This
 *   requires all non-missing codes to be 0, 1 or 2 (i.e. raw calls or
 *   imputed calls, but not dosages), and diploid or pseudohaploid data (as
 *   qc_report_loci() checks). Loci are processed in blocks of block_size,
 *   checking for user interrupts between blocks.
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param groupIds the (0-based) group of each individual (for HWE)
 * @param ngroups the number of groups
 * @param ploidy the ploidy of each individual (1 for pseudohaploids)
 * @param hwe should the HWE p-values be computed?
 * @param midp if non-zero, mid-p values are used
 * @param ncores the number of OpenMP threads
 * @param block_size the number of loci in each block
 * @return a list with the vectors maf, missingness and hwe_p
 */
// [[Rcpp::export]]
List loci_qc_cpp(Environment BM,
                 const IntegerVector& rowInd,
                 const IntegerVector& colInd,
                 const IntegerVector& groupIds,
                 int ngroups,
                 const NumericVector& ploidy,
                 bool hwe,
                 uint32_t midp,
                 int ncores,
                 int block_size = 100000) {

  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow(); // number of individuals
  size_t m = acc.ncol(); // number of loci

  if (!acc.has_int_codes(2)) {
    stop("loci_qc_cpp requires genotypes coded as 0, 1, 2 or missing");
  }
  if (static_cast<size_t>(ploidy.size()) != n) {
    stop("ploidy must have one entry per individual (rowInd)");
  }
  std::vector<size_t> group_ids = check_group_ids(groupIds, n, ngroups);

  // distinct ploidy values (1 and/or 2), and the class of each individual
  std::vector<size_t> first;
  std::vector<size_t> ploidy_ids = class_ids(n, [&](size_t i, size_t k) {
    return same_value(ploidy[i], ploidy[k]);
  }, first);
  size_t nclasses = first.size();
  std::vector<double> ploidy_values(nclasses);
  for (size_t c = 0; c < nclasses; c++) ploidy_values[c] = ploidy[first[c]];
  // weight of the dosages of each ploidy class (0.5 for pseudohaploids, the
  // individuals of ploidy 1, as only diploid and pseudohaploid data reach
  // this function; see allele_weight())
  std::vector<double> pseudo_multiplier(nclasses);
  for (size_t c = 0; c < nclasses; c++) {
    pseudo_multiplier[c] = allele_weight(ploidy_values[c], true);
  }

  // genotypes are counted for each combination of group and ploidy class
  std::vector<size_t> count_ids(n);
  for (size_t i = 0; i < n; i++) {
    count_ids[i] = group_ids[i] * nclasses + ploidy_ids[i];
  }
  std::vector<uint64_t> lut = genotype_count_lut(acc);
  GroupedRows grouped(acc.rows(), count_ids, std::vector<size_t>(n, 0),
                      max_run_length<4>(lut));

  NumericVector maf(m), missingness(m), hwe_p(m, NA_REAL);
  double* p_maf = maf.begin();
  double* p_missingness = missingness.begin();
  double* p_hwe = hwe_p.begin();

  lut_sums<4>(acc, grouped, lut, ngroups * nclasses, ncores, block_size,
              [&](size_t j, const uint64_t* tot) {
                double n_alt = 0, n_valid = 0;
                uint64_t n_na = 0;
                double min_p = R_PosInf;
                for (size_t g = 0; g < static_cast<size_t>(ngroups); g++) {
                  uint64_t n0 = 0, n1 = 0, n2 = 0;
                  for (size_t c = 0; c < nclasses; c++) {
                    const uint64_t* cnt = tot + 4 * (g * nclasses + c);
                    // alternate alleles and valid alleles (sums of
                    // integers and halves, so they are exact)
                    n_alt += (cnt[1] + 2 * cnt[2]) * pseudo_multiplier[c];
                    n_valid += (cnt[0] + cnt[1] + cnt[2]) * ploidy_values[c];
                    n_na += cnt[3];
                    n0 += cnt[0];
                    n1 += cnt[1];
                    n2 += cnt[2];
                  }
                  if (hwe) {
                    min_p = std::min(min_p, SNPHWE2(n1, n0, n2, midp));
                  }
                }
                // minor allele frequency (NA if no valid alleles)
                double freq = (n_valid > 0) ? n_alt / n_valid : NA_REAL;
                if (!ISNAN(freq) && freq > 0.5) freq = 1 - freq;
                p_maf[j] = freq;
                p_missingness[j] = static_cast<double>(n_na) / n;
                if (hwe) p_hwe[j] = min_p;
              });

  return List::create(_["maf"] = maf,
                      _["missingness"] = missingness,
                      _["hwe_p"] = hwe_p);
}

/******************************************************************************/
