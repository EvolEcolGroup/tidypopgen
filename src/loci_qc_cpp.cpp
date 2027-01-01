/******************************************************************************/

#include "fbm_byte_acc.h"

/******************************************************************************/

// defined in hwe.cpp
double SNPHWE2(int32_t obs_hets, int32_t obs_hom1, int32_t obs_hom2,
               uint32_t midp);
double SNPHWE_X(int32_t f0, int32_t f1, int32_t f2,
                int32_t m0, int32_t m2, uint32_t midp);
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
                 double block_size = 100000) {

  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow(); // number of individuals
  size_t m = acc.ncol(); // number of loci
  size_t n_grp = check_ngroups(ngroups);
  size_t bs = sanitize_block_size(block_size, m);

  if (!acc.has_int_codes(2)) {
    stop("loci_qc_cpp requires genotypes coded as 0, 1, 2 or missing");
  }
  if (static_cast<size_t>(ploidy.size()) != n) {
    stop("ploidy must have one entry per individual (rowInd)");
  }
  std::vector<size_t> group_ids = check_group_ids(groupIds, n, n_grp);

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

  lut_sums<4>(acc, grouped, lut, n_grp * nclasses, ncores, bs,
              [&](size_t j, const uint64_t* tot) {
                double n_alt = 0, n_valid = 0;
                uint64_t n_na = 0;
                double min_p = R_PosInf;
                for (size_t g = 0; g < n_grp; g++) {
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
                if (hwe && n_grp > 0) p_hwe[j] = min_p;
              });

  return List::create(_["maf"] = maf,
                      _["missingness"] = missingness,
                      _["hwe_p"] = hwe_p);
}

/******************************************************************************/

/**
 * @brief Class-aware single-pass statistics for qc_report_loci().
 *
 * @details Computes sex-aware maf, missingness, hwe_p (SNPHWE2 on autosome/PAR,
 *   Graffelman & Weir SNPHWE_X on X/Z, NA on Y/W/MT), and n_het_haploid
 *   (heterozygous calls in hemizygous individuals: heterogametic X/Z,
 *   heterogametic Y/W, and all MT) in a single pass per chromosome class.
 *   Also returns n_hwe_groups per locus (number of groups with a HWE p-value,
 *   i.e. without the NAs of X/Z in groups with no homogametic genotypes) for
 *   the Bonferroni correction in grouped QC.
 */
// [[Rcpp::export]]
List loci_qc_classes_cpp(Environment BM,
                         const IntegerVector& rowInd,
                         const IntegerVector& colInd,
                         const IntegerVector& groupIds,
                         int ngroups,
                         const IntegerVector& locusClass,
                         const IntegerMatrix& indivMode,
                         bool hwe,
                         uint32_t midp,
                         int ncores,
                         double block_size = 100000) {
  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow();
  size_t m = acc.ncol();
  const size_t n_grp = check_ngroups(ngroups);
  const size_t bs = sanitize_block_size(block_size, m);
  if (!acc.has_int_codes(2)) {
    stop("loci_qc_classes_cpp requires genotypes coded as 0, 1, 2 or missing");
  }
  if (static_cast<size_t>(indivMode.nrow()) != n || indivMode.ncol() < 4) {
    stop("indivMode must have nrow == length(rowInd) and 4 columns");
  }
  std::vector<size_t> group_ids = check_group_ids(groupIds, n, n_grp);
  std::vector<std::vector<size_t>> class_loci =
    partition_loci_by_class(locusClass, m, 4);

  NumericVector maf(m, NA_REAL);
  NumericVector missingness(m, R_NaN);
  NumericVector hwe_p(m, NA_REAL);
  IntegerVector n_het_haploid(m, 0);
  IntegerVector n_hwe_groups(m, 0);

  double* p_maf = maf.begin();
  double* p_miss = missingness.begin();
  double* p_hwe = hwe_p.begin();
  int* p_hh = n_het_haploid.begin();
  int* p_ng = n_hwe_groups.begin();

  std::vector<uint64_t> lut = genotype_count_lut(acc);
  size_t run_cap = max_run_length<4>(lut);
  const std::vector<size_t>& all_rows = acc.rows();

  // Per-class single pass:
  // sub-classes of active individuals (mode != 0) per class:
  //   0 = normal diploid (+2)
  //   1 = hemizygous 0/2 (-2)
  //   2 = pseudohaploid 0/2 (-1)
  //   3 = true haploid 0/1 (+1)
  for (size_t c = 0; c < 4; c++) {
    const std::vector<size_t>& loci = class_loci[c];
    if (loci.empty()) continue;

    // map active individuals into compact sub-classes for this chromosome class
    std::vector<int> sub_modes; // distinct mode values among active rows
    std::vector<size_t> active_rows, active_grp, active_sub;
    std::vector<size_t> grp_elig(n_grp, 0);
    size_t n_elig = 0;
    active_rows.reserve(n);
    active_grp.reserve(n);
    active_sub.reserve(n);

    for (size_t i = 0; i < n; i++) {
      int mode = indivMode(i, c);
      if (mode == NA_INTEGER) {
        Rcpp::stop("indivMode cannot contain missing values.");
      }
      if (mode == 0) continue;
      size_t sub = sub_modes.size();
      for (size_t k = 0; k < sub_modes.size(); k++) {
        if (sub_modes[k] == mode) {
          sub = k;
          break;
        }
      }
      if (sub == sub_modes.size()) sub_modes.push_back(mode);
      active_rows.push_back(all_rows[i]);
      active_grp.push_back(group_ids[i]);
      active_sub.push_back(sub);
      grp_elig[group_ids[i]]++;
      n_elig++;
    }
    if (n_elig == 0) continue;

    size_t n_sub = sub_modes.size();
    std::vector<size_t> count_ids(active_rows.size());
    for (size_t k = 0; k < active_rows.size(); k++) {
      count_ids[k] = active_grp[k] * n_sub + active_sub[k];
    }

    int tested_groups = 0;
    for (size_t g = 0; g < n_grp; g++) {
      if (grp_elig[g] > 0) tested_groups++;
    }

    GroupedRows grouped(active_rows, count_ids,
                        std::vector<size_t>(active_rows.size(), 0), run_cap);
    const bool do_hwe = hwe && (c == 0 || c == 1) && (tested_groups > 0);
    const double inv_elig = 1.0 / static_cast<double>(n_elig);

    lut_sums_indexed<4>(
      acc, loci, grouped, lut, n_grp * n_sub, ncores, bs,
      [&](size_t j, const uint64_t* tot) {
        double n_alt = 0.0, n_valid = 0.0;
        uint64_t n_miss = 0;
        uint64_t n_hh = 0;
        int n_tested = 0;
        double min_p = R_PosInf;

        for (size_t g = 0; g < n_grp; g++) {
          uint64_t f0 = 0, f1 = 0, f2 = 0;
          uint64_t m0 = 0, m2 = 0;
          for (size_t s = 0; s < n_sub; s++) {
            const uint64_t* cnt = tot + 4 * (g * n_sub + s);
            int mode = sub_modes[s];
            if (mode > 0) {
              // normal diploid (+2) or true haploid (+1)
              n_alt += static_cast<double>(cnt[1] + 2 * cnt[2]);
              n_valid += static_cast<double>(cnt[0] + cnt[1] + cnt[2]) * mode;
              n_miss += cnt[3];
              f0 += cnt[0];
              f1 += cnt[1];
              f2 += cnt[2];
            } else if (mode == -1) {
              // pseudohaploid 0/2
              n_alt += static_cast<double>(cnt[1] + 2 * cnt[2]) * 0.5;
              n_valid += static_cast<double>(cnt[0] + cnt[1] + cnt[2]);
              n_miss += cnt[3];
            } else {
              // hemizygous 0/2 (mode <= -2): dosage 1 is het-haploid -> missing
              n_alt += static_cast<double>(cnt[2]);
              n_valid += static_cast<double>(cnt[0] + cnt[2]);
              n_miss += cnt[3] + cnt[1];
              n_hh += cnt[1];
              m0 += cnt[0];
              m2 += cnt[2];
            }
          }
          if (do_hwe && grp_elig[g] > 0) {
            double gp = (c == 0)
              ? SNPHWE2(static_cast<int32_t>(f1),
                        static_cast<int32_t>(f0),
                        static_cast<int32_t>(f2), midp)
              : SNPHWE_X(static_cast<int32_t>(f0),
                         static_cast<int32_t>(f1),
                         static_cast<int32_t>(f2),
                         static_cast<int32_t>(m0),
                         static_cast<int32_t>(m2), midp);
            // (NA on X/Z in groups without homogametic genotypes)
            if (!ISNAN(gp)) {
              n_tested++;
              if (gp < min_p) min_p = gp;
            }
          }
        }
        double freq = (n_valid > 0.0) ? n_alt / n_valid : NA_REAL;
        if (!ISNAN(freq) && freq > 0.5) freq = 1.0 - freq;
        p_maf[j] = freq;
        p_miss[j] = static_cast<double>(n_miss) * inv_elig;
        p_hh[j] = static_cast<int>(n_hh);
        if (do_hwe) {
          p_hwe[j] = (n_tested > 0) ? min_p : NA_REAL;
          p_ng[j] = n_tested;
        }
      });
  }

  return List::create(_["maf"] = maf,
                      _["missingness"] = missingness,
                      _["hwe_p"] = hwe_p,
                      _["n_het_haploid"] = n_het_haploid,
                      _["n_hwe_groups"] = n_hwe_groups);
}

/******************************************************************************/
