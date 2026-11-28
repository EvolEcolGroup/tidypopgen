/******************************************************************************/

#include "fbm_byte_acc.h"

/******************************************************************************/

/**
 * @brief Nucleotide diversity (pi) at each locus, for each group.
 *
 * @details pi is the unbiased gene diversity of Nei & Roychoudhury (1974),
 *   M / (M - 1) * (1 - sum_i p_i^2), where M is the number of valid allele
 *   copies, generalised to arbitrary and mixed ploidy as in DeGiorgio,
 *   Jankovic & Rosenberg (2010), eqn 3; it is computed from the counts of
 *   alternate and valid allele copies by pi_from_counts(). Each individual
 *   contributes as many allele copies as its ploidy, and pseudohaploids
 *   (individuals of ploidy 1 in a dataset flagged as pseudohaploid, whose
 *   single allele is stored as a 0/2 dosage) half their dosage (see
 *   allele_weights()); the dataset-level flag distinguishes them from
 *   haploid 0/1 calls. Individuals of different ploidy use different lookup
 *   tables (see alt_valid_counts()), so this is as fast for mixed ploidy as
 *   for diploid data. Ungrouped data are a single group (all groupIds 0,
 *   ngroups 1). pi is NA when a group has fewer than two valid allele copies
 *   at a locus. Loci are processed in blocks of block_size, checking for
 *   user interrupts between blocks.
 *
 *   References: Nei M, Roychoudhury AK (1974) Sampling variances of
 *   heterozygosity and genetic distance. Genetics 76:379-390. DeGiorgio M,
 *   Jankovic I, Rosenberg NA (2010) Unbiased estimation of gene diversity in
 *   samples containing related individuals: exact variance and arbitrary
 *   ploidy. Genetics 186:1367-1387.
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param groupIds the (0-based) group of each individual
 * @param ngroups the number of groups
 * @param ploidy the ploidy of each individual
 * @param is_pseudohaploid whether the dataset is flagged as pseudohaploid
 * @param ncores the number of OpenMP threads
 * @param block_size the number of loci in each block
 * @param return_n should the number of valid allele copies be returned? (it
 *   is not needed by loci_pi(), and is as large as pi)
 * @return a list with pi, a loci x groups matrix, and, if return_n, n, the
 *   loci x groups matrix of the numbers of valid allele copies
 */
// [[Rcpp::export]]
ListOf<NumericMatrix> gt_grouped_pi(Environment BM,
                                    const IntegerVector& rowInd,
                                    const IntegerVector& colInd,
                                    const IntegerVector& groupIds,
                                    int ngroups,
                                    const NumericVector& ploidy,
                                    bool is_pseudohaploid,
                                    int ncores,
                                    int block_size = 100000,
                                    bool return_n = false) {

  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow(); // number of individuals
  size_t m = acc.ncol(); // number of loci

  if (static_cast<size_t>(ploidy.size()) != n) {
    stop("ploidy must have one entry per individual (rowInd)");
  }
  std::vector<size_t> group_ids = check_group_ids(groupIds, n, ngroups);

  // pseudohaploid individuals contribute half their (0/2) dosage, and every
  // individual contributes as many valid alleles as its ploidy
  std::vector<double> weight, copies;
  allele_weights(ploidy, is_pseudohaploid, weight, copies);

  NumericMatrix pi(m, ngroups);
  // only allocate the valid allele counts if they are needed
  NumericMatrix valid_alleles(return_n ? m : 0, return_n ? ngroups : 0);
  double* p_pi = pi.begin();
  double* p_valid = valid_alleles.begin();

  alt_valid_counts(acc, group_ids, ngroups, weight, copies, ncores, block_size,
                   [&](size_t j, size_t g, double alt, double valid) {
                     // NA with fewer than 2 valid allele copies in this
                     // group at this locus
                     p_pi[j + g * m] = pi_from_counts(alt, valid, NA_REAL);
                     if (return_n) p_valid[j + g * m] = valid;
                   });

  if (!return_n) {
    return List::create(_["pi"] = pi);
  }
  return List::create(_["pi"] = pi,
                      _["n"] = valid_alleles);
}

/******************************************************************************/
