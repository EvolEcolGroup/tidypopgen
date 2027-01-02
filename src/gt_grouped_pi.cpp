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
 * @param by_locus if TRUE, pi is returned as a plain vector (without
 *   dimensions) with the groups of each locus next to each other (element
 *   j * ngroups + g), the order of the rows of the tidy output of grouped
 *   loci_pi(), which can then use it as its value column directly, rather
 *   than transposing a copy of the matrix
 * @return a loci x groups matrix of pi (or, if by_locus, a vector in the
 *   order of the tidy output). It is returned directly (not in a list), so
 *   that loci_pi() can drop its dimensions for ungrouped data in place,
 *   without copying it
 */
// [[Rcpp::export]]
NumericVector gt_grouped_pi(Environment BM,
                                    const IntegerVector& rowInd,
                                    const IntegerVector& colInd,
                                    const IntegerVector& groupIds,
                                    int ngroups,
                                    const NumericVector& ploidy,
                                    bool is_pseudohaploid,
                                    int ncores,
                                    double block_size = 100000,
                                    bool by_locus = false) {

  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow(); // number of individuals
  size_t m = acc.ncol(); // number of loci
  size_t n_grp = check_ngroups(ngroups);
  size_t bs = sanitize_block_size(block_size, m);

  if (static_cast<size_t>(ploidy.size()) != n) {
    stop("ploidy must have one entry per individual (rowInd)");
  }
  std::vector<size_t> group_ids = check_group_ids(groupIds, n, n_grp);

  // pseudohaploid individuals contribute half their (0/2) dosage, and every
  // individual contributes as many valid alleles as its ploidy
  std::vector<double> weight, copies;
  allele_weights(ploidy, is_pseudohaploid, weight, copies);

  // a loci x groups matrix or, with by_locus, a plain vector (in the order
  // of the tidy output: the groups of each locus next to each other)
  NumericVector pi = by_locus ? NumericVector(m * n_grp) :
    NumericVector(NumericMatrix(m, n_grp));
  double* p_pi = pi.begin();

  if (by_locus) {
    // a separate call, so that the code of the matrix layout (also used for
    // ungrouped data) does not change
    alt_valid_counts(acc, group_ids, n_grp, weight, copies, ncores, bs,
                     [&](size_t j, size_t g, double alt, double valid) {
                       p_pi[j * n_grp + g] =
                         pi_from_counts(alt, valid, NA_REAL);
                     });
    return pi;
  }

  alt_valid_counts(acc, group_ids, n_grp, weight, copies, ncores, bs,
                   [&](size_t j, size_t g, double alt, double valid) {
                     // NA with fewer than 2 valid allele copies in this
                     // group at this locus
                     p_pi[j + g * m] = pi_from_counts(alt, valid, NA_REAL);
                   });

  return pi;
}

/******************************************************************************/

/**
 * @brief Class-aware nucleotide diversity (pi) at each locus, for each group.
 *
 * @details Reuses alt_valid_counts_by_class() from fbm_byte_acc.h so sex
 *   chromosomes (X, Y, Z, W) and MT use sex-specific / haploid allele counts,
 *   ignoring excluded individuals (mode == 0). Loci or groups with fewer than
 *   2 valid allele copies receive NA.
 */
// [[Rcpp::export]]
NumericVector gt_grouped_pi_classes_cpp(Environment BM,
                                        const IntegerVector& rowInd,
                                        const IntegerVector& colInd,
                                        const IntegerVector& groupIds,
                                        int ngroups,
                                        const IntegerVector& locusClass,
                                        const IntegerMatrix& indivMode,
                                        int ncores,
                                        double block_size = 100000,
                                        bool by_locus = false) {
  FBMByteAcc acc(BM, rowInd, colInd);

  size_t n = acc.nrow();
  size_t m = acc.ncol();
  size_t n_grp = check_ngroups(ngroups);
  size_t bs = sanitize_block_size(block_size, m);
  std::vector<size_t> group_ids = check_group_ids(groupIds, n, n_grp);

  NumericVector pi = by_locus ? NumericVector(m * n_grp, NA_REAL) :
    NumericVector(NumericMatrix(m, n_grp));
  if (!by_locus) {
    std::fill(pi.begin(), pi.end(), NA_REAL);
  }
  double* p_pi = pi.begin();

  if (by_locus) {
    alt_valid_counts_by_class(
      acc, locusClass, indivMode, group_ids, n_grp, ncores, bs,
      [&](size_t j, size_t g, double alt, double valid) {
        p_pi[j * n_grp + g] = pi_from_counts(alt, valid, NA_REAL);
      });
    return pi;
  }

  alt_valid_counts_by_class(
    acc, locusClass, indivMode, group_ids, n_grp, ncores, bs,
    [&](size_t j, size_t g, double alt, double valid) {
      p_pi[j + g * m] = pi_from_counts(alt, valid, NA_REAL);
    });

  return pi;
}

/******************************************************************************/
