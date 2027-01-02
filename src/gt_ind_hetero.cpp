/******************************************************************************/

#include "gt_ind_counts.h"

/******************************************************************************/

/**
 * @brief Count heterozygous and missing genotypes of each individual.
 *
 * @details For any ploidy, including mixed ploidy: a genotype is
 *   heterozygous whenever its dosage is an integer strictly between 0 and the
 *   individual's own ploidy (see is_het_dosage(); e.g. dosage 1 for a
 *   diploid, and non-integer dosages are never heterozygous), and missing
 *   unless its decoded value is > -1. The counts are made by the
 *   lookup-table kernel gt_ind_het_na_counts() (see gt_ind_counts.h), with
 *   one table per distinct ploidy, so the comparison with the ploidy is done
 *   once per (ploidy, byte) rather than once per genotype. When all
 *   individuals have the same ploidy (e.g. diploid data), there is a single
 *   table, and the kernel uses its fastest path (no per-individual table
 *   lookup). indiv_missingness() only uses the counts of missing genotypes,
 *   which do not depend on the ploidy, and passes a single ploidy for all
 *   individuals to keep that path. All the loci are counted in one call, on
 *   ncores threads, in blocks of block_size loci, checking for user
 *   interrupts between blocks; the counts do not depend on ncores or
 *   block_size. Stops if there are no loci.
 * @param BM the FBM.code256 of the genotypes
 * @param rowInd the (1-based) rows of the individuals
 * @param colInd the (1-based) columns of the loci
 * @param ploidy the ploidy of each individual (one value per rowInd)
 * @param ncores the number of OpenMP threads (one if below 1)
 * @param block_size the maximum number of loci of each block (see
 *   gt_ind_het_na_counts(); a double, so that the Inf of
 *   bigstatsr::block_size() without individuals gives a single block)
 * @return a 2 x n integer matrix: the number of heterozygous (row 1) and of
 *   missing (row 2) genotypes of each individual
 */
// [[Rcpp::export]]
IntegerMatrix gt_ind_hetero(Environment BM,
                            const IntegerVector& rowInd,
                            const IntegerVector& colInd,
                            const NumericVector& ploidy,
                            int ncores,
                            double block_size) {

  if (ploidy.size() != rowInd.size()) {
    Rcpp::stop("ploidy should have one value per individual");
  }
  NumericVector code256 = BM["code256"];
  if (code256.size() != 256) {
    Rcpp::stop("code256 must have length 256");
  }

  // assign each distinct ploidy value to a lookup table ("class"), whose
  // first individual is first[c], and record for each individual the offset
  // of its table
  std::size_t n = ploidy.size();
  std::vector<std::size_t> first;
  std::vector<std::size_t> row_class = class_ids(n, [&](size_t i, size_t k) {
    return same_value(ploidy[i], ploidy[k]);
  }, first);
  for (std::size_t i = 0; i < n; i++) row_class[i] *= 256;
  // the table of each class, of 256 entries: (het, na) increments for each
  // byte, built with the same rules as decoding each genotype
  std::vector<uint64_t> lut(256 * first.size());
  for (std::size_t c = 0; c < first.size(); c++) {
    double this_ploidy = ploidy[first[c]];
    for (int b = 0; b < 256; b++) {
      double x = code256[b];
      bool valid = x > -1; // false for NA (as NaN)
      lut[256 * c + b] =
        gt_pack_het_na(valid && is_het_dosage(x, this_ploidy), !valid);
    }
  }

  // the number of loci of each block, from 1 (also for NA) to all the loci
  // (also for Inf)
  std::size_t n_loci = colInd.size();
  std::size_t block = 1;
  if (block_size >= static_cast<double>(n_loci)) {
    block = std::max<std::size_t>(n_loci, 1);
  } else if (block_size > 1) {
    block = static_cast<std::size_t>(block_size);
  }

  return gt_ind_het_na_counts(BM, rowInd, colInd, lut, row_class, ncores,
                              block);
}

/******************************************************************************/

/**
 * @brief Sex-aware per-individual missingness counts and eligible locus counts.
 *
 * @details Partitions loci by chromosome class (0 = autosome/PAR, 1 = X/Z,
 *   2 = Y/W, 3 = MT). For each class c:
 *   - indivMode(i, c) == 0: individual i is excluded on class c (contributes
 *     neither to n_missing nor to n_eligible).
 *   - indivMode(i, c) > 0 or -1: normal/pseudohaploid (NA counts as missing).
 *   - indivMode(i, c) <= -2: hemizygous coded 0 / (-mode) (NA and heterozygous
 *     hard calls count as missing, but not fractional dosages: see
 *     is_hemizygous_het_byte()).
 *   Reuses the 4-column unrolled OpenMP LUT kernel of gt_ind_counts.h.
 * @return a 2 x n integer matrix: row 1 = n_missing, row 2 = n_eligible
 */
// [[Rcpp::export]]
IntegerMatrix gt_ind_missingness_classes_cpp(Environment BM,
                                             const IntegerVector& rowInd,
                                             const IntegerVector& colInd,
                                             const IntegerVector& locusClass,
                                             const IntegerMatrix& indivMode,
                                             int ncores,
                                             double block_size) {
  const std::size_t n = static_cast<std::size_t>(rowInd.size());
  const std::size_t m = static_cast<std::size_t>(colInd.size());
  if (static_cast<std::size_t>(indivMode.nrow()) != n || indivMode.ncol() < 4) {
    Rcpp::stop("indivMode must have nrow == length(rowInd) and 4 columns");
  }
  if (m == 0) {
    Rcpp::stop("There are no loci.");
  }

  if (m > static_cast<std::size_t>(INT_MAX)) {
    Rcpp::stop("too many loci (more than %d)", INT_MAX);
  }

  FBMByteAcc acc(BM, rowInd, colInd);
  const std::vector<std::size_t>& all_rows_vec = acc.rows();
  const bool int_codes = acc.has_int_codes(255);
  std::vector<std::vector<std::size_t>> class_loci =
    partition_loci_by_class(locusClass, m, 4);

  IntegerMatrix out(2, n); // row 0: n_missing, row 1: n_eligible
  std::fill(out.begin(), out.end(), 0);
  if (n == 0) {
    return out;
  }

  bool full_all_rows = (n == acc.nrow_fbm());
  for (std::size_t i = 0; full_all_rows && i < n; i++) {
    full_all_rows = (all_rows_vec[i] == i);
  }

  std::vector<uint64_t> counts_threads;
  std::vector<std::size_t> active_idx;
  std::vector<std::size_t> active_rows;
  std::vector<std::size_t> active_row_class;
  active_idx.reserve(n);
  active_rows.reserve(n);
  active_row_class.reserve(n);

  for (std::size_t c = 0; c < 4; c++) {
    const std::vector<std::size_t>& loci = class_loci[c];
    if (loci.empty()) continue;

    // collect only active individuals (mode != 0) so excluded rows (e.g.
    // females on Y/W or unknown sex on X/Z) are skipped completely and
    // single-mode active classes (e.g. males on Y/W) hit single_class = true
    std::vector<int> modes;
    active_idx.clear();
    active_rows.clear();
    active_row_class.clear();
    for (std::size_t i = 0; i < n; i++) {
      int mode = indivMode(i, c);
      if (mode == NA_INTEGER) {
        Rcpp::stop("indivMode cannot contain missing values.");
      }
      if (mode == 0) continue;
      out(1, i) += static_cast<int>(loci.size());
      // collapse all normal modes (> 0 or -1) into a single sentinel 1
      int key = (mode <= -2) ? mode : 1;
      std::size_t idx = modes.size();
      for (std::size_t k = 0; k < modes.size(); k++) {
        if (modes[k] == key) {
          idx = k;
          break;
        }
      }
      if (idx == modes.size()) modes.push_back(key);
      active_idx.push_back(i);
      active_rows.push_back(all_rows_vec[i]);
      active_row_class.push_back(idx * 256);
    }
    const std::size_t n_active = active_idx.size();
    if (n_active == 0) continue;

    std::vector<uint64_t> lut(256 * modes.size(), 0);
    for (std::size_t k = 0; k < modes.size(); k++) {
      int key = modes[k];
      for (int b = 0; b < 256; b++) {
        bool is_miss = !(acc.code(b) > -1) ||
          (key <= -2 && is_hemizygous_het_byte(acc, b, -key, int_codes));
        lut[256 * k + b] = gt_pack_het_na(false, is_miss);
      }
    }

    std::size_t n_loci_c = loci.size();
    std::size_t block = 1;
    if (block_size >= static_cast<double>(n_loci_c)) {
      block = std::max<std::size_t>(n_loci_c, 1);
    } else if (block_size > 1) {
      block = static_cast<std::size_t>(block_size);
    }
    const bool use_all_rows = (n_active == n) && full_all_rows;
    std::size_t stride = 0;
    gt_ind_het_na_counts_core(
      acc,
      use_all_rows ? all_rows_vec : active_rows,
      loci.data(),
      n_loci_c,
      use_all_rows,
      lut,
      active_row_class,
      ncores,
      block,
      counts_threads,
      stride
    );
    const uint64_t* counts = counts_threads.data();
    if (n_active == n) {
      for (std::size_t i = 0; i < n; i++) {
        out(0, i) += static_cast<int>(counts[i] >> 32);
      }
    } else {
      for (std::size_t i = 0; i < n_active; i++) {
        out(0, active_idx[i]) += static_cast<int>(counts[i] >> 32);
      }
    }
  }

  return out;
}

/******************************************************************************/
