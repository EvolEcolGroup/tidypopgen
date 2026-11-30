#' Compute the Pairwise Allele Sharing Matrix for a bigSNP object
#'
#' This function computes the Allele Sharing matrix. Estimates Allele Sharing
#' (matching in `hierfstat`)) between pairs of individuals (for each locus,
#' gives 1 if the two individuals are homozygous for the same allele, 0 if they
#' are homozygous for a different allele, and 1/2 if at least one individual is
#' heterozygous. Matching is the average of these 0, 1/2 and 1s)
#'
#' @param X a [bigstatsr::FBM.code256] matrix (as found in the `genotypes`
#' slot of a [bigsnpr::bigSNP] object). Genotypes are decoded with its
#' `code256`, and values other than 0, 1 and 2 are treated as missing.
#' @param ind.row An optional vector of the row indices that are used. If not
#'   specified, all rows are used. Don't use negative indices.
#' @param ind.col An optional vector of the column indices that are used. If not
#'   specified, all columns are used. Don't use negative indices.
#' @param block.size `r lifecycle::badge("deprecated")` not used: all the
#'   loci are compared in a single pass, in chunks chosen internally.
#' @param n_cores number of cores to be used, it defaults to
#'   [tidypopgen_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @returns a matrix of allele sharing between all pairs of individuals
#' @export
#' @seealso [pairwise_allele_sharing()] [hierfstat::matching()]
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' X <- attr(example_gt$genotypes, "fbm")
#' snp_allele_sharing(X)
#'
#' # Compute for individuals 1 to 5
#' snp_allele_sharing(X, ind.row = 1:5, ind.col = 1:5)
#'
snp_allele_sharing <- function(
  X, # nolint start
  ind.row = bigstatsr::rows_along(X),
  ind.col = bigstatsr::cols_along(X),
  block.size = lifecycle::deprecated(),
  n_cores = tidypopgen_cores()
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # nolint end
  # block.size is deprecated (all the loci are compared in a single pass)
  if (lifecycle::is_present(block.size)) {
    lifecycle::deprecate_soft(
      "1.2.0", "snp_allele_sharing(block.size)",
      details = "All the loci are compared in a single pass."
    )
  }

  n <- length(ind.row)
  # no individuals (e.g. an empty group in group_map()): an empty matrix, as
  # FBMs can not be empty
  if (n == 0) {
    return(matrix(numeric(0), 0, 0))
  }
  # The allele sharing matrix is:
  # Mij <- 1/2 * (1+1/tcrossprod(na) * tcrossprod(dos-1)) #nolint
  # where dos is a dosage matrix (with missing values replaced by 1) and
  # na is a matrix with 0 for NAs and 1 for valid values, i.e.
  # 0.5 * (1 + num / denom) with the counts of .allele_sharing_counts() (NA
  # where denom is 0), computed in C++ from the counts of each pair
  allele_sharing_cpp(X, ind.row, ind.col, ncores = n_cores)
}

# The sums from which the allele sharing of each pair of individuals is
# computed, over the loci genotyped in both: `num`, the sum of the products of
# their centred dosages (dosage - 1), and `denom`, the number of loci
# genotyped in both (square matrices, in the order of `ind.row`, which must
# not be empty). Allele sharing is `0.5 * (1 + num / denom)`; used by
# snp_allele_sharing() and pairwise_dist(). The genotypes of all the loci are
# packed into bits and compared with popcounts in C++, in a single pass (see
# src/pairwise_bitpacked.h and as_counts_cpp() in src/snp_as.cpp).
.allele_sharing_counts <- function(X, ind.row, ind.col, n_cores) { # nolint
  as_counts_cpp(X, ind.row, ind.col, ncores = n_cores)
}
