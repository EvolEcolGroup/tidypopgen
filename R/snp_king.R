#' Compute the KING-robust Matrix for a bigSNP object
#'
#' This function computes the KING-robust estimator of kinship, reimplementing
#' the KING algorithm of Manichaikul et al. (2010).
#'
#' @references Manichaikul, A. et al. (2010) Robust relationship inference in
#'   genome-wide association studies. Bioinformatics, 26(22), 2867–2873.
#'   https://doi.org/10.1093/bioinformatics/btq559.
#'
#' @param X a [bigstatsr::FBM.code256] matrix (as found in the `genotypes`
#' slot of a [bigsnpr::bigSNP] object). Genotypes are decoded with its
#' `code256`, and values other than 0, 1 and 2 are treated as missing.
#' @param ind.row An optional vector of the row indices that are used.
#' If not specified, all rows are used. Don't use negative indices.
#' @param ind.col An optional vector of the column indices that are used. If not
#'  specified, all columns are used. Don't use negative indices.
#' @param block.size `r lifecycle::badge("deprecated")` not used: all the
#'   loci are compared in a single pass, in chunks chosen internally.
#' @param n_cores number of cores to be used, it defaults to
#'   [bigstatsr::nb_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores]).
#' @returns a square symmetrical matrix of relationship coefficients between
#'  individuals
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' X <- attr(example_gt$genotypes, "fbm")
#' snp_king(X)
#'
#' # Compute for individuals 1 to 5
#' snp_king(X, ind.row = 1:5, ind.col = 1:5)
#'
snp_king <- function(
  X, # nolint start
  ind.row = bigstatsr::rows_along(X),
  ind.col = bigstatsr::cols_along(X),
  block.size = lifecycle::deprecated(),
  n_cores = bigstatsr::nb_cores()
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # nolint end
  # block.size is deprecated (all the loci are compared in a single pass)
  if (lifecycle::is_present(block.size)) {
    lifecycle::deprecate_soft(
      "1.2.0", "snp_king(block.size)",
      details = "All the loci are compared in a single pass."
    )
  }
  if (!inherits(X, "FBM.code256")) {
    stop("X should be a FBM.code256 matrix")
  }

  n <- length(ind.row)
  # no individuals (e.g. an empty group in group_map()): an empty matrix
  if (n == 0) {
    return(matrix(numeric(0), 0, 0))
  }
  # the genotypes of all the loci are packed into bits and compared with
  # popcounts in C++ (see src/pairwise_bitpacked.h), which also computes the
  # kinship coefficients from the counts (see king_matrix_cpp() in
  # src/snp_king.cpp)
  king_matrix_cpp(X, ind.row, ind.col, ncores = n_cores)
}
