#' Compute the KING-robust Matrix for a `gen_tibble` object
#'
#' This function computes the KING-robust estimator of kinship, reimplementing
#' the KING algorithm of Manichaikul et al. (2010).
#'
#' Imputed genotypes are used if `x` is set to use them (see
#' [gt_set_imputed()]), and treated as missing otherwise.
#'
#' `pairwise_king()` is an S3 generic. The method for a [`gen_tibble`]
#' computes the matrix with the method for its `genotypes` column (of class
#' `vctrs_bigSNP`), and labels it with the `id` of the individuals. Other
#' packages can add methods for their own classes of genotypes (e.g. genotype
#' likelihoods).
#'
#' For a grouped [`gen_tibble`], kinship is computed within each group (e.g.
#' within each population), giving the same results as
#' `group_map(x, ~ pairwise_king(.x))`, but much faster: the genotypes are
#' read only once, and only the pairs of individuals within each group are
#' compared. With `as_matrix = TRUE`, the result is a list of matrices, one
#' per group in the order of [dplyr::group_keys()] (an empty group gives an
#' empty matrix); otherwise, it is a tibble with the pairs of individuals of
#' all groups, preceded by a `group` column (or by one column per grouping
#' variable, if there are several).
#'
#' @references Manichaikul, A. et al. (2010) Robust relationship inference in
#'   genome-wide association studies. Bioinformatics, 26(22), 2867–2873.
#'   https://doi.org/10.1093/bioinformatics/btq559.
#'
#' Note that monomorphic sites are currently considered. Remove monomorphic
#' sites before running pairwise_king if this is a concern.
#' @param x a `gen_tibble` object, or a vector of class `vctrs_bigSNP` (the
#'   `genotypes` column of a [`gen_tibble`], whose individuals are then
#'   labelled with the names of the vector).
#' @param as_matrix boolean, determining whether the results should be a square
#'   symmetrical matrix (TRUE), or a tidied tibble (FALSE, the default)
#' @param block_size `r lifecycle::badge("deprecated")` not used: all the
#'   loci are compared in a single pass, in chunks chosen internally.
#' @param n_cores number of cores to be used, it defaults to
#'   [tidypopgen_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param ... other arguments passed to specific methods, currently unused.
#' @returns a square symmetrical matrix of relationship coefficients between
#'   individuals if `as_matrix` is TRUE, or a tidied tibble of coefficients if
#'   `as_matrix` is FALSE. For a grouped [`gen_tibble`], a list of matrices
#'   (one per group), or a tidied tibble of the pairs within each group, with
#'   the group columns first.
#' @rdname pairwise_king
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # Compute the KING-robust matrix
#' pairwise_king(example_gt, as_matrix = TRUE)
#'
#' # Or return a tidy tibble
#' pairwise_king(example_gt, as_matrix = FALSE)
#'
#' # Kinship within each population
#' example_gt %>%
#'   group_by(population) %>%
#'   pairwise_king()
#'
pairwise_king <- function(x, ...) {
  UseMethod("pairwise_king", x)
}

#' @export
#' @rdname pairwise_king
pairwise_king.tbl_df <- function(
  x,
  as_matrix = FALSE,
  block_size = lifecycle::deprecated(),
  n_cores = tidypopgen_cores(),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # block_size is deprecated (all the loci are compared in a single pass)
  if (lifecycle::is_present(block_size)) {
    lifecycle::deprecate_soft(
      "1.2.0", "pairwise_king(block_size)",
      details = "All the loci are compared in a single pass."
    )
  }
  # only the autosomal loci (and pseudo-autosomal regions) are used
  # (see gt_chromosome_types())
  x <- .gt_autosomes_only(x, loci_cols = "big_index")
  stopifnot_has_genotypes(x)
  # hand the genotypes column over to its method, which returns a
  # pairwise_matrix, and label it with the ids of the tibble (the matrix is
  # modified in place, without copies)
  king_matrix <- pairwise_king(
    x$genotypes,
    as_matrix = TRUE,
    n_cores = n_cores,
    ...
  )
  dimnames(king_matrix) <- list(x$id, x$id)
  if (as_matrix) {
    return(king_matrix)
  } else {
    class(king_matrix) <- NULL
    return(tidy_dist_matrix(king_matrix))
  }
}

#' @export
#' @rdname pairwise_king
pairwise_king.vctrs_bigSNP <- function(
  x,
  as_matrix = FALSE,
  block_size = lifecycle::deprecated(),
  n_cores = tidypopgen_cores(),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # block_size is deprecated (all the loci are compared in a single pass)
  if (lifecycle::is_present(block_size)) {
    lifecycle::deprecate_soft(
      "1.2.0", "pairwise_king(block_size)",
      details = "All the loci are compared in a single pass."
    )
  }
  # only the autosomal loci (and pseudo-autosomal regions) are used
  # (see gt_chromosome_types())
  x <- .gt_autosomes_only(x, loci_cols = "big_index")
  rlang::check_dots_empty()
  stopifnot_diploid(x)
  king_matrix <- snp_king(
    attr(x, "fbm"),
    ind.row = vctrs::vec_data(x),
    ind.col = show_loci(x)$big_index,
    n_cores = n_cores
  )
  # the individuals are labelled with the names of the vector (the ids of the
  # gen_tibble)
  dimnames(king_matrix) <- list(names(x), names(x))
  if (as_matrix) {
    # add a class to indicate this is a pairwise matrix
    class(king_matrix) <- c("pairwise_matrix", class(king_matrix))
    return(king_matrix)
  } else {
    return(tidy_dist_matrix(king_matrix))
  }
}

#' @export
#' @rdname pairwise_king
pairwise_king.grouped_df <- function(
  x,
  as_matrix = FALSE,
  block_size = lifecycle::deprecated(),
  n_cores = tidypopgen_cores(),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # block_size is deprecated (all the loci are compared in a single pass)
  if (lifecycle::is_present(block_size)) {
    lifecycle::deprecate_soft(
      "1.2.0", "pairwise_king(block_size)",
      details = "All the loci are compared in a single pass."
    )
  }
  # only the autosomal loci (and pseudo-autosomal regions) are used
  # (see gt_chromosome_types())
  x <- .gt_autosomes_only(x, loci_cols = "big_index")
  stopifnot_has_genotypes(x)
  rlang::check_dots_empty()
  # the genotypes of all individuals are read once, comparing only the pairs
  # within groups
  king <- .pairwise_king_by_group(x, n_cores = n_cores)
  if (as_matrix) {
    return(king)
  }
  # the pairs of all groups (combined as vectors: a tibble for each group
  # is slow with many small groups, e.g. families), with the group columns
  # first
  pairs <- lapply(king, dist_matrix_pairs)
  n_pairs <- vapply(pairs, function(p) length(p$value), integer(1))
  king_tidy <- tibble::new_tibble(
    list(
      item1 = as.character(unlist(lapply(pairs, `[[`, "item1"))),
      item2 = as.character(unlist(lapply(pairs, `[[`, "item2"))),
      value = as.numeric(unlist(lapply(pairs, `[[`, "value")))
    ),
    nrow = sum(n_pairs)
  )
  group_cols <- .group_columns(.group_info(x), rep(seq_along(king), n_pairs))
  .check_group_col_names(names(group_cols), names(king_tidy))
  dplyr::bind_cols(group_cols, king_tidy)
}


# KING-robust kinship within each group of a grouped gen_tibble, as a list of
# matrices (one per group, in the order of the groups), identical to the
# output of pairwise_king(as_matrix = TRUE) on each group (an empty matrix
# for empty groups). Rather than reading all the loci once for each group,
# the genotypes of all individuals are packed once, and only the pairs of
# individuals within each group are compared (see
# king_matrices_within_groups_cpp()).
.pairwise_king_by_group <- function(
  .x,
  n_cores = tidypopgen_cores()
) {
  stopifnot_diploid(.x$genotypes)
  X <- attr(.x$genotypes, "fbm") # nolint
  # the rows of each group, and the individuals (rows of the FBM) ordered by
  # group (keeping their order within each group)
  group_rows <- dplyr::group_rows(.x)
  sizes <- lengths(group_rows)
  # empty groups have an empty matrix, as pairwise_king() on a gen_tibble
  # without individuals
  empty_king <- structure(
    matrix(numeric(0), 0, 0, dimnames = list(NULL, NULL)),
    class = c("pairwise_matrix", "matrix", "array")
  )
  king <- rep(list(empty_king), length(sizes))
  if (sum(sizes) == 0) {
    return(king)
  }
  ind_row <- vctrs::vec_data(.x$genotypes)[unlist(group_rows)]
  ind_col <- show_loci(.x$genotypes)$big_index
  mats <- king_matrices_within_groups_cpp(X,
    rowInd = ind_row,
    colInd = ind_col,
    groupSizes = as.integer(sizes),
    ncores = n_cores
  )
  for (g in which(sizes > 0)) {
    king_g <- mats[[g]]
    ids <- .x$id[group_rows[[g]]]
    dimnames(king_g) <- list(ids, ids)
    class(king_g) <- c("pairwise_matrix", class(king_g))
    king[[g]] <- king_g
  }
  king
}
