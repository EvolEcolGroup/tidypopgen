#' Compute the Population Branch Statistics for each combination of populations
#'
#' The function computes the population branch statistics (PBS) for each
#' combination of populations at each locus. The PBS is a measure of the genetic
#' differentiation between one focal population and two reference populations,
#' and is used to identify outlier loci that may be under selection.
#' @references Yi X, et al. (2010) Sequencing of 50 human exomes reveals
#'   adaptation to high altitude. Science 329: 75-78.
#' @param .x A grouped `gen_tibble`.
#'   If grouped by more than one variable, groups are labelled by the values
#'   of the grouping variables pasted with "." (e.g. `pop1.F`).
#' @param type type of object to return. One of "tidy" or "matrix".
#'   Default is "tidy".
#' @param fst_method the method to use for calculating Fst, one of 'Hudson',
#'   'Nei87', and 'WC84'. See [pairwise_pop_fst()] for details (including
#'   sex-chromosome and MT support with `'Hudson'`).
#' @param return_fst A logical value indicating whether to return the Fst values
#'   along with the PBS values. Default is `FALSE`.
#' @return Either a [matrix_int_names] with locus ID as row names (use
#'   [row_names()] to retrieve them, as they can be integers) and the following
#'   columns:
#' - `pbs_a.b.c`: the PBS value for population a given b & c (there
#'   will be multiple such columns covering all 3 way combinations of
#'   populations in the grouped `gen_tibble` object)
#' - `pbsn1_a.b.c`: the normalized PBS value for population a given b & c.
#' - `fst_a.b`: the Fst value for population a and b, if `return_fst` is TRUE
#' or a tidy tibble with the following columns:
#'  - `loci`: the locus ID
#'  - `stat_name`: the name of populations used in the pbs calculation
#'    (e.g. "pbs_pop1.pop2.pop3"). If return_fst is TRUE, stat_name will also
#'    include "fst" calculations in the same column (e.g. "fst_pop1.pop2").
#' - `value`: the pbs value for the populations
#' @param n_cores number of cores to be used, it defaults to
#'   [tidypopgen_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param ... other arguments passed to specific methods, currently
#'   unused.
#' @rdname nwise_pop_pbs
#' @export
#' @examples
#' example_gt <- load_example_gt()
#'
#' # We can compute the PBS for all populations using "Hudson" method
#' example_gt %>%
#'   group_by(population) %>%
#'   nwise_pop_pbs(fst_method = "Hudson")
nwise_pop_pbs <- function(.x, ...) {
  UseMethod("nwise_pop_pbs", .x)
}

#' @export
#' @rdname nwise_pop_pbs
nwise_pop_pbs.gen_tbl <- function(
  .x,
  type = c("tidy", "matrix"),
  fst_method = c("Hudson", "Nei87", "WC84"),
  return_fst = FALSE,
  n_cores = tidypopgen_cores(),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()
  # Check if the input is a grouped gen_tibble
  if (!inherits(.x, "gen_tbl") || !inherits(.x, "grouped_df")) {
    stop(".x should be a grouped gen_tibble")
  }
  # Check if the return_fst is logical
  if (!is.logical(return_fst)) {
    stop("return_fst must be a logical value (TRUE or FALSE)")
  }
  type <- match.arg(type)
  fst_method <- match.arg(fst_method)

  # get the populations
  groups <- .group_info(.x)
  # Check if there are at least 3 populations
  if (groups$n < 3) {
    stop("At least 3 populations are required to compute PBS.")
  }

  # Compute pairwise Fst values (handles autosomal filtering and sex-aware
  # Hudson ploidy once)
  fst_values <- pairwise_pop_fst(.x,
    method = fst_method,
    by_locus = TRUE,
    by_locus_type = "matrix",
    n_cores = n_cores
  )$Fst_by_locus

  # get the loci names (integer or character) from the fst matrix
  loci_ids <- row_names(fst_values)
  # the fst values as a plain matrix (loci as rows, pairs as columns)
  fst_values <- matrix(
    as.numeric(fst_values),
    nrow = nrow(fst_values),
    dimnames = list(NULL, col_names(fst_values))
  )
  # compute the pbs for all 3 way combinations of populations, in a
  # single matrix (loci as rows)
  pbs_results <- pbs_all_triplets(
    fst_values,
    pops = groups$labels,
    canonical_pairs = TRUE
  )
  # add fst values if requested
  if (return_fst) {
    pbs_results <- cbind(fst_values, pbs_results)
  }

  if (type == "matrix") {
    pbs_results <- matrix_int_names(pbs_results, row_names = loci_ids)
    return(pbs_results)
  } else if (type == "tidy") {
    # build the long tibble directly (one row per locus and statistic, with
    # the statistics of each locus in consecutive rows), rather than
    # pivoting a data.frame
    pbs_results <- tibble::tibble(
      loci = rep(loci_ids, each = ncol(pbs_results)),
      stat_name = rep(colnames(pbs_results), times = nrow(pbs_results)),
      value = as.vector(t(pbs_results))
    )
    return(pbs_results)
  }
}


#' Internal function to compute pbs for all triplets of populations
#'
#' The branch length \eqn{T = -log(1 - Fst)} of each pair of populations is
#' computed once, and the PBS (and normalised PBS) of each triplet are written
#' into a preallocated matrix.
#'
#' @param fst_values A numeric matrix of Fst values (rows are markers/windows,
#'   columns are named as fst_pop1.pop2, fst_pop1.pop3, fst_pop2.pop3, etc.)
#' @param pops A vector of population names (in the order used to create the
#'   pairs)
#' @param pop_combinations A list of triplets of populations (by default, all
#'   triplets of `pops`, as given by `utils::combn()`); a subset can be given
#'   to compute the PBS of some triplets only
#' @return A matrix with one row per row of `fst_values`, and 6 columns for
#'   each triplet of populations a, b and c (in `pop_combinations`):
#'   `pbs_a.b.c`, `pbs_b.a.c`, `pbs_c.a.b`, `pbsn1_a.b.c`, `pbsn1_b.a.c` and
#'   `pbsn1_c.a.b`
#' @keywords internal
#' @noRd
pbs_all_triplets <- function(fst_values, pops,
                             pop_combinations = utils::combn(pops, 3,
                               simplify = FALSE
                             ),
                             triplet_indices = NULL,
                             canonical_pairs = NULL) {
  # branch lengths for all pairs of populations (computed once per pair)
  t_values <- -log(1 - fst_values)
  n_pops <- length(pops)
  n_pairs <- (n_pops * (n_pops - 1L)) %/% 2L

  if (is.null(triplet_indices)) {
    if (missing(pop_combinations)) {
      triplet_indices <- utils::combn(n_pops, 3)
    } else {
      trip_mat <- matrix(0L, nrow = 3L, ncol = length(pop_combinations))
      for (k in seq_along(pop_combinations)) {
        trip_mat[, k] <- match(pop_combinations[[k]], pops)
      }
      triplet_indices <- trip_mat
    }
  }
  n_trips <- ncol(triplet_indices)
  i1 <- triplet_indices[1L, ]
  i2 <- triplet_indices[2L, ]
  i3 <- triplet_indices[3L, ]
  p1 <- pops[i1]
  p2 <- pops[i2]
  p3 <- pops[i3]

  # preallocate the results
  pbs_names <- as.vector(rbind(
    paste0("pbs_", p1, ".", p2, ".", p3),
    paste0("pbs_", p2, ".", p1, ".", p3),
    paste0("pbs_", p3, ".", p1, ".", p2),
    paste0("pbsn1_", p1, ".", p2, ".", p3),
    paste0("pbsn1_", p2, ".", p1, ".", p3),
    paste0("pbsn1_", p3, ".", p1, ".", p2)
  ))
  pbs_results <- matrix(NA_real_,
    nrow = nrow(fst_values),
    ncol = length(pbs_names),
    dimnames = list(NULL, pbs_names)
  )

  # determine whether fst_values columns follow canonical combn(n_pops, 2)
  # order (avoiding ambiguous "fst_a.b" lookups when pop names contain ".")
  use_canonical <- isTRUE(canonical_pairs)
  if (is.null(canonical_pairs) && ncol(fst_values) == n_pairs &&
        !anyNA(triplet_indices)) {
    if (is.null(colnames(fst_values))) {
      use_canonical <- TRUE
    } else {
      pair_combn <- utils::combn(n_pops, 2)
      expected_names <- paste0(
        "fst_", pops[pair_combn[1L, ]], ".", pops[pair_combn[2L, ]]
      )
      use_canonical <- identical(colnames(fst_values), expected_names)
    }
  }

  pair_col_idx <- function(a, b) {
    lo <- pmin(a, b)
    hi <- pmax(a, b)
    (lo - 1L) * n_pops - (lo * (lo - 1L)) %/% 2L + (hi - lo)
  }

  if (use_canonical) {
    col_12 <- pair_col_idx(i1, i2)
    col_13 <- pair_col_idx(i1, i3)
    col_23 <- pair_col_idx(i2, i3)
  } else {
    cn <- colnames(fst_values)
    col_12 <- match(paste0("fst_", p1, ".", p2), cn)
    col_13 <- match(paste0("fst_", p1, ".", p3), cn)
    col_23 <- match(paste0("fst_", p2, ".", p3), cn)
  }

  for (i_trip in seq_len(n_trips)) {
    # branch lengths for the three pairs of this triplet
    t12 <- t_values[, col_12[i_trip]]
    t13 <- t_values[, col_13[i_trip]]
    t23 <- t_values[, col_23[i_trip]]

    # Compute PBS values
    pbs_1 <- (t12 + t13 - t23) / 2
    pbs_2 <- (t12 + t23 - t13) / 2
    pbs_3 <- (t13 + t23 - t12) / 2
    # normalisation term
    pbs_sum <- 1 + pbs_1 + pbs_2 + pbs_3

    # fill the 6 columns of this triplet
    first_col <- 6 * (i_trip - 1)
    pbs_results[, first_col + 1] <- pbs_1
    pbs_results[, first_col + 2] <- pbs_2
    pbs_results[, first_col + 3] <- pbs_3
    pbs_results[, first_col + 4] <- pbs_1 / pbs_sum
    pbs_results[, first_col + 5] <- pbs_2 / pbs_sum
    pbs_results[, first_col + 6] <- pbs_3 / pbs_sum
  }
  pbs_results
}

# a data frame that has lost the class of its tibble (e.g. a gen_tibble
# returned by pick() or reframe()): restore the class and dispatch again
#' @export
#' @noRd
nwise_pop_pbs.data.frame <- function(.x, ...) {
  nwise_pop_pbs(restore_genotypes_tbl(.x, "nwise_pop_pbs"), ...)
}
