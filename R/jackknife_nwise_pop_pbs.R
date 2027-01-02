#' Compute the Population Branch Statistics with block jackknife standard errors
#'
#' @description The function computes the genome-wide population branch
#'   statistics (PBS) for each combination of populations, together with its
#'   standard error estimated with a weighted block jackknife. The PBS is a
#'   measure of the genetic differentiation between one focal population and two
#'   reference populations.
#'
#' @details The genome is divided into non-overlapping blocks, which never span
#'   more than one chromosome, and pairwise Fst (and thus PBS) is recomputed
#'   leaving out one block at a time. The standard error is computed with the
#'   weighted delete-m jackknife of Busing et al. (1999), where each block is
#'   weighted by the number of loci it contains (for PBS, the mean number of
#'   informative loci of its three pairs of populations; a block is only left
#'   out if it has no informative loci for any of them). See
#'   [jackknife_stats_generic()] for details. On sex chromosomes and MT, only
#'   `fst_method = "Hudson"` is supported, on a subset containing a single
#'   non-autosomal class (see [pairwise_pop_fst()]).
#'
#' @references Busing FMTA, Meijer E, Van Der Leeden R (1999) Delete-m
#'   jackknife for unequal m. Statistics and Computing 9:3-8.
#' @param .x a grouped `gen_tibble` object.
#'   If grouped by more than one variable, groups are labelled by the values
#'   of the grouping variables pasted with "." (e.g. `pop1.F`).
#' @param type type of object to return. One of "matrix" or "tidy". Default is
#'   "matrix". "matrix" returns a dataframe where each row is a quantity
#'   (estimate, jack_estimate, se, z and n_blocks), followed by columns for
#'   each population comparison. "tidy" returns a tidy tibble where each row is
#'   one population comparison.
#' @param fst_method the method to use for calculating Fst, one of 'Hudson',
#'   'Nei87', and 'WC84'. See [pairwise_pop_fst()] for details.
#' @param return_fst a logical value indicating whether to return the Fst values
#' @param block_size The size of the blocks to leave out.
#' @param size_unit Either "snp", "cM" or "bp". If "snp", the block size is in
#'   number of SNPs. If "cM", the block size is in centiMorgans. If "bp", the
#'   block size is in base pairs.
#' @param n_cores number of cores to be used, it defaults to
#'   [tidypopgen_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param ... other arguments passed to specific methods, currently unused.
#' @returns either a data frame with the following columns:
#' - `quantity`: the quantity reported in the row, one of `estimate` (computed
#'   on all loci), `jack_estimate` (the bias corrected jackknife estimate), `se`
#'   (the jackknife standard error), `z` (jack_estimate/se), and `n_blocks` (the
#'   number of blocks used)
#' - `fst_a.b`: the Fst value for population a and b, if `return_fst` is TRUE
#' - `pbs_a.b.c`: the PBS value for population a given b & c (there
#'   will be multiple such columns covering all 3 way combinations of
#'   populations in the grouped `gen_tibble` object)
#' - `pbsn1_a.b.c`: the normalised PBS value for population a given b & c
#' or a tidy tibble with the following columns:
#' - `stat_name`: the name of populations used in the pbs calculation
#'    (e.g. "pbs_pop1.pop2.pop3"). If return_fst is TRUE, stat_name will also
#'    include "fst" calculations in the same column (e.g. "fst_pop1.pop2").
#' - `estimate`, `jack_estimate`, `se`, `z`, `n_blocks`: as described above
#' @rdname jackknife_nwise_pop_pbs
#' @export
#' @examples
#' example_gt <- load_example_gt("grouped_gen_tbl")
#'
#' # Calculate nwise pbs with blocks of 2 SNPs
#' example_gt %>%
#'   jackknife_nwise_pop_pbs(
#'     block_size = 2,
#'     size_unit = "snp"
#'   )
jackknife_nwise_pop_pbs <- function(.x, ...) {
  UseMethod("jackknife_nwise_pop_pbs", .x)
}

#' @export
#' @rdname jackknife_nwise_pop_pbs
jackknife_nwise_pop_pbs.gen_tbl <- function(
  .x,
  type = c("matrix", "tidy"),
  fst_method = c("Hudson", "Nei87", "WC84"),
  return_fst = FALSE,
  block_size,
  size_unit = c("snp", "cM", "bp"),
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
  size_unit <- match.arg(size_unit)
  # get the populations
  groups <- .group_info(.x)
  # Check if there are at least 3 populations
  if (groups$n < 3) {
    stop("At least 3 populations are required to compute PBS.")
  }
  fst_method <- match.arg(fst_method)
  # autosomal fast path, or sex-aware Hudson on a pure X/Z/Y/W/MT subset
  sel <- .gt_allele_count_loci(
    .x,
    loci_cols = .block_autosome_cols(size_unit, .x$genotypes)
  )
  .x <- sel$x
  plan <- sel$plan
  .check_fst_sex_method(plan, fst_method)
  .warn_nonrecombining_blocks(plan)

  # assign each locus to a block (splitting PAR stretches on X/Z)
  loci_table <- .split_par_chromosomes(show_loci(.x), .x$genotypes, plan)
  block_id <- .jackknife_block_ids(
    loci_table = loci_table,
    block_size = block_size,
    size_unit = size_unit
  )
  # compute Fst on all loci, and leaving out each block in turn
  fst_blocks <- .jackknife_fst_blocks(.x,
    method = fst_method,
    block_id = block_id,
    n_cores = n_cores,
    plan = plan
  )

  # fst on all loci (first row) and leaving out each block in turn (other
  # rows)
  fst_values <- rbind(fst_blocks$full, fst_blocks$loo)
  # create all 3 way combinations of populations (by integer index to avoid
  # ambiguity when population names contain ".")
  pops <- groups$labels
  n_pops <- groups$n
  trip_idx <- utils::combn(n_pops, 3)
  pair_col <- function(a, b) {
    (a - 1L) * n_pops - (a * (a - 1L)) %/% 2L + (b - a)
  }
  col_12 <- pair_col(trip_idx[1L, ], trip_idx[2L, ])
  col_13 <- pair_col(trip_idx[1L, ], trip_idx[3L, ])
  col_23 <- pair_col(trip_idx[2L, ], trip_idx[3L, ])

  # compute the jackknife for chunks of triplets, so that the matrices of
  # leave-one-out pbs (one row per block, 6 columns per triplet) stay small
  # even with many populations
  n_trips <- ncol(trip_idx)
  chunks <- split(
    seq_len(n_trips),
    ceiling(seq_len(n_trips) / 1000)
  )
  res <- lapply(chunks, function(i_trip) {
    # pbs on all loci (first row) and leaving out each block in turn
    pbs_all <- pbs_all_triplets(fst_values,
      pops = pops,
      triplet_indices = trip_idx[, i_trip, drop = FALSE],
      canonical_pairs = TRUE
    )
    # the block weight is the average number of loci across the three pairs
    # of each triplet, so a block is only dropped (weight 0) when all three
    # pairs have zero loci in that block (and removing it leaves PBS unchanged)
    m_triplet <- (
      fst_blocks$m[, col_12[i_trip], drop = FALSE] +
        fst_blocks$m[, col_13[i_trip], drop = FALSE] +
        fst_blocks$m[, col_23[i_trip], drop = FALSE]
    ) / 3
    jack <- .jackknife_weighted(
      theta_full = pbs_all[1, ],
      theta_loo = pbs_all[-1, , drop = FALSE],
      m = m_triplet[, rep(seq_along(i_trip), each = 6), drop = FALSE]
    )
    list(jack = jack, stat_names = colnames(pbs_all))
  })
  stat_names <- unlist(lapply(res, `[[`, "stat_names"), use.names = FALSE)
  res <- dplyr::bind_rows(lapply(res, `[[`, "jack"))

  # if we return fst, we add it before the pbs values
  if (return_fst) {
    res <- dplyr::bind_rows(
      .jackknife_weighted(
        theta_full = fst_blocks$full,
        theta_loo = fst_blocks$loo,
        m = fst_blocks$m
      ),
      res
    )
    stat_names <- c(names(fst_blocks$full), stat_names)
  }
  .jackknife_format(res, stat_names = stat_names, type = type)
}

# a data frame that has lost the class of its tibble (e.g. a gen_tibble
# returned by pick() or reframe()): restore the class and dispatch again
#' @export
#' @noRd
jackknife_nwise_pop_pbs.data.frame <- function(.x, ...) {
  jackknife_nwise_pop_pbs(
    restore_genotypes_tbl(.x, "jackknife_nwise_pop_pbs"),
    ...
  )
}
