# Internal helpers for the weighted block jackknife (Busing et al. 1999)

#' Assign loci to jackknife blocks
#'
#' Blocks are non-overlapping and never span chromosomes. Block ids are
#' integers that are unique across the whole genome.
#'
#' @param loci_table a dataframe including at least a column 'chromosome', and
#'   additionally a column 'position' if `size_unit` is "bp", or a column
#'   'genetic_dist' if `size_unit` is "cM".
#' @param block_size the size of the blocks
#' @param size_unit one of "snp", "bp" or "cM"
#' @returns an integer vector of block ids, one per locus
#' @keywords internal
#' @noRd
.jackknife_block_ids <- function(loci_table, block_size,
                                 size_unit = c("snp", "bp", "cM")) {
  size_unit <- match.arg(size_unit)
  .check_loci_table_units(loci_table, size_unit)
  # check that block_size is positive (Inf gives one block per chromosome)
  if (!is.numeric(block_size) || length(block_size) != 1L ||
        is.na(block_size) || block_size <= 0) {
    stop("block_size must be a single positive number.")
  }
  if (nrow(loci_table) == 0L) {
    return(integer(0))
  }
  # fast C++ single-pass block assignment for factor, integer and ASCII
  # character chromosomes (avoiding sorting and hashing millions of contigs)
  unit_code <- match(size_unit, c("snp", "bp", "cM")) - 1L
  coord <- if (size_unit == "bp") {
    loci_table$position
  } else if (size_unit == "cM") {
    loci_table$genetic_dist
  } else {
    NULL
  }
  block_id <- jackknife_block_ids_cpp(
    chrom = loci_table$chromosome,
    coord = coord,
    block_size = as.numeric(block_size),
    unit_code = unit_code
  )
  if (!is.null(block_id)) {
    return(block_id)
  }
  # fallback R path (e.g. non-ASCII character or numeric chromosomes, or NAs)
  chrom_idx <- .chromosome_index(loci_table$chromosome)
  # block id within each chromosome
  if (size_unit == "snp") {
    # the rank of each snp within its chromosome (the loci of a chromosome
    # need not be contiguous in the table): order() lists the loci of each
    # chromosome in turn, in the order of the table
    snp_idx <- integer(length(chrom_idx))
    snp_idx[order(chrom_idx)] <- sequence(tabulate(chrom_idx))
    local_id <- ceiling(snp_idx / block_size)
  } else if (size_unit == "bp") {
    # positions start from 1, so block b covers positions
    # ((b - 1) * block_size, b * block_size], as the windows of
    # .window_definitions() with step_size equal to window_size
    local_id <- ceiling(loci_table$position / block_size)
  } else if (size_unit == "cM") {
    # genetic distances start from 0, so block b covers distances
    # [(b - 1) * block_size, b * block_size)
    local_id <- floor(loci_table$genetic_dist / block_size)
  }
  # combine chromosome and local block id and number blocks in order of
  # appearance without 53-bit double-hash collisions
  as.integer(vctrs::vec_group_id(tibble::new_tibble(
    list(chrom_idx = chrom_idx, local_id = local_id),
    nrow = length(chrom_idx)
  )))
}

#' Sum a matrix of per locus values within each block
#'
#' @param mat a matrix (or vector) of per locus values (loci as rows)
#' @param block_id a vector of block ids (as returned by
#'   `.jackknife_block_ids()`)
#' @returns a list with `sums` (a matrix with one row per block, with the sum
#'   of the non-NA values in each block) and `n` (a matrix with the number of
#'   non-NA values in each block)
#' @keywords internal
#' @noRd
.block_sums <- function(mat, block_id) {
  # remove all attributes other than dim (e.g. names of the loci, or
  # matrix_int_names); we avoid as.matrix(), which would copy the names of a
  # vector as row names
  stat_names <- colnames(mat)
  mat <- matrix(as.numeric(mat), nrow = NROW(mat), ncol = NCOL(mat))
  if (length(block_id) == 0L) {
    empty <- matrix(numeric(0), nrow = 0L, ncol = ncol(mat))
    colnames(empty) <- stat_names
    return(list(sums = empty, n = empty))
  }
  # each block is a window of window_sums_cpp(): the loci sorted by block
  # (keeping their order within each block), with block b covering positions
  # (lo[b], hi[b]] of that order
  n_loci <- tabulate(block_id, nbins = max(block_id))
  hi <- cumsum(n_loci)
  block_sums <- window_sums_cpp(mat,
    loci = order(block_id),
    lo = as.integer(hi - n_loci),
    hi = as.integer(hi),
    # accumulate in double, as rowsum() does
    long_double = FALSE
  )
  sums <- block_sums$sum
  n <- block_sums$n
  colnames(sums) <- colnames(n) <- stat_names
  list(sums = sums, n = n)
}

#' Weighted block jackknife
#'
#' Compute the weighted delete-m jackknife estimate and standard error, as
#' described in Busing et al. (1999). This function is vectorised over
#' statistics (columns).
#'
#' @param theta_full a vector of estimates based on all the data (one per
#'   statistic)
#' @param theta_loo a matrix of leave-one-out estimates (one row per block,
#'   one column per statistic)
#' @param m a matrix of the number of loci in each block (same dimensions as
#'   `theta_loo`). Blocks with 0 loci are ignored.
#' @returns a tibble with one row per statistic, with columns `estimate`,
#'   `jack_estimate`, `se`, `z` and `n_blocks`
#' @keywords internal
#' @noRd
.jackknife_weighted <- function(theta_full, theta_loo, m) {
  theta_loo <- as.matrix(theta_loo)
  m <- as.matrix(m)
  if (!all(dim(theta_loo) == dim(m))) {
    stop("theta_loo and m must have the same dimensions")
  }
  if (length(theta_full) != ncol(theta_loo)) {
    stop("theta_full must have one value per column of theta_loo")
  }
  res <- jackknife_weighted_cpp(
    theta_full = as.numeric(theta_full),
    theta_loo = theta_loo,
    m = m
  )
  tibble::new_tibble(res, nrow = length(res$estimate))
}

#' Compute full and leave-one-out pairwise Fst for jackknife blocks
#'
#' The numerators and denominators of Fst of each pair of populations are
#' summed within each block in a single pass over the genotypes (each block is
#' a non-overlapping window for `windows_pairwise_pop_fst_cpp()`), without
#' storing them by locus. As for the genome-wide Fst in [pairwise_pop_fst()],
#' only loci where both the numerator and the denominator are available are
#' used.
#'
#' @param .x a grouped `gen_tibble`
#' @param method the method to use for calculating Fst
#' @param block_id a vector of block ids, one per locus (integers from 1 to the
#'   number of blocks, as returned by `.jackknife_block_ids()`)
#' @param n_cores the number of cores
#' @returns a list with `full` (a named vector of Fst based on all loci),
#'   `loo` (a matrix of leave-one-out Fst, one row per block and one column per
#'   pair of populations, named `fst_a.b`), and `m` (a matrix of the number of
#'   loci used in each block)
#' @keywords internal
#' @noRd
.jackknife_fst_blocks <- function(.x, method, block_id,
                                  n_cores = tidypopgen_cores(),
                                  plan = NULL) {
  # the same checks as in pairwise_pop_fst()
  if (!inherits(.x, "grouped_df")) {
    stop(".x should be a grouped df")
  }
  .check_fst_ploidy(.x, method)
  .check_fst_sex_method(plan, method)
  # get the populations, and all pairs of populations
  groups <- .group_info(.x)
  pairwise_combn <- utils::combn(groups$n, 2)
  n_blocks <- if (length(block_id) == 0L) 0L else max(block_id)
  # sum the numerators and denominators of each pair in each block, with
  # memory n_blocks x n_pairs (rather than n_loci x n_pairs)
  if (is.null(plan)) {
    block_sums <- windows_pairwise_pop_fst_cpp(
      .gt_get_fbm(.x),
      rowInd = .gt_fbm_rows(.x),
      colInd = .gt_fbm_cols(.x),
      groupIds = groups$ids,
      ngroups = groups$n,
      ploidy = indiv_ploidy(.x),
      pairwise_combn = pairwise_combn,
      method = method,
      locus_first = block_id - 1L,
      locus_last = block_id - 1L,
      n_windows = n_blocks,
      both_valid = TRUE,
      block_size = 1024,
      ncores = n_cores
    )
  } else {
    block_sums <- windows_pairwise_pop_fst_hudson_classes_cpp(
      .gt_get_fbm(.x),
      rowInd = .gt_fbm_rows(.x),
      colInd = .gt_fbm_cols(.x),
      groupIds = groups$ids,
      ngroups = groups$n,
      locusClass = plan$locus_class,
      indivMode = plan$indiv_mode,
      pairwise_combn = pairwise_combn,
      locus_first = block_id - 1L,
      locus_last = block_id - 1L,
      n_windows = n_blocks,
      both_valid = TRUE,
      block_size = 1024,
      ncores = n_cores
    )
  }
  # name the statistics after the pairs of populations
  stat_names <- paste0("fst_", .pair_labels(groups$labels, pairwise_combn))
  # Fst on all loci, and leaving each block out in turn
  num_tot <- colSums(block_sums$sum_num)
  den_tot <- colSums(block_sums$sum_den)
  full <- num_tot / den_tot
  loo <- (rep_rows(num_tot, n_blocks) - block_sums$sum_num) /
    (rep_rows(den_tot, n_blocks) - block_sums$sum_den)
  names(full) <- stat_names
  colnames(loo) <- stat_names
  # the number of loci used in each block
  m <- block_sums$n_num
  colnames(m) <- stat_names
  list(full = full, loo = loo, m = m)
}

# create a matrix with n_rows copies of the vector x as its rows
rep_rows <- function(x, n_rows) {
  if (n_rows == 0L) {
    return(matrix(numeric(0), nrow = 0L, ncol = length(x)))
  }
  matrix(x, nrow = n_rows, ncol = length(x), byrow = TRUE)
}

#' Format jackknife results to mirror the windows functions
#'
#' @param jack a tibble as returned by `.jackknife_weighted()`
#' @param stat_names the names of the statistics
#' @param type either "matrix" (one row per quantity, one column per
#'   statistic) or "tidy" (one row per statistic)
#' @param name_col the name of the column holding the statistic names in the
#'   tidy format
#' @keywords internal
#' @noRd
.jackknife_format <- function(jack, stat_names, type = c("matrix", "tidy"),
                              name_col = "stat_name") {
  type <- match.arg(type)
  if (type == "tidy") {
    res <- dplyr::bind_cols(
      tibble::tibble(!!name_col := stat_names),
      jack
    )
  } else {
    quantities <- names(jack)
    res <- as.data.frame(t(as.matrix(jack)))
    names(res) <- stat_names
    res <- dplyr::bind_cols(
      tibble::tibble(quantity = quantities),
      tibble::as_tibble(res, .name_repair = "unique")
    )
  }
  res
}
