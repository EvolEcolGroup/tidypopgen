#' Compute the Population Branch Statistics over a sliding window
#'
#' @description The function computes the population branch statistics (PBS) for
#'   a sliding window for each combination of populations at each locus. The
#'   PBS is a measure of the genetic differentiation between one focal
#'   population and two reference populations, and is used to identify outlier
#'   loci that may be under selection.
#'
#' @param .x a grouped `gen_tibble` object.
#'   If grouped by more than one variable, groups are labelled by the values
#'   of the grouping variables pasted with "." (e.g. `pop1.F`).
#' @param type type of object to return. One of "matrix" or "tidy". Default is
#'   "matrix". "matrix" returns a dataframe where each row is a window, followed
#'   by columns of pbs values for each population comparison. "tidy" returns a
#'   tidy tibble of the same data in 'long' format, where each
#'   row is one window for one population comparison.
#' @param fst_method the method to use for calculating Fst, one of 'Hudson',
#'   'Nei87', and 'WC84'. See [pairwise_pop_fst()] for details.
#' @param return_fst a logical value indicating whether to return the Fst values
#' @param window_size The size of the window to use for the estimates.
#' @param step_size The step size to use for the windows.
#' @param size_unit Either "snp" or "bp". If "snp", the window size and step
#'   size are in number of SNPs. If "bp", the window size and step size are in
#'   base pairs.
#' @param min_loci The minimum number of loci required to calculate a window
#'   statistic. If the number of loci in a window is less than this, the window
#'   statistic will be NA.
#' @param complete Should the function be evaluated on complete windows only? If
#'   FALSE, the default, then partial computations will be allowed at the end of
#'   the chromosome.
#' @param sex_chromosomes logical, whether to include sex chromosomes (X, Y, Z,
#'   W) and MT alongside autosomes in the scan (only supported with
#'   `fst_method = "Hudson"`). Default is `FALSE` (see
#'   [windows_pairwise_pop_fst()], also for the names of the pseudo-autosomal
#'   regions in the output).
#' @returns either a data frame with the following columns:
#' - `chromosome`: the chromosome for the window
#' - `start`: the starting locus of the window
#' - `end`: the ending locus of the window
#' - `pbs_a.b.c`: the PBS value for population a given b & c (there
#'   will be multiple such columns covering all 3 way combinations of
#'   populations in the grouped `gen_tibble` object)
#' - `fst_a.b`: the Fst value for population a and b, if `return_fst` is TRUE
#' or a tidy tibble with the following columns:
#' - `chromosome`: the chromosome for the window
#' - `start`: the starting locus of the window
#' - `end`: the ending locus of the window
#' - `stat_name`: the name of populations used in the pbs calculation
#'    (e.g. "pbs_pop1.pop2.pop3"). If return_fst is TRUE, stat_name will also
#'    include "fst" calculations in the same column (e.g. "fst_pop1.pop2").
#' - `value`: the pbs value for the populations
#' @param n_cores number of cores to be used, it defaults to
#'   [tidypopgen_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param ... other arguments passed to specific methods, currently
#'   unused.
#' @rdname windows_nwise_pop_pbs
#' @export
#' @examples
#' example_gt <- load_example_gt("grouped_gen_tbl")
#'
#' # Calculate nwise pbs across a window of 3 SNPs, with a step size of 2 SNPs
#' example_gt %>%
#'   windows_nwise_pop_pbs(
#'     window_size = 3, step_size = 2,
#'     size_unit = "snp", min_loci = 2
#'   )
windows_nwise_pop_pbs <- function(.x, ...) {
  UseMethod("windows_nwise_pop_pbs", .x)
}

#' @export
#' @rdname windows_nwise_pop_pbs
windows_nwise_pop_pbs.gen_tbl <- function(
  .x,
  type = c("matrix", "tidy"),
  fst_method = c("Hudson", "Nei87", "WC84"),
  return_fst = FALSE,
  window_size,
  step_size,
  size_unit = c("snp", "bp"),
  min_loci = 1,
  complete = FALSE,
  sex_chromosomes = FALSE,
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
  type <- match.arg(type)
  # get the populations
  groups <- .group_info(.x)
  # Check if there are at least 3 populations
  if (groups$n < 3) {
    stop("At least 3 populations are required to compute PBS.")
  }
  fst_method <- match.arg(fst_method)

  # compute windowed pairwise Fst (handles autosomal filtering and sex-aware
  # Hudson ploidy once)
  fst_values <- windows_pairwise_pop_fst(.x,
    method = fst_method,
    window_size = window_size,
    step_size = step_size,
    size_unit = size_unit,
    min_loci = min_loci,
    complete = complete,
    sex_chromosomes = sex_chromosomes,
    n_cores = n_cores
  )

  # compute the pbs for all 3 way combinations of populations, from a matrix
  # of the windowed fst values (windows as rows, pairs as columns)
  fst_cols <- names(fst_values)[
    !names(fst_values) %in% c("chromosome", "start", "end")
  ]
  fst_mat <- as.matrix(fst_values[fst_cols])
  pbs_mat <- pbs_all_triplets(
    fst_mat,
    pops = groups$labels,
    canonical_pairs = TRUE
  )
  if (type == "tidy") {
    out_mat <- if (return_fst) cbind(fst_mat, pbs_mat) else pbs_mat
    stat_names <- colnames(out_mat)
    n_win <- nrow(fst_values)
    n_cols <- length(stat_names)
    if (as.numeric(n_win) * n_cols > .Machine$integer.max) {
      stop(
        "tidy output would have ", format(as.numeric(n_win) * n_cols),
        " rows (exceeding R's maximum vector length); use type = 'matrix'"
      )
    }
    row_idx <- rep(seq_len(n_win), each = n_cols)
    return(tibble::new_tibble(
      list(
        chromosome = fst_values$chromosome[row_idx],
        start = fst_values$start[row_idx],
        end = fst_values$end[row_idx],
        stat_name = rep(stat_names, times = n_win),
        value = as.vector(t(out_mat))
      ),
      nrow = n_win * n_cols
    ))
  }
  pbs_results <- tibble::as_tibble(pbs_mat, .name_repair = "unique")
  # if we return fst, we simply cbind the whole thing
  if (return_fst) {
    pbs_results <- dplyr::bind_cols(fst_values, pbs_results)
  } else {
    # we just bind the window information
    pbs_results <- dplyr::bind_cols(
      fst_values %>%
        dplyr::select(dplyr::all_of(c("chromosome", "start", "end"))),
      pbs_results
    )
  }
  pbs_results
}

# a data frame that has lost the class of its tibble (e.g. a gen_tibble
# returned by pick() or reframe()): restore the class and dispatch again
#' @export
#' @noRd
windows_nwise_pop_pbs.data.frame <- function(.x, ...) {
  windows_nwise_pop_pbs(restore_genotypes_tbl(.x, "windows_nwise_pop_pbs"), ...)
}
