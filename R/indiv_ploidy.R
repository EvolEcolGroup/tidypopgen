#' Return individual ploidy
#'
#' Returns the ploidy for each individual. On a grouped [`gen_tibble`], the
#' ploidy of all the individuals is returned, in the order of the rows (it
#' does not depend on the groups).
#'
#' @param .x a [`gen_tibble`] (grouped or not), or a vector of class
#'   `vctrs_bigSNP` (usually the `genotype` column of a [`gen_tibble`] object)
#' @param ... currently unused.
#' @returns a vector of ploidy, one per individuals in the [`gen_tibble`]
#'   (`NA` for rows without an individual, e.g. added by a join)
#' @rdname indiv_ploidy
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' example_gt %>% indiv_ploidy()
#'
indiv_ploidy <- function(.x, ...) {
  UseMethod("indiv_ploidy", .x)
}

#' @export
#' @rdname indiv_ploidy
indiv_ploidy.tbl_df <- function(.x, ...) {
  stopifnot_has_genotypes(.x)
  # extract the column and hand it over to its method
  indiv_ploidy(.x$genotypes, ...)
}

#' @export
#' @rdname indiv_ploidy
indiv_ploidy.grouped_gen_tbl <- function(.x, ...) {
  stopifnot_has_genotypes(.x)
  # ploidy does not depend on the groups: return it for all the individuals
  # (the whole column), in the order of the rows
  indiv_ploidy(.x$genotypes, ...)
}

# (no method for grouped_df: ploidy does not depend on the groups, so other
# grouped tibbles, including those of other packages built on tidypopgen, use
# the tbl_df method, which hands their genotypes column over to its method)

# a data frame that has lost the class of its tibble (e.g. a gen_tibble
# returned by pick() or reframe()): restore the class and dispatch again
#' @export
#' @noRd
indiv_ploidy.data.frame <- function(.x, ...) {
  indiv_ploidy(restore_genotypes_tbl(.x, "indiv_ploidy"), ...)
}

#' @export
#' @rdname indiv_ploidy
indiv_ploidy.vctrs_bigSNP <- function(.x, ...) {
  rlang::check_dots_empty()
  ploidy_label <- show_ploidy(.x)
  if ((ploidy_label != 0) && (ploidy_label != -2)) {
    # the rows held (the data of the vctrs_bigSNP), read with unclass() rather
    # than vctrs::vec_data(): calling vctrs::vec_data() on .x in the index of
    # the replacement below kept the caller's frame alive, so the vectors
    # returned by the callers (e.g. the frequencies of loci_alt_freq()) had a
    # reference count of 2, and were copied when modified in place (e.g. by
    # the fold of loci_maf(), 158 MB more for 20.8M loci)
    rows <- unclass(.x)
    attributes(rows) <- NULL
    ploidy <- rep(ploidy_label, length(rows))
    # missing rows (e.g. added by a join) are not individuals
    if (anyNA(rows)) {
      ploidy[is.na(rows)] <- NA
    }
    ploidy
  } else {
    attr(.x, "fbm_ploidy")[vctrs::vec_data(.x)]
  }
}
