#' Show the genotypes of a `gen_tibble`
#'
#' Extract the genotypes (as a matrix) from a  `gen_tibble`.
#' @param .x a vector of class `vctrs_bigSNP` (usually the `genotype` column of
#' a [`gen_tibble`] object),
#' or a [`gen_tibble`].
#' @param indiv_indices indices of individuals
#' @param loci_indices indices of loci
#' @param ... currently unused.
#' @returns a matrix of counts of the alternative alleles (see [show_loci()]) to
#' extract information on the alleles for those loci from a [`gen_tibble`].
#' @rdname show_genotypes
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' example_gt %>% show_genotypes()
show_genotypes <- function(.x, indiv_indices = NULL, loci_indices = NULL, ...) {
  UseMethod("show_genotypes", .x)
}

#' @export
#' @rdname show_genotypes
show_genotypes.tbl_df <- function(
  .x,
  indiv_indices = NULL,
  loci_indices = NULL,
  ...
) {
  stopifnot_has_genotypes(.x)
  # extract the column and hand it over to its method
  show_genotypes(
    .x$genotypes,
    indiv_indices = indiv_indices,
    loci_indices = loci_indices,
    ...
  )
}

#' @export
#' @rdname show_genotypes
show_genotypes.vctrs_bigSNP <- function(
  .x,
  indiv_indices = NULL,
  loci_indices = NULL,
  ...
) {
  rlang::check_dots_empty()
  indiv_big_index <- vctrs::vec_data(.x)
  if (!is.null(indiv_indices)) {
    indiv_big_index <- indiv_big_index[indiv_indices]
  }
  loci_big_index <- show_loci(.x)$big_index
  if (!is.null(loci_indices)) {
    loci_big_index <- loci_big_index[loci_indices]
  }
  fbm <- attr(.x, "fbm")
  if (anyNA(indiv_big_index) || anyNA(loci_big_index)) {
    out <- matrix(
      NA_real_,
      nrow = length(indiv_big_index),
      ncol = length(loci_big_index)
    )
    ok_r <- which(!is.na(indiv_big_index))
    ok_c <- which(!is.na(loci_big_index))
    if (length(ok_r) > 0L && length(ok_c) > 0L) {
      out[ok_r, ok_c] <- fbm[
        indiv_big_index[ok_r],
        loci_big_index[ok_c],
        drop = FALSE
      ]
    }
    return(out)
  }
  fbm[indiv_big_index, loci_big_index, drop = FALSE]
}
