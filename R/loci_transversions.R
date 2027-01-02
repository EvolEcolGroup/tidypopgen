#' Find transversions
#'
#' Use the loci table to define which loci are transversions
#'
#' @param .x a vector of class `vctrs_bigSNP` (usually the `genotype` column of
#' a [`gen_tibble`] object),
#' or a [`gen_tibble`].
#' @param .col the column to be used when a tibble (or grouped tibble is passed
#' directly to the function). This defaults to "genotypes" and can only take
#' that value. There is no need for the user to set it, but it is included to
#' resolve certain tidyselect operations.
#' @param ... other arguments passed to specific methods.
#' @returns a logical vector defining which loci are transversions
#' @rdname loci_transversions
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#' example_gt %>% loci_transversions()
loci_transversions <- function(.x, .col = "genotypes", ...) {
  UseMethod("loci_transversions", .x)
}

#' @export
#' @rdname loci_transversions
loci_transversions.tbl_df <- function(.x, .col = "genotypes", ...) {
  stopifnot_has_genotypes(.x)
  .col <- rlang::enquo(.col) %>%
    rlang::quo_get_expr() %>%
    rlang::as_string()
  # confirm that .col is "genotypes"
  if (.col != "genotypes") {
    stop("loci_transversions only works with the genotypes column")
  }
  if (!inherits(.x$genotypes, "vctrs_bigSNP")) {
    check_allele_alphabet(show_loci(.x$genotypes))
  }
  loci_transversions(.x$genotypes, ...)
}


#' @export
#' @rdname loci_transversions
loci_transversions.vctrs_bigSNP <- function(.x, .col = "genotypes", ...) {
  rlang::check_dots_empty()
  loci <- show_loci(.x)
  check_allele_alphabet(loci)
  a_ref <- loci$allele_ref
  a_alt <- loci$allele_alt
  # Fast path for canonical 4-level ACGT factors: codes 1=A, 2=C, 3=G, 4=T
  # have odd codes for purines (A, G) and even codes for pyrimidines (C, T),
  # and NA propagates identically to (pur & pyr) | (pyr & pur).
  if (is.factor(a_ref) && is.factor(a_alt) &&
        identical(levels(a_ref), c("A", "C", "G", "T")) &&
        identical(levels(a_alt), c("A", "C", "G", "T"))) {
    return(bitwAnd(unclass(a_ref), 1L) != bitwAnd(unclass(a_alt), 1L))
  }
  # General path: a transversion swaps a purine (A, G) with a pyrimidine (C, T)
  # (for factor alleles, the tests are on the levels only, see .allele_apply())
  purine <- function(x) .allele_apply(x, function(v) (v == "A") | (v == "G"))
  pyrimidine <- function(x) {
    .allele_apply(x, function(v) (v == "C") | (v == "T"))
  }
  (purine(a_ref) & pyrimidine(a_alt)) | (pyrimidine(a_ref) & purine(a_alt))
}
