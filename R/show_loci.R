#' Show the loci information of a `gen_tibble`
#'
#' Extract and set the information on loci from a  `gen_tibble`.
#'
#' The alleles of the loci (`allele_ref` and `allele_alt`) are stored as
#' factors that share the same levels: "A", "C", "G" and "T" (even if some of
#' them are absent), followed by any other allele in alphabetical order (in
#' the C locale); missing alleles are `NA`. A factor takes half of the memory
#' of a character vector, and is saved and loaded much faster. The loci
#' tables of two datasets of SNPs have the same levels, so their alleles can
#' be compared with `==`. Note that [ifelse()] gives the integer codes of a
#' factor, and that values that are not levels can not be assigned to it: use
#' [as.character()] first if needed. A replacement loci table can have
#' alleles as character vectors or factors, which are turned into such
#' factors. `gen_tibble`s saved by older versions of tidypopgen, with
#' alleles as character vectors, get factor alleles when loaded with
#' [gt_load()].
#'
#' @param .x a vector of class `vctrs_bigSNP` (usually the `genotype` column of
#' a [`gen_tibble`] object),
#' or a [`gen_tibble`].
#' @param ... currently unused.
#' @returns a [`tibble::tibble`] of information (see [`gen_tibble`] for details
#' on compulsory columns that will always be present)
#' @rdname show_loci
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' example_gt %>% show_loci()
show_loci <- function(.x, ...) {
  UseMethod("show_loci", .x)
}

#' @export
#' @rdname show_loci
show_loci.tbl_df <- function(.x, ...) {
  stopifnot_has_genotypes(.x)
  # extract the column and hand it over to its method
  show_loci(.x$genotypes, ...)
}


#' @export
#' @rdname show_loci
show_loci.vctrs_bigSNP <- function(.x, ...) {
  rlang::check_dots_empty()
  attr(.x, "loci")
}


#' @export
#' @param value a data.frame or tibble of loci information to replace the
#'   current one.
#' @rdname show_loci
"show_loci<-" <- function(.x, value) {
  UseMethod("show_loci<-", .x)
}

#' @export
#' @rdname show_loci
"show_loci<-.tbl_df" <- function(.x, value) {
  stopifnot_has_genotypes(.x)
  # extract the column and hand it over to its method
  show_loci(.x$genotypes) <- value
  .x
}

#' @export
#' @rdname show_loci
"show_loci<-.vctrs_bigSNP" <- function(.x, value) {
  # test for validity of loci (keeping integer chromosomes if the loci table
  # already has them, i.e. chromosomes_as_int; otherwise chromosomes become a
  # factor, as before)
  keep_int_chromosomes <- is.integer(show_loci(.x)$chromosome) &&
    !is.factor(show_loci(.x)$chromosome) &&
    is.numeric(value$chromosome) && !is.factor(value$chromosome)
  value <- validate_loci(value, chromosomes_as_int = keep_int_chromosomes)
  if (nrow(show_loci(.x)) != nrow(value)) {
    stop(paste(
      "the replacement loci tibble does not have the same number",
      "of loci as the original one"
    ))
  }
  # big_index links each locus to a column of the file backed matrix
  if (!"big_index" %in% names(value)) {
    stop("the replacement loci tibble must contain a 'big_index' column")
  }
  # (check the range rather than each value, and only check for whole
  # numbers if big_index is not an integer, to avoid creating several
  # vectors as long as the loci table)
  big_index <- value$big_index
  if (
    !is.numeric(big_index) ||
      anyNA(big_index) ||
      (!is.integer(big_index) && any(big_index != round(big_index))) ||
      (length(big_index) > 0 &&
         (min(big_index) < 1 || max(big_index) > ncol(attr(.x, "fbm"))))
  ) {
    stop(
      "'big_index' must contain integers between 1 and the number of ",
      "loci in the file backed matrix"
    )
  }
  if (!is.integer(big_index)) {
    value$big_index <- as.integer(big_index)
  }
  attr(.x, "loci") <- tibble::as_tibble(value)
  # clear any cached autosomes-only marker now that the loci table changed
  attr(.x, "autosomes_only") <- NULL
  .x
}
