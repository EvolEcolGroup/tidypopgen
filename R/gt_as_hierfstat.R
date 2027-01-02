#' Convert a `gen_tibble` to a data.frame compatible with `hierfstat`
#'
#' This function converts a `gen_tibble` to a data.frame formatted
#' to be used by `hierfstat` functions.
#'
#' @note `hierfstat` only supports haploid or diploid data, so this function
#'   only works on diploid (or pseudohaploid) `gen_tibble` objects.
#'   Pseudohaploid data is simply treated as regular diploid genotype counts
#'   (dosage 0/2), the same convention used by other tools (e.g. PLINK).
#' @param x a [`gen_tibble`], with population coded as 'population'
#' @returns a data.frame with a column 'pop' and further column representing
#' the genotypes (with alleles recoded as 1 and 2)
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # Convert to hierfstat format
#' gt_hierfstat <- example_gt %>% gt_as_hierfstat()
#'
#' # Check object class
#' class(gt_hierfstat)
gt_as_hierfstat <- function(x) {
  stopifnot_dip_pseudo(x)
  # hierfstat needs the population of each individual
  if (!"population" %in% names(x)) {
    stop(
      "x should have a 'population' column, with the population of each ",
      "individual"
    )
  }
  # recode raw FBM bytes directly in C++ (0 -> 11, 1 -> 12, 2 -> 22, NA -> NA)
  # without materialising an intermediate decoded genotype matrix
  geno_cols <- gt_as_hierfstat_cols_cpp(
    BM = .gt_get_fbm(x),
    rowInd = .gt_fbm_rows(x),
    colInd = .gt_fbm_cols(x)
  )
  names(geno_cols) <- loci_names(x)
  # the same data frame as data.frame(pop = ..., <matrix of genotypes>,
  # check.names = FALSE), built directly from the columns
  res <- c(list(pop = as.factor(x$population)), geno_cols)
  attr(res, "row.names") <- .set_row_names(nrow(x))
  class(res) <- "data.frame"
  res
}
