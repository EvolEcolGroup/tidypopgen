#' Convert a `gen_tibble` to a `genlight` object from `adegenet`
#'
#' This function converts a `gen_tibble` to a `genlight` object from `adegenet`
#'
#' The chromosome and position of each locus are stored in the `genlight`
#' object, and the alleles are stored as "ref/alt" in `loc.all` (`genlight`
#' counts the second allele, i.e. the alternate allele). As `genlight` only
#' supports single letter alleles, `loc.all` is not set (with a warning) if any
#' locus has a missing or multi-character allele.
#'
#' The genotypes are read in chunks of loci, so that the full matrix of
#' genotypes is never loaded in memory; the result is the same as building the
#' `genlight` from that matrix.
#'
#' @param x a [`gen_tibble`], with population coded as 'population'
#' @param chunk_size the number of loci processed at a time (rounded up to a
#'   multiple of 8). If left to NULL, chunks of about 10 million genotypes
#'   are used.
#' @returns a `genlight` object
#' @export
#' @examplesIf rlang::is_installed("adegenet")
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # Convert to genlight
#' gt_genlight <- example_gt %>% gt_as_genlight()
#'
#' # Check object class
#' class(gt_genlight)
#'
gt_as_genlight <- function(x, chunk_size = NULL) {
  if (!requireNamespace("adegenet", quietly = TRUE)) {
    stop(
      "to use this function, first install package 'adegenet' with\n",
      "install.packages('adegenet')"
    )
  }
  stopifnot_diploid(x) # currently we only support diploid data
  loci <- show_loci(x)
  # genlight counts the second allele in loc.all, i.e. the alternate allele
  loc_all <- paste0(loci$allele_ref, "/", loci$allele_alt)
  # adegenet only accepts single letter alleles (e.g. "a/t") for all loci
  if (!all(grepl("^[[:alpha:]]{1}/[[:alpha:]]{1}$", loc_all))) {
    warning(
      "some loci have missing or multi-character alleles, which genlight ",
      "does not support; the alleles (loc.all) were not stored"
    )
    loc_all <- NULL
  }
  pop_vec <- if ("population" %in% names(x)) x$population else NULL
  test_genlight <- methods::new( # nolint
    "genlight", # nolint
    gen = gt_as_snpbin_list(x, chunk_size = chunk_size),
    ploidy = 2, # TODO update this when ploidy is implemented
    ind.names = x$id,
    pop = pop_vec,
    loc.names = loci_names(x),
    loc.all = loc_all,
    chromosome = loci$chromosome,
    position = loci$position
  )
}

# the genotypes of each individual of a diploid gen_tibble as a list of
# `SNPbin` objects (from `adegenet`), reading the genotypes in chunks of loci.
# The objects are the same as those that new("SNPbin") makes from the vector
# of dosages of each individual (as new("genlight") does from a matrix): the
# bits of loci with a dosage of 2, then those with a dosage of 1 or 2 (only
# the latter if the individual has no dosage of 2), with missing genotypes as
# 0 and their positions in NA.posi, and the largest dosage as ploidy (at least
# 1, or NA if all the genotypes of the individual are missing).
gt_as_snpbin_list <- function(x, chunk_size = NULL) {
  n_indiv <- nrow(x)
  n_loci <- count_loci(x)
  if (!is.null(chunk_size)) {
    if (
      !is.numeric(chunk_size) || length(chunk_size) != 1 ||
        is.na(chunk_size) || chunk_size < 1
    ) {
      stop("'chunk_size' should be a positive number")
    }
  }
  if (n_indiv == 0L) {
    return(list())
  }
  packed <- gt_as_snpbin_cpp(
    BM = .gt_get_fbm(x),
    rowInd = .gt_fbm_rows(x),
    colInd = .gt_fbm_cols(x),
    ncores = check_n_cores(tidypopgen_cores())
  )
  bits_two <- packed$bits_two
  bits_any <- packed$bits_any
  has_two <- packed$has_two
  n_called <- packed$n_called
  na_posi_list <- packed$na_posi

  # create a SNPbin for each individual
  lapply(seq_len(n_indiv), function(i) {
    na_posi <- na_posi_list[[i]]
    if (n_called[i] == 0) {
      # all genotypes are missing
      snp <- list(bits_any[, i])
      ploidy <- NA_integer_
    } else if (has_two[i]) {
      snp <- list(bits_two[, i], bits_any[, i])
      ploidy <- 2L
    } else {
      snp <- list(bits_any[, i])
      ploidy <- 1L
    }
    methods::new(
      "SNPbin",
      snp = snp,
      n.loc = n_loci,
      NA.posi = na_posi,
      ploidy = ploidy
    )
  })
}
