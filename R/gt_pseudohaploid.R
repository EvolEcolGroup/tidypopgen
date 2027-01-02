#' Set the ploidy of a `gen_tibble` to include pseudohaploids
#'
#' If a `gen_tibble` includes pseudohaploid data, its ploidy is set to -2 to
#' indicate that some individuals are coded as pseudohaploids. The ploidy of the
#' individuals is updated, with pseudohaploids set to 1 and diploids set to 2.
#' However, the dosages are not changed, meaning that pseudohaploids are still
#' coded as 0 or 2. If the `gen_tibble` is already set to pseudohaploid, running
#' gt_pseudohaploid will update the ploidy values again, if pseudohaploid
#' individuals have been removed then ploidy is reset to 2. Subsetting the
#' individuals (e.g. with `filter()` or `slice()`) also resets the ploidy to 2
#' once no pseudohaploid individual remains.
#'
#' An individual is considered pseudohaploid if it has no heterozygous
#' genotype on the autosomal loci tested (loci on sex chromosomes and mtDNA are
#' not used, see [gt_chromosome_types()]). By default, all the autosomal loci
#' are tested, which reads every genotype once. Testing only the first
#' `test_n_loci` loci is faster, but a diploid individual with few genotypes
#' among them (e.g. a low-coverage ancient sample) may then have no
#' heterozygote among them by chance, and is called pseudohaploid; an
#' individual with no genotype among them is kept as diploid, with a message.
#' ADMIXTOOLS 2
#' tests the first 1,000 loci (`extract_f2(adjust_pseudohaploid = TRUE)`).
#'
#' @param x a `gen_tibble` object
#' @param test_n_loci the number of loci to test to determine if an individual
#'   is pseudohaploid: if `NULL` (the default), all the autosomal loci are
#'   tested; otherwise, the first `test_n_loci` autosomal loci only. If there
#'   are no heterozygotes among the tested loci, the individual is considered
#'   a pseudohaploid.
#' @param n_cores number of cores to be used, it defaults to
#'   [tidypopgen_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @return a `gen_tibble` object with the ploidy set to -2 and the individual
#' ploidy values updated to 1 or 2.
#' @references Maier R, Flegontov P, Flegontova O, Isildak U, Changmai P,
#'   Reich D (2023) On the limits of fitting complex models of population
#'   history to f-statistics. eLife 12:e85492.
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # Detect pseudohaploids and set ploidy for the whole gen_tibble (testing
#' # only the first 3 loci: on all 6, every individual of these diploid data
#' # has a heterozygote)
#' example_gt <- example_gt %>% gt_pseudohaploid(test_n_loci = 3)
#'
#' # Ploidy is now set to -2
#' show_ploidy(example_gt)
#'
#' # Individual ploidy now varies between 1 (pseudohaploid) and 2 (diploid)
#' indiv_ploidy(example_gt)
gt_pseudohaploid <- function(x, test_n_loci = NULL,
                             n_cores = tidypopgen_cores()) {
  # check that the input is a gen_tibble
  stopifnot_gen_tibble(x)
  # pseudohaploids can only be identified in diploid data
  stopifnot_dip_pseudo(x)
  # the number of loci to test: NULL (all of them), or a positive number
  if (!is.null(test_n_loci) &&
        (!is.numeric(test_n_loci) || (length(test_n_loci) != 1) ||
           is.na(test_n_loci) || (test_n_loci < 1))) {
    stop("test_n_loci should be NULL (all the loci) or a positive number")
  }
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)

  # nothing to detect on a 0-row gen_tibble (avoid min(numeric(0)) warning and
  # keep the existing ploidy unchanged)
  if (nrow(x) == 0L) {
    return(x)
  }

  # if this is already set to pseudohaploid, reset it to diploid to reprocess it
  # (its individuals too, so that the label describes them while they are
  # tested again, see .gt_refresh_ploidy())
  if (attr(x$genotypes, "ploidy") == -2) {
    fbm_ploidy <- attr(x$genotypes, "fbm_ploidy")
    fbm_ploidy[.gt_fbm_rows(x)] <- 2
    x$genotypes <- .gt_set_fbm_ploidy(x$genotypes, fbm_ploidy)
    attr(x$genotypes, "ploidy") <- 2
  }

  # get the number of loci
  n_loci <- count_loci(x)

  # if test_n_loci is NULL (the default), test all the loci
  if (is.null(test_n_loci)) {
    test_n_loci <- n_loci
  }
  # if test_n_loci greater than n_loci, set it to n_loci
  test_n_loci <- min(test_n_loci, n_loci)

  # if fbm_ploidy is missing, initialise it for the whole FBM (it also covers
  # individuals not in the tibble, whose ploidy is kept as is)
  fbm_ploidy <- attr(x$genotypes, "fbm_ploidy")
  if (is.null(fbm_ploidy)) {
    fbm_ploidy <- rep(2, nrow(.gt_get_fbm(x)))
  }

  fbm_ploidy[.gt_fbm_rows(x)] <-
    identify_pseudohaploids(x, n_test = test_n_loci, n_cores = n_cores)
  # (with "fbm_ploidy_single", see .gt_set_fbm_ploidy())
  x$genotypes <- .gt_set_fbm_ploidy(x$genotypes, fbm_ploidy)

  if (min(attr(x$genotypes, "fbm_ploidy")[.gt_fbm_rows(x)]) == 2) {
    # if all individuals are diploid, set ploidy to 2
    attr(x$genotypes, "ploidy") <- 2
  } else {
    # otherwise, set ploidy to -2
    attr(x$genotypes, "ploidy") <- -2
  }
  return(x)
}


#' Identify pseudohaploids
#'
#' Pseudohaploids are coded as all homozygotes; we find them by checking the
#' first 'n_test' autosomal loci (all of them by default) and call a
#' pseudohaploid if they have zero heterozygosity (admixtools uses the same
#' strategy, on the first 1000 loci)
#' @param x the gen_tibble
#' @param n_test the number of loci being tested (`NULL` for all the loci)
#' @param n_cores the number of cores
#' @return a numeric vector of ploidy (individuals with no genotype on the
#'   tested loci are kept as diploid, with a message)
#' @keywords internal
#' @noRd
identify_pseudohaploids <- function(x, n_test = NULL,
                                    n_cores = tidypopgen_cores()) {
  # only the autosomal loci (and pseudo-autosomal regions) are used
  # (see gt_chromosome_types())
  x <- .gt_autosomes_only(x, loci_cols = "big_index")
  # select the first n_test loci only when fewer than all of them are tested
  # (selecting all the loci would copy the loci table for nothing, about half
  # a second with a million loci)
  subset_tested <- !is.null(n_test) && (n_test < count_loci(x))
  if (subset_tested) {
    x <- select_loci(x, .sel_arg = dplyr::all_of(seq_len(n_test)))
  }
  # evaluate heterozygosity on observed genotypes only (imputed calls must not
  # mask pseudohaploids); use a local shallow FBM copy so caller is unmutated
  if (gt_has_imputed(x) && gt_uses_imputed(x)) {
    attr(x$genotypes, "fbm") <- .gt_get_fbm(x)$copy(code = bigsnpr::CODE_012)
  }
  # count the heterozygous and the missing genotypes of each individual
  counts <- indiv_het_obs(
    dplyr::ungroup(x),
    as_counts = TRUE,
    n_cores = n_cores
  )
  # the number of tested loci genotyped in each individual
  n_genotyped <- count_loci(x) - counts[, "na_n"]
  # individuals without heterozygotes are pseudohaploids; those without any
  # genotype on the tested loci can not be told apart, and stay diploid
  ploidy <- rep(2, nrow(x))
  ploidy[(counts[, "het_n"] == 0) & (n_genotyped > 0)] <- 1
  n_untested <- sum(n_genotyped == 0)
  if (n_untested > 0) {
    message(
      n_untested,
      if (n_untested == 1) " individual has" else " individuals have",
      " no genotype on the ",
      if (subset_tested) paste(count_loci(x), "loci tested") else "autosomes",
      ", and ", if (n_untested == 1) "is" else "are", " kept as diploid",
      if (subset_tested) " (test more loci with `test_n_loci`)"
    )
  }
  return(ploidy)
}
