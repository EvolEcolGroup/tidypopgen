#' Convert a `gen_tibble` to a `genind` object from `adegenet`
#'
#' This function converts a `gen_tibble` to a `genind` object from `adegenet`.
#' `genind` objects support arbitrary ploidy (including mixed-ploidy data
#' across individuals), so this works on diploid, polyploid and mixed-ploidy
#' `gen_tibble` objects alike.
#'
#' @note pseudohaploid individuals are treated as diploid (ploidy 2) using
#'   their stored genotype counts (dosage 0/2) directly, the same convention
#'   used by other tools (e.g. PLINK) when handling pseudohaploid data.
#' @param x a [`gen_tibble`], with population coded as 'population'
#' @returns a `genind` object
#' @export
#' @examplesIf rlang::is_installed("adegenet")
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # Convert to genind
#' gt_genind <- example_gt %>% gt_as_genind()
#'
#' # Check object class
#' class(gt_genind)
gt_as_genind <- function(x) {
  if (!requireNamespace("adegenet", quietly = TRUE)) {
    stop(
      "to use this function, first install package 'adegenet' with\n",
      "install.packages('adegenet')"
    )
  }
  geno_mat <- show_genotypes(x)
  # pseudohaploid individuals have their dosage stored on the doubled,
  # diploid-like scale (0/2, never 1); treat them as ploidy 2 when decoding
  # dosage into allele codes, matching every other diploid/pseudohaploid
  # dispatch in the package
  geno_ploidy <- indiv_ploidy(x)
  if (is_pseudohaploid(x)) {
    geno_ploidy[geno_ploidy == 1] <- 2
  }

  if (nrow(geno_mat) == 0L || ncol(geno_mat) == 0L) {
    stop("gt_as_genind() requires at least one individual and one locus")
  }
  # the dosages must be non-negative integers within the ploidy of each
  # individual (avoiding silent truncation of fractional dosages)
  if (any(geno_mat < 0 | geno_mat != round(geno_mat), na.rm = TRUE)) {
    stop(
      "gt_as_genind() needs non-negative integer genotype calls, ",
      "not fractional dosages",
      call. = FALSE
    )
  }
  if (any(geno_mat > geno_ploidy, na.rm = TRUE)) {
    stop("some dosages are larger than the ploidy of their individual")
  }

  # genind names its columns [LOCUS].[ALLELE], so loci names can not contain
  # '.'; df2genind() means to replace it with '_', but does not
  loc_names <- loci_names(x)
  if (any(grepl(".", loc_names, fixed = TRUE))) {
    warning("character '.' detected in names of loci; replacing with '_'")
    loc_names <- gsub(".", "_", loc_names, fixed = TRUE)
  }

  # build the integer allele-count matrix @tab directly (allele "1" = ref
  # count = ploidy - dosage, allele "2" = alt count = dosage), matching
  # adegenet::df2genind() on monomorphic loci, all-NA loci/individuals, and
  # polyploid/mixed-ploidy data without allocating genotype strings
  storage.mode(geno_mat) <- "integer"
  geno_ploidy_int <- as.integer(geno_ploidy)
  ind_names <- x$id
  pop_vec <- if ("population" %in% names(x)) x$population else NULL

  ref_mat <- geno_ploidy_int - geno_mat
  has_ref <- colSums(ref_mat > 0L, na.rm = TRUE) > 0L
  has_alt <- colSums(geno_mat > 0L, na.rm = TRUE) > 0L
  keep_loc <- has_ref | has_alt
  if (!all(keep_loc)) {
    warning("Markers with no scored alleles have been removed")
    geno_mat <- geno_mat[, keep_loc, drop = FALSE]
    ref_mat <- ref_mat[, keep_loc, drop = FALSE]
    loc_names <- loc_names[keep_loc]
    has_ref <- has_ref[keep_loc]
    has_alt <- has_alt[keep_loc]
  }
  n_loc <- ncol(geno_mat)
  if (n_loc == 0L) {
    stop("no loci with scored alleles remain")
  }

  keep_ind <- rowSums(!is.na(geno_mat)) > 0L
  if (!all(keep_ind)) {
    warning("Individuals with no scored loci have been removed")
    geno_mat <- geno_mat[keep_ind, , drop = FALSE]
    ref_mat <- ref_mat[keep_ind, , drop = FALSE]
    geno_ploidy_int <- geno_ploidy_int[keep_ind]
    ind_names <- ind_names[keep_ind]
    if (!is.null(pop_vec)) {
      pop_vec <- pop_vec[keep_ind]
    }
  }
  n_ind <- nrow(geno_mat)
  if (n_ind == 0L) {
    stop("no individuals with scored loci remain")
  }

  n_all <- as.integer(has_ref) + as.integer(has_alt)
  total_cols <- sum(n_all)
  tab <- matrix(NA_integer_, nrow = n_ind, ncol = total_cols)
  col_names <- character(total_cols)
  ref_pos <- cumsum(c(1L, n_all[-n_loc]))[has_ref]
  alt_pos <- cumsum(n_all)[has_alt]
  if (length(ref_pos) > 0L) {
    tab[, ref_pos] <- ref_mat[, has_ref, drop = FALSE]
    col_names[ref_pos] <- paste0(loc_names[has_ref], ".1")
  }
  if (length(alt_pos) > 0L) {
    tab[, alt_pos] <- geno_mat[, has_alt, drop = FALSE]
    col_names[alt_pos] <- paste0(loc_names[has_alt], ".2")
  }
  dimnames(tab) <- list(ind_names, col_names)
  adegenet::genind(
    tab = tab,
    pop = pop_vec,
    ploidy = geno_ploidy_int,
    type = "codom"
  )
}
