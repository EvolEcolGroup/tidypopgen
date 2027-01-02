#' @export
format.vctrs_bigSNP <- function(x, ..., width = 2) {
  # nothing to format if there are no individuals
  if (length(x) == 0) {
    return(character(0))
  }
  # prevent width from being greater than the number of loci
  if (width > nrow(show_loci(x))) {
    width <- nrow(show_loci(x))
  }
  na_rows <- is.na(vctrs::vec_data(x))
  # if there are no loci, there are no genotypes to show
  if (width == 0) {
    res <- rep("[]", length(x))
    res[na_rows] <- NA_character_
    return(res)
  }
  geno <- show_genotypes(x, loci_indices = seq_len(width))
  geno[is.na(geno)] <- "."
  joined <- if (ncol(geno) == 1L) {
    as.character(geno[, 1L])
  } else {
    do.call(paste, c(lapply(seq_len(ncol(geno)), function(j) geno[, j]),
      list(sep = ",")
    ))
  }
  geno <- paste0("[", joined, ",...]")
  geno[na_rows] <- NA_character_
  return(geno)
}
