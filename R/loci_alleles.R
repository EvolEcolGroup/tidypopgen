# The alleles of the loci table (`allele_ref` and `allele_alt`) are factors
# that share the same levels: "A", "C", "G" and "T" (always, even if absent),
# followed by any other allele of the data in C-locale order. Missing alleles
# are NA (never a level). Compared with character columns, a factor takes 4
# rather than 8 bytes per locus, is saved and loaded with a single call
# rather than one per locus, and is not scanned by the garbage collector.
#
# The shared, canonical levels make the common operations safe on factors:
# the two columns can be compared, and their alleles swapped, without
# creating levels; the strands of A, C, G and T can be flipped; and the loci
# tables of two SNP datasets have the same levels, so that their alleles can
# be compared with `==` (which stops for factors with different sets of
# levels) and tested with identical().
#
# validate_loci() gives every new loci table (from the readers, from
# gen_tibble() with a matrix, and from show_loci<-) factor alleles, and
# gt_load() upgrades gen_tibbles saved with character alleles. The internal
# code also accepts character alleles (e.g. in a gen_tibble saved with
# saveRDS(), or in the loci of a gt_pca object), through the helpers below.

# the levels that every allele factor starts with
.allele_base_levels <- c("A", "C", "G", "T")

# the levels of allele factors, from the alleles found in the data (a
# character vector of distinct, non-missing alleles)
.allele_levels <- function(values) {
  others <- values[!values %in% .allele_base_levels]
  c(.allele_base_levels, sort(unique(others), method = "radix"))
}

# whether `x` is an allele factor with canonical levels (see .allele_levels())
.is_allele_factor <- function(x) {
  if (!is.factor(x) || is.ordered(x)) {
    return(FALSE)
  }
  lv <- levels(x)
  length(lv) >= 4L && identical(lv[1:4], .allele_base_levels) &&
    !anyNA(lv) && identical(lv, .allele_levels(lv[-(1:4)]))
}

# the codes (into `levels`) of an allele column, a character vector or a
# factor; a character vector is coded into its distinct strings (NA is one of
# them), and the levels of a factor are kept as they are. `fresh` is TRUE if
# the codes are a new vector, which .allele_remap() can then recode in place
.allele_raw_codes <- function(x) {
  if (is.factor(x)) {
    list(codes = x, levels = levels(x), fresh = FALSE)
  } else if (is.character(x)) {
    enc <- encode_strings_cpp(list(x))
    list(codes = enc$codes[[1]], levels = enc$levels, fresh = TRUE)
  } else if (is.logical(x) && all(is.na(x))) {
    # (a column of missing alleles, e.g. from a data.frame)
    list(
      codes = rep(NA_integer_, length(x)), levels = character(0),
      fresh = TRUE
    )
  } else {
    stop("the alleles should be a character vector or a factor")
  }
}

# an allele factor with levels `new_levels`, from the codes into the levels of
# `raw` (see .allele_raw_codes()); alleles that are not in `new_levels`, and
# those in `missing` (which can be one of A, C, G and T, that are always
# levels), become NA
.allele_remap <- function(raw, new_levels, missing = NULL) {
  lut <- match(raw$levels, new_levels)
  lut[raw$levels %in% missing] <- NA_integer_
  remap_allele_codes_cpp(raw$codes, lut,
    levels = new_levels, in_place = isTRUE(raw$fresh)
  )
}

# the alleles `ref` and `alt` (character vectors or factors) as allele
# factors with the same canonical levels; the alleles in `missing` (e.g. "0"
# and ".") become NA. Factors that already have canonical (and identical)
# levels, with none of `missing`, are returned as they are.
.alleles_as_factors <- function(ref, alt, missing = NULL) {
  if (.is_allele_factor(ref) && identical(levels(ref), levels(alt)) &&
        !is.ordered(alt) && !any(levels(ref) %in% missing)) {
    return(list(ref = ref, alt = alt))
  }
  if (is.character(ref) && is.character(alt)) {
    # both columns in a single pass, into the same distinct strings
    enc <- encode_strings_cpp(list(ref, alt))
    raw_ref <- list(codes = enc$codes[[1]], levels = enc$levels, fresh = TRUE)
    raw_alt <- list(codes = enc$codes[[2]], levels = enc$levels, fresh = TRUE)
    rm(enc)
  } else {
    raw_ref <- .allele_raw_codes(ref)
    raw_alt <- .allele_raw_codes(alt)
  }
  values <- unique(c(raw_ref$levels, raw_alt$levels))
  values <- values[!is.na(values) & !values %in% missing]
  new_levels <- .allele_levels(values)
  list(
    ref = .allele_remap(raw_ref, new_levels, missing = missing),
    alt = .allele_remap(raw_alt, new_levels, missing = missing)
  )
}

# a loci table with allele factors (see .alleles_as_factors()); loci tables
# without allele columns are returned as they are
loci_alleles_as_factors <- function(loci, missing = NULL) {
  if (!all(c("allele_ref", "allele_alt") %in% names(loci))) {
    return(loci)
  }
  alleles <- .alleles_as_factors(loci$allele_ref, loci$allele_alt,
    missing = missing
  )
  # (only replace the columns that changed, as replacing a column of a
  # tibble copies its list of columns)
  if (!identical(alleles$ref, loci$allele_ref)) {
    loci$allele_ref <- alleles$ref
  }
  if (!identical(alleles$alt, loci$allele_alt)) {
    loci$allele_alt <- alleles$alt
  }
  loci
}

# the distinct alleles (not NA) found in an allele column (a factor or a
# character vector); for a factor, only the levels that are used
.alleles_used <- function(x) {
  if (is.factor(x)) {
    levels(x)[tabulate(x, nbins = nlevels(x)) > 0]
  } else {
    values <- unique(x)
    values[!is.na(values)]
  }
}

# fun() applied to the alleles of `x` (a factor or a character vector): for
# a factor, it is applied to its levels only, and the result indexed by the
# codes, so that no string is created per locus. fun() must be vectorised
# and give one value per allele; missing alleles give NA (whatever fun(NA)
# would give)
.allele_apply <- function(x, fun) {
  if (is.factor(x)) {
    # (indexing by a factor uses its codes)
    fun(levels(x))[x]
  } else {
    res <- fun(x)
    res[is.na(x)] <- NA
    res
  }
}

# the alleles of several columns (factors or character vectors, e.g. from two
# loci tables) as integer codes into the same set of alleles, so that they
# can be compared with `==` (NA for missing alleles)
.allele_codes <- function(...) {
  cols <- list(...)
  all_levels <- unique(unlist(lapply(cols, function(x) {
    if (is.factor(x)) levels(x) else .alleles_used(x)
  })))
  lapply(cols, function(x) {
    if (is.factor(x)) {
      remap_allele_codes_cpp(x, match(levels(x), all_levels))
    } else {
      match(x, all_levels)
    }
  })
}

# whether two allele columns (factors or character vectors) have the same
# alleles at every locus (NA matching NA), whatever their types and levels
.alleles_identical <- function(x, y) {
  if (identical(x, y)) {
    return(TRUE)
  }
  if (length(x) != length(y)) {
    return(FALSE)
  }
  codes <- .allele_codes(x, y)
  identical(codes[[1]], codes[[2]])
}

# an allele column (a factor or a character vector) with its missing alleles
# replaced by `value` (e.g. "0" to write PLINK files); a factor stays a factor
# (with `value` as an extra level if needed)
.alleles_fill_missing <- function(x, value) {
  missing <- which(is.na(x))
  if (length(missing) == 0) {
    return(x)
  }
  if (is.factor(x) && !value %in% levels(x)) {
    levels(x) <- c(levels(x), value)
  }
  x[missing] <- value
  x
}

# loci tables (with allele columns) whose alleles are allele factors with the
# same levels: the canonical levels of the alleles of all of them, so that
# alleles can be copied from one table to another
.alleles_shared_levels <- function(...) {
  tables <- list(...)
  # (all the levels of factors, so that tables that already share the same
  # canonical levels, e.g. of two SNP datasets, are not recoded)
  values <- unique(unlist(lapply(tables, function(loci) {
    lapply(list(loci$allele_ref, loci$allele_alt), function(x) {
      if (is.factor(x)) levels(x) else .alleles_used(x)
    })
  })))
  new_levels <- .allele_levels(values)
  lapply(tables, function(loci) {
    for (col in c("allele_ref", "allele_alt")) {
      if (!is.factor(loci[[col]]) ||
            !identical(levels(loci[[col]]), new_levels)) {
        loci[[col]] <- .allele_remap(.allele_raw_codes(loci[[col]]),
          new_levels
        )
      }
    }
    loci
  })
}
