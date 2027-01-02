#' Export a `gen_tibble` object to PLINK bed format
#'
#' This function exports all the information of a `gen_tibble` object into a
#' PLINK bed, ped or raw file (and associated files, i.e. .bim and .fam for
#' .bed; .fam for .ped).
#'
#' If the gen_tibble has been read in from vcf format, family.ID in the
#' resulting plink files will be the same as sample.ID. If the gen_tibble has a
#' grouping variable, this will be used as the family.ID in the resulting plink
#' files (with several grouping variables, their values are pasted with ".",
#' e.g. `pop1.F`); otherwise, the population is used as the family.ID. Parents,
#' sex and phenotype are taken from the columns `paternal_ID`, `maternal_ID`,
#' `sex` and `phenotype`, if present, as created by [gen_tibble()] when
#' reading PLINK files (bed, ped or bigSNP rds): `sex` accepts the same
#' encodings as [indiv_sex_check()] ("male"/"female", "M"/"F" in any case,
#' PLINK's numeric codes 1/2/0, and `NA`, `""`, `"0"`, `"U"`, `"unknown"` for
#' unknown), written as 1 for males, 2 for females and 0 for unknown
#' (unrecognised values raise an error); phenotype as 1 for
#' "control" and 2 for "case", and other values (e.g. a quantitative
#' phenotype) as they are; missing parents are written as 0, and missing
#' phenotypes as -9. Genotypes are read and written directly from the file
#' backed matrix, so all formats can be written for datasets that do not fit in
#' memory (but note that ped and raw files are much larger, and thus slower to
#' write, than bed files).
#'
#' @param x a [`gen_tibble`] object
#' @param file a character string giving the path to output file. If left to
#'   NULL, the output file will have the same path and prefix of the
#'   backingfile.
#' @param type one of "bed", "ped" or "raw"
#' @param overwrite boolean whether to overwrite the file.
#' @param chromosomes_as_int boolean whether to use the integer representation
#'   of the chromosomes (for "bed" and "ped" files): numbers are kept, and sex
#'   chromosomes and mtDNA (see [gt_chromosome_types()]) get PLINK's codes:
#'   with n autosomes, X (or Z) is n+1, Y (or W) n+2, the pseudo-autosomal
#'   regions (XY) n+3 and MT n+4, where n is the number of autosomes declared
#'   with `chr_set` in [gt_set_chromosome_types()], or 22 (PLINK's default,
#'   for humans), or the largest number of an autosome if it is larger; other
#'   names are numbered after n+4.
#' @note PLINK's bed, ped and raw formats only support diploid data, so this
#'   function only works on diploid (or pseudohaploid) `gen_tibble` objects.
#'   Pseudohaploid data is simply treated as regular diploid genotype counts
#'   (dosage 0/2), the same convention used by PLINK itself.
#' @returns the path of the saved file
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # Write a bed file
#' example_gt %>% gt_as_plink(type = "bed", file = paste0(tempfile(), "_plink"))
#'
#' # Write a ped file
#' example_gt %>% gt_as_plink(type = "ped", file = paste0(tempfile(), "_plink"))
#'
#' # Write a raw file
#' example_gt %>% gt_as_plink(type = "raw", file = paste0(tempfile(), "_plink"))
gt_as_plink <- function(
  x,
  file = NULL,
  type = c("bed", "ped", "raw"),
  overwrite = TRUE,
  chromosomes_as_int = FALSE
) {
  # check that x is a gen_tibble
  if (!methods::is(x, "gen_tbl")) {
    stop("x must be a gen_tibble")
  }
  stopifnot_dip_pseudo(x)

  type <- match.arg(type)
  # the bed writer needs the code256 of diploid data (the ped and raw writers
  # decode the genotypes through the code256, whatever it is); bed and ped
  # store hard calls, whereas raw supports continuous dosages
  if (type == "bed") {
    stopifnot_diploid_code256(x)
    stopifnot_integer_code256(x, "gt_as_plink(type = \"bed\")")
  } else if (type == "ped") {
    stopifnot_integer_code256(x, "gt_as_plink(type = \"ped\")")
  }

  # validate sex encoding before removing any existing output files
  .gt_sex(x)
  if (chromosomes_as_int && type %in% c("bed", "ped")) {
    gt_sex_system(loci_type_index(x$genotypes))
  }

  if (is.null(file)) {
    fbm_obj <- attr(x$genotypes, "fbm")
    if (is.null(fbm_obj) || is.null(fbm_obj$backingfile)) {
      stop(
        "No FBM backingfile found on x$genotypes; run ",
        "gt_update_backingfile() or supply `file`."
      )
    }
    file <- bigstatsr::sub_bk(
      fbm_obj$backingfile,
      paste0(".", type)
    )
  }
  if (file_ext(file) != type) {
    file <- paste0(file, ".", type)
  }

  if (type == "bed") {
    all_files <- c(
      file,
      bigsnpr::sub_bed(file, ".bim"),
      bigsnpr::sub_bed(file, ".fam")
    )
  } else if (type == "ped" || type == "raw") {
    all_files <- c(
      file,
      paste0(substr(file, 1, nchar(file) - 4), ".map")
    )
  }

  if (any(file.exists(all_files))) {
    if (overwrite) {
      file.remove(all_files[file.exists(all_files)])
    } else {
      stop(
        "at least one of ",
        paste(all_files, collapse = ", "),
        " already exists; remove it first or set 'overwrite' = TRUE"
      )
    }
  }

  if (type == "bed") {
    gt_write_bed(x, file, chromosomes_as_int)
  } else {
    # (the chromosomes are only converted for bed and ped files)
    gt_write_ped_raw(x, file, type,
      chromosomes_as_int = chromosomes_as_int && type == "ped"
    )
  }
}


gt_write_bed <- function(x, file, chromosomes_as_int) {
  # the bim and fam files written by bigsnpr contain the information of the
  # original bigsnpr object. We now update that information with the info
  # from the gen_tibble

  # create a bim table
  if (!chromosomes_as_int) {
    bim_table <- show_loci(x) %>%
      dplyr::select(dplyr::all_of(c(
        "chromosome",
        "name",
        "genetic_dist",
        "position",
        "allele_alt",
        "allele_ref"
      )))
    colnames(bim_table) <- c(
      "chromosome",
      "name",
      "genetic_dist",
      "position",
      "allele_ref",
      "allele_alt"
    )
    bim_table$allele_alt <- .alleles_fill_missing(bim_table$allele_alt, "0")
    bim_table$allele_ref <- .alleles_fill_missing(bim_table$allele_ref, "0")
    bim_table
  } else {
    bim_table <- show_loci(x) %>%
      dplyr::select(dplyr::all_of(c(
        "chromosome",
        "name",
        "genetic_dist",
        "position",
        "allele_alt",
        "allele_ref"
      )))
    colnames(bim_table) <- c(
      "chromosome",
      "name",
      "genetic_dist",
      "position",
      "allele_ref",
      "allele_alt"
    )
    # integer codes of chromosomes, with PLINK's codes for X, Y, XY and MT
    bim_table$chromosome <- plink_chromosome_codes(x)
    bim_table$allele_alt <- .alleles_fill_missing(bim_table$allele_alt, "0")
    bim_table$allele_ref <- .alleles_fill_missing(bim_table$allele_ref, "0")
    bim_table
  }

  # create a fam table
  fam_table <- as.data.frame(plink_indiv_meta(x))

  # code adapted from bigsnpr::snp_writeBed
  write_bed <- function(G, bedfile, new_fam, new_bim, ind.row = NULL, ind.col = NULL) { # nolint start
    if (!inherits(G, "FBM.code256")) {
      stop("G is not of class FBM.code256")
    }
    bimfile <- bigsnpr::sub_bed(bedfile, ".bim")
    famfile <- bigsnpr::sub_bed(bedfile, ".fam")

    # indices default to the full matrix
    if (is.null(ind.row)) ind.row <- bigstatsr::rows_along(G)
    if (is.null(ind.col)) ind.col <- bigstatsr::cols_along(G)
    # sanity checks
    if (length(ind.row) != nrow(new_fam)) {
      stop("Row mismatch: length(ind.row) must equal nrow(new_fam)")
    }
    if (length(ind.col) != nrow(new_bim)) {
      stop("Column mismatch: length(ind.col) must equal nrow(new_bim)")
    }

    G.round <- G$copy(code = replace(
      round(G$code256), is.na(G$code256),
      3
    )) # nolint end
    stopifnot(all(G.round$code256 %in% 0:3))
    writebina(
      path.expand(bedfile), G.round, getInverseCode(),
      ind.row, ind.col
    )
    write.table2(new_fam, file = famfile, na = 0)
    write.table2(new_bim, file = bimfile, na = 0)
    bedfile
  }

  bed_path <- write_bed(
    attr(x$genotypes, "fbm"),
    bedfile = file,
    new_fam = fam_table,
    new_bim = bim_table,
    ind.row = vctrs::vec_data(x$genotypes),
    ind.col = show_loci(x)$big_index
  )

  # return the path to the file
  return(bed_path) # nolint
}


gt_write_ped_raw <- function(
  x,
  file,
  plink_format = c("raw", "ped"),
  chunk_size = 1e5,
  chromosomes_as_int = FALSE
) {
  plink_format <- match.arg(plink_format)
  # loci information
  loci <- show_loci(x)
  # replace missing values with zero (in either allele column, as for bed;
  # factor alleles get "0" as a level, see .alleles_fill_missing())
  loci$allele_alt <- .alleles_fill_missing(loci$allele_alt, "0")
  loci$allele_ref <- .alleles_fill_missing(loci$allele_ref, "0")

  # create the info for the fam file
  indiv_meta <- plink_indiv_meta(x)
  # the start of each line (one per individual), with the information for the
  # fam file, formatted as utils::write.table() would (factors as their labels,
  # and "NA" for missing values)
  indiv_prefix <- do.call(paste, c(unname(as.list(indiv_meta)), sep = " "))

  # the dosages decoded from each raw value of the FBM
  fbm_dosages <- .gt_get_fbm(x)$code256
  if (plink_format == "raw") {
    # write the header with the column names (processing the loci in chunks,
    # to avoid creating a string for each locus at once)
    con <- file(file, open = "w")
    writeLines("FID IID PAT MAT SEX PHENOTYPE", con, sep = "")
    allele_alt_up <- .allele_apply(loci$allele_alt, toupper)
    allele_ref_up <- .allele_apply(loci$allele_ref, toupper)
    for (chunk_i in seq_len(ceiling(nrow(loci) / chunk_size))) {
      chunk <- seq(
        (chunk_i - 1) * chunk_size + 1,
        min(chunk_i * chunk_size, nrow(loci))
      )
      writeLines(
        paste0(
          " ",
          loci$name[chunk],
          "_",
          allele_alt_up[chunk],
          "(/",
          allele_ref_up[chunk],
          ")",
          collapse = ""
        ),
        con,
        sep = ""
      )
    }
    writeLines("", con)
    if (nrow(loci) == 0L && length(indiv_prefix) > 0L) {
      writeLines(indiv_prefix, con)
    }
    close(con)
    # genotypes are written as their dosages (and missing values as NA), so
    # each raw value has its own category, and all loci use the same strings
    byte_cat <- 0:255
    genotypes_lut <- as.character(fbm_dosages)
    genotypes_lut[is.na(genotypes_lut)] <- "NA"
    n_cat <- 256L
    locus_lut <- integer(0)
  } else if (nrow(loci) == 0L) {
    writeLines(indiv_prefix, file)
  } else {
    # genotypes are written as pairs of alleles; raw values are put into four
    # categories (dosages 0, 1 and 2, and anything else, which is missing)
    byte_cat <- match(as.character(fbm_dosages), c("0", "1", "2"),
      nomatch = 4L
    ) - 1L
    # the strings for each category depend on the alleles of a locus; to avoid
    # creating strings for each locus, we create them for each combination of
    # alleles found in the data, and give each locus the index of its
    # combination (from the codes of the alleles, which for factors are
    # those of their levels, so no strings are matched)
    allele_codes <- .allele_codes(loci$allele_ref, loci$allele_alt)
    # (as a double, since the number of pairs can be above the largest integer
    # when factors have many levels)
    n_values <- as.numeric(
      max(0L, allele_codes[[1]], allele_codes[[2]], na.rm = TRUE)
    )
    allele_pair <- allele_codes[[1]] + n_values * (allele_codes[[2]] - 1L)
    rm(allele_codes)
    unique_pairs <- unique(allele_pair)
    locus_lut <- match(allele_pair, unique_pairs) - 1L
    first_locus <- match(unique_pairs, allele_pair)
    genotypes_lut <- as.vector(rbind(
      paste(loci$allele_ref[first_locus], loci$allele_ref[first_locus]),
      paste(loci$allele_ref[first_locus], loci$allele_alt[first_locus]),
      paste(loci$allele_alt[first_locus], loci$allele_alt[first_locus]),
      "0 0"
    ))
    n_cat <- 4L
  }
  if (nrow(loci) > 0L) {
    # append the genotypes to the file in C++, one line per individual
    gt_write_text_by_indiv(
      BM = .gt_get_fbm(x),
      rowInd = .gt_fbm_rows(x),
      colInd = .gt_fbm_cols(x),
      byte_cat = byte_cat,
      lut = genotypes_lut,
      n_cat = n_cat,
      locus_lut = locus_lut,
      prefix = indiv_prefix,
      sep = " ",
      file = path.expand(file)
    )
  }

  ## create info for the map file
  loci_meta <- show_loci(x)
  map_file <- paste0(substr(file, 1, nchar(file) - 4), ".map")
  # integer positions are written as they are (never in scientific notation),
  # rather than creating a string for each locus; other positions are formatted
  # as plain integers
  position <- pull_na(loci_meta, "position")
  if (!is.integer(position)) {
    position <- format_position(position)
  }
  map_chrom <- if (chromosomes_as_int) {
    plink_chromosome_codes(x)
  } else {
    pull_na(loci_meta, "chromosome")
  }
  map_table <- tibble(
    chrom = map_chrom,
    id = pull_na(loci_meta, "name"),
    cM = pull_na(loci_meta, "genetic_dist"),
    position = position
  )
  for (col_nm in names(map_table)) {
    col_v <- map_table[[col_nm]]
    if (anyNA(col_v)) {
      if (is.factor(col_v)) {
        col_v <- as.character(col_v)
      }
      col_v[is.na(col_v)] <- if (is.character(col_v)) "0" else 0
      map_table[[col_nm]] <- col_v
    }
  }

  data.table::fwrite(
    map_table,
    file = map_file,
    sep = " ",
    col.names = FALSE,
    quote = FALSE
  )
  return(file)
}


# internal function creating the individual information shared by the fam,
# ped and raw files (family ID, individual ID, parents, sex and phenotype)
plink_indiv_meta <- function(x) {
  # if this is a group tibble, use the grouping variable as family ID (or the
  # values of the grouping variables pasted with ".", if there are several);
  # otherwise use the population, or the sample ID if there is no
  # population (e.g. from a vcf)
  if (inherits(x, "grouped_gen_tbl")) {
    family_id <- .group_of_rows(x)
  } else if ("population" %in% names(x)) {
    family_id <- x$population
  } else {
    family_id <- x$id
  }
  # the other columns are those created by gen_tibble() when reading PLINK
  # files (bed, ped or a bigSNP rds)
  indiv_meta <- tibble(
    population = family_id,
    id = x$id,
    pat = pull_na(x, "paternal_ID"),
    mat = pull_na(x, "maternal_ID"),
    sex = pull_na(x, "sex"),
    phenotype = pull_na(x, "phenotype")
  )
  # recode sex using .gt_sex() so "M"/"F", any case of "male"/"female", and
  # PLINK's 1/2/0 codes are exported consistently with the rest of tidypopgen
  sex_codes <- .gt_sex(x)
  indiv_meta$sex <- ifelse(is.na(sex_codes), "0", as.character(sex_codes))
  if (is.factor(indiv_meta$pat)) {
    indiv_meta$pat <- as.character(indiv_meta$pat)
  }
  if (is.factor(indiv_meta$mat)) {
    indiv_meta$mat <- as.character(indiv_meta$mat)
  }
  indiv_meta$pat[is.na(indiv_meta$pat)] <- 0
  indiv_meta$mat[is.na(indiv_meta$mat)] <- 0
  indiv_meta$phenotype <- dplyr::recode_values(
    as.character(indiv_meta$phenotype),
    "control" ~ "1",
    "case" ~ "2",
    default = as.character(indiv_meta$phenotype)
  )
  indiv_meta$phenotype[is.na(indiv_meta$phenotype)] <- -9
  indiv_meta
}

# internal function returning either a vector from a given column
# or NA if it does not exist
pull_na <- function(.x, .col_name) {
  if (.col_name %in% names(.x)) {
    return(.x %>% pull(.col_name)) # nolint
  } else {
    return(rep(NA, nrow(.x))) # nolint
  }
}

# The integer codes of the chromosomes of the loci of x for a PLINK .bim/.map
# file: the codes of cast_chromosome_to_int() for autosomes, and PLINK's
# codes for the other types of chromosomes (see gt_chromosome_types()): with
# n autosomes, X (or Z) is n+1, Y (or W) n+2, the pseudo-autosomal regions
# (XY) n+3 and MT n+4. n is the number of autosomes declared with chr_set (see
# gt_set_chromosome_types()), or 22 (PLINK's default, for humans), or the
# largest numeric name of an autosome if it is larger; the codes of
# autosomes that are not numbers come after n+4.
plink_chromosome_codes <- function(x) {
  chromosome <- show_loci(x)$chromosome
  codes <- cast_chromosome_to_int(chromosome)
  locus_types <- loci_type_index(x$genotypes)
  gt_sex_system(locus_types)
  # the offset of each type from n (NA for autosomes)
  offsets <- c(X = 1L, Z = 1L, Y = 2L, W = 2L, PAR = 3L, MT = 4L)
  locus_offset <- unname(offsets[chromosome_type_levels[locus_types]])
  other <- !is.na(locus_offset)
  if (!any(other)) {
    return(codes)
  }
  # the autosomes whose resolved name is a positive integer keep that number
  # (resolving chromosome sidecars when chromosomes_as_int = TRUE, and treating
  # numeric names above INT_MAX as named autosomes instead of NA)
  chr <- chromosome_index(x$genotypes, chromosome)
  stripped <- gsub(
    "^(chromosome_|chr_|chromosome|chr)", "", chr$names,
    ignore.case = TRUE
  )
  is_digits <- grepl("^[0-9]+$", stripped, perl = TRUE)
  parsed_names <- rep(NA_integer_, length(chr$names))
  if (any(is_digits)) {
    parsed_names[is_digits] <- suppressWarnings(
      as.integer(stripped[is_digits])
    )
    parsed_names[!is.na(parsed_names) & parsed_names <= 0L] <- NA_integer_
  }
  parsed_locus <- parsed_names[chr$index]
  numeric_name <- !is.na(parsed_locus)
  codes[!other & numeric_name] <- parsed_locus[!other & numeric_name]
  autosome_numbers <- parsed_locus[!other & numeric_name]
  n_chr_set <- attr(x$genotypes, "chr_types")$chr_set
  n_base <- if (is.null(n_chr_set)) 22L else as.integer(n_chr_set)
  n <- max(c(n_base, autosome_numbers), na.rm = TRUE)
  # autosomes with other names come after the codes of PLINK, in the order of
  # their codes (or their chromosome index when cast_chromosome_to_int gave NA)
  named <- !other & !numeric_name & !is.na(chr$index)
  if (any(named)) {
    raw_codes <- as.double(codes[named])
    has_code <- !is.na(raw_codes)
    max_code <- max(c(0, raw_codes[has_code]))
    named_key <- ifelse(
      has_code,
      raw_codes,
      max_code + as.double(chr$index[named])
    )
    codes[named] <- n + 4L + match(named_key, sort(unique(named_key)))
  }
  codes[other] <- n + locus_offset[other]
  codes
}
