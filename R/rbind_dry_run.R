#' Generate a report of what would happen to each SNP in a merge
#'
#' This function provides an overview of the fate of each SNP in two
#' [`gen_tibble`] objects in the case of a merge. Only SNPs found in both
#' objects will be kept. One object is used as a `reference`, and SNPs in the
#' other dataset will be flipped and/or alleles swapped as needed. SNPs that
#' have different alleles in the two datasets will also be dropped.
#'
#' Loci are matched by name, unless `use_position = TRUE`. If the loci names of
#' either dataset are integers (as created by `gen_tibble(names_as_int =
#' TRUE)`), loci are always matched by chromosome and position (see
#' `use_position`).
#'
#' @param ref either a [`gen_tibble`] object, or the path to the PLINK bim file;
#'   the alleles in this objects will be used as template to flip the ones in
#'   `target` and/or swap their order as necessary.
#' @param target either a [`gen_tibble`] object, or the path to the PLINK bim
#'   file
#' @param use_position boolean of whether a combination of chromosome and
#'   position should be used for matching SNPs. By default, `rbind` uses the
#'   locus name, so this is set to FALSE. If the loci names of either dataset
#'   are integers (as created by `gen_tibble(names_as_int = TRUE)`, which
#'   numbers the loci in the order in which they are found in the *VCF*), the
#'   names do not identify the same locus in the two datasets, so loci are
#'   always matched by position: `use_position` is then set to TRUE
#'   automatically (even if it was set to FALSE), with a message unless `quiet
#'   = TRUE`. When using 'use_position=TRUE', make
#'   sure chromosomes are coded in the same way in both `gen_tibbles` (a mix of
#'   e.g. 'chr1', '1' or 'chromosome1' can be the reasons if an unexpectedly
#'   large number variants are dropped when merging).
#' @param flip_strand boolean on whether strand flipping should be checked to
#'   match the two datasets. Ambiguous SNPs (i.e. A/T and C/G) will also be
#'   removed.  It defaults to FALSE
#' @param quiet boolean whether to omit reporting to screen
#' @returns a list with two `data.frames`, named `target` and `ref`. Each
#'   data.frame has `nrow()` equal to the number of loci in the respective
#'   dataset, and columns `id` (the index of the locus in the dataset), `new_id`
#'   (the index of the locus in the merged dataset, NA if the locus is dropped,
#'   either because it is not found in both datasets, because its alleles do not
#'   match, or because it is ambiguous), `name` (the locus name, also when loci
#'   are matched by position), `to_flip`
#'   (boolean, loci whose strand is flipped to match the reference, only in the
#'   `target` data.frame), `to_swap` (boolean, loci whose alleles, and thus
#'   genotypes, are swapped in the merge: in `target`, to match the order of
#'   alleles in the reference; in `ref`, loci whose `allele_ref` is missing in
#'   both datasets, which are swapped so that the observed allele becomes
#'   `allele_ref`, only when `flip_strand = TRUE`), `missing_allele` and
#'   `missing_allele_col` (for loci with one unobserved allele (NA), the allele
#'   inferred from the other dataset, and the column it fills, `allele_alt` or
#'   `allele_ref`; both are NA if nothing was inferred), and `ambiguous`
#'   (boolean, strand-ambiguous loci, i.e. A/T and C/G).
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # Create a second gen_tibble to merge
#' test_indiv_meta <- data.frame(
#'   id = c("x", "y", "z"),
#'   population = c("pop1", "pop1", "pop2")
#' )
#' test_genotypes <- rbind(
#'   c(1, 1, 2, 1, 1),
#'   c(2, 1, 2, 0, 0),
#'   c(2, 2, 2, 0, 1)
#' )
#' test_loci <- data.frame(
#'   name = paste0("rs", 1:5),
#'   chromosome = paste0("chr", c(1, 1, 1, 1, 2)),
#'   position = as.integer(c(3, 5, 65, 343, 23)),
#'   genetic_dist = as.double(rep(0, 5)),
#'   allele_ref = c("A", "T", "C", "G", "C"),
#'   allele_alt = c("T", "C", NA, "C", "G")
#' )
#'
#' test_gt <- gen_tibble(
#'   x = test_genotypes,
#'   loci = test_loci,
#'   indiv_meta = test_indiv_meta,
#'   valid_alleles = c("A", "T", "C", "G"),
#'   quiet = TRUE
#' )
#'
#' # Create an rbind report using rbind_dry_run
#' rbind_dry_run(example_gt, test_gt, flip_strand = TRUE)
rbind_dry_run <- function(
  ref,
  target,
  use_position = FALSE,
  flip_strand = FALSE,
  quiet = FALSE
) {
  # check there are no ID's in common (bim files have no individuals)
  if (!is.character(ref) && !is.character(target)) {
    if (any(ref$id %in% target$id)) {
      stop(
        "The two gen_tibbles contain at least one individual with the",
        " same ID."
      )
    }
  }
  # get the loci tables (read from the bim files if paths were given)
  ref_df <- dry_run_loci(ref)
  target_df <- dry_run_loci(target)

  # integer loci names can not be used to match loci, so match them by
  # position
  use_position <- rbind_use_position(
    ref_names = ref_df$name,
    target_names = target_df$name,
    use_position = use_position,
    quiet = quiet
  )

  # the keys used to match loci: their names, or a combination of chromosome
  # and position (the loci keep their names in the report)
  if (use_position) {
    keys <- position_keys(ref_df, target_df)
    ref_key <- keys$ref
    target_key <- keys$target
  } else {
    ref_key <- ref_df$name
    target_key <- target_df$name
  }

  # check for duplicates within each dataset
  if (vctrs::vec_duplicate_any(target_key)) {
    stop(
      "The target gen_tibble contains duplicated loci. ",
      "Use 'find_duplicated_loci()' to identify and remove them."
    )
  }
  if (vctrs::vec_duplicate_any(ref_key)) {
    stop(
      "The reference gen_tibble contains duplicated loci. ",
      "Use 'find_duplicated_loci()' to identify and remove them."
    )
  }

  rbind_dry_run_df(
    ref_df = ref_df,
    target_df = target_df,
    ref_key = ref_key,
    target_key = target_key,
    flip_strand = flip_strand,
    quiet = quiet
  )
}


# Whether rbind() and rbind_dry_run() should match loci by position: loci
# names that are not characters (i.e. integers, from gen_tibble(names_as_int =
# TRUE), which are the index of each locus in its own VCF) do not identify the
# same locus in two datasets, so loci are then always matched by position
# (with a message, unless quiet). Returns use_position, set to TRUE if needed.
rbind_use_position <- function(ref_names, target_names, use_position, quiet) {
  if (!use_position &&
        (!is.character(ref_names) || !is.character(target_names))) {
    if (!quiet) {
      message(
        "Loci names are integers in at least one of the two datasets, so ",
        "loci are matched by chromosome and position (use_position = TRUE)"
      )
    }
    use_position <- TRUE
  }
  use_position
}

# The keys to match loci by chromosome and position: a data.frame for each of
# ref and target, with the chromosome (as an integer code) and the position of
# each locus. Pasting chromosome and position into a string would create a new
# string for every locus (about 90 MB per million loci). Chromosomes are coded
# over the labels of both datasets, so they match only if their labels are
# identical (e.g. "chr1" and "1" do not match).
position_keys <- function(ref_df, target_df) {
  ref_chr <- chromosome_codes(ref_df$chromosome)
  target_chr <- chromosome_codes(target_df$chromosome)
  # missing chromosomes are left as NA (which match each other)
  all_labels <- union(ref_chr$labels, target_chr$labels)
  all_labels <- all_labels[!is.na(all_labels)]
  key <- function(chr, position) {
    vctrs::data_frame(
      chromosome = match(chr$labels, all_labels)[chr$codes],
      position = position
    )
  }
  list(
    ref = key(ref_chr, ref_df$position),
    target = key(target_chr, target_df$position)
  )
}

# The labels of the chromosomes, and the index of the label of each locus (for
# a factor, its levels and codes, so that the labels of each locus are not
# created)
chromosome_codes <- function(chromosome) {
  if (is.factor(chromosome)) {
    list(labels = levels(chromosome), codes = as.integer(chromosome))
  } else {
    values <- unique(chromosome)
    list(labels = as.character(values), codes = match(chromosome, values))
  }
}

# get the loci table of a gen_tibble, or read it from the path to a PLINK bim
# file (keeping factor alleles as factors so rbind_dry_run_df() can encode them
# into shared integer codes without materializing millions of strings)
dry_run_loci <- function(x) {
  if (is.character(x)) {
    # duplicated loci are reported by rbind_dry_run()
    loci <- loci_from_bim(x, allow_duplicates = TRUE)
  } else {
    loci <- show_loci(x)
    # integer chromosomes (chromosomes_as_int) can not be compared across
    # datasets (the same code may be different chromosomes), so loci are
    # matched by the names of their chromosomes, from the chromosome sidecar
    if (is_int_column(loci$chromosome)) {
      loci$chromosome <- chromosome_sidecar_factor(x, loci$chromosome)
    }
  }
  loci
}

# Encode allele_ref and allele_alt vectors from ref and target into a shared
# integer vocabulary: 1 = "0" (missing/NA), 2 = "A", 3 = "C", 4 = "G", 5 = "T",
# and >= 6 for any other alleles. Factor columns are mapped on their levels.
encode_dry_run_alleles <- function(r1, r2, t1, t2) {
  base_vocab <- c("0", "A", "C", "G", "T")
  col_vals <- function(v) {
    if (is.factor(v)) levels(v) else unique(as.character(v))
  }
  extras <- unique(c(col_vals(r1), col_vals(r2), col_vals(t1), col_vals(t2)))
  extras <- extras[!is.na(extras) & !(extras %in% base_vocab)]
  vocab <- c(base_vocab, extras)
  flip_lut <- c(1L, 5L, 4L, 3L, 2L, seq_along(extras) + 5L)

  to_code <- function(v) {
    if (is.factor(v)) {
      lv_map <- match(levels(v), vocab)
      lv_map[is.na(lv_map)] <- 1L
      out <- lv_map[unclass(v)]
    } else {
      out <- match(as.character(v), vocab)
    }
    out[is.na(out)] <- 1L
    out
  }
  list(
    vocab = vocab,
    flip_lut = flip_lut,
    ref_1 = to_code(r1),
    ref_2 = to_code(r2),
    target_1 = to_code(t1),
    target_2 = to_code(t2)
  )
}

# Integer-coded strand-ambiguity check: A(2)/T(5) and C(3)/G(4)
ambiguous_codes <- function(a1, a2) {
  (a1 + a2 == 7L) & (a1 >= 2L) & (a1 <= 5L) & (a2 >= 2L) & (a2 <= 5L)
}

# Integer-coded missing-allele resolution (1L = missing "0") matching
# resolve_missing_alleles() and fill_missing_alleles() exactly
fill_missing_allele_codes <- function(m1, m2, o1, o2, flip_lut, vocab,
                                      flip_strand = TRUE) {
  n <- length(m1)
  missing_replacements <- rep(NA_character_, n)
  missing_cols <- rep(NA_character_, n)
  rows <- which(xor(m1 == 1L, m2 == 1L))
  if (length(rows) == 0L) {
    return(list(
      a1 = m1, a2 = m2,
      missing_allele = missing_replacements,
      missing_allele_col = missing_cols
    ))
  }
  first_missing <- m1[rows] == 1L
  known_allele <- ifelse(first_missing, m2[rows], m1[rows])
  other_1 <- o1[rows]
  other_2 <- o2[rows]
  other_known <- (other_1 != 1L) & (other_2 != 1L)
  same_strand <- other_known &
    ((known_allele == other_1) | (known_allele == other_2))
  rep_code <- rep(NA_integer_, length(rows))
  if (any(same_strand)) {
    rep_code[same_strand] <- ifelse(
      known_allele[same_strand] == other_1[same_strand],
      other_2[same_strand],
      other_1[same_strand]
    )
  }
  if (isTRUE(flip_strand)) {
    flip_1 <- flip_lut[other_1]
    flip_2 <- flip_lut[other_2]
    opposite_strand <- other_known & !same_strand &
      ((known_allele == flip_1) | (known_allele == flip_2))
    if (any(opposite_strand)) {
      rep_code[opposite_strand] <- ifelse(
        known_allele[opposite_strand] == flip_1[opposite_strand],
        flip_2[opposite_strand],
        flip_1[opposite_strand]
      )
    }
  } else {
    opposite_strand <- rep(FALSE, length(rows))
  }
  resolved <- same_strand | opposite_strand
  if (any(resolved)) {
    res_rows <- rows[resolved]
    res_codes <- rep_code[resolved]
    res_first <- first_missing[resolved]
    m1[res_rows[res_first]] <- res_codes[res_first]
    m2[res_rows[!res_first]] <- res_codes[!res_first]
    missing_replacements[res_rows] <- vocab[res_codes]
    missing_cols[res_rows] <- ifelse(res_first, "allele_1", "allele_2")
  }
  list(
    a1 = m1, a2 = m2,
    missing_allele = missing_replacements,
    missing_allele_col = missing_cols
  )
}

##############################################################################
# Methods can simply call the function below after having correctly formatted
# the dataframes
##############################################################################

# ref_key and target_key are the keys used to match the loci of the two tables
# (their names, or a data.frame of chromosome and position, see
# position_keys()), unique within each table
rbind_dry_run_df <- function(ref_df, target_df, ref_key, target_key,
                             flip_strand, quiet) {
  # encode alleles (allele_1 = allele_alt, allele_2 = allele_ref) into shared
  # integer codes once (factor columns are encoded via their levels)
  enc <- encode_dry_run_alleles(
    r1 = ref_df$allele_alt, r2 = ref_df$allele_ref,
    t1 = target_df$allele_alt, t2 = target_df$allele_ref
  )
  ref_a1 <- enc$ref_1
  ref_a2 <- enc$ref_2
  target_a1 <- enc$target_1
  target_a2 <- enc$target_2
  flip_lut <- enc$flip_lut
  vocab <- enc$vocab

  # match the loci only once (matching is slow for many loci), and keep the
  # rows of the loci in common in each table: keys are unique within each
  # table, so the loci of target are in the same order as in ref
  ref_in_target <- vctrs::vec_match(ref_key, target_key)
  ref_sub_rows <- which(!is.na(ref_in_target))
  target_sub_rows <- ref_in_target[ref_sub_rows]

  r1_sub <- ref_a1[ref_sub_rows]
  r2_sub <- ref_a2[ref_sub_rows]
  t1_sub <- target_a1[target_sub_rows]
  t2_sub <- target_a2[target_sub_rows]

  # fix any missing alleles (the gap can be in either allele column)
  t_filled <- fill_missing_allele_codes(
    m1 = t1_sub, m2 = t2_sub, o1 = r1_sub, o2 = r2_sub,
    flip_lut = flip_lut, vocab = vocab, flip_strand = flip_strand
  )
  t1_sub <- t_filled$a1
  t2_sub <- t_filled$a2
  r_filled <- fill_missing_allele_codes(
    m1 = r1_sub, m2 = r2_sub, o1 = t1_sub, o2 = t2_sub,
    flip_lut = flip_lut, vocab = vocab, flip_strand = flip_strand
  )
  r1_sub <- r_filled$a1
  r2_sub <- r_filled$a2

  # preliminary list of alleles to keep based on whether alleles are correct
  # (irrespective of order, we will deal with that later)
  to_keep_orig <- ((t1_sub == r1_sub) & (t2_sub == r2_sub)) |
    ((t1_sub == r2_sub) & (t2_sub == r1_sub))

  if (flip_strand) {
    # flip the ones that are not correct (in case it solves the problem)
    not_keep <- !to_keep_orig
    if (any(not_keep)) {
      t1_sub[not_keep] <- flip_lut[t1_sub[not_keep]]
      t2_sub[not_keep] <- flip_lut[t2_sub[not_keep]]
    }
  }

  # redefine alleles to keep (to include the ones we fixed with the flip)
  to_keep_flip <- ((t1_sub == r1_sub) & (t2_sub == r2_sub)) |
    ((t1_sub == r2_sub) & (t2_sub == r1_sub))

  to_flip <- to_keep_flip & !to_keep_orig
  # and now check which have to be swapped (identical alleles such as
  # "0"/"0" do not need swapping)
  to_swap <- (t1_sub == r2_sub) & (t2_sub == r1_sub) & (r1_sub != r2_sub)

  # loci to swap in the reference (none unless flip_strand is TRUE)
  ref_to_swap <- rep(FALSE, length(to_keep_flip))
  if (flip_strand) {
    # remove ambiguous snps from the boolean vectors
    ambiguous_sub <- ambiguous_codes(t1_sub, t2_sub)
    to_keep_flip <- to_keep_flip & !ambiguous_sub
    to_flip <- to_flip & !ambiguous_sub
    to_swap <- to_swap & !ambiguous_sub
    # kept loci whose allele_ref is missing in both datasets (so it could not
    # be resolved, and is still "0" = code 1L) but whose allele_alt is observed:
    # we swap them in the reference, so that the observed allele becomes
    # allele_ref
    ref_to_swap <- to_keep_flip & (r2_sub == 1L) & (r1_sub != 1L)
    # the target has to follow the new orientation of the reference: loci that
    # matched the reference as is now need swapping, and those that needed
    # swapping already match it
    to_swap <- xor(to_swap, ref_to_swap)
  }
  # the new index of each locus in common in the merged data: loci to keep
  # are numbered in the order of ref (loci with an NA in to_keep_flip also
  # take up an index, as when matching names against
  # ref_sub$name[to_keep_flip])
  new_id_sub <- cumsum(is.na(to_keep_flip) | to_keep_flip)
  new_id_sub[!(to_keep_flip %in% TRUE)] <- NA
  # now we create the two reporting data.frames
  # note that they include all loci (including the ones we dropped because they
  # did not exist in one of the datasets)
  # first create a report for the ref
  n_ref <- nrow(ref_df)
  ref_new_id <- rep(NA_integer_, n_ref)
  ref_new_id[ref_sub_rows] <- new_id_sub
  ref_report <- data.frame(
    id = seq_len(n_ref),
    new_id = ref_new_id,
    name = ref_df$name,
    to_swap = FALSE,
    missing_allele = NA,
    missing_allele_col = NA,
    ambiguous = ambiguous_codes(ref_a1, ref_a2)
  )
  # (using the rows of the loci in common in ref)
  ref_report$to_swap[ref_sub_rows[ref_to_swap]] <- TRUE
  ref_report$missing_allele[ref_sub_rows] <- r_filled$missing_allele
  ref_report$missing_allele_col[ref_sub_rows] <-
    allele_col_names(r_filled$missing_allele_col)
  # and now one for target
  n_target <- nrow(target_df)
  target_new_id <- rep(NA_integer_, n_target)
  target_new_id[target_sub_rows] <- new_id_sub
  target_report <- data.frame(
    id = seq_len(n_target),
    new_id = target_new_id,
    name = target_df$name,
    to_flip = FALSE,
    to_swap = FALSE,
    missing_allele = NA,
    missing_allele_col = NA,
    ambiguous = ambiguous_codes(target_a1, target_a2)
  )

  # update the to_keep list (using the rows of the loci in common in target)
  target_report$to_flip[target_sub_rows[to_flip]] <- TRUE
  target_report$to_swap[target_sub_rows[to_swap]] <- TRUE
  target_report$missing_allele[target_sub_rows] <- t_filled$missing_allele
  target_report$missing_allele_col[target_sub_rows] <-
    allele_col_names(t_filled$missing_allele_col)

  report <- list(target = target_report, ref = ref_report)
  class(report) <- c("rbind_report", class(report))
  attr(report, "flip_strand") <- flip_strand
  attr(report, "remove_ambiguous") <- flip_strand
  if (!quiet) {
    summary(report)
  }
  return(report) # nolint
}


# Infer the unobserved allele of each locus in missing_table from the alleles
# of the same locus in other_table (the two tables must have the same loci in
# the same order). Missing alleles are coded as "0", and can be in either
# allele_1 or allele_2. A locus can only be resolved if exactly one of its
# alleles is missing, and both alleles are known in other_table.
# Returns a list with the inferred allele (`allele`) and the column it belongs
# to (`col`, either "allele_1" or "allele_2"); both are NA for loci that were
# not resolved.
resolve_missing_alleles <- function(missing_table, other_table,
                                    flip_strand = TRUE) {
  missing_replacements <- rep(NA_character_, nrow(missing_table))
  missing_cols <- rep(NA_character_, nrow(missing_table))
  # the loci with exactly one missing allele (we work on these rows only, all
  # at once, rather than looping over them)
  rows <- which(xor(
    missing_table$allele_1 == "0",
    missing_table$allele_2 == "0"
  ))
  # the missing column, and the known allele, of each locus
  first_missing <- missing_table$allele_1[rows] == "0"
  missing_col <- ifelse(first_missing, "allele_1", "allele_2")
  known_allele <- ifelse(first_missing,
    missing_table$allele_2[rows],
    missing_table$allele_1[rows]
  )
  other_1 <- other_table$allele_1[rows]
  other_2 <- other_table$allele_2[rows]
  # as long as we don't have a missing allele in the other table as well
  # (if so, there is nothing to infer it from)
  other_known <- other_1 != "0" & other_2 != "0"
  # if the known allele is one of the alleles of the other dataset, the
  # missing allele is the other one
  same_strand <- other_known &
    (known_allele == other_1 | known_allele == other_2)
  replacement <- rep(NA_character_, length(rows))
  replacement[same_strand] <- ifelse(
    known_allele[same_strand] == other_1[same_strand],
    other_2[same_strand],
    other_1[same_strand]
  )
  # else, if strand flipping is enabled and it is one of them on the opposite
  # strand, the missing allele is the other one (on the opposite strand)
  if (isTRUE(flip_strand)) {
    flip_1 <- flip(other_1)
    flip_2 <- flip(other_2)
    opposite_strand <- other_known & !same_strand &
      (known_allele == flip_1 | known_allele == flip_2)
    replacement[opposite_strand] <- ifelse(
      known_allele[opposite_strand] == flip_1[opposite_strand],
      flip_2[opposite_strand],
      flip_1[opposite_strand]
    )
  } else {
    opposite_strand <- rep(FALSE, length(rows))
  }
  # if the known allele matches neither strand of the other dataset, we
  # leave the gap, and the locus will be dropped as mismatched
  resolved <- same_strand | opposite_strand
  missing_replacements[rows[resolved]] <- replacement[resolved]
  missing_cols[rows[resolved]] <- missing_col[resolved]
  return(list(allele = missing_replacements, col = missing_cols)) # nolint
}

# Resolve the missing alleles in missing_table using other_table, fill them in
# the appropriate allele column, and record them in the columns
# missing_allele and missing_allele_col
fill_missing_alleles <- function(missing_table, other_table,
                                 flip_strand = TRUE) {
  resolved <- resolve_missing_alleles(
    missing_table = missing_table,
    other_table = other_table,
    flip_strand = flip_strand
  )
  for (allele_col in c("allele_1", "allele_2")) {
    to_fix <- resolved$col %in% allele_col
    missing_table[[allele_col]][to_fix] <- resolved$allele[to_fix]
  }
  missing_table$missing_allele <- resolved$allele
  missing_table$missing_allele_col <- resolved$col
  return(missing_table) # nolint
}

# Translate the internal allele column names into those used in the loci
# table (allele_1 is allele_alt and allele_2 is allele_ref, see
# rbind_dry_run())
allele_col_names <- function(cols) {
  unname(c(allele_1 = "allele_alt", allele_2 = "allele_ref")[cols])
}


ambiguous <- function(alleles_df) {
  (((alleles_df$allele_1 == "A") & (alleles_df$allele_2 == "T")) | # nolint start
    ((alleles_df$allele_1 == "T") & (alleles_df$allele_2 == "A")) |
    ((alleles_df$allele_1 == "C") & (alleles_df$allele_2 == "G")) |
    ((alleles_df$allele_1 == "G") & (alleles_df$allele_2 == "C"))) # nolint end
}
