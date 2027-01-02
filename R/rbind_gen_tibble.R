#' Combine two gen_tibbles
#'
#' This function combined two [gen_tibble]s. It subsets the loci and swaps ref
#' and alt alleles to make the two datasets compatible. The first object is
#' used as a
#' "reference" , and SNPs in the other dataset will be flipped and/or alleles
#' swapped as needed. SNPs that have different alleles in the two datasets (i.e.
#' triallelic) will also be dropped. There are also options (NOT default) to
#' attempt strand flipping to match alleles (often needed in human datasets from
#' different SNP chips), and remove ambiguous alleles (C/G and A/T) where the
#' correct strand can not be guessed.
#'
#' Loci are matched by name, unless `use_position = TRUE`. If the loci names of
#' either `gen_tibble` are integers (as created by `gen_tibble(names_as_int =
#' TRUE)`), loci are always matched by chromosome and position (see
#' `use_position`).
#'
#' rbind differs from merging data with plink, which swaps the order of allele1
#' and allele2 according to minor allele frequency when merging datasets. rbind
#' flips and/or swaps alleles according to the reference dataset, not according
#' to allele frequency.
#'
#' If both `gen_tibble`s are phased (see `phased` in [gen_tibble()]), the merged
#' `gen_tibble` is phased too, and the alleles of phased genotypes are never
#' swapped or flipped: `rbind` stops with an error if `flip_strand = TRUE`, or
#' if the reference and alternate alleles of any locus in common are swapped
#' between the two datasets (use [rbind_dry_run()] to find these loci, in the
#' column `to_swap` of its `target` table, and [select_loci()] to remove
#' them). If only one of them is phased, the phase of its genotypes is
#' discarded (with a message), and the two datasets are merged as unphased
#' data (swapping alleles as needed).
#'
#' The merged `gen_tibble` holds only observed genotypes: the imputed
#' genotypes of either dataset (see [gt_impute_simple()]) become missing,
#' whether or not it uses them (see [gt_set_imputed()]), and the merged data
#' can be imputed again. Its genotypes are stored with the code of the backing
#' matrix of the first `gen_tibble` (its `code256`), or with the code of
#' diploid data if the first one uses the code of data of higher ploidy (as do
#' the diploids of a dataset that also has tetraploids) or of imputed data.
#' The genotypes of each dataset are translated where its code differs (e.g.
#' for such diploids), so that every observed genotype keeps its value; a
#' value that the merged code can not store gives an error.
#'
#' If the first `gen_tibble` is grouped, the merged `gen_tibble` is grouped by
#' the same variables (as with [dplyr::bind_rows()]); the grouping of the
#' second `gen_tibble` is ignored.
#'
#' @param ... two [`gen_tibble`] objects. Note that this function can not take
#'   more objects, `rbind` has to be done sequentially for large sets of
#'   objects.
#' @param as_is deprecated, and ignored: `rbind` always subsets the loci and
#'   swaps alleles as needed (setting `as_is = TRUE` never stopped it, and now
#'   gives a warning).
#' @param use_position boolean of whether a combination of chromosome and
#'   position should be used for matching SNPs. By default, `rbind` uses the
#'   locus name, so this is set to FALSE. If the loci names of either
#'   `gen_tibble` are integers (as created by `gen_tibble(names_as_int =
#'   TRUE)`, which numbers the loci in the order in which they are found in the
#'   *VCF*), the names do not identify the same locus in the two datasets, so
#'   loci are always matched by position: `use_position` is then set to TRUE
#'   automatically (even if it was set to FALSE), with a message unless `quiet
#'   = TRUE`. In either case, the merged loci keep
#'   the names of the reference dataset. When using 'use_position=TRUE', make
#'   sure chromosomes are coded in the same way in both `gen_tibbles` (a mix of
#'   e.g. 'chr1', '1' or 'chromosome1' can be the reasons if an unexpectedly
#'   large number variants are dropped when merging).
#' @param flip_strand boolean on whether strand flipping should be checked to
#'   match the two datasets. If this is set to TRUE, ambiguous SNPs (i.e. A/T
#'   and C/G) will also be removed, and loci whose `allele_ref` is missing in
#'   both datasets will have their alleles swapped, so that the observed allele
#'   becomes `allele_ref`. It defaults to FALSE
#' @param quiet boolean whether to omit reporting to screen
#' @param backingfile the path and prefix of the files used to store the merged
#'   data (it will be a .RDS to store the `bigSNP` object and a .bk file as its
#'   backing file for the FBM)
#' @returns a [`gen_tibble`] with the merged data.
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
#'   c(1, 1, 0, 1, 1, 0),
#'   c(2, 1, 0, 0, 0, 0),
#'   c(2, 2, 0, 0, 1, 1)
#' )
#' test_loci <- data.frame(
#'   name = paste0("rs", 1:6),
#'   chromosome = paste0("chr", c(1, 1, 1, 1, 2, 2)),
#'   position = as.integer(c(3, 5, 65, 343, 23, 456)),
#'   genetic_dist = as.double(rep(0, 6)),
#'   allele_ref = c("A", "T", "C", "G", "C", "T"),
#'   allele_alt = c("T", "C", NA, "C", "G", "A")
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
#' # Merge the datasets using rbind
#' merged_gt <- rbind(ref = example_gt, target = test_gt, flip_strand = TRUE)
#'
#' merged_gt
rbind.gen_tbl <- function(
  ...,
  as_is = FALSE,
  flip_strand = FALSE,
  use_position = FALSE,
  quiet = FALSE,
  backingfile = NULL
) {
  dots <- list(...)
  if (length(dots) != 2) {
    stop("rbind for gen_tibble can only take two tibbles at a time")
  }
  ref <- dots[[1]]
  target <- dots[[2]]
  # the merged gen_tibble is grouped as the first one (as with
  # dplyr::bind_rows()): we record its grouping, and merge ungrouped copies
  ref_groups <- dplyr::group_vars(ref)
  ref_drop <- dplyr::group_by_drop_default(ref)
  ref <- dplyr::ungroup(ref)
  target <- dplyr::ungroup(target)
  # only bind diploid tibbles
  stopifnot_dip_pseudo(ref$genotypes)
  stopifnot_dip_pseudo(target$genotypes)
  any_pseudohaploid <- FALSE
  if (is_pseudohaploid(ref) || is_pseudohaploid(target)) {
    any_pseudohaploid <- TRUE
  }
  if (any(!is.na(match(ref$id, target$id)))) {
    stop(
      "The two gen_tibbles contain at least one individual with the",
      " same ID."
    )
  }
  # phased genotypes stay phased only if both datasets are phased; their
  # alleles are then never swapped or flipped
  ref_phased <- is_phased(ref)
  target_phased <- is_phased(target)
  keep_phase <- ref_phased && target_phased
  # with extended phased codes (see ?phased_encoding), the annotations stored
  # in the bytes above 4 are kept only if both datasets use the same code (the
  # same number of blocks of five bytes) and the same "ancestry_labels";
  # otherwise each byte is recoded into the genotype it stores (bytes 0 to 4)
  ref_blocks <- phased_code_blocks(attr(ref$genotypes, "fbm")$code256)
  target_blocks <- phased_code_blocks(attr(target$genotypes, "fbm")$code256)
  ref_labels <- attr(ref$genotypes, "ancestry_labels", exact = TRUE)
  target_labels <- attr(target$genotypes, "ancestry_labels", exact = TRUE)
  keep_extension <- keep_phase && ref_blocks == target_blocks &&
    identical(ref_labels, target_labels)
  if (keep_phase && flip_strand) {
    stop(
      "strands can not be flipped when merging phased gen_tibbles: ",
      "use 'flip_strand = FALSE'",
      call. = FALSE
    )
  }
  # deprecation of as_is (which was never implemented: loci were always
  # harmonised)
  if (isTRUE(as_is)) {
    warning(
      "'as_is' is deprecated and ignored: rbind always harmonises the loci ",
      "(subsetting them and swapping alleles as needed)"
    )
  }
  # integer loci names can not be used to match loci, so match them by
  # position (rbind_dry_run() is then called with use_position = TRUE, so the
  # message is only given once)
  use_position <- rbind_use_position(
    ref_names = loci_names(ref),
    target_names = loci_names(target),
    use_position = use_position,
    quiet = quiet
  )
  # sort out paths
  if (is.null(backingfile)) {
    save_path <- dirname(attr(ref$genotypes, "fbm")$backingfile)
    backingfile <- tempfile("gt_merged_", tmpdir = save_path, fileext = "")
  }

  # check for duplicates within each dataset (if we use position, loci are
  # matched by a combination of chromosome and position, whose duplicates
  # are checked by rbind_dry_run(), so the names of the loci are left as
  # they are)
  if (!use_position) {
    if (any_duplicated_names(loci_names(target)) > 0) {
      stop(
        "The target gen_tibble contains duplicated loci. ",
        "Use 'find_duplicated_loci()' to identify and remove them."
      )
    }
    if (any_duplicated_names(loci_names(ref)) > 0) {
      stop(
        "The reference gen_tibble contains duplicated loci. ",
        "Use 'find_duplicated_loci()' to identify and remove them."
      )
    }
  }

  report <- rbind_dry_run(
    ref = ref,
    target = target,
    flip_strand = flip_strand,
    quiet = quiet,
    use_position = use_position
  )
  # the alleles of phased genotypes are never swapped
  if (keep_phase) {
    in_common <- !is.na(report$target$new_id)
    n_swapped <- sum(report$target$to_swap[in_common] %in% TRUE) +
      sum(report$ref$to_swap %in% TRUE)
    if (n_swapped > 0) {
      stop(
        "the reference and alternate alleles of ", n_swapped, " loci are ",
        "swapped between the two phased gen_tibbles, and rbind() does not ",
        "swap the alleles of phased genotypes: use rbind_dry_run() to find ",
        "these loci (column 'to_swap' of its 'target' table) and ",
        "select_loci() to remove them",
        call. = FALSE
      )
    }
  }
  # now edit the gen_tibble objects
  ###########
  # the alleles of both loci tables become factors with the same levels (see
  # R/loci_alleles.R), so that the alleles filled in from the other dataset,
  # swapped or flipped are levels of both
  shared <- .alleles_shared_levels(
    attr(ref$genotypes, "loci"), attr(target$genotypes, "loci")
  )
  attr(ref$genotypes, "loci") <- shared[[1]]
  attr(target$genotypes, "loci") <- shared[[2]]
  rm(shared)
  # we start with the ref object
  # we fix the missing alleles
  ## in the gt_table, in whichever allele column was missing
  for (allele_col in c("allele_alt", "allele_ref")) {
    id_missing <- which(report$ref$missing_allele_col %in% allele_col)
    attr(ref$genotypes, "loci")[[allele_col]][id_missing] <-
      report$ref$missing_allele[id_missing]
  }
  # swap the alleles of loci whose allele_ref is missing in both datasets, so
  # that the observed allele becomes allele_ref (only with flip_strand)
  ## in the gt_table (only if needed, to avoid copying the loci table)
  to_swap <- report$ref$to_swap
  if (any(to_swap)) {
    ref_loci <- attr(ref$genotypes, "loci")
    attr(ref$genotypes, "loci")$allele_ref[to_swap] <-
      ref_loci$allele_alt[to_swap]
    attr(ref$genotypes, "loci")$allele_alt[to_swap] <-
      ref_loci$allele_ref[to_swap]
  }
  # now create a new loci table (we'll use it later)
  ref_loci_order <- order(report$ref$new_id, na.last = NA)
  new_ref_loci_tbl <- show_loci(ref)[ref_loci_order, ]
  if (nrow(new_ref_loci_tbl) == 0) {
    stop("there are no loci in common between the two gen_tibbles")
  }
  ###########
  # now we move to the target object
  # we fix the missing alleles
  ## in the gt_table, in whichever allele column was missing
  for (allele_col in c("allele_alt", "allele_ref")) {
    id_missing <- which(report$target$missing_allele_col %in% allele_col)
    attr(target$genotypes, "loci")[[allele_col]][id_missing] <-
      report$target$missing_allele[id_missing]
  }
  # now flip the strands
  ## in the gt_table
  to_flip <- report$target$to_flip
  attr(target$genotypes, "loci")$allele_alt[to_flip] <-
    flip(attr(target$genotypes, "loci")$allele_alt[to_flip])
  attr(target$genotypes, "loci")$allele_ref[to_flip] <-
    flip(attr(target$genotypes, "loci")$allele_ref[to_flip])

  # now create a new loci table (we'll use it later)
  target_loci_order <- order(report$target$new_id, na.last = NA)
  new_target_loci_tbl <- show_loci(target)[target_loci_order, ]

  # imputed genotypes are not merged (the merged data hold only observed
  # genotypes, and can be imputed again): the genotypes of a dataset with
  # imputed values are read through the code256 of its observed genotypes
  # (see rbind_observed_code())
  ref_observed <- rbind_observed_code(ref)
  target_observed <- rbind_observed_code(target)
  # if only one of the datasets is phased, its genotypes are unphased (byte
  # 4, 1|0, becomes the unphased heterozygote, byte 1), and the merged FBM
  # uses the code of unphased data
  merged_code <- ref_observed$code
  # only diploid (and pseudohaploid) data are merged, so a reference stored
  # with the code256 of data of higher ploidy (e.g. the diploids of
  # mixed-ploidy data) gives a merged FBM with the code256 of diploid data
  # (the bytes of both datasets are translated, see below)
  if (any(merged_code > 2, na.rm = TRUE)) {
    merged_code <- bigsnpr::CODE_012
  }
  if (ref_phased != target_phased) {
    if (!quiet) {
      message(
        "only the ", ifelse(ref_phased, "ref", "target"), " gen_tibble ",
        "is phased: the phase of its genotypes is discarded, and the ",
        "merged gen_tibble is not phased"
      )
    }
    if (ref_phased) {
      merged_code <- code_phased
      merged_code[(phased_genotype_byte[3] + 1)] <- NA
    }
  }
  # both datasets are phased, but their extended codes (or ancestry labels)
  # differ: the annotations are dropped, and the merged FBM uses code_phased
  if (keep_phase && !keep_extension) {
    if (!quiet) {
      message(
        "the two phased gen_tibbles use different extended phased codes ",
        "or 'ancestry_labels': the annotations of their haplotypes are ",
        "dropped, and only the phased genotypes are kept"
      )
    }
    merged_code <- code_phased
  }
  # validate and merge declared chromosome types before creating files on disk
  merged_chr_types <- merge_chr_types(
    attr(ref$genotypes, "chr_types"),
    attr(target$genotypes, "chr_types")
  )
  # now we create the merged FBM, with the individuals of ref followed by
  # those of target (it uses the code256 of ref, unless only ref is phased)
  ref_rows <- vctrs::vec_data(ref$genotypes)
  target_rows <- vctrs::vec_data(target$genotypes)
  merged_fbm <- bigstatsr::FBM.code256(
    nrow = length(ref_rows) + length(target_rows),
    ncol = nrow(new_ref_loci_tbl),
    code = merged_code,
    backingfile = backingfile,
    init = NULL,
    create_bk = TRUE
  )
  merged_bk <- merged_fbm$backingfile
  fbm_done <- FALSE
  on.exit(
    if (!fbm_done) {
      if (exists("merged_fbm", inherits = FALSE)) {
        rm(merged_fbm)
      }
      remove_fbm_files(merged_bk)
    },
    add = TRUE
  )
  # and copy the raw genotypes of the loci in common directly into it (in
  # C++, without intermediate files), swapping the dosages of the loci whose
  # alleles are swapped: in ref, loci whose allele_ref is missing in both
  # datasets (only with flip_strand), and in target, loci swapped to match ref
  # (there are none if both datasets are phased)
  ref_luts <- rbind_byte_luts(ref_phased,
    keep_phase = keep_phase,
    n_blocks = ref_blocks, keep_extension = keep_extension,
    code256 = ref_observed$code
  )
  target_luts <- rbind_byte_luts(target_phased,
    keep_phase = keep_phase,
    n_blocks = target_blocks, keep_extension = keep_extension,
    code256 = target_observed$code
  )
  # the bytes of each dataset are then translated from the code256 of its
  # observed genotypes into the code256 of the merged FBM, which can store
  # the same values in other bytes (e.g. missing genotypes are byte 3 in
  # diploid data, but byte 5 in the diploids of data with tetraploids); this
  # changes nothing when the two code256 are identical, except that the
  # bytes of imputed genotypes (which decode to NA as observed genotypes)
  # become missing (see code256_translation_lut())
  ref_code <- ref_observed$code
  target_code <- target_observed$code
  ref_translation <- code256_translation_lut(ref_code, merged_code,
    all_na_to_missing = ref_observed$imputed
  )
  target_translation <- code256_translation_lut(target_code, merged_code,
    all_na_to_missing = target_observed$imputed
  )
  bad_byte <- gt_copy_fbm(
    BM_from = attr(ref$genotypes, "fbm"),
    BM_to = merged_fbm,
    rowInd = ref_rows,
    colInd = new_ref_loci_tbl$big_index,
    col_offset = 0,
    row_offset = 0,
    swap = report$ref$to_swap[ref_loci_order],
    swap_lut = ref_translation[ref_luts$swap + 1L],
    copy_lut = ref_translation[ref_luts$copy + 1L]
  )
  if (bad_byte >= 0) {
    stop_untranslatable_genotype(bad_byte, ref_code, "the reference")
  }
  bad_byte <- gt_copy_fbm(
    BM_from = attr(target$genotypes, "fbm"),
    BM_to = merged_fbm,
    rowInd = target_rows,
    colInd = new_target_loci_tbl$big_index,
    col_offset = 0,
    row_offset = length(ref_rows),
    swap = report$target$to_swap[target_loci_order],
    swap_lut = target_translation[target_luts$swap + 1L],
    copy_lut = target_translation[target_luts$copy + 1L]
  )
  if (bad_byte >= 0) {
    stop_untranslatable_genotype(bad_byte, target_code, "the target")
  }
  # save the FBM (its .rds is used as fbm_file below)
  merged_fbm$save()
  # with integer loci names (or chromosomes), the merged loci are those of ref
  # (with their names and chromosomes), so the sidecars of the merged backing
  # file have the lines of those loci (and chromosomes) from the sidecars of
  # ref (see R/loci_sidecar.R)
  copy_sidecars(ref, merged_fbm$backingfile, new_ref_loci_tbl)

  # Now we need to create the gen_tibble
  # Make sure that the two tibbles have the same columns

  ref <- add_missing_cols(ref, target)
  names(ref$genotypes) <- ref$id
  target <- add_missing_cols(target, ref)
  names(target$genotypes) <- target$id
  merged_tbl <- rbind(
    ref %>% select(-dplyr::any_of("genotypes")),
    target %>% select(-dplyr::any_of("genotypes"))
  )
  # make sure that the genotypes vector points to the correct rows
  vctrs::vec_data(ref$genotypes)
  # and finally append the loci table
  indivs_with_big_names <- c(names(ref$genotypes), names(target$genotypes))
  # TODO check that this is the correct order!!!!
  new_ref_loci_tbl$big_index <- seq_len(nrow(new_ref_loci_tbl))
  # by default, this should just be a subset in the same order as the reference
  # TODO check that all individuals in tibble and bigsnp object are the same

  # the rds of the FBM (as for other gen_tibbles; its md5sum is quick to
  # compute, unlike that of the backing file)
  fbm_path <- merged_fbm$rds

  # fbm_ploidy covers the full FBM of each object, but only the rows in the
  # tibbles (in tibble order) were copied into the merged FBM
  indivs_ploidy <- c(
    attr(ref$genotypes, "fbm_ploidy")[vctrs::vec_data(ref$genotypes)],
    attr(target$genotypes, "fbm_ploidy")[vctrs::vec_data(target$genotypes)]
  )
  # (without individuals, keep the type of the two gen_tibbles)
  has_pseudo <- any_pseudohaploid &&
    (length(indivs_ploidy) == 0L || any(indivs_ploidy == 1))
  merged_ploidy <- if (has_pseudo) -2L else 2L
  merged_tbl$genotypes <- new_vctrs_bigsnp(
    fbm_obj = merged_fbm,
    fbm_file = fbm_path,
    loci = new_ref_loci_tbl,
    indiv_id = indivs_with_big_names,
    ploidy = merged_ploidy,
    fbm_ploidy = indivs_ploidy
  )
  # the ancestry labels of extended phased codes are kept with their bytes
  if (keep_extension && !is.null(ref_labels)) {
    attr(merged_tbl$genotypes, "ancestry_labels") <- ref_labels
  }

  # the declared types of chromosomes of both gen_tibbles
  attr(merged_tbl$genotypes, "chr_types") <- merged_chr_types
  merged_tbl$genotypes <- .refresh_autosomes_only(merged_tbl$genotypes)

  merged_tibble <- tibble::new_tibble(
    merged_tbl,
    class = "gen_tbl"
  )
  # restore the grouping of the first gen_tibble
  if (length(ref_groups) > 0) {
    merged_tibble <- dplyr::group_by(
      merged_tibble,
      dplyr::pick(dplyr::all_of(ref_groups)),
      .drop = ref_drop
    )
  }
  gt_save(merged_tibble, quiet = quiet)
  fbm_done <- TRUE
  return(merged_tibble)
}

# rbind() dispatches on the classes of its arguments: without this method,
# dplyr's method for grouped_df (which calls bind_rows()) would be used for a
# grouped gen_tibble, and fail
#' @export
#' @noRd
rbind.grouped_gen_tbl <- function(
  ...,
  as_is = FALSE,
  flip_strand = FALSE,
  use_position = FALSE,
  quiet = FALSE,
  backingfile = NULL
) {
  rbind.gen_tbl(
    ...,
    as_is = as_is,
    flip_strand = flip_strand,
    use_position = use_position,
    quiet = quiet,
    backingfile = backingfile
  )
}


add_missing_cols <- function(x, y) {
  missing_cols <- names(y)[!names(y) %in% names(x)]
  if (length(missing_cols) > 0) {
    for (col_i in missing_cols) {
      x[[col_i]] <- vctrs::vec_init(y[[col_i]], nrow(x))
    }
  }
  x
}

# lookup tables used to copy the raw bytes of a dataset into the merged FBM of
# rbind(): `copy` for the loci whose alleles are not swapped, and `swap` for
# those whose alleles are swapped. For unphased data, bytes are copied as they
# are, and swapping turns each dosage d into 2 - d, as given by the code256
# of the data (see code256_swap_lut(); e.g. raw values 0 <-> 2, imputed
# values 4 <-> 6, and the dosages of bigsnpr::CODE_DOSAGE, bytes 7 to 207,
# b <-> 214 - b). Phased data (see code_phased) that stay phased
# (keep_phase, when both datasets are phased) are copied as they are, and
# never swapped (rbind() stops if any locus would need swapping), so both
# tables leave the bytes unchanged. Phased data that are not kept phased
# (when the other dataset is unphased) are unphased (1|0 becomes the unphased
# heterozygote, byte 1), after swapping the alleles of both haplotypes for
# swapped loci. For extended phased codes (n_blocks > 1, see ?phased_encoding)
# that stay phased, the bytes are kept if keep_extension (both datasets use
# the same code and labels), and otherwise recoded into the genotype they
# store (bytes 0 to 4). `code256` is the code256 of unphased data (the
# default swaps 0 <-> 2 and 4 <-> 6, as for bigsnpr::CODE_IMPUTE_PRED)
rbind_byte_luts <- function(phased, keep_phase, n_blocks = 1L,
                            keep_extension = TRUE,
                            code256 = bigsnpr::CODE_IMPUTE_PRED) {
  copy_lut <- 0:255
  swap_lut <- 0:255
  if (!phased) {
    swap_lut <- code256_swap_lut(code256)
  } else if (!keep_phase) {
    copy_lut <- phased_byte_lut(function(h1, h2) {
      list(pmin(h1, h2), pmax(h1, h2))
    }, n_blocks = n_blocks)
    swap_lut <- phased_byte_lut(function(h1, h2) {
      list(pmin(1L - h1, 1L - h2), pmax(1L - h1, 1L - h2))
    }, n_blocks = n_blocks)
  } else if (!keep_extension) {
    # keep the phased genotype of each byte, dropping the annotation (loci
    # are never swapped when the phase is kept)
    copy_lut <- phased_byte_lut(function(h1, h2) {
      list(h1, h2)
    }, n_blocks = n_blocks)
    swap_lut <- copy_lut
  }
  list(copy = copy_lut, swap = swap_lut)
}

# a lookup table (for bytes 0 to 255) that translates the raw bytes of an FBM
# whose code256 is `from_code` into bytes that decode to the same values with
# the code256 `to_code` (for the copies of gt_copy_fbm()). Different code256
# can store the same values in different bytes: e.g. missing genotypes are
# byte 3 with the code of diploid data (bigsnpr::CODE_012), but byte
# max_ploidy + 1 with the code of data of higher ploidy (see
# gt_write_fbm_from_dfs()), which also decodes byte 3 as a dosage of 3. The
# translation is decided byte by byte (identical codes give 0:255, so that
# the bytes are copied as they are):
# - a byte that decodes to the same value with both codes is kept, so that
#   the bytes of imputed or phased genotypes are kept wherever `to_code`
#   decodes them in the same way;
# - every byte that decodes to NA with `from_code` becomes the missing byte
#   of `to_code` (its first byte that decodes to NA), also if `to_code`
#   decodes it to NA too: the bytes of missing genotypes (e.g. byte 5 with
#   the code of data of ploidy up to 4) then take the byte that functions
#   written for `to_code` expect (byte 3 with bigsnpr::CODE_012, which
#   bigsnpr::CODE_IMPUTE_PRED, used after imputation, decodes as missing,
#   while it decodes byte 5 as an imputed 1);
# - any other byte becomes the first byte that decodes to the same value with
#   `to_code` (e.g. an imputed dosage of 1, byte 5 of
#   bigsnpr::CODE_IMPUTE_PRED, becomes byte 1 with bigsnpr::CODE_012), or -1
#   if `to_code` can not store that value (e.g. a dosage of 4 with the code of
#   diploid data): gt_copy_fbm() then stops if the byte is in the data.
# @param from_code,to_code the code256 (256 values) of the two FBMs
# @param all_na_to_missing whether every byte that decodes to NA with
#   `from_code` goes to the missing byte of `to_code` even when the two codes
#   are identical (for the bytes of imputed genotypes that `from_code` reads
#   as missing, see rbind_observed_code())
# @returns an integer vector of 256 bytes (or -1), for bytes 0 to 255
# @keywords internal
# @noRd
code256_translation_lut <- function(from_code, to_code,
                                    all_na_to_missing = FALSE) {
  lut <- 0:255
  if (identical(from_code, to_code) && !all_na_to_missing) {
    return(lut)
  }
  # the bytes that decode to the same value with both codes are kept (the
  # bytes that decode to NA all go to the missing byte, see below)
  same <- !is.na(from_code) & !is.na(to_code) & from_code == to_code
  other <- which(!same)
  from_values <- from_code[other]
  # the byte of to_code that stores each value (the first one, NA if none)
  new_bytes <- match(from_values, to_code) - 1L
  # missing genotypes go to the missing byte of to_code (NA if none)
  new_bytes[is.na(from_values)] <- which(is.na(to_code))[1] - 1L
  # values that to_code can not store
  new_bytes[is.na(new_bytes)] <- -1L
  lut[other] <- new_bytes
  lut
}

# the code256 through which rbind() reads the genotypes of a dataset: its own
# code256, or, if it has imputed genotypes (see gt_impute_simple()), the
# code256 of its observed genotypes (bigsnpr::CODE_012, which decodes the
# bytes of imputed genotypes, 4 and above, as missing), whether or not it
# uses its imputed values. Imputed genotypes are those of a dataset flagged
# as imputed, or of an FBM with bigsnpr::CODE_IMPUTE_PRED (as left by rbind()
# before November 2026 for a reference that used its imputed values, without
# the flag)
# @param x a gen_tibble
# @returns a list with `code` (256 values) and `imputed` (whether x has
#   imputed genotypes)
# @keywords internal
# @noRd
rbind_observed_code <- function(x) {
  code <- attr(x$genotypes, "fbm")$code256
  imputed <- gt_has_imputed(x) || identical(code, bigsnpr::CODE_IMPUTE_PRED)
  if (imputed) {
    code <- bigsnpr::CODE_012
  }
  list(code = code, imputed = imputed)
}

# stop when gt_copy_fbm() met a byte that the code256 of the new FBM can not
# store (see code256_translation_lut()), giving the value it stores (decoded
# with `from_code`, the code256 of the FBM it was copied from)
stop_untranslatable_genotype <- function(byte, from_code, which) {
  stop(
    "the genotypes of ", which, " gen_tibble include a value (",
    from_code[byte + 1], ", stored as byte ", byte, ") that can not be ",
    "stored with the code256 of the new backing file",
    call. = FALSE
  )
}

# a lookup table (for bytes 0 to 255) that swaps the alleles of the raw bytes
# of unphased diploid data whose code256 is `code256`: each byte that decodes
# to a dosage d becomes the byte that decodes to 2 - d in the same block of
# bytes, a block being a run of consecutive bytes whose decoded values
# increase (bytes 0 to 2 of bigsnpr::CODE_012; also 4 to 6, the imputed
# genotypes of bigsnpr::CODE_IMPUTE_PRED; and 7 to 207, the dosages 0 to 2 in
# steps of 0.01 of bigsnpr::CODE_DOSAGE, so that byte b becomes 214 - b).
# Bytes without such a counterpart (NA, or dosages above 2 in the code of
# data of higher ploidy, which diploids do not have) are unchanged.
# @param code256 the code256 (256 values) of the data
# @returns an integer vector of 256 bytes, for bytes 0 to 255
# @keywords internal
# @noRd
code256_swap_lut <- function(code256) {
  lut <- 0:255
  # a byte starts a new block if it, or the byte before it, decodes to NA, or
  # if it does not decode to a larger value than the byte before it
  previous <- c(NA, code256[-length(code256)])
  new_block <- is.na(code256) | is.na(previous) | code256 <= previous
  block <- cumsum(new_block)
  for (this_block in unique(block[!is.na(code256)])) {
    bytes <- which(block == this_block)
    # the byte of the block that decodes to 2 - d (compared after rounding,
    # as dosages in steps of 0.01 are not exact in binary)
    mirrored <- match(round(2 - code256[bytes], 6), round(code256[bytes], 6))
    lut[bytes[!is.na(mirrored)]] <- bytes[mirrored[!is.na(mirrored)]] - 1L
  }
  lut
}

# a lookup table (for bytes 0 to 255) that recodes each phased genotype h1|h2
# into the genotype f(h1, h2) (a list of the two new haplotypes), stored in
# bytes 0 to 4; the missing bytes of each block of five bytes of an extended
# code become the missing byte, and bytes that are not used are left unchanged
phased_byte_lut <- function(f, n_blocks = 1L) {
  lut <- 0:255
  bytes_table <- phased_bytes_table(n_blocks)
  is_genotype <- !is.na(bytes_table[, 1]) & !is.na(bytes_table[, 2])
  new_haps <- f(bytes_table[is_genotype, 1], bytes_table[is_genotype, 2])
  lut[is_genotype] <-
    phased_genotype_byte[1 + 2 * new_haps[[1]] + new_haps[[2]]]
  # the missing byte of each block (bytes 3, 8, 13, ...)
  is_missing <- seq_len(256) <= 5 * n_blocks & !is_genotype
  lut[is_missing] <- phased_missing_byte
  lut
}
