#' Update the backing matrix
#'
#' This functions forces a re-write of the file backing matrix to match the
#' [`gen_tibble`]. Individuals and loci are subsetted and reordered according to
#' the current state of the `gen_tibble`. A `.gt`, `.bk` and `.rds` file will be
#' created (and, if the names of the loci are integers, a new locus sidecar
#' with their original names, see [gt_lookup_loci()]).
#'
#' If all the individuals are diploid (or pseudohaploid), the new backing
#' matrix stores their genotypes with the code of diploid data
#' ([bigsnpr::CODE_012]), even if the current one uses the code of data of
#' higher ploidy, as do the diploids of a dataset that also has polyploid
#' individuals (e.g. selected with `filter()`). This turns such a subset into
#' a plain diploid dataset, as needed by e.g. [gt_as_plink()] and
#' [gt_impute_simple()].
#'
#' This function does not check whether the positions of your genetic loci are
#' sorted. To check this, and update the file backing matrix, use
#' `gt_order_loci()`. Tests for this function are in
#' test_gt_order_loci.R
#'
#' @param .x a `gen_tibble` object
#' @param backingfile the path, including the file name without extension, for
#'   backing files used to store the data (they will be given a .bk and .rds
#'   automatically). If left to NULL (the default), the file name will be based
#'   on the name of the current backing file.
#' @param rm_unsorted_dist boolean to set `genetic_dist` to zero (i.e. remove
#'   it) if it is unsorted within the chromosomes, or has missing values.
#' @param chunk_size the number of loci to process at once
#' @param quiet boolean to suppress information about the files
#' @returns a [`gen_tibble`] with updated `.gt`, `.bk`, and `.rds` files
#' (i.e. a new File Backed Matrix)
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # Here, new backingfiles are created, but without using `<-` the object
#' # loaded in the R session is not updated
#' gt_update_backingfile(example_gt)
#'
#' # Make sure to use `<-` to update the file names associated with the
#' # gen_tibble object loaded in the R session
#' example_gt <- example_gt %>% gt_update_backingfile()
#'
# Note that this is tested through gt_order_loci()
gt_update_backingfile <- function(
  .x,
  backingfile = NULL,
  chunk_size = NULL,
  rm_unsorted_dist = TRUE,
  quiet = FALSE
) {
  # a backing file needs at least one individual and one locus (bigstatsr
  # would otherwise fail to map an empty file)
  if (nrow(.x) == 0) {
    stop("there are no individuals to write to a new backing file",
      call. = FALSE
    )
  }
  if (count_loci(.x) == 0) {
    stop("there are no loci to write to a new backing file", call. = FALSE)
  }
  # if the backingfile is null, create a name based on the current backing file
  if (is.null(backingfile)) {
    backingfile <- change_duplicated_file_name(gt_get_file_names(.x)[2])
  }
  # if the chunk size is null, set it to the block size
  if (is.null(chunk_size)) {
    chunk_size <- bigstatsr::block_size(nrow(.x))
  }

  # set up chunks
  no_variants <- count_loci(.x)
  chunks_vec <- c(
    rep(chunk_size, floor(no_variants / chunk_size)),
    no_variants %% chunk_size
  )
  # remove any 0 length chunks (there could be one at the end)
  chunks_vec <- chunks_vec[chunks_vec > 0L]
  chunks_vec <- c(0, cumsum(chunks_vec))

  # get the 256 code
  original_256code <- attr(.x$genotypes, "fbm")$code256
  # individuals that are all diploid (or pseudohaploid, whose dosages are 0
  # or 2) but stored with the code256 of data of higher ploidy (as are the
  # diploids of mixed-ploidy data, which keep the code256 of their FBM) get
  # the code256 of diploid data, so that the new backing file is that of a
  # plain diploid dataset; the bytes are translated by the copy below (see
  # code256_translation_lut())
  new_256code <- original_256code
  if (abs(show_ploidy(.x)) == 2 && any(original_256code > 2, na.rm = TRUE)) {
    new_256code <- bigsnpr::CODE_012
  }
  copy_lut <- code256_translation_lut(original_256code, new_256code)
  original_imputation_code <- attr(.x$genotypes, "imputed")
  # and the declared types of chromosomes (see gt_set_chromosome_types())
  original_chr_types <- attr(.x$genotypes, "chr_types")
  # the labels of extended phased codes (see ?phased_encoding), whose bytes
  # are copied unchanged
  original_ancestry_labels <- attr(.x$genotypes, "ancestry_labels",
    exact = TRUE
  )

  # initialise a FBM with the dimensions of the data used in the gen_tibble
  new_bk_matrix <- bigstatsr::FBM.code256(
    nrow = length(.gt_fbm_rows(.x)),
    ncol = length(.gt_fbm_cols(.x)),
    code = new_256code,
    backingfile = backingfile,
    init = NULL,
    create_bk = TRUE
  )

  # now copy the raw values of the genotypes (so that imputed values are kept)
  # in chunks of loci; the copy is done in C++, so the genotypes are never
  # decoded into R (the bytes are copied as they are, unless the code256
  # changes)
  fbm_rows <- .gt_fbm_rows(.x)
  fbm_cols <- .gt_fbm_cols(.x)
  for (i in seq_along(chunks_vec[-1])) {
    this_chunk <- seq(chunks_vec[i] + 1, chunks_vec[i + 1])
    bad_byte <- gt_copy_fbm(
      BM_from = .gt_get_fbm(.x),
      BM_to = new_bk_matrix,
      rowInd = fbm_rows,
      colInd = fbm_cols[this_chunk],
      col_offset = chunks_vec[i],
      row_offset = 0,
      swap = logical(0),
      swap_lut = copy_lut,
      copy_lut = copy_lut
    )
    # a dosage above 2 in individuals flagged as diploid: the new backing file
    # is not complete, and is removed once the FBM is dropped and unmapped
    # (see remove_fbm_files())
    if (bad_byte >= 0) {
      new_bk <- new_bk_matrix$backingfile
      rm(new_bk_matrix)
      remove_fbm_files(new_bk)
      stop_untranslatable_genotype(bad_byte, original_256code, "this")
    }
  }
  # with integer loci names (or chromosomes), the sidecars of the new backing
  # file have the original names of the loci (or chromosomes) that are kept
  # (see R/loci_sidecar.R)
  copy_sidecars(.x, new_bk_matrix$backingfile, show_loci(.x))

  # get fbm_ploidy
  fbm_ploidy <- attr(.x$genotypes, "fbm_ploidy")
  # if it is not null, then subset it to the new individuals
  if (!is.null(fbm_ploidy)) {
    fbm_ploidy <- fbm_ploidy[.gt_fbm_rows(.x)]
  }

  # if we remove unsorted genetic distance, set it to zero if it is not sorted
  if (rm_unsorted_dist) {
    # missing genetic distances can not be used either; otherwise, check the
    # genetic distances within each chromosome (in a single pass, without
    # copying the column). If they are sorted across the whole table (e.g.
    # all zero, as when read from a VCF), they are sorted within each
    # chromosome, and we skip grouping the loci by chromosome, which takes
    # seconds with millions of chromosomes (e.g. RAD loci)
    if (anyNA(show_loci(.x)$genetic_dist)) {
      if (!quiet) {
        message("Some genetic distances are missing, setting them all to zero")
      }
      show_loci(.x)$genetic_dist <- 0
    } else if (is.unsorted(show_loci(.x)$genetic_dist) &&
      any_unsorted_by_chromosome(
        show_loci(.x)$genetic_dist,
        show_loci(.x)$chromosome
      )[["unsorted"]]) {
      if (!quiet) {
        message("Genetic distances are not sorted, setting them to zero")
      }
      show_loci(.x)$genetic_dist <- 0
    }
  }

  # save it
  fbm_file <- bigstatsr::sub_bk(new_bk_matrix$backingfile, ".rds")
  saveRDS(new_bk_matrix, fbm_file)

  # now return a gen_tibble based on the new backing file
  new_gen_tbl <- .x

  new_gen_tbl$genotypes <- new_vctrs_bigsnp(
    fbm_obj = new_bk_matrix,
    fbm_file = fbm_file,
    loci = show_loci(.x),
    indiv_id = .x$id,
    ploidy = attr(.x$genotypes, "ploidy"),
    fbm_ploidy = fbm_ploidy
  )

  # reorder the bignsp column in the loci table
  show_loci(new_gen_tbl)$big_index <- 1:count_loci(new_gen_tbl)

  # derive .gt filename from .bk backing file path
  file_name <- bigstatsr::sub_bk(gt_get_file_names(new_gen_tbl)[2], ".gt")

  # add imputation code
  if (!is.null(original_imputation_code)) {
    attr(new_gen_tbl$genotypes, "imputed") <- original_imputation_code
  }
  # keep the declared types of chromosomes
  attr(new_gen_tbl$genotypes, "chr_types") <- original_chr_types
  # and the ancestry labels
  if (!is.null(original_ancestry_labels)) {
    attr(new_gen_tbl$genotypes, "ancestry_labels") <- original_ancestry_labels
  }

  gt_save_light(new_gen_tbl, file_name = file_name, quiet = TRUE)

  if (!quiet) {
    message("\ngen_backing files updated, now")
    message("using FBM RDS: ", gt_get_file_names(new_gen_tbl)[1])
    message("with FBM backing file: ", gt_get_file_names(new_gen_tbl)[2])
    message_sidecar_files(new_gen_tbl)
    message("make sure that you do NOT delete those files!")
    message("to reload the gen_tibble in another session, use:")
    message("gt_load('", file_name, "')")
  }

  # prioritise "gen_tbl" class over "sf"
  obj_class <- class(new_gen_tbl)
  if ("sf" %in% obj_class) {
    obj_class <-
      c("gen_tbl", "sf", obj_class[!obj_class %in% c("gen_tbl", "sf")])
    class(new_gen_tbl) <- obj_class
  }

  return(new_gen_tbl)
}
