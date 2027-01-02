#' Load a gen_tibble
#'
#' Load a `gen_tibble` previously saved with [gt_save()]. If the *.rds* and
#'  *.bk* files have not
#' been moved, they should be found automatically. If they were moved, use
#' `reattach_to` to point to the *.rds* file (the *.bk* file needs to be in the
#' same directory as the *.rds* file). Sidecar files with the original names
#' of loci and chromosomes stored as integers (*.loci.tsv* and
#' *.chromosomes.tsv*, see [gt_lookup_loci()] and [gt_lookup_chromosomes()])
#' are found next to the *.bk* file, so move any of them with it.
#'
#' @param file the file name, including the full path. If it does not end with
#'   *.gt*, the extension will be added.
#' @param reattach_to the file name, including the full path, of the *.rds* file
#'   if it was moved. It assumes that the *.bk* file is found in the same path.
#'   You should be able to leave this to NULL unless you have moved the files.
#' @returns a [`gen_tibble`]
#' @seealso [gt_save()]
#' @export
#' @examples
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # remove some individuals
#' example_gt_filtered <- example_gt %>% filter(id != "a")
#'
#' # save the filtered gen_tibble object
#' backing_files <- gt_save(example_gt_filtered,
#'   file_name = paste0(tempfile(), "_example_filtered")
#' )
#'
#' # backing_files[1] contains the name of the saved .gt file
#' backing_files[1]
#'
#' # To load the saved gen_tibble object, use the path to the saved .gt file
#' reloaded_gt <- gt_load(backing_files[1])
#'
#' # And we have loaded the gt without individual "a"
#' reloaded_gt
gt_load <- function(file = NULL, reattach_to = NULL) {
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file)) { # nolint
    stop("'file' must be a single non-empty file path")
  }
  if (file_ext(file) != "gt") {
    file <- paste0(file, ".gt")
  }
  if (!file.exists(file)) {
    stop(file, " does not exist")
  }

  if (!is.null(reattach_to)) {
    if (!is.character(reattach_to) || length(reattach_to) != 1L ||
          is.na(reattach_to) || !nzchar(reattach_to)) {
      stop("'reattach_to' must be a single non-empty file path")
    }
    if (file_ext(reattach_to) != "rds") {
      reattach_to <- paste0(reattach_to, ".rds")
    }
    if (!file.exists(reattach_to)) {
      stop(reattach_to, " does not exist")
    }
    reattach_bk <- sub_rds(reattach_to, ".bk")
    if (!file.exists(reattach_bk)) {
      stop(reattach_bk, " does not exist")
    }
  }

  x <- readRDS(file)
  # update if we have old objects
  x <- update_old_bigsnp(x, reattach_to = reattach_to)
  # gen_tibbles saved before the alleles were factors (or with factors whose
  # levels are not canonical) get factor alleles (see R/loci_alleles.R); this
  # only changes the object in memory (the .gt file is updated by the next
  # gt_save())
  loci <- attr(x$genotypes, "loci")
  new_loci <- loci_alleles_as_factors(loci)
  if (!identical(new_loci, loci)) {
    attr(x$genotypes, "loci") <- new_loci
  }
  rm(loci, new_loci)
  # objects saved before "fbm_ploidy_single" existed get it (see
  # .gt_set_fbm_ploidy())
  if (is.null(attr(x$genotypes, "fbm_ploidy_single"))) {
    x$genotypes <- .gt_set_fbm_ploidy(
      x$genotypes, attr(x$genotypes, "fbm_ploidy")
    )
  }

  # now deal with the backing files
  if (is.null(reattach_to)) {
    # we expect the backing files to exist
    backingfiles <- gt_get_file_names(x)
    if (!file.exists(backingfiles[1])) {
      stop(backingfiles[1], " does not exist")
    }
    if (!file.exists(backingfiles[2])) {
      stop(backingfiles[2], " does not exist")
    }
  } else {
    # we want to reattach to a backing file that has been moved
    attr(x$genotypes, "fbm") <- bigstatsr::big_attach(reattach_to)
    attr(x$genotypes, "fbm_file") <- reattach_to
    attr(x$genotypes, "fbm_md5sum") <- tools::md5sum(reattach_to)
  }
  stop_if_fractional_fbm(attr(x$genotypes, "fbm"), file)
  # whether all loci are autosomal depends on the original names of the
  # chromosomes, which (for chromosomes stored as integers) are in a file next
  # to the .bk file, so it is worked out again rather than read from the file
  x$genotypes <- .refresh_autosomes_only(x$genotypes)

  return(x)
}


sub_rds <- function(path, replacement = "", stop_if_not_ext = TRUE) {
  pattern <- "\\.rds$"
  if (!grepl(pattern, path)) {
    stop(sprintf("Path '%s' must have '.rds' extension.", path))
  }
  if (
    stop_if_not_ext &&
      (nchar(replacement) > 0) &&
      (substr(
        replacement,
        1,
        1
      ) !=
        ".")
  ) {
    stop("Replacement must be an extension starting with '.' if provided.")
  }
  sub(pattern, replacement, path)
}


# Update old objects to use FBM directly instead of a bigsnp_obj
update_old_bigsnp <- function(x, reattach_to = NULL) {
  # if we have a bignsp attribute, we need to upgrade
  if (!is.null(attr(x$genotypes, "bigsnp"))) {
    # move the fbm into its own slot
    attr(x$genotypes, "fbm") <- attr(x$genotypes, "bigsnp")$genotypes
    # fix ploidy (fbm_ploidy covers all the individuals in the fbm)
    if ((attr(x$genotypes, "ploidy") != 0) && (attr(x$genotypes, "ploidy") != -2)) { # nolint
      fbm_ploidy <- rep(
        attr(x$genotypes, "ploidy"),
        nrow(attr(x$genotypes, "fbm"))
      )
    } else {
      fbm_ploidy <- attr(x$genotypes, "bigsnp")$fam$ploidy
    }
    x$genotypes <- .gt_set_fbm_ploidy(x$genotypes, fbm_ploidy)

    if (is.null(reattach_to)) {
      # save it (we have to overwrite the old file, as rds and bk have to have
      # the same name)
      saveRDS(attr(x$genotypes, "fbm"), file = gt_get_file_names(x)[1])
      # add the file to the object
      attr(x$genotypes, "fbm_file") <- gt_get_file_names(x)[1]
      # add the md5 sum of this file
      attr(x$genotypes, "fbm_md5sum") <- tools::md5sum(gt_get_file_names(x)[1])
    } else {
      # the .rds that was moved holds a bigSNP object, and the FBM of the old
      # gen_tibble has the old path of its .bk file: as above, overwrite the
      # .rds, with the FBM of the .bk file that was moved with it (gt_load()
      # then attaches it)
      old_fbm <- attr(x$genotypes, "fbm")
      saveRDS(
        bigstatsr::FBM.code256(
          nrow = nrow(old_fbm),
          ncol = ncol(old_fbm),
          code = old_fbm$code256,
          backingfile = sub_rds(reattach_to),
          create_bk = FALSE
        ),
        file = reattach_to
      )
    }
    # now remove the old bignsp objects
    attr(x$genotypes, "bigsnp") <- NULL
    attr(x$genotypes, "bigsnp_file") <- NULL
    attr(x$genotypes, "bigsnp_md5sum") <- NULL
    message(
      "your gen_tibble was in an old format, and it has now ",
      "been updated\n",
      "note that the old RDS was overwritten"
    )
  }
  return(x)
}
