#' Convert vcf to FBM using vcfR as a parser.
#'
#' Convert a vcf file to a Filebacked Big Matrix (FBM) object. This should work
#' even for large vcf files that would not fit in memory.
#'
#' @param vcf_path the path to the vcf
#' @param chunk_size the chunk size to use on the vcf when loading the file
#' @param backingfile the name of the file to use as the backing file
#' @param valid_alleles a character vector of valid alleles. Default is c("A",
#'   "T", "C", "G").
#' @param missing_alleles a character vector of alleles to be treated as
#'   missing. Default is c("0", ".").
#' @param allow_duplicates whether to allow duplicated loci (same chromosome and
#'   position) or duplicated locus names. Default is FALSE.
#' @param quiet whether to print messages
#' @param ... further arguments to be passed to [vcfR::read.vcfR()]. Do not pass
#'   nrows, skip, verbose, or convertNA; these are controlled internally.
#' @returns an object of the class `gen_tbl`.
#' @keywords internal
#' @noRd
# nolint start
vcf_to_fbm_vcfR <- function(
  # nolint end
  vcf_path,
  chunk_size = NULL,
  backingfile = NULL,
  valid_alleles = c("A", "T", "C", "G"),
  missing_alleles = c("0", "."),
  allow_duplicates = FALSE,
  quiet = FALSE,
  ...
) {
  dots <- list(...)
  forbidden <- intersect(
    names(dots),
    c("nrows", "skip", "verbose", "convertNA")
  )
  if (length(forbidden)) {
    stop("Unsupported via ...: ", paste(forbidden, collapse = ", "),
      call. = FALSE
    )
  }

  if (is.null(backingfile)) {
    backingfile <- vcf_path
    backingfile <- sub("\\.vcf\\.gz$", "", backingfile, ignore.case = TRUE)
    backingfile <- sub("\\.vcf$", "", backingfile, ignore.case = TRUE)
  }
  if (file_ext(backingfile) == "bk") {
    backingfile <- bigstatsr::sub_bk(backingfile, "")
  }

  # count the variants in the file
  no_variants <- count_vcf_variants(vcf_path)
  if (no_variants == 0L) {
    stop("the VCF has no biallelic SNPs")
  }
  # vcfR::read.vcfR() drops a last line without a newline
  if (isFALSE(attr(no_variants, "lastLineHasNewline"))) {
    stop(
      "the last line of the VCF does not end with a newline, so vcfR would ",
      "not read its last variant: check that the file is complete, and add a ",
      "newline, or use parser = \"cpp\""
    )
  }
  # count individuals in the file
  no_individuals <- count_vcf_individuals(vcf_path)
  if (no_individuals == 0L) {
    stop("the VCF has no individuals (samples)")
  }
  # if chunk is null, get the best guess of an efficient approach
  if (is.null(chunk_size)) {
    chunk_size <- bigstatsr::block_size(no_individuals)
  }

  # set up chunks
  chunks_vec <- c(
    rep(chunk_size, floor(no_variants / chunk_size)),
    no_variants %% chunk_size
  )
  # remove any 0 length chunks (there could be one at the end)
  chunks_vec <- chunks_vec[chunks_vec > 0L]

  is_single_allele <- function(x) is.na(x) | nchar(x) == 1L

  # figure out ploidy from the first biallelic SNP markers (matching the cpp
  # parser: skip indels/CNVs before ploidy discovery, and look in at most
  # 1 + ploidy_search_variants biallelic SNPs)
  ploidy <- rep(NA_integer_, no_individuals)
  unknown_ploidy <- rep(TRUE, no_individuals)
  hemizygous_call <- rep(FALSE, no_individuals)
  sample_ids <- NULL
  n_read <- 0L
  n_bi_read <- 0L
  max_bi_search <- 1L + ploidy_search_variants
  while (
    any(unknown_ploidy) &&
      (n_read < no_variants) &&
      (n_bi_read < max_bi_search)
  ) {
    n_to_read <- if (n_read == 0L) {
      1L
    } else {
      min(chunk_size, no_variants - n_read, max_bi_search - n_bi_read)
    }
    next_vcf <- vcfR::read.vcfR(
      vcf_path,
      nrows = n_to_read,
      skip = n_read,
      verbose = !quiet,
      convertNA = FALSE,
      ...
    )
    # (without row names: IDs that are repeated, e.g. ".", can not be used)
    next_gt <- vcfR::extract.gt(next_vcf,
      convertNA = FALSE, IDtoRowNames = FALSE
    )
    if (is.null(sample_ids)) {
      sample_ids <- colnames(next_gt)
    }
    if (nrow(next_gt) == 0L) {
      break
    }
    bi <- vcfR::is.biallelic(next_vcf) &
      is_single_allele(vcfR::getREF(next_vcf)) &
      is_single_allele(vcfR::getALT(next_vcf))
    if (any(bi)) {
      bi_gt <- next_gt[bi, , drop = FALSE]
      bi_chrom <- vcfR::getCHROM(next_vcf)[bi]
      n_bi_read <- n_bi_read + nrow(bi_gt)
      if (nrow(bi_gt) == 1L) {
        idx <- which(unknown_ploidy)
        row_gt <- bi_gt[1L, idx]
        inf <- ploidy_informative(row_gt, bi_chrom[1L])
        if (any(inf)) {
          got <- idx[inf]
          ploidy[got] <- vapply(
            bi_gt[1L, got],
            get_ploidy,
            integer(1L),
            USE.NAMES = FALSE
          )
          unknown_ploidy[got] <- FALSE
        }
        still <- idx[!inf]
        if (length(still) > 0L) {
          hemizygous_call[still] <- hemizygous_call[still] |
            haploid_hemizygous(bi_gt[1L, still], bi_chrom[1L])
        }
      } else {
        for (i in which(unknown_ploidy)) {
          known <- which(ploidy_informative(bi_gt[, i], bi_chrom))
          if (length(known) > 0L) {
            ploidy[i] <- get_ploidy(bi_gt[known[1L], i])
            unknown_ploidy[i] <- FALSE
          } else {
            hemizygous_call[i] <- hemizygous_call[i] ||
              any(haploid_hemizygous(bi_gt[, i], bi_chrom))
          }
        }
      }
    }
    n_read <- n_read + nrow(next_gt)
  }
  if (n_bi_read == 0L) {
    stop("the VCF has no biallelic SNPs")
  }
  # individuals with only missing genotypes get the largest ploidy of the
  # other individuals (or 2 if no ploidy could be estimated, with a warning
  # for those whose genotypes were haploid on sex chromosomes or mtDNA when
  # no ploidy was known or known ploidies are mixed, as in the cpp parser)
  if (any(unknown_ploidy)) {
    if (all(unknown_ploidy)) {
      ploidy[unknown_ploidy] <- 2L
      warn_hemizygous_ploidy(sum(hemizygous_call & unknown_ploidy), 2L)
    } else {
      known_ploidies <- ploidy[!unknown_ploidy]
      guessed_ploidy <- max(known_ploidies)
      ploidy[unknown_ploidy] <- guessed_ploidy
      if (min(known_ploidies) < guessed_ploidy) {
        warn_hemizygous_ploidy(
          sum(hemizygous_call & unknown_ploidy),
          guessed_ploidy
        )
      }
    }
  }


  # check that there are no missing values in ploidy vector
  if (any(is.na(ploidy))) {
    stop("'ploidy' can not contain NAs")
  }
  # check all values > 0
  if (any(ploidy <= 0)) {
    stop(
      "the vector of individual ploidies ('ploidy') must contain ",
      "positive integers"
    )
  }
  fbm_ploidy <- ploidy
  max_ploidy <- max(ploidy)
  if (max_ploidy > 253L) {
    stop("ploidy larger than 253 is not supported")
  }


  # set up codes for the appropriate ploidy level
  code256 <- rep(NA_real_, 256)
  code256[1:(max_ploidy + 1)] <- seq(0, max_ploidy)

  indiv_meta <- list(
    id = sample_ids
  )

  loci <- tibble::tibble(
    name = NULL,
    chromosome = NULL,
    position = NULL,
    genetic_dist = NULL,
    allele_ref = NULL,
    allele_alt = NULL
  )

  # create the file backed matrix (removing its file on error before
  # completion, once it can be unmapped, see remove_fbm_files())
  file_backed_matrix <- bigstatsr::FBM.code256(
    nrow = no_individuals,
    ncol = 0,
    code = code256,
    backingfile = backingfile
  )
  bk_file <- file_backed_matrix$backingfile
  fbm_created <- FALSE
  on.exit(
    if (!fbm_created) {
      file_backed_matrix <- NULL
      remove_fbm_files(bk_file)
    },
    add = TRUE
  )

  for (i in seq_along(chunks_vec)) {
    temp_vcf <- vcfR::read.vcfR(
      vcf_path,
      nrows = chunks_vec[i],
      skip = sum(chunks_vec[seq_len(i - 1)]),
      verbose = !quiet,
      ...
    )
    # filter any marker that is not a biallelic SNP (as in the cpp parser, REF
    # and ALT must be a single character; a missing allele "." is NA)
    bi <- vcfR::is.biallelic(temp_vcf) &
      is_single_allele(vcfR::getREF(temp_vcf)) &
      is_single_allele(vcfR::getALT(temp_vcf))
    gt <- vcfR::extract.gt(temp_vcf, convertNA = FALSE, IDtoRowNames = FALSE)
    gt <- gt[bi, , drop = FALSE]
    if (nrow(gt) == 0) {
      next
    }
    # dosages as raw bytes, with individuals as rows (as in the FBM), parsed
    # in C++: a genotype is missing if any of its alleles is missing, its
    # dosage is otherwise the sum of its alleles, and genotypes with more
    # than max_ploidy alleles (or a larger dosage) are an error
    gt_dosages <- vcf_gt_dosages_cpp(gt,
      max_ploidy = max_ploidy,
      ploidy = as.integer(ploidy)
    )
    if (gt_dosages$error == 1) {
      stop_max_ploidy()
    } else if (gt_dosages$error == 2) {
      stop("the genotypes (GT) contain alleles that are not numbers")
    } else if (gt_dosages$error == 3) {
      stop("the genotypes (GT) contain allele indices greater than 1")
    }
    gt <- gt_dosages$dosages
    rm(gt_dosages)
    # expand the file backed matrix according to the size of the gt matrix
    # get current size
    index_start <- dim(file_backed_matrix)[2] + 1
    # add the new columns
    file_backed_matrix$add_columns(ncol(gt))
    # fill them in
    file_backed_matrix[
      ,
      index_start:(index_start + ncol(gt) - 1)
    ] <- gt

    # add metadata
    # empty metadata
    temp_vcf <- vcfR::addID(temp_vcf)

    # create loci table
    loci <- rbind(
      loci,
      tibble(
        # remove names as it does have ID as a name
        name = unname(vcfR::getID(temp_vcf)[bi]),
        chromosome = unname(vcfR::getCHROM(temp_vcf)[bi]),
        position = vcfR::getPOS(temp_vcf)[bi],
        genetic_dist = 0,
        allele_ref = unname(vcfR::getREF(temp_vcf)[bi]),
        allele_alt = unname(vcfR::getALT(temp_vcf)[bi])
      )
    )
  }
  if (nrow(loci) == 0L) {
    stop("the VCF has no biallelic SNPs")
  }
  # validate the loci (the loci are only known once the backing file has been
  # written, so on.exit removes it if validation fails)
  loci <- validate_loci(loci,
    check_alphabet = TRUE,
    harmonise_loci = TRUE,
    check_duplicates = TRUE,
    allow_duplicates = allow_duplicates,
    valid_alleles = valid_alleles,
    missing_alleles = missing_alleles
  )
  # validate individuals
  indiv_meta <- validate_indiv_meta(as.data.frame(indiv_meta))
  stopifnot_dosages_in_ploidy(
    file_backed_matrix, fbm_ploidy, indiv_meta$id, loci
  )
  # construct path, and save the FBM (before its md5 sum is taken by
  # new_vctrs_bigsnp(); this takes the same time whatever the size of the
  # data, as the .rds only holds the description of the FBM)
  fbm_path <- bigstatsr::sub_bk(file_backed_matrix$backingfile, ".rds")
  saveRDS(file_backed_matrix, fbm_path)
  fbm_created <- TRUE

  # create genotypes column
  indiv_meta$genotypes <- new_vctrs_bigsnp(
    fbm_obj = file_backed_matrix,
    fbm_file = fbm_path,
    loci = loci,
    indiv_id = indiv_meta$id,
    ploidy = max_ploidy,
    fbm_ploidy = fbm_ploidy
  )

  new_gen_tbl <- tibble::new_tibble(
    indiv_meta,
    class = "gen_tbl"
  )
  return(new_gen_tbl)
}

# the number of variants after the first in which the ploidy of an
# individual is looked for, if its genotype at the first variant gives no
# information on it (missing, or haploid on a sex chromosome or mtDNA):
# 10,000, so that e.g. the mtDNA at the start of a whole-genome VCF is
# skipped. The cpp parser uses the same window (ploidy_search_variants in
# src/vcf_parser_fast.cpp): change both together.
ploidy_search_variants <- 10000

# whether genotypes tell the ploidy of their individual: not if they are
# missing (NA, "" or "."), nor if they are haploid on a sex chromosome or mtDNA
# (chrom, the chromosome of each genotype), e.g. the X of a male
ploidy_informative <- function(gt, chrom) {
  !is.na(gt) & nzchar(gt) & (gt != ".") & !haploid_hemizygous(gt, chrom)
}

# whether genotypes are haploid calls (not missing) on a sex chromosome or
# mtDNA (chrom, the chromosome of each genotype), e.g. the X of a male, which
# do not tell the ploidy of their individual
haploid_hemizygous <- function(gt, chrom) {
  hemizygous <- chromosome_name_type_index(chrom) %in%
    match(hemizygous_types, chromosome_type_levels)
  haploid <- !is.na(gt) & nzchar(gt) & !grepl("[/|]", gt)
  (gt != ".") & hemizygous & haploid
}

# warning for the n individuals whose ploidy was guessed because their only
# genotypes were haploid on sex chromosomes or mtDNA and either no individual
# had a known ploidy (set to 2) or known individuals had mixed ploidies (set to
# max_ploidy), by both parsers (see vcf_to_bk() for the cpp parser)
warn_hemizygous_ploidy <- function(n, guessed_ploidy = 2L) {
  if (n > 0) {
    warning(
      "the ploidy of ", n, " individual(s) could not be determined, as ",
      "their genotypes were haploid on sex chromosomes or mtDNA: their ",
      "ploidy was set to ", guessed_ploidy,
      " (haploid genotypes are stored as homozygotes)",
      call. = FALSE
    )
  }
}

# get ploidy for a given individual
get_ploidy <- function(x) {
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0L) {
    return(0L)
  }
  max(vapply(strsplit(x, "[/|]"), length, integer(1)))
}

# error for genotypes with more alleles than max_ploidy
stop_max_ploidy <- function() {
  stop(paste(
    "a genotype has more than max_ploidy alleles. We estimate",
    "max_ploidy from the first variant in the vcf file, make",
    "sure that variant is representative of ploidy (e.g. it is",
    "not on a sex chromosome)."
  ), call. = FALSE)
}

# error for a dosage larger than the ploidy of its individual, in a VCF of
# individuals of different ploidy (by both parsers and gt_merge_vcfs()): it
# means that the ploidy of the individual was not estimated correctly, and it
# would give allele frequencies above 1. The dosages are checked once they
# are all in the FBM, whose bytes are the dosages (see
# first_dosage_above_ploidy_cpp()); missing genotypes are not checked, as
# some callers write them as "./." whatever the ploidy. In data of a single
# ploidy, a genotype with more alleles than the ploidy is already an error of
# the parsers.
# @param fbm the FBM.code256 with the genotypes (unphased)
# @param ploidy the ploidy of each individual (row of the FBM)
# @param indiv_id the names of the individuals
# @param loci the tibble of loci
# @param n_cores the number of cores
stopifnot_dosages_in_ploidy <- function(fbm, ploidy, indiv_id, loci,
                                        n_cores = 1) {
  if (length(ploidy) == 0L || min(ploidy) == max(ploidy)) {
    return(invisible())
  }
  bad <- first_dosage_above_ploidy_cpp(fbm, as.integer(ploidy), n_cores)
  if (length(bad) > 0L) {
    stop(
      "the genotype of individual '", indiv_id[bad[1]], "' at locus '",
      loci$name[bad[2]], "' (", loci$chromosome[bad[2]], ":",
      loci$position[bad[2]], ") has more alternate alleles than the ploidy ",
      "of the individual (", ploidy[bad[1]], "). We estimate the ploidy of ",
      "each individual from its first informative genotype in the VCF; make ",
      "sure that it is representative (e.g. it is not a haploid genotype on ",
      "a sex chromosome whose name is not recognised).",
      call. = FALSE
    )
  }
}
