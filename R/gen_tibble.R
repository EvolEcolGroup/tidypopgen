#' Constructor for a `gen_tibble`
#'
#' A `gen_tibble` stores genotypes for individuals in a tidy format. DESCRIBE
#' here the format
#'
#' - *VCF* files: the fast `cpp` parser is used by default. Both `cpp` and
#' `vcfR` parsers establish the ploidy of each individual from its genotype at
#' the first variant. Genotypes that give no information on ploidy are
#' skipped: missing genotypes ('.'), and haploid genotypes on chromosomes
#' recognised as sex chromosomes or mtDNA (e.g. the X of a male; see
#' [gt_chromosome_types()]). Individuals with such a genotype on the first
#' variant get their ploidy from their first informative genotype: both
#' parsers look for it in the next 10,000 variants only, enough to skip,
#' e.g., the mtDNA at the start of a whole-genome *VCF*, without slowing
#' down parsing by searching the whole file.
#' Individuals with no such genotype get the largest ploidy of the other
#' individuals (or 2, if no ploidy is known, with a warning if their genotypes
#' were haploid on sex chromosomes or mtDNA, e.g. in a *VCF* of mtDNA only).
#' Sex chromosomes named with
#' numbers (e.g. 23) are not recognised: if the first variant is on such a
#' chromosome, the parser may fail with 'Error: a genotype has more than
#' max_ploidy alleles...'; change the order of variants so that the first
#' chromosome is an autosome using a tool such as `vcftools`. Currently, only
#' biallelic SNPs are supported. A haploid genotype of an individual of
#' higher ploidy (e.g. the X chromosome of a diploid male) is stored as a
#' homozygote, as PLINK stores hemizygous genotypes: a reference allele is
#' coded as 0, and an alternative allele as the ploidy of the individual (2
#' for a diploid). The phase of phased genotypes (e.g. `0|1`) is ignored,
#' unless `phased = TRUE` (see below).
#'
#' - *PLINK* files (.bed, .ped, or a bigSNP .rds): the individual information
#' (from the .fam file, or the first six columns of the .ped file) is stored
#' in the same columns for all formats: the individual ID as `id`; the family
#' ID as `population` (unless it is the same as the individual ID for all
#' individuals); the paternal and maternal IDs as `paternal_ID` and
#' `maternal_ID`; sex as `sex`, a factor with levels "female" (PLINK code 2)
#' and "male" (code 1); and the phenotype as `phenotype`, a factor with levels
#' "control" (code 1) and "case" (code 2), or a number for a quantitative
#' phenotype (with values other than 1, 2, 0 and -9). Missing values (0 for
#' parents and sex, 0 or -9 for a case/control phenotype, and -9 for a
#' quantitative one) are NA, and `paternal_ID`, `maternal_ID`, `sex` and
#' `phenotype` are only created if they have some non-missing values.
#' [gt_as_plink()] writes these columns back to PLINK files.
#'
#' - *packedancestry* files: the genotype file can be in either of the two
#' layouts of EIGENSOFT, GENO (one record per locus) or TGENO (one record per
#' individual, "transposed", as in recent releases of the Allen Ancient DNA
#' Resource, AADR); the layout is detected from the header of the file,
#' whatever its extension (.geno or .tgeno). A TGENO file is read into memory
#' in one go if it is smaller than 2 GB (and otherwise in slabs of loci,
#' using up to 2 GB of memory). When loading *packedancestry* files,
#' missing alleles will be converted from 'X' to NA. The sex of individuals
#' (M or F in the .ind file) is stored as `sex`, as for PLINK files (U is NA).
#'
#' - Phased genotypes: with `phased = TRUE`, `gen_tibble()` creates a phased
#' `gen_tibble` of diploid individuals, which also knows which allele of each
#' genotype is on the first and which on the second haplotype (e.g. `0|1`
#' versus `1|0`), as needed by haplotype based statistics. Phased genotypes
#' are stored in the same file backed matrix as unphased ones (see
#' [phased_encoding]), so that all other
#' functions work on phased `gen_tibble`s as usual, treating their genotypes
#' as ordinary dosages of the alternate allele. [is_phased()] tests whether a
#' `gen_tibble` is phased, and [show_haplotypes()] returns its haplotypes.
#' Phased genotypes can be read from *VCF* files (with parser "cpp"), in which
#' all individuals have to be diploid and all genotypes phased (with `|`, e.g.
#' `0|1`): any unphased genotype (with `/`, including `0/0` and `./.`) is an
#' error, naming the individual and the locus, a genotype with a missing
#' allele (e.g. `.|.`, `0|.`, or a single `.`) is missing, and a haploid
#' genotype (e.g. `1`, the X of a male) is a homozygote (`1|1`). They can
#' also be created from a matrix of haplotypes, with two rows per individual
#' (the first and second haplotypes of individual `i` are rows `2 * i - 1` and
#' `2 * i`) and one column per locus, containing 0 (reference allele), 1
#' (alternate allele) or `NA` (if either haplotype is missing, the genotype is
#' missing). [gt_merge_vcfs()] and [gt_concat_vcfs()] also read phased *VCF*
#' files with `phased = TRUE`. Functions that write genotypes keep the phase
#' where they can: [gt_as_vcf()] writes phased genotypes (`0|1`), subsetting,
#' [gt_save()], [gt_load()], [gt_order_loci()] and [gt_update_backingfile()]
#' keep phased data phased, and [rbind()][rbind.gen_tbl] keeps the phase when
#' both `gen_tibble`s are phased (it then never swaps or flips alleles), and
#' discards it (with a message) when only one of them is phased. Imputation
#' ([gt_impute_simple()], [gt_impute_xgboost()]) is not available for phased
#' `gen_tibble`s.
#'
#' @note Helper functions for accessing `gen_tibble` object attributes and
#'   checking gen_tibble ploidy can be found in gt_helper_functions.R
#'
#' @param x can be:
#' - a string giving the path to a PLINK BED or PED file. The associated
#'   BIM and FAM files for the BED, or MAP for PED are expected to be in the
#'   same directory and have the same file name.
#' - a string giving the path to a RDS file storing a `bigSNP` object from
#'   the `bigsnpr` package (usually created with [bigsnpr::snp_readBed()])
#' - a string giving the path to a vcf file. Only biallelic SNPs will be
#'   considered.
#' - a string giving the path to a *packedancestry* .geno (or .tgeno) file,
#'   in GENO or TGENO layout (see Details). The associated .ind and .snp files
#'   are expected to be in the same directory and share the same file name
#'   prefix.
#' - a genotype matrix of dosages (0, 1, 2, NA) giving the dosage of the
#'   alternate allele.
#' - with `phased = TRUE`, a matrix of haplotypes (see Details).
#' @param indiv_meta a list, data.frame or tibble with compulsory columns 'id'
#'   and 'population', plus any additional metadata of interest. This is only
#'   used if `x` is a genotype matrix. Otherwise this information is extracted
#'   directly from the files.
#' @param loci a data.frame or tibble, with compulsory columns 'name',
#'   'chromosome', and 'position','genetic_dist', 'allele_ref' and 'allele_alt'.
#'   This is only used if `x` is a genotype matrix. Otherwise this information
#'   is extracted directly from the files. The alleles can be character vectors
#'   or factors; in the `gen_tibble`, they are stored as factors (see
#'   [show_loci()]).
#' @param chunk_size the number of loci or individuals (depending on the format)
#'   processed at a time (currently used if `x` is a vcf with parser "vcfR")
#' @param ... if `x` is the name of a vcf file, additional arguments passed to
#'   [vcfR::read.vcfR()]. Otherwise, unused.
#' @param parser the name of the parser used for *VCF*, either "cpp" to use a
#'   fast C++ parser (the default), or "vcfR" to use the R package `vcfR`. The
#'   latter is slower but more robust; if "cpp" gives an error, try using "vcfR"
#'   in case your
#'   *VCF* has an unusual structure.
#' @param n_cores the number of cores used to read a *VCF* file with
#'   `parser = "cpp"`: the genotypes are parsed in parallel, and a *.vcf.gz*
#'   file compressed with `bgzip` (as most are) is also decompressed in
#'   parallel (other gzipped files are decompressed on a single core); the
#'   genotypes are written to the backing file by one more thread, in the
#'   background. For
#'   a PLINK *.ped* file, the lines are split and the genotypes coded in
#'   parallel, for a PLINK *.bed* file and a *packedancestry* GENO file the
#'   genotypes are decoded in parallel, and for a *packedancestry* TGENO file
#'   they are transposed in parallel. It is ignored for other formats and for
#'   `parser = "vcfR"`.
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param valid_alleles a vector of valid allele values; it defaults to 'A','T',
#'   'C' and 'G'.
#' @param missing_alleles a vector of values in the BIM file/loci dataframe that
#'   indicate a missing value for the allele value (e.g. when we have a
#'   monomorphic locus with only one allele). It defaults to '0' and '.' (the
#'   same as PLINK 1.9).
#' @param backingfile the path, including the file name without extension, for
#'   backing files used to store the data (they will be given a .bk and .RDS
#'   automatically). If `x` is a bigSNP .RDS file, its backing file is copied to
#'   `backingfile`, so that the original files are not modified (if
#'   `backingfile` is left NULL, the copy is saved next to the original, with a
#'   version suffix such as `_v2`). If `x`
#'   is a .BED or a *VCF* file and `backingfile` is left NULL, the backing file
#'   will be saved in the same directory as the bed or vcf file, using the same
#'   file name but with a different file type (.bk rather than .bed or .vcf). If
#'   `x` is a genotype matrix and `backingfile` is NULL, then a temporary file
#'   will be created (but note that R will delete it at the end of the session!)
#' @param allow_duplicates logical. If TRUE, the tibble will allow duplicated
#'   loci (those with genomic coordinate (chromosome + position) or locus name
#'   appearing more than once). If FALSE, an error will be thrown if duplicated
#'   loci are found. These validations run before backing files are saved.
#'   Default is FALSE.
#' @param names_as_int logical. If TRUE, locus names will be
#'   converted to integers. Only used when `x` is a *VCF* file with parser
#'   "cpp", a PLINK *bed* file or a bigSNP *rds* file. Default is FALSE. This
#'   can be useful when working with very large datasets where storing the
#'   names as string can use a large amount of memory. Integer names are the
#'   index of each locus in the *VCF* (or *bim*) file, so they can not be used
#'   to match loci across datasets: [rbind()][rbind.gen_tbl] and
#'   [rbind_dry_run()] always match loci with integer names by chromosome and
#'   position. For *VCF* files, the original names (with the chromosomes and
#'   positions) are written to a sidecar file next to the backing file
#'   (*.loci.tsv*), from which [gt_lookup_loci()] and [gt_restore_loci()] get
#'   them back.
#' @param chromosomes_as_int logical. If TRUE, chromosomes will be stored as
#'   integer codes rather than as a factor. Only used when `x` is a *VCF* file
#'   with parser "cpp". Default is FALSE. This saves memory and time with
#'   many chromosomes (e.g. RAD loci assembled de novo, each its own
#'   "chromosome"). A chromosome whose name is a positive number (after an
#'   optional "chr" or "chromosome" prefix, e.g. "7", "chr7" or "Chr07")
#'   keeps that number as its code, unless an earlier name has the same
#'   number (e.g. "chr1" after "1"); these names, "0", numbers larger than
#'   the largest integer, and other names are numbered after the largest
#'   number, in order of first appearance. The names are written to a sidecar
#'   file
#'   next to the backing file (*.chromosomes.tsv*), from which
#'   [gt_lookup_chromosomes()], [gt_lookup_loci()] and [gt_restore_loci()]
#'   get them back.
#' @param phased logical. If TRUE, the genotypes are stored with their phase,
#'   giving a phased `gen_tibble` of diploid individuals (see Details). Only
#'   available when `x` is a *VCF* file read with parser "cpp", or a matrix of
#'   haplotypes. Default is FALSE (the phase of phased *VCF* files is
#'   ignored).
#' @param quiet if `TRUE`, suppress messages about the files used to store the
#'   data and about missing `sex` information when sex chromosomes (X, Y, Z, W)
#'   are detected.
#' @returns an object of the class `gen_tbl`.
#' @rdname gen_tibble
#' @export
#' @examples
#' \dontshow{
#' data.table::setDTthreads(2)
#' RhpcBLASctl::blas_set_num_threads(2)
#' RhpcBLASctl::omp_set_num_threads(2)
#' }
#' # Create a gen_tibble from a .bed file
#' bed_file <-
#'   system.file("extdata", "lobster", "lobster.bed", package = "tidypopgen")
#' gen_tibble(bed_file,
#'   backingfile = tempfile("lobsters"),
#'   quiet = TRUE
#' )
#'
#' # Create a gen_tibble from a .vcf file
#' vcf_path <-
#'   system.file("extdata", "anolis",
#'     "punctatus_t70_s10_n46_filtered.recode.vcf.gz",
#'     package = "tidypopgen"
#'   )
#' gen_tibble(vcf_path, quiet = TRUE, backingfile = tempfile("anolis_"))
#'
#' # Create a phased gen_tibble from a phased .vcf file
#' phased_vcf <-
#'   system.file("extdata", "phased_example.vcf", package = "tidypopgen")
#' phased_gt <- gen_tibble(phased_vcf,
#'   phased = TRUE,
#'   quiet = TRUE, backingfile = tempfile("phased_")
#' )
#' show_haplotypes(phased_gt)
#'
#' # Create a gen_tibble from a matrix of genotypes:
#' test_indiv_meta <- data.frame(
#'   id = c("a", "b", "c"),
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
#' gen_tibble(
#'   x = test_genotypes,
#'   loci = test_loci,
#'   indiv_meta = test_indiv_meta,
#'   valid_alleles = c("A", "T", "C", "G"),
#'   quiet = TRUE
#' )
#'
gen_tibble <-
  function(x,
           ...,
           valid_alleles = c("A", "T", "C", "G"),
           missing_alleles = c("0", "."),
           backingfile = NULL,
           allow_duplicates = FALSE,
           quiet = FALSE) {
    UseMethod("gen_tibble", x)
  }

###############################################################################
# character method for files
###############################################################################
#' @export
#' @rdname gen_tibble
gen_tibble.character <-
  function(x,
           ...,
           parser = c("cpp", "vcfR"),
           n_cores = tidypopgen_cores(),
           chunk_size = NULL,
           valid_alleles = c("A", "T", "C", "G"),
           missing_alleles = c("0", "."),
           backingfile = NULL,
           allow_duplicates = FALSE,
           names_as_int = FALSE,
           chromosomes_as_int = FALSE,
           phased = FALSE,
           quiet = FALSE) {
    # the number of cores (0 for all the available cores)
    n_cores <- check_n_cores(n_cores)
    # parser for vcf
    parser <- match.arg(parser)
    # check that valid alleles does not contain zero
    if ("0" %in% valid_alleles) {
      stop(paste(
        "'0' cannot be a valid allele",
        "(it is the default missing allele value!)"
      ))
    }

    if (is.null(backingfile)) {
      backingfile <- change_duplicated_file_name(x)
    } else if (!is.null(backingfile)) {
      backingfile <- change_duplicated_file_name(backingfile)
    }


    # test that the string is not empty (or it will break the code later on)
    if (nchar(x) == 0) {
      stop("x should not be an empty string")
    }

    # normalise path
    x <- normalizePath(x, mustWork = FALSE)

    # integer names of loci are only available for some formats
    ext <- tolower(file_ext(x))
    names_as_int_ok <- ext %in% c("bed", "rds") ||
      (ext %in% c("vcf", "gz") && parser == "cpp")
    if (isTRUE(names_as_int) && !names_as_int_ok) {
      stop(
        "names_as_int = TRUE is only available for PLINK bed files, ",
        "bigSNP rds files and VCF files read with parser = 'cpp'"
      )
    }
    if (isTRUE(chromosomes_as_int) &&
          !(ext %in% c("vcf", "gz") && parser == "cpp")) {
      stop(
        "chromosomes_as_int = TRUE is only available for VCF files read ",
        "with parser = 'cpp'"
      )
    }
    if (isTRUE(phased) && !(ext %in% c("vcf", "gz") && parser == "cpp")) {
      stop(
        "phased = TRUE is only available for VCF files read with ",
        "parser = 'cpp' (and for matrices of haplotypes)"
      )
    }

    if ((tolower(file_ext(x)) == "bed") || (tolower(file_ext(x)) == "rds")) {
      rlang::check_dots_empty()
      x_gt <- gen_tibble_bed_rds(
        x = x,
        ...,
        valid_alleles = valid_alleles,
        missing_alleles = missing_alleles,
        backingfile = backingfile,
        allow_duplicates = allow_duplicates,
        names_as_int = names_as_int,
        n_cores = n_cores,
        quiet = quiet
      )
    } else if (
      (tolower(file_ext(x)) == "vcf") || (tolower(file_ext(x)) == "gz")
    ) {
      # note that gen_tibble_vcf generates the files for a bigSNP object, which
      # is then passed back to gen_tibble_bed_rds to create the gen_tibble
      # so, the object returned by gen_tibble_vcf is already the
      # final gen_tibble
      x_gt <- gen_tibble_vcf(
        x = x,
        ...,
        parser = parser,
        chunk_size = chunk_size,
        n_cores = n_cores,
        valid_alleles = valid_alleles,
        missing_alleles = missing_alleles,
        backingfile = backingfile,
        allow_duplicates = allow_duplicates,
        names_as_int = names_as_int,
        chromosomes_as_int = chromosomes_as_int,
        phased = phased,
        quiet = quiet
      )
    } else if (tolower(file_ext(x)) == "ped") {
      x_gt <- gen_tibble_ped(
        x = x,
        ...,
        valid_alleles = valid_alleles,
        missing_alleles = missing_alleles,
        backingfile = backingfile,
        allow_duplicates = allow_duplicates,
        n_cores = n_cores,
        quiet = quiet
      )
    } else if (tolower(file_ext(x)) %in% c("geno", "tgeno")) {
      x_gt <- gen_tibble_packedancestry(
        x = x,
        ...,
        valid_alleles = valid_alleles,
        missing_alleles = missing_alleles,
        backingfile = backingfile,
        allow_duplicates = allow_duplicates,
        n_cores = n_cores,
        quiet = quiet
      )
    } else {
      stop(paste(
        "x should be a valid file path pointing to a either a PLINK .bed",
        "or .ped file, a bigSNP .rds file, a VCF .vcf or",
        ".vcf.gz file, or a packedancestrymap .geno or .tgeno file"
      ))
    }

    # sidecars next to the new backing file are left from older files with
    # the same name (they can not belong to the new data), unless the reader
    # wrote them (VCF files with the cpp parser)
    if (!(tolower(file_ext(x)) %in% c("vcf", "gz") && parser == "cpp")) {
      remove_stale_sidecars(gt_get_file_names(x_gt)[2])
    }

    # check alleles
    if (has_genotypes_without_alleles(x_gt)) {
      # clean up files if we are stopping (dropping the gen_tibble first,
      # so that its backing file can be unmapped, see remove_fbm_files());
      # the sidecars are listed by path, as gt_get_file_names() would list
      # them too (and twice) only when the loci table uses them
      files <- c(
        fbm_file_names(x_gt), loci_sidecar_path(x_gt),
        chromosomes_sidecar_path(x_gt)
      )
      rm(x_gt)
      remove_fbm_files(files)
      stop_genotypes_without_alleles()
    }

    # the readers save the FBM (.rds), so only the gen_tibble is saved
    gt_save_light(x_gt, quiet = quiet) # nolint
    if (!quiet) {
      .gt_message_incomplete_sex(x_gt)
    }
    return(x_gt)
  }


###############################################################################
# matrix method to provide data directly from R
###############################################################################
#' @param ploidy the ploidy of the samples (either a single value, or
#' a vector of values for mixed ploidy). Only used if creating
#' a gen_tibble from a matrix of data; otherwise, ploidy is determined
#' automatically from the data as they are read.
#' @export
#' @rdname gen_tibble
gen_tibble.matrix <- function(
  x,
  indiv_meta,
  loci,
  ...,
  ploidy = 2,
  valid_alleles = c("A", "T", "C", "G"),
  missing_alleles = c("0", "."),
  backingfile = NULL,
  allow_duplicates = FALSE,
  phased = FALSE,
  quiet = FALSE
) {
  rlang::check_dots_empty()
  # a matrix of haplotypes (see R/phased_genotypes.R)
  if (isTRUE(phased)) {
    return(gen_tibble_haplotypes(x,
      indiv_meta = indiv_meta, loci = loci, ploidy = ploidy,
      valid_alleles = valid_alleles, missing_alleles = missing_alleles,
      backingfile = backingfile, allow_duplicates = allow_duplicates,
      quiet = quiet
    ))
  }

  # check that valid alleles does not contain zero
  if ("0" %in% valid_alleles) {
    stop(paste(
      "'0' cannot be a valid allele",
      "(it is the default missing allele value!)"
    ))
  }

  if (!is.numeric(ploidy) || length(ploidy) == 0L) {
    stop(
      "'ploidy' must be a positive integer or a vector of positive integers"
    )
  }
  if (anyNA(ploidy)) {
    stop("'ploidy' can not contain NAs")
  }
  if (length(ploidy) > 1L) {
    # check that there is a ploidy value for each individual
    if (length(ploidy) != nrow(x)) {
      stop(
        "'ploidy' should be a single value or a vector with one value ",
        "per individual (row of 'x')"
      )
    }
    # check all values are finite positive integers
    if (any(!is.finite(ploidy) | ploidy <= 0 | ploidy != round(ploidy))) {
      stop(
        "the vector of individual ploidies ('ploidy') must contain ",
        "positive integers"
      )
    }
    fbm_ploidy <- ploidy
    max_ploidy <- max(fbm_ploidy)
  } else {
    if ((ploidy == 0) || (ploidy == -2)) {
      stop(
        "'ploidy' 0 (mixed ploidy) or -2 (pseudohaploids) ",
        "require a vector of individual ploidies"
      )
    }
    if (!is.finite(ploidy) || ploidy <= 0 || ploidy != round(ploidy)) {
      stop("'ploidy' must be a positive integer")
    }
    max_ploidy <- ploidy
    fbm_ploidy <- rep(max_ploidy, nrow(x))
  }
  if (max_ploidy > 254) {
    stop("ploidy larger than 254 is not supported")
  }

  loci <- validate_loci(loci,
    check_alphabet = TRUE,
    check_duplicates = TRUE,
    allow_duplicates = allow_duplicates,
    harmonise_loci = TRUE,
    valid_alleles = valid_alleles,
    missing_alleles = missing_alleles
  )
  indiv_meta <- validate_indiv_meta(indiv_meta)

  # validate x (the genotypes)
  # check that x (the genotypes) is numeric matrix
  if (inherits(x, "data.frame")) {
    x <- as.matrix(x)
  }
  if (!(is.matrix(x) && is.numeric(x))) {
    stop("'x' is not a numeric matrix of integers")
  }
  # check that dosages are non-negative integers, within each ploidy (in a
  # single pass in C++, which does not create temporary matrices as large as
  # x)
  dosage_check <- check_dosage_matrix_cpp(x,
    ploidy = as.numeric(fbm_ploidy),
    check_integer = TRUE
  )
  if (dosage_check == 1) {
    stop("'x' should only contain non-negative integer dosages (or NA)")
  }
  if (dosage_check == 2) {
    stop(
      "'x' contains dosages greater than the ploidy of the individual ",
      "(see 'ploidy')"
    )
  }

  # check dimensions
  if (ncol(x) != nrow(loci)) {
    stop(paste(
      "there is a mismatch between the number of loci in the",
      "genotype table x and in the loci table"
    ))
  }
  if (nrow(x) != nrow(indiv_meta)) {
    stop(paste(
      "there is a mismatch between the number of individuals in the",
      "genotype table x and in the indiv_meta table"
    ))
  }

  if (!is.null(backingfile)) {
    backingfile <- change_duplicated_file_name(backingfile)
  }

  fbm_obj <- gt_write_fbm_from_dfs(
    genotypes = x,
    backingfile = backingfile,
    max_ploidy = max_ploidy
  )

  fbm_path <- bigstatsr::sub_bk(fbm_obj$backingfile, ".rds")

  indiv_id <- indiv_meta$id

  indiv_meta <- as.list(indiv_meta)

  indiv_meta$genotypes <- new_vctrs_bigsnp(
    fbm_obj,
    fbm_file = fbm_path,
    loci = loci,
    indiv_id = indiv_id,
    ploidy = max_ploidy,
    fbm_ploidy = fbm_ploidy
  )

  new_gen_tbl <- tibble::new_tibble(
    indiv_meta,
    class = "gen_tbl"
  )

  # check alleles
  if (has_genotypes_without_alleles(new_gen_tbl)) {
    # clean up files if we are stopping (dropping every object holding the
    # FBM first, so that its backing file can be unmapped, see
    # remove_fbm_files())
    files <- gt_get_file_names(new_gen_tbl)
    rm(new_gen_tbl, indiv_meta, fbm_obj)
    remove_fbm_files(files)
    stop_genotypes_without_alleles()
  }

  gt_save(new_gen_tbl, quiet = quiet) # nolint
  if (!quiet) {
    .gt_message_incomplete_sex(new_gen_tbl)
  }
  return(new_gen_tbl)
}


################################################################################
## vctrs_bigSNP class to store the genotype info in a gen_tibble
################################################################################

#' create a vctrs_bigSNP
#' @param fbm_obj the FBM object (bigstatsr::FBM.code256)
#' @param fbm_file the rds file associated with the FBM object
#' @param loci a tibble of loci (needs to be validated first with
#'   `validate_loci`)
#' @param indiv_id a vector of individual ids (from indiv_meta)
#' @param ploidy the ploidy of the samples, a single value.
#' @param fbm_ploidy a vector of ploidies for each individual in the fbm object
#'   (note that this is for the full FBM, not just the tibble)
#' @returns a vctrs_bigSNP object
#' @keywords internal
#' @noRd
new_vctrs_bigsnp <- function(fbm_obj, fbm_file, loci, indiv_id, ploidy = 2,
                             fbm_ploidy = NULL) {
  # check that indiv_id is the same length as the nrow of fmb_obj
  if (length(indiv_id) != nrow(fbm_obj)) {
    stop(paste(
      "'indiv_id' should be the same length as the number of rows",
      "in the fbm_obj"
    ))
  }
  # check that nrow(loci) is ncol(fbm_obj)
  if (nrow(loci) != ncol(fbm_obj)) {
    stop(paste(
      "'loci' should have the same number of rows as the number of",
      "columns in the fbm_obj"
    ))
  }

  if (ploidy != -2) {
    if (length(unique(fbm_ploidy)) > 1) {
      max_ploidy <- 0
    } else {
      max_ploidy <- max(fbm_ploidy)
    }
  } else {
    max_ploidy <- -2
  }

  # alleles are factors with canonical levels (see R/loci_alleles.R); loci
  # tables from validate_loci() already have them, and are not copied
  loci <- loci_alleles_as_factors(loci)
  # add (or reset) the big_index column at position 1 without dplyr::mutate
  n_loci <- nrow(loci)
  other_cols <- setdiff(names(loci), "big_index")
  loci <- tibble::new_tibble(
    c(list(big_index = seq_len(n_loci)), unclass(loci)[other_cols]),
    nrow = n_loci
  )

  new_vectr <- vctrs::new_vctr(
    seq_along(indiv_id),
    fbm = fbm_obj,
    fbm_file = fbm_file,
    # TODO make sure this does not take too long
    fbm_md5sum = tools::md5sum(fbm_file),
    loci = loci,
    names = indiv_id,
    ploidy = max_ploidy,
    class = "vctrs_bigSNP"
  )
  new_vectr <- .gt_set_fbm_ploidy(new_vectr, fbm_ploidy)
  .refresh_autosomes_only(new_vectr)
}

# set the per-row ploidies ("fbm_ploidy", for all the rows of the FBM) of a
# vctrs_bigSNP, and "fbm_ploidy_single": whether they are all the same. A
# single-ploidy FBM can not give a stale ploidy label, so vec_restore() skips
# the refresh of the label for such data (the standard diploid case), at no
# cost (see .gt_refresh_ploidy()). Always set "fbm_ploidy" with this
# function, so that the two attributes agree; gt_load() adds
# "fbm_ploidy_single" to objects saved before it existed.
# @param x a vctrs_bigSNP
# @param fbm_ploidy the ploidy of each row of the FBM (or NULL)
# @returns x with the two attributes
# @keywords internal
# @noRd
.gt_set_fbm_ploidy <- function(x, fbm_ploidy) {
  attr(x, "fbm_ploidy") <- fbm_ploidy
  attr(x, "fbm_ploidy_single") <- .gt_is_single_ploidy(fbm_ploidy)
  x
}

# whether all the per-row ploidies of an FBM are the same (also with none)
.gt_is_single_ploidy <- function(fbm_ploidy) {
  length(fbm_ploidy) == 0 || isTRUE(all(fbm_ploidy == fbm_ploidy[1]))
}

#' @export
summary.vctrs_bigSNP <- function(object, ...) {
  summary(rep("bigSNP-genotypes", length(object)))
}

# vctrs methods that keep the ploidy label of a vctrs_bigSNP up to date ------
#
# The data of a vctrs_bigSNP are the rows of the FBM that it holds, and its
# attributes (the FBM, the loci, the per-row ploidies in "fbm_ploidy", ...)
# are shared by all its subsets, except the top-level label "ploidy", which
# describes the individuals held (see show_ploidy()).

# vctrs rebuilds the column with vec_restore() whenever individuals are
# subset (`[`, filter(), slice(), arrange(), group_split(), the subsets of
# grouped computations, vctrs::vec_slice(), ...), combined
# (vctrs::vec_c(), dplyr::bind_rows(), tidyr::unnest()) or assigned
# (vctrs::vec_assign()): after the default method has copied the attributes
# of `to`, the ploidy label is refreshed from the individuals that the
# column now holds (e.g. a mixed-ploidy label becomes 2 for a subset of
# diploids)
#' @exportS3Method vctrs::vec_restore
#' @noRd
vec_restore.vctrs_bigSNP <- function(x, to, ...) {
  # what the methods for vctrs_vctr do (vctrs:::vec_restore.vctrs_vctr() and
  # the default method), written out because this runs on every subset, and
  # NextMethod() would cost more than the restore itself: `x` (the rows) gets
  # all the attributes of `to`, but keeps its own names
  if (typeof(x) != typeof(to)) {
    # (the method of vctrs_vctr gives the error)
    return(NextMethod())
  }
  attrs <- attributes(to)
  attrs[["names"]] <- names(x)
  attributes(x) <- attrs
  # a single-ploidy FBM (the standard diploid case) can not give a stale
  # label: nothing else to do
  if (isTRUE(attrs[["fbm_ploidy_single"]])) {
    return(x)
  }
  # otherwise, refresh the ploidy label from the individuals held
  .gt_refresh_ploidy(x)
}

# the common ploidy label of two vctrs_bigSNP of the same FBM, whose labels
# can differ because each was refreshed from the individuals it holds (see
# .gt_refresh_ploidy()), or NULL if they can not be combined. The common
# label must describe all the individuals of both, before
# .gt_refresh_ploidy() refines it from the individuals of the combination:
# - equal labels are kept;
# - diploid (2) and pseudohaploid (-2) give pseudohaploid (-2);
# - other different labels (e.g. 2 and 4, or 0 and 2) give mixed (0);
# - pseudohaploid with any label other than 2 gives NULL: pseudohaploids
#   are only set in diploid data, so such labels can only come from the same
#   FBM if gt_pseudohaploid() was used on the diploids of mixed-ploidy data,
#   and gt_pseudohaploid() then gives its result its own "fbm_ploidy", which
#   makes the two vctrs_bigSNP different types anyway.
# @param x_ploidy,y_ploidy the "ploidy" attributes of the two vctrs_bigSNP
# @returns the common label, or NULL
# @keywords internal
# @noRd
.gt_common_ploidy <- function(x_ploidy, y_ploidy) {
  # a missing label can not be combined with anything
  if (length(x_ploidy) != 1 || length(y_ploidy) != 1) {
    return(NULL)
  }
  if (x_ploidy == y_ploidy) {
    return(x_ploidy)
  }
  if (x_ploidy %in% c(2, -2) && y_ploidy %in% c(2, -2)) {
    return(-2)
  }
  if (x_ploidy != -2 && y_ploidy != -2) {
    return(0)
  }
  NULL
}

# the common type of two vctrs_bigSNP (e.g. in vctrs::vec_c(),
# dplyr::bind_rows() or tidyr::unnest()): the same vctrs_bigSNP whatever the
# individuals each holds, with the common ploidy label. Without this method,
# vctrs would refuse to combine two subsets of the same gen_tibble whose
# labels were refreshed to different values (e.g. its diploids and its
# tetraploids)
#' @exportS3Method vctrs::vec_ptype2
#' @noRd
vec_ptype2.vctrs_bigSNP.vctrs_bigSNP <- function(x, y, ...) {
  common_ploidy <- .gt_common_ploidy(attr(x, "ploidy"), attr(y, "ploidy"))
  if (!is.null(common_ploidy)) {
    # give both the common label (on their prototypes, without individuals,
    # so that the data are not copied)
    x <- vctrs::vec_ptype(x)
    y <- vctrs::vec_ptype(y)
    attr(x, "ploidy") <- common_ploidy
    attr(y, "ploidy") <- common_ploidy
    # normalize the cached autosomes_only flag so objects saved before it
    # existed (or with/without the flag) combine cleanly whenever their loci
    # and chr_types match
    ao <- if (
      isTRUE(attr(x, "autosomes_only")) || isTRUE(attr(y, "autosomes_only"))
    ) {
      TRUE
    } else {
      NULL
    }
    attr(x, "autosomes_only") <- ao
    attr(y, "autosomes_only") <- ao
  }
  # the default method checks that all the other attributes (the FBM, the
  # loci, ...) are identical, and refuses to combine them otherwise
  vctrs::vec_default_ptype2(x, y, ...)
}

# casting a vctrs_bigSNP to another of the same FBM (e.g. to their common
# type in vctrs::vec_c(), or to the type of a column in dplyr::rows_append()
# or in assignments): the individuals, and so their label, are unchanged,
# whatever the label of `to`. The combination that follows gets the label of
# all the individuals (vec_ptype2() above, then vec_restore()), and so do
# assignments with `[<-` and `[[<-` (see below). The cast is refused, as by
# the default method, if the two labels can not be combined, or if the other
# attributes differ (a different FBM, other loci, ...).
# Pseudohaploid genotypes (label -2) can not be cast to genotypes with
# another label: vctrs::vec_assign() (used by dplyr::rows_update(),
# dplyr::rows_upsert(), and `x[i, ] <- y` on a tibble) and combinations with
# a given prototype (e.g. vctrs::vec_c(.ptype =), dplyr::if_else(ptype =))
# rebuild the result with the label of `to`, and the pseudohaploids would
# then be taken as haploids (individuals of ploidy 1, whose dosages are 0 or
# 1, while those of pseudohaploids are 0 or 2), giving wrong allele
# frequencies. The error names the ways that flag the result as
# pseudohaploid. Pseudohaploid genotypes without individuals (no rows, or
# only missing rows) are cast, as they add no pseudohaploid.
#' @exportS3Method vctrs::vec_cast
#' @noRd
vec_cast.vctrs_bigSNP.vctrs_bigSNP <- function(x, to, ...) {
  x_ploidy <- attr(x, "ploidy")
  to_ploidy <- attr(to, "ploidy")
  if (!is.null(.gt_common_ploidy(x_ploidy, to_ploidy))) {
    # check all the other attributes with the default method (which returns
    # `x` if they are identical to those of `to`)
    attr(x, "ploidy") <- to_ploidy
    attr(x, "autosomes_only") <- attr(to, "autosomes_only")
    out <- vctrs::vec_default_cast(x, to, ...)
    # (values without individuals, e.g. no rows, or only the missing rows
    # added by a join, bring no pseudohaploid)
    if (x_ploidy == -2 && to_ploidy != -2 && !all(is.na(unclass(x)))) {
      stop_cast_pseudohaploid()
    }
    # and keep the label of the individuals of x
    attr(out, "ploidy") <- x_ploidy
    return(out)
  }
  vctrs::vec_default_cast(x, to, ...)
}

# the error of vec_cast.vctrs_bigSNP.vctrs_bigSNP() for pseudohaploid
# genotypes cast to genotypes that are not pseudohaploid
stop_cast_pseudohaploid <- function() {
  stop(
    "pseudohaploid genotypes can not be cast to genotypes that are not ",
    "pseudohaploid (their ploidy label would be wrong, and they would be ",
    "taken as haploids): combine them with dplyr::bind_rows() or rbind(), ",
    "or assign them with `[<-` on the genotypes column (e.g. ",
    "x$genotypes[i] <- y$genotypes), which flag the result as pseudohaploid; ",
    "functions that cast their second argument to the type of the first ",
    "(e.g. dplyr::rows_append()) work with the pseudohaploid data first, and ",
    "steps can be done in another order (e.g. dplyr::rows_insert() before ",
    "dplyr::rows_update(), when the update would remove the last ",
    "pseudohaploid)",
    call. = FALSE
  )
}

# the ploidy label of a vctrs_bigSNP with label `x_ploidy` after `value` is
# assigned to some of its elements (with `[<-` or `[[<-`): a label that
# describes both its individuals and those of `value` (see
# .gt_common_ploidy()), which .gt_refresh_ploidy() then refines from the
# individuals it holds after the assignment. Values that are not a
# vctrs_bigSNP (e.g. NA) bring no labelled individuals, so the label of the
# column is kept: .gt_refresh_ploidy() then refines it for mixed and
# pseudohaploid FBMs (e.g. 2 once NA replaces the tetraploids of mixed data,
# or the pseudohaploids), while it returns at once for single-ploidy FBMs,
# whose label is then still right
# @param x_ploidy the "ploidy" attribute of the vctrs_bigSNP assigned to
# @param value the value assigned
# @returns the label, or `x_ploidy` if the labels can not be combined (the
#   cast of value then fails)
# @keywords internal
# @noRd
.gt_assigned_ploidy <- function(x_ploidy, value) {
  if (length(x_ploidy) != 1) {
    return(x_ploidy)
  }
  if (inherits(value, "vctrs_bigSNP")) {
    common_ploidy <- .gt_common_ploidy(x_ploidy, attr(value, "ploidy"))
    if (is.null(common_ploidy)) {
      return(x_ploidy)
    }
    return(common_ploidy)
  }
  x_ploidy
}

# assigning to some elements of a vctrs_bigSNP (e.g.
# `x$genotypes[3:4] <- x$genotypes[1:2]`, or the assignments made by base
# rbind() and unsplit() of data frames): the methods of vctrs_vctr cast the
# value and assign it without vec_restore(), keeping the label of `x`, so the
# label is set here to one that describes the individuals of both, and then
# refined from the individuals held after the assignment
#' @export
#' @noRd
`[<-.vctrs_bigSNP` <- function(x, i, value) {
  # give x the label of both (before value is cast to the type of x, so that
  # pseudohaploids can be assigned to genotypes that are not pseudohaploid)
  new_ploidy <- .gt_assigned_ploidy(attr(x, "ploidy"), value)
  if (!is.null(new_ploidy)) {
    attr(x, "ploidy") <- new_ploidy
  }
  # cast value and assign it (the method of vctrs_vctr)
  out <- NextMethod()
  .gt_refresh_ploidy(out)
}

#' @export
#' @noRd
`[[<-.vctrs_bigSNP` <- function(x, ..., value) {
  # give x the label of both (see `[<-.vctrs_bigSNP`)
  new_ploidy <- .gt_assigned_ploidy(attr(x, "ploidy"), value)
  if (!is.null(new_ploidy)) {
    attr(x, "ploidy") <- new_ploidy
  }
  # cast value and assign it (the method of vctrs_vctr)
  out <- NextMethod()
  .gt_refresh_ploidy(out)
}

################################################################################

#' Test if a tibble is really `gen_tibble`
#'
#' Some `dplyr` operations strip the subclass from the tibble. This function
#' is used to check if the tibble is, in reality, still of class `gen_tbl`
#' @param .x the tibble
#' @returns the gen_tibble, invisibly
#' @keywords internal
#' @noRd
stopifnot_gen_tibble <- function(.x) {
  if (!"genotypes" %in% names(.x)) {
    stop("not a gen_tibble, 'genotypes' column is missing")
  }
  if (!inherits(.x$genotypes, "vctrs_bigSNP")) {
    stop("not a gen_tibble, the genotypes column is not of class vctrs_bigSNP")
  }
  return(invisible(.x))
}

# a tibble with a genotypes column, whose class determines the method used
# (vctrs_bigSNP for a gen_tibble; other packages register their own classes
# with genotypes_tbl_class())
stopifnot_has_genotypes <- function(.x) {
  if (!"genotypes" %in% names(.x)) {
    stop("not a gen_tibble, 'genotypes' column is missing")
  }
  if (is.null(genotypes_tbl_class(.x$genotypes))) {
    stop("not a gen_tibble, the genotypes column is not of class vctrs_bigSNP")
  }
  return(invisible(.x))
}

# print method
#' @export
tbl_sum.gen_tbl <- function(x, ...) {
  c(
    "A gen_tibble" = paste(count_loci(x), " loci"),
    NextMethod()
  )
}


# whether a gen_tibble has loci whose reference and alternate alleles are both
# missing (NA), but with genotypes that are not all missing, which the readers
# of files do not allow (the caller then removes the files of the gen_tibble,
# and stops with stop_genotypes_without_alleles()). If such loci only have
# missing genotypes, it gives a warning (and returns FALSE)
has_genotypes_without_alleles <- function(x_gt) {
  loci <- show_loci(x_gt)
  doubles <- which(is.na(loci$allele_ref) & is.na(loci$allele_alt))
  if (length(doubles) == 0) {
    return(FALSE)
  }
  n_indiv <- nrow(x_gt)
  n_na <- if (n_indiv == 0L) {
    integer(length(doubles))
  } else {
    .loci_n_missing(
      .gt_get_fbm(x_gt),
      rows = .gt_fbm_rows(x_gt),
      cols = loci$big_index[doubles],
      n_cores = 1L
    )
  }
  if (any(n_na < n_indiv)) {
    return(TRUE)
  }
  warning(
    "Your data contain loci with no genotypes or allele ",
    "information. Use loci_missingness() to identify them ",
    "and select_loci() to remove them."
  )
  FALSE
}

# (the error is reported as coming from the caller, e.g. gen_tibble())
stop_genotypes_without_alleles <- function() {
  stop(simpleError(
    paste(
      "Some loci are missing both reference and alternate alleles.",
      "Genotypes are not missing at these loci.",
      "Please check the loci and genotype data."
    ),
    call = sys.call(-1)
  ))
}

# function to check the allele alphabet
check_allele_alphabet <- function(
  x,
  valid_alleles = c("A", "T", "C", "G"),
  missing_alleles = c("0", ".")
) {
  # 0 is always considered as a missing value (see harmonise_missing_values)
  missing_alleles <- union(missing_alleles, "0")
  allowed_alleles <- as.character(c(valid_alleles, missing_alleles, NA))
  # all_in_cpp(x, table) is all(x %in% table), in a single pass that does not
  # allocate vectors as long as the loci table; for factor alleles, only the
  # levels in use are checked
  all_allowed <- function(alleles) {
    if (is.factor(alleles)) {
      all(.alleles_used(alleles) %in% allowed_alleles)
    } else {
      all_in_cpp(as.character(alleles), allowed_alleles)
    }
  }
  if (!all_allowed(x$allele_ref) || !all_allowed(x$allele_alt)) {
    found <- function(alleles) {
      if (is.factor(alleles)) {
        values <- .alleles_used(alleles)
        if (anyNA(alleles)) values <- c(values, NA)
        values
      } else {
        unique(alleles)
      }
    }
    stop(
      "valid alleles are ",
      paste(c(valid_alleles, missing_alleles), collapse = " "),
      " but ",
      paste(
        # the same as unique(c(allele_ref, allele_alt)), without
        # concatenating the two columns
        unique(c(
          found(x$allele_ref),
          found(x$allele_alt)
        )),
        collapse = " "
      ),
      " were found."
    )
  }
}

# set all missing values to NA
# loci_info is usually from show_loci()
harmonise_missing_values <- function(loci_info, missing_alleles = c("0", ".")) {
  # 0 is always considered as a missing value
  if (!"0" %in% missing_alleles) {
    missing_alleles <- c(missing_alleles, "0")
  }
  # factor alleles (see R/loci_alleles.R): the missing alleles are dropped
  # from the levels, recoding both columns at once
  if (is.factor(loci_info$allele_ref) || is.factor(loci_info$allele_alt)) {
    return(loci_alleles_as_factors(loci_info, missing = missing_alleles))
  }
  for (allele_col in c("allele_ref", "allele_alt")) {
    # which_in_cpp(x, table) is which(x %in% table), in a single pass that
    # does not allocate vectors as long as the loci table; we only modify the
    # column if it has missing alleles, as modifying it copies the whole column
    is_missing <- which_in_cpp(
      as.character(loci_info[[allele_col]]),
      as.character(missing_alleles)
    )
    if (length(is_missing) > 0) {
      loci_info[[allele_col]][is_missing] <- NA
    }
  }
  return(loci_info)
}


# replace the extension `ext` of a file (matched ignoring case) with
# `new_ext`; if that file does not exist, but one with an upper case `new_ext`
# does, the latter is returned
sub_ext_ignore_case <- function(file, ext, new_ext) {
  ext_pattern <- paste0("\\.", ext, "$")
  new_file <- sub(ext_pattern, new_ext, file, ignore.case = TRUE)
  upper_file <- sub(ext_pattern, toupper(new_ext), file, ignore.case = TRUE)
  if (!file.exists(new_file) && file.exists(upper_file)) {
    new_file <- upper_file
  }
  new_file
}

# remove the files (.rds and .bk) of a gen_tibble that is being discarded.
# An FBM keeps its backing file memory-mapped until it is garbage collected,
# and Windows cannot delete a mapped file, so the caller must first drop
# every object referring to the FBM; we then garbage collect (which unmaps
# the backing file) before removing the files
remove_fbm_files <- function(files) {
  gc()
  files <- files[file.exists(files)]
  file.remove(files)
  invisible(NULL)
}

# check for existing .bk files
change_duplicated_file_name <- function(file) {
  # remove the extensions of backing files and of input files (other dots in
  # the file name are kept)
  file <- sub(
    "\\.(bk|rds|gt|bed|ped|geno|tgeno|vcf\\.gz|vcf|gz)$",
    "",
    file,
    ignore.case = TRUE
  )

  bk <- paste0(file, ".bk")
  rds <- paste0(file, ".rds")

  if (file.exists(bk) || file.exists(rds)) {
    version <- 2
    # extract the base name and version number
    base_name_pattern <- "^(.*)_v(\\d+)$"
    # check for any matches
    matches <- regmatches(
      basename(file),
      regexec(base_name_pattern, basename(file))
    )

    if (length(matches[[1]]) > 0) {
      # Extract base name without version and current version number
      base_name <- matches[[1]][2] # Part before "_v<number>"
      # extract current version number
      current_version <- as.numeric(matches[[1]][3]) # nolint
    } else {
      base_name <- basename(file) # Use the full name if there's no "_v" suffix
      current_version <- 1
    }

    # (perl = TRUE, as the escapes within the brackets need it)
    escaped_base <- gsub("([.^$|()*+?{}\\[\\]\\\\])", "\\\\\\1", base_name,
      perl = TRUE
    )
    version_pattern <- paste0("^", escaped_base, "_v(\\d+)\\.(bk|rds)$")
    # read files to check for existing versions (.bk or .rds)
    existing_files <- list.files(
      dirname(bk),
      pattern = version_pattern
    )

    if (length(existing_files) > 0) {
      versions <- sub(version_pattern, "\\1", existing_files)
      versions <- as.numeric(versions)
      if (!any(is.na(versions))) {
        version <- max(c(current_version, versions)) + 1
      }
    }
    # create new file path
    new_file <- file.path(dirname(file), paste0(base_name, "_v", version))

    return(new_file)
  }
  return(file) # nolint
}

# adding a chr_int column
cast_chromosome_to_int <- function(chromosome) {
  # if chromosome is a factor, cast its levels rather than each locus (a
  # factor has few levels, but it can have tens of millions of elements); we
  # keep the levels to order non-numeric chromosomes
  chr_levels <- NULL
  level_codes <- NULL
  if (is.factor(chromosome)) {
    chr_levels <- levels(chromosome)
    level_codes <- as.integer(chromosome)
    # only cast the levels that are used, which are exactly the values found
    # in the data (unused levels would change the largest numeric chromosome)
    used_levels <- tabulate(level_codes, nbins = length(chr_levels)) > 0
    chromosome <- chr_levels[used_levels]
  }
  # if chromosome is a character, then cast it to integer
  if (is.character(chromosome)) {
    # attempt to strip chr from the chromosome
    strip_chr <- function(x) {
      # only names starting with "c" or "C" can be stripped, so the (slow)
      # regular expression is only applied to them: with millions of
      # chromosomes (e.g. RAD loci), gsub() on all of them takes seconds
      maybe_chr <- which(startsWith(x, "c") | startsWith(x, "C"))
      if (length(maybe_chr) > 0) {
        x[maybe_chr] <- gsub("^(chromosome_|chr_|chromosome|chr)", "",
          x[maybe_chr],
          ignore.case = TRUE
        )
      }
      x
    }
    chromosome <- strip_chr(chromosome)
    # numeric names keep their own value (PCRE is several times faster than
    # the default engine here; "\\z" is the very end of the string, as "$" is
    # for the default engine, whereas "$" in PCRE also matches before a final
    # newline)
    is_numeric <- grepl("^[0-9]+\\z", chromosome, perl = TRUE)
    chr_int <- rep(NA_integer_, length(chromosome))
    chr_int[is_numeric] <- as.integer(chromosome[is_numeric])
    # other names are coded above the largest numeric value, in order of first
    # appearance (or in the order of the levels for a factor)
    is_other <- !is_numeric & !is.na(chromosome)
    if (any(is_other)) {
      other <- chromosome[is_other]
      if (is.null(chr_levels) || all(used_levels)) {
        # the code of each name is the rank of its first appearance (for a
        # factor whose levels are all used, this is their order), as with
        # match(other, unique(other)), but with a single hash table: the
        # first occurrence of each name, and a running count of new names
        first <- match(other, other)
        other_codes <- cumsum(first == seq_along(first))[first]
      } else {
        # with unused levels, the order of the levels (all of them) is kept
        other_names <- intersect(strip_chr(chr_levels), other)
        other_codes <- match(other, other_names)
      }
      chr_int[is_other] <- max(c(0L, chr_int[is_numeric]), na.rm = TRUE) +
        other_codes
    }
    chromosome <- chr_int
  }
  # for a factor, map each locus to the integer of its level
  if (!is.null(level_codes)) {
    levels_int <- rep(NA_integer_, length(chr_levels))
    levels_int[used_levels] <- chromosome
    chromosome <- levels_int[level_codes]
  }
  if (is.numeric(chromosome)) {
    chromosome <- as.integer(chromosome)
  }
  if (is.integer(chromosome)) {
    return(chromosome) # nolint
  } else {
    stop("Chromosome column should be integer, character, or factor")
  }
}
