#' Types of chromosomes: autosomes, sex chromosomes and mtDNA
#'
#' The loci of a `gen_tibble` are on autosomes, on sex chromosomes (X and Y
#' in XY systems, Z and W in ZW systems), on their pseudo-autosomal regions
#' (PAR), or on the mitochondrial genome (MT, which can also be used for the
#' genomes of other organelles, e.g. chloroplasts).
#' `gt_set_chromosome_types()` declares the type of chromosomes that can not be
#' recognised from their names (e.g. the numeric codes of PLINK), and the
#' pseudo-autosomal regions of the X chromosome.
#' `gt_chromosome_types()` lists the chromosomes with their type, and
#' `loci_chromosome_types()` gives the type of each locus (e.g. to select the
#' autosomal loci with [select_loci_if()]).
#'
#' @details Chromosomes are recognised from their names, regardless of case
#'   and of a prefix "chr", "chr_", "chromosome" or "chromosome_" (e.g. "X",
#'   "chrX" or "chromosome_x"): "X", "Y", "Z" and "W" are sex chromosomes;
#'   "XY", "PAR", "PAR1" and "PAR2" are pseudo-autosomal regions; and "MT",
#'   "M" and "0M" are the mitochondrial genome. All other chromosomes are
#'   autosomes. Numbers are never recognised, as their meaning depends on the
#'   species (PLINK codes the human X as 23, but chromosome 23 is an autosome
#'   in a dog): declare them with `types` or `chr_set`.
#'
#'   The types declared with `gt_set_chromosome_types()` are kept with the
#'   `gen_tibble` (they are saved by [gt_save()]); each call replaces the
#'   previous declaration, and a call without `types`, `chr_set` and `par`
#'   removes it. A declaration can also bring a recognised chromosome back
#'   among the autosomes (e.g. `types = c(X = "autosome")`).
#'
#'   Functions that pool loci and assume that they are on diploid autosomes
#'   only use the autosomal loci and the pseudo-autosomal regions, and say how
#'   many loci they left out: the individual statistics [indiv_het_obs()],
#'   [indiv_inbreeding()], [indiv_missingness()] (by default; pass
#'   `sex_chromosomes = TRUE` to include sex chromosomes and mtDNA with
#'   sex-specific eligibility), and [qc_report_indiv()]; the pairwise
#'   statistics [pairwise_king()], [pairwise_ibs()], [pairwise_dist()],
#'   [pairwise_allele_sharing()] and [pairwise_grm()]; [gt_pca()] (and the
#'   deprecated `gt_pca_*SVD()`) and [gt_pcadapt()]; [gt_extract_f2()],
#'   [gt_admixture()] and [gt_snmf()]; [windows_indiv_roh()] (by default; pass
#'   `sex_chromosomes = TRUE` to include homogametic X/Z runs); and the
#'   population statistics ([pop_fst()], [pop_fis()], [pop_het_obs()],
#'   [pop_het_exp()], [pop_gene_div()] and [pop_global_stats()]). The
#'   allele-count population statistics ([pairwise_pop_fst()] with
#'   `method = "Hudson"`, [nwise_pop_pbs()] with `fst_method = "Hudson"`,
#'   [pop_tajimas_d()], the site frequency spectra [pop_sfs()],
#'   [pop_sfs_preview()], [pairwise_pop_sfs()], [nwise_pop_sfs()],
#'   [bootstrap_pop_sfs()], and their `windows_*()` and `jackknife_*()`
#'   versions) also default to autosomal (and PAR) loci when autosomes are
#'   present so distinct effective-population-size classes are not pooled,
#'   but run with sex-specific / haploid ploidy on any single-class subset
#'   (X, Z, Y, W or MT); [windows_pairwise_pop_fst()],
#'   [windows_nwise_pop_pbs()] and [windows_pop_tajimas_d()] also accept
#'   `sex_chromosomes = TRUE` to scan all chromosomes in one call.
#'   [gt_pseudohaploid()] also tests autosomal loci.
#'   [loci_alt_freq()], [loci_maf()], [loci_missingness()], [loci_pi()],
#'   [loci_hwe()] (Graffelman & Weir exact test on X/Z; `NA` on Y/W/MT),
#'   [qc_report_loci()], [gt_impute_simple()] and [gt_impute_xgboost()] use
#'   sex-specific ploidy on X, Y, Z and W (ignoring individuals with unknown
#'   sex, with a message; see [indiv_sex_check()]) and haploid ploidy on MT
#'   (see their help pages). When sex chromosomes (X, Y, Z or W) are present
#'   and `sex` is missing or incomplete, `gt_set_chromosome_types()` and
#'   [gen_tibble()] (unless `quiet = TRUE`) emit an informative message.
#'   [loci_ld_prune()] and [loci_ld_clump()] are sex-aware on X, Y, Z, W and
#'   MT (coding hemizygous genotypes as haploid, with heterozygous calls as
#'   missing, and excluding unknown-sex individuals on sex chromosomes). To
#'   include a
#'   sex chromosome or the mitochondrial genome in the analyses that use
#'   autosomes only, or to treat them as autosomes in frequency, missingness,
#'   diversity and HWE calculations, declare them as autosomes.
#'
#'   PLINK codes chromosomes with numbers: with n autosomes, X is n+1, Y is
#'   n+2, the pseudo-autosomal region of X ("XY") is n+3, and MT is n+4 (23
#'   to 26 in humans, as set by `--chr-set n`). `chr_set = n` declares those
#'   codes; `chr_set = "human"` is `chr_set = 22`, plus the codes of
#'   EIGENSOFT for the mitochondrial genome (90) and XY (91).
#'
#'   PLINK's `--split-x` moves the loci of the pseudo-autosomal regions of
#'   the human X chromosome to the chromosome "XY", using the boundaries of a
#'   build of the human genome: a locus on X is in a pseudo-autosomal region
#'   if its position is at most the last position of PAR1, or at least the
#'   first position of PAR2. `par` gives the type "PAR" to those loci without
#'   changing their chromosome: "b36" (or "hg18") uses 2709521 and
#'   154584237, "b37" (or "hg19") 2699520 and 154931044, and "b38" (or
#'   "hg38") 2781479 and 155701383, as PLINK.
#' @references Purcell S, Neale B, Todd-Brown K, Thomas L, Ferreira MAR,
#'   Bender D, Maller J, Sklar P, de Bakker PIW, Daly MJ, Sham PC (2007)
#'   PLINK: a tool set for whole-genome association and population-based
#'   linkage analyses. American Journal of Human Genetics, 81(3), 559-575.
#'   \doi{10.1086/519795}
#' @param .x a [`gen_tibble`] (for `loci_chromosome_types()`, also its
#'   `genotypes` column).
#' @param types a named character vector giving the type of chromosomes: its
#'   names are the chromosomes (as in [loci_chromosomes()]; for chromosomes
#'   stored as integer codes, their names, see [gt_lookup_chromosomes()]), and
#'   its values their types, one of "autosome", "X", "Y", "Z", "W", "PAR" and
#'   "MT". For example, `c("23" = "X", "24" = "Y")`.
#' @param chr_set the number of autosomes, as in PLINK's `--chr-set`, to
#'   declare the numeric codes of X, Y, XY and MT (see details), or "human".
#'   The types given in `types` take precedence.
#' @param par the pseudo-autosomal regions of the X (or Z) chromosome: either a
#'   build of the human genome ("b36", "b37", "b38", or their names "hg18",
#'   "hg19", "hg38"), whose boundaries apply to the chromosome of type "X", or
#'   a data frame with columns `chromosome`, `start` and `end` (positions, both
#'   included) giving the regions of each chromosome of type "X" or "Z" that
#'   are pseudo-autosomal.
#' @returns `gt_set_chromosome_types()` returns the `gen_tibble` with the
#'   declared types; `gt_chromosome_types()` returns a tibble with columns
#'   `chromosome`, `type` and `n_loci` (the number of loci), with one row for
#'   each chromosome and type (an X chromosome with pseudo-autosomal regions
#'   has two rows); `loci_chromosome_types()` returns a factor with the type
#'   of each locus.
#' @rdname gt_chromosome_types
#' @export
#' @examples
#' bed_file <- system.file("extdata", "pop_a.bed", package = "tidypopgen")
#' example_gt <- gen_tibble(bed_file,
#'   backingfile = tempfile("pop_a_"),
#'   quiet = TRUE
#' )
#'
#' # chromosome 23 is taken as an autosome
#' gt_chromosome_types(example_gt)
#'
#' # declare the human codes of PLINK: 23 is the X chromosome
#' example_gt <- gt_set_chromosome_types(example_gt, chr_set = "human")
#' gt_chromosome_types(example_gt)
#' loci_chromosome_types(example_gt)
#'
#' # keep the autosomal loci only
#' example_gt %>%
#'   select_loci_if(loci_chromosome_types(genotypes) == "autosome") %>%
#'   count_loci()
gt_set_chromosome_types <- function(.x, types = NULL, chr_set = NULL,
                                    par = NULL) {
  stopifnot_gen_tibble(.x)
  declared <- character(0)
  # the numeric codes of PLINK (and of EIGENSOFT, for humans)
  if (!is.null(chr_set)) {
    declared <- chr_set_types(chr_set)
    # (the number of autosomes, used by gt_as_plink() for PLINK's codes)
    chr_set <- if (identical(chr_set, "human")) 22L else as.integer(chr_set)
  }
  # the types given explicitly take precedence over chr_set
  if (!is.null(types)) {
    types <- check_chromosome_type_names(types)
    declared <- declared[!names(declared) %in% names(types)]
    declared <- c(declared, types)
  }
  # the pseudo-autosomal regions
  if (!is.null(par)) {
    par <- par_regions(par)
  }
  geno <- .x[["genotypes"]]
  if ((length(declared) == 0) && is.null(par)) {
    attr(geno, "chr_types") <- NULL
  } else {
    attr(geno, "chr_types") <- list(
      types = declared, par = par, chr_set = chr_set
    )
  }
  # refresh cached autosomes-only marker now that chromosome types changed
  geno <- .refresh_autosomes_only(geno)
  # replace the column on the underlying list so dplyr's `$<-.grouped_df` does
  # not recompute groups and drop empty groups (e.g. filter(.preserve = TRUE))
  attrs <- attributes(.x)
  .x <- unclass(.x)
  .x[["genotypes"]] <- geno
  attributes(.x) <- attrs
  .gt_message_incomplete_sex(.x)
  .x
}

#' @rdname gt_chromosome_types
#' @export
gt_chromosome_types <- function(.x) {
  .x <- genotypes_of(.x)
  chromosome <- attr(.x, "loci")$chromosome
  # the chromosome of each locus, as an index into a vector of chromosome
  # names
  chr <- chromosome_index(.x, chromosome)
  locus_types <- loci_type_index(.x)
  # count the loci of each combination of chromosome and type (without a
  # data frame of all loci), as a code (chromosome - 1) * n_types + type
  n_types <- length(chromosome_type_levels)
  # (as a double, which cannot overflow)
  n_cells <- as.double(length(chr$names)) * n_types
  if (n_cells <= length(locus_types)) {
    # few chromosomes: a table of all the combinations
    combination <- (chr$index - 1L) * n_types + locus_types
    counts <- tabulate(combination, nbins = n_cells)
    present <- which(counts > 0)
    counts <- counts[present]
  } else {
    # many chromosomes (e.g. the millions of contigs of RAD loci), for which
    # a table of all combinations would be larger than the loci table: the
    # autosomal loci (usually all of them) are counted by chromosome, and
    # only the loci of other types by combination
    other <- which(locus_types != 1L)
    if (length(other) == 0) {
      auto_counts <- tabulate(chr$index, nbins = length(chr$names))
    } else {
      auto_counts <- tabulate(chr$index[-other], nbins = length(chr$names))
    }
    auto_present <- which(auto_counts > 0)
    # (loci with a missing chromosome are autosomal, and not counted here)
    other_codes <- (chr$index[other] - 1L) * n_types + locus_types[other]
    other_present <- sort(unique(other_codes))
    other_counts <- tabulate(match(other_codes, other_present),
      nbins = length(other_present)
    )
    # all the combinations, in increasing order of code
    present <- c((auto_present - 1L) * n_types + 1L, other_present)
    counts <- c(auto_counts[auto_present], other_counts)
    if (length(other) > 0) {
      ord <- order(present)
      present <- present[ord]
      counts <- counts[ord]
    }
  }
  res <- tibble::tibble(
    chromosome = chr$names[(present - 1L) %/% n_types + 1L],
    # (a factor built from the codes of the types)
    type = structure((present - 1L) %% n_types + 1L,
      levels = chromosome_type_levels,
      class = "factor"
    ),
    n_loci = counts
  )
  # loci with a missing chromosome
  n_missing <- sum(is.na(chr$index))
  if (n_missing > 0) {
    res <- dplyr::bind_rows(
      res,
      tibble::tibble(
        chromosome = NA_character_,
        type = factor("autosome", levels = chromosome_type_levels),
        n_loci = n_missing
      )
    )
  }
  res
}

#' @rdname gt_chromosome_types
#' @param .col the column to be used when a tibble (or grouped tibble is passed
#'   directly to the function). This defaults to "genotypes" and can only take
#'   that value. There is no need for the user to set it, but it is included
#'   to resolve certain tidyselect operations.
#' @param ... currently unused.
#' @export
loci_chromosome_types <- function(.x, .col = "genotypes", ...) {
  UseMethod("loci_chromosome_types", .x)
}

#' @export
#' @rdname gt_chromosome_types
loci_chromosome_types.tbl_df <- function(.x, .col = "genotypes", ...) {
  stopifnot_has_genotypes(.x)
  .col <- rlang::enquo(.col) %>%
    rlang::quo_get_expr() %>%
    rlang::as_string()
  # confirm that .col is "genotypes"
  if (.col != "genotypes") {
    stop("loci_chromosome_types only works with the genotypes column")
  }
  # extract the column and hand it over to its method
  loci_chromosome_types(.x$genotypes)
}

#' @export
#' @rdname gt_chromosome_types
loci_chromosome_types.vctrs_bigSNP <- function(.x, .col = "genotypes", ...) {
  rlang::check_dots_empty()
  # a factor made from the integer codes of the types (without a vector of
  # strings as long as the loci table)
  structure(loci_type_index(.x),
    levels = chromosome_type_levels,
    class = "factor"
  )
}

# the types of chromosomes, in the order of the levels of the factor returned
# by loci_chromosome_types() (the index of a type in this vector is its code
# in the internal functions below)
chromosome_type_levels <- c("autosome", "X", "Y", "Z", "W", "PAR", "MT")

# the types of the chromosomes that are kept by the functions that only use
# autosomes
autosomal_types <- c("autosome", "PAR")

# the types of chromosomes on which males (or females) are hemizygous, and
# whose haploid genotypes say nothing of the ploidy of an individual
hemizygous_types <- c("X", "Y", "Z", "W", "MT")

# the sex chromosomes whose ploidy depends on individual sex (unlike autosomes,
# PAR, and MT)
sex_chromosome_types <- c("X", "Y", "Z", "W")

# the boundaries of the pseudo-autosomal regions of the human X chromosome in
# each build (the last position of PAR1 and the first position of PAR2), as
# in PLINK's --split-x
par_builds <- list(
  b36 = c(2709521, 154584237),
  b37 = c(2699520, 154931044),
  b38 = c(2781479, 155701383)
)
par_builds$hg18 <- par_builds$b36
par_builds$hg19 <- par_builds$b37
par_builds$hg38 <- par_builds$b38

# check the types given to gt_set_chromosome_types(), and return them as a
# named character vector
check_chromosome_type_names <- function(types) {
  if (!is.character(types) || is.null(names(types)) ||
        anyNA(names(types)) || any(names(types) == "")) {
    stop(
      "'types' should be a named character vector, giving the type ",
      "(the values) of each chromosome (the names)"
    )
  }
  if (anyDuplicated(names(types))) {
    stop("each chromosome should be named only once in 'types'")
  }
  bad <- !types %in% chromosome_type_levels
  if (any(bad)) {
    stop(
      "the types of chromosomes should be one of ",
      paste0("'", chromosome_type_levels, "'", collapse = ", "),
      " (not '", types[bad][1], "')"
    )
  }
  types
}

# the types of the numeric codes of chromosomes set by PLINK's --chr-set
# (with n autosomes, X is n+1, Y n+2, XY n+3 and MT n+4); "human" also
# includes the codes of EIGENSOFT for MT (90) and XY (91)
chr_set_types <- function(chr_set) {
  human <- identical(chr_set, "human")
  if (human) {
    chr_set <- 22
  }
  if (!is.numeric(chr_set) || (length(chr_set) != 1) || !is.finite(chr_set) ||
        (chr_set < 1) || (chr_set != round(chr_set)) ||
        (chr_set > .Machine$integer.max - 4L)) {
    stop(
      "'chr_set' should be the number of autosomes (a positive integer), ",
      "or \"human\""
    )
  }
  types <- stats::setNames(
    c("X", "Y", "PAR", "MT"),
    as.character(chr_set + 1:4)
  )
  if (human) {
    types <- c(types, "90" = "MT", "91" = "PAR")
  }
  types
}

# the pseudo-autosomal regions given to gt_set_chromosome_types(), as a data
# frame with columns chromosome (NA for the chromosome of type X), start and
# end
par_regions <- function(par) {
  if (is.character(par)) {
    if ((length(par) != 1) || !par %in% names(par_builds)) {
      stop(
        "'par' should be one of ",
        paste0("'", names(par_builds), "'", collapse = ", "),
        ", or a data frame with columns 'chromosome', 'start' and 'end'"
      )
    }
    bounds <- par_builds[[par]]
    return(data.frame(
      chromosome = NA_character_,
      start = c(-Inf, bounds[2]),
      end = c(bounds[1], Inf)
    ))
  }
  if (!is.data.frame(par) ||
        !all(c("chromosome", "start", "end") %in% names(par))) {
    stop(
      "'par' should be a build of the human genome, or a data frame with ",
      "columns 'chromosome', 'start' and 'end'"
    )
  }
  if (!is.numeric(par$start) || !is.numeric(par$end) ||
        anyNA(par$start) || anyNA(par$end) || anyNA(par$chromosome) ||
        any(par$start > par$end)) {
    stop(
      "the regions in 'par' should have a chromosome, and numeric 'start' ",
      "and 'end' positions (with 'start' not after 'end')"
    )
  }
  data.frame(
    chromosome = as.character(par$chromosome),
    start = as.numeric(par$start),
    end = as.numeric(par$end)
  )
}

# the codes of the types recognised from the names of chromosomes (and
# declared in chr_types, the declaration of a gen_tibble), one for each name
chromosome_name_type_index <- function(chr_names, chr_types = NULL) {
  types <- rep(1L, length(chr_names))
  # only the names of other types are set (and those declared as autosomes)
  special <- chromosome_name_special_types(chr_names, chr_types)
  types[special$index] <- special$type
  types
}

# the names of chromosomes whose type is recognised or declared (see
# chromosome_name_type_index()), as a list with `index`, their indices in
# chr_names (increasing), and `type`, the codes of their types; all other
# names are autosomes (a name declared as an autosome is listed, with code
# 1). Data with millions of chromosomes (e.g. the contigs of RAD loci) have
# few such names: they are found without vectors as long as chr_names
chromosome_name_special_types <- function(chr_names, chr_types = NULL) {
  declared <- chr_types$types
  # the names that can be recognised or declared, in a single pass in C++
  # (see chromosome_name_candidates_cpp()): only short names can be those
  # of sex chromosomes or mtDNA (the longest is "chromosome_PAR1"), so that
  # the (slow) regular expression is only applied to a few of the names of,
  # e.g., millions of RAD loci; names with non-ASCII characters, which can
  # have fewer characters than bytes, are candidates too, as are the names
  # that may be declared
  candidates <- chromosome_name_candidates_cpp(
    chr_names, 15L,
    as.character(names(declared))
  )
  # the short names among them (the same as testing all the names, as the
  # other names have more than 15 characters)
  short <- candidates[nchar(chr_names[candidates]) <= 15]
  index <- integer(0)
  type <- integer(0)
  if (length(short) > 0) {
    # strip the prefix of the names, as in cast_chromosome_to_int()
    stripped <- toupper(gsub("^(chromosome_|chr_|chromosome|chr)", "",
      chr_names[short],
      ignore.case = TRUE
    ))
    recognised <- c(
      X = "X", Y = "Y", Z = "Z", W = "W",
      XY = "PAR", PAR = "PAR", PAR1 = "PAR", PAR2 = "PAR",
      MT = "MT", M = "MT", "0M" = "MT"
    )
    hit <- stripped %in% names(recognised)
    index <- short[hit]
    type <- match(recognised[stripped[hit]], chromosome_type_levels)
  }
  # the declared types take precedence (the names that can be declared are
  # all among the candidates)
  if (length(declared) > 0) {
    hit <- match(chr_names[candidates], names(declared))
    found <- !is.na(hit)
    declared_index <- candidates[found]
    keep <- !index %in% declared_index
    index <- c(index[keep], declared_index)
    type <- c(
      type[keep],
      match(declared[hit[found]], chromosome_type_levels)
    )
    # (in increasing order of index)
    ord <- order(index)
    index <- index[ord]
    type <- type[ord]
  }
  list(index = index, type = type)
}

# the chromosome of each locus, as a list with `index` (for each locus, the
# index of its chromosome in `names`, NA for a missing chromosome) and
# `names` (the names of the chromosomes)
chromosome_index <- function(.x, chromosome) {
  if (is.factor(chromosome)) {
    # a factor already has this structure (a factor used as an index is
    # taken as its integer codes)
    return(list(index = unclass(chromosome), names = levels(chromosome)))
  }
  if (is_int_column(chromosome)) {
    # integer codes: their names are in the chromosome sidecar (if any)
    codes <- unique(chromosome)
    codes <- codes[!is.na(codes)]
    if (file.exists(chromosomes_sidecar_path(.x))) {
      chr_names <- chromosome_sidecar_names(.x, codes)
    } else {
      chr_names <- as.character(codes)
    }
    return(list(index = match(chromosome, codes), names = chr_names))
  }
  chr_names <- unique(as.character(chromosome))
  chr_names <- chr_names[!is.na(chr_names)]
  list(index = match(as.character(chromosome), chr_names), names = chr_names)
}

# the code of the type of each locus of .x (a genotypes column): the type of
# its chromosome, or PAR for the loci of the X chromosome in a
# pseudo-autosomal region
loci_type_index <- function(.x) {
  chr_types <- attr(.x, "chr_types")
  loci <- attr(.x, "loci")
  chromosome <- loci$chromosome
  if (is_int_column(chromosome)) {
    # integer codes: only the codes of the (few) chromosomes that are not
    # autosomes are looked up (from the chromosome sidecar, read once and
    # cached, plus any declared overrides), as there can be millions of codes
    special <- int_chromosome_types(.x, chr_types)
    hit <- match(chromosome, special$code)
    types <- rep(1L, length(chromosome))
    types[!is.na(hit)] <- special$type[hit[!is.na(hit)]]
    chr_type_codes <- special$type
    locus_chr_names <- function(i) special$name[hit[i]]
  } else {
    chr <- chromosome_index(.x, chromosome)
    # the chromosomes whose type is recognised or declared
    special <- chromosome_name_special_types(chr$names, chr_types)
    chr_type_codes <- special$type
    if (all(chr_type_codes == 1L)) {
      # all chromosomes are autosomes (as in most data, e.g. with millions
      # of contigs): no type to look up for each locus
      types <- rep(1L, length(chromosome))
    } else {
      # the type of each chromosome, then of each locus
      name_types <- rep(1L, length(chr$names))
      name_types[special$index] <- chr_type_codes
      types <- name_types[chr$index]
      # loci with a missing chromosome are taken as autosomal
      types[is.na(types)] <- 1L
    }
    locus_chr_names <- function(i) chr$names[chr$index[i]]
  }
  # loci of the X (or Z, for explicit par data frames) chromosome in a
  # pseudo-autosomal region
  par <- chr_types$par
  x_code <- match("X", chromosome_type_levels)
  z_code <- match("Z", chromosome_type_levels)
  if (!is.null(par) && any(chr_type_codes %in% c(x_code, z_code))) {
    on_xz <- which(types %in% c(x_code, z_code))
    xz_chr <- locus_chr_names(on_xz)
    xz_is_x <- types[on_xz] == x_code
    for (i in seq_len(nrow(par))) {
      # a region with a chromosome name applies to that X or Z chromosome; a
      # human build (chromosome = NA) applies only to chromosomes of type X
      in_region <- loci$position[on_xz] >= par$start[i] &
        loci$position[on_xz] <= par$end[i]
      if (!is.na(par$chromosome[i])) {
        in_region <- in_region & (xz_chr == par$chromosome[i])
      } else {
        in_region <- in_region & xz_is_x
      }
      types[on_xz[which(in_region)]] <- match("PAR", chromosome_type_levels)
    }
  }
  types
}

# the integer codes of the chromosomes of .x (a genotypes column with
# integer chromosomes) whose names are recognised or declared as chromosomes
# other than autosomes: a data frame with columns code, name and type (the
# code of the type). The names come from the chromosome sidecar, which is
# read once and cached (as long as the file does not change); declared
# overrides in `chr_types$types` are cached separately without modifying the
# base auto-recognised cache. Without a sidecar, names are the decimal
# representations of the integer codes (numbers are never auto-recognised,
# so only declared types matching canonical integer strings apply).
# With cached_only = TRUE, the sidecar is not read if it is not in the cache
# (it has millions of names in RAD data), and the result is NULL.
int_chromosome_types <- function(.x, chr_types = NULL, cached_only = FALSE) {
  none <- data.frame(
    code = integer(0),
    name = character(0),
    type = integer(0),
    stringsAsFactors = FALSE
  )
  declared <- chr_types$types
  path <- chromosomes_sidecar_path(.x)
  if (!file.exists(path)) {
    if (length(declared) == 0L) {
      return(none)
    }
    decl_names <- names(declared)
    codes <- suppressWarnings(as.integer(decl_names))
    valid <- !is.na(codes) & (as.character(codes) == decl_names)
    if (!any(valid)) {
      return(none)
    }
    codes <- codes[valid]
    decl_names <- decl_names[valid]
    types_decl <- match(unname(declared[valid]), chromosome_type_levels)
    keep <- types_decl != 1L
    if (!any(keep)) {
      return(none)
    }
    return(data.frame(
      code = codes[keep],
      name = decl_names[keep],
      type = types_decl[keep],
      stringsAsFactors = FALSE
    ))
  }
  info <- file.info(path, extra_cols = FALSE)
  norm_path <- normalizePath(path)
  cache_key <- paste0(norm_path, "#types")
  cached <- sidecar_cache[[cache_key]]
  if (!is.null(cached) && identical(cached$size, info$size) &&
        identical(cached$mtime, info$mtime)) {
    base_res <- cached$table
  } else if (cached_only) {
    return(NULL)
  } else {
    sidecar <- data.table::fread(path,
      sep = "\t", header = TRUE, quote = "", na.strings = NULL,
      colClasses = c("integer", "character"), showProgress = FALSE,
      data.table = FALSE
    )
    # (without declared types, all the names it lists are of other types than
    # autosomes, in the order of the sidecar)
    special <- chromosome_name_special_types(sidecar[[2]])
    base_res <- data.frame(
      code = sidecar[[1]][special$index],
      name = sidecar[[2]][special$index],
      type = special$type,
      stringsAsFactors = FALSE
    )
    assign(cache_key,
      list(size = info$size, mtime = info$mtime, table = base_res),
      envir = sidecar_cache
    )
  }
  if (length(declared) == 0L) {
    return(base_res)
  }
  decl_sig <- paste(names(declared), unname(declared),
    sep = "=", collapse = "\x1f"
  )
  decl_key <- paste0(norm_path, "#decl#", decl_sig)
  cached_decl <- sidecar_cache[[decl_key]]
  if (!is.null(cached_decl) && identical(cached_decl$size, info$size) &&
        identical(cached_decl$mtime, info$mtime)) {
    return(cached_decl$table)
  }
  if (cached_only) {
    return(NULL)
  }
  sidecar <- data.table::fread(path,
    sep = "\t", header = TRUE, quote = "", na.strings = NULL,
    colClasses = c("integer", "character"), showProgress = FALSE,
    data.table = FALSE
  )
  decl_names <- names(declared)
  decl_idx <- which(sidecar[[2]] %in% decl_names)
  decl_codes <- sidecar[[1]][decl_idx]
  decl_matched <- sidecar[[2]][decl_idx]
  decl_types <- match(
    unname(declared[match(decl_matched, decl_names)]),
    chromosome_type_levels
  )
  keep_base <- !(base_res$code %in% decl_codes)
  keep_decl <- decl_types != 1L
  res <- data.frame(
    code = c(base_res$code[keep_base], decl_codes[keep_decl]),
    name = c(base_res$name[keep_base], decl_matched[keep_decl]),
    type = c(base_res$type[keep_base], decl_types[keep_decl]),
    stringsAsFactors = FALSE
  )
  if (nrow(res) > 1L) {
    res <- res[order(res$code), , drop = FALSE]
    rownames(res) <- NULL
  }
  prefix <- paste0(norm_path, "#decl#")
  existing_decl <- ls(sidecar_cache, all.names = TRUE)
  existing_decl <- existing_decl[startsWith(existing_decl, prefix)]
  if (length(existing_decl) >= 16L) {
    rm(list = existing_decl, envir = sidecar_cache)
  }
  assign(decl_key,
    list(size = info$size, mtime = info$mtime, table = res),
    envir = sidecar_cache
  )
  res
}

# Refresh the cached "autosomes_only" attribute on a vctrs_bigSNP genotypes
# column without allocating per-locus type vectors. Sets TRUE when the
# O(levels)/sidecar check proves that zero non-autosomal (non-PAR) chromosomes
# have any loci, and NULL otherwise (there are others, or we do not know: the
# sidecar with the names of integer chromosomes is not read only for this, as
# it would make reading and loading RAD data slower; the functions that need
# the types read it once). Never suppresses PAR splitting because PAR helpers
# inspect attr(geno, "chr_types")$par directly.
.refresh_autosomes_only <- function(geno) {
  loci <- attr(geno, "loci")
  chromosome <- loci$chromosome
  if (length(chromosome) == 0L) {
    attr(geno, "autosomes_only") <- TRUE
    return(geno)
  }
  chr_types <- attr(geno, "chr_types")
  keep_codes <- match(autosomal_types, chromosome_type_levels)
  is_auto_only <- FALSE
  if (is.factor(chromosome)) {
    lvls <- levels(chromosome)
    level_types <- chromosome_name_special_types(lvls, chr_types)
    other <- level_types$index[!level_types$type %in% keep_codes]
    if (length(other) == 0L) {
      is_auto_only <- TRUE
    } else {
      counts <- tabulate(chromosome, nbins = length(lvls))
      is_auto_only <- !any(counts[other] > 0L)
    }
  } else if (is_int_column(chromosome)) {
    special <- int_chromosome_types(geno, chr_types, cached_only = TRUE)
    other_codes <- special$code[!special$type %in% keep_codes]
    is_auto_only <- !is.null(special) && !any(chromosome %in% other_codes)
  } else {
    chr_names <- unique(as.character(chromosome))
    chr_names <- chr_names[!is.na(chr_names)]
    special <- chromosome_name_special_types(chr_names, chr_types)
    if (!any(!special$type %in% keep_codes)) {
      is_auto_only <- TRUE
    }
  }
  attr(geno, "autosomes_only") <- if (is_auto_only) TRUE else NULL
  geno
}

# Lightweight check for callers with sex_chromosomes = FALSE to avoid
# allocating a length-m loci_type_index() vector when both autosomes (code 1L,
# strictly excluding PAR) and non-autosomal chromosomes are present. Returns
# "autosomes_only", "mixed_with_autosomes", or "unknown".
.fast_autosome_status <- function(geno) {
  if (isTRUE(attr(geno, "autosomes_only"))) {
    return("autosomes_only")
  }
  chr_types <- attr(geno, "chr_types")
  chromosome <- attr(geno, "loci")$chromosome
  n_loci <- length(chromosome)
  if (n_loci == 0L) {
    return("autosomes_only")
  }
  keep_codes <- match(autosomal_types, chromosome_type_levels)
  if (is.factor(chromosome)) {
    lvls <- levels(chromosome)
    special <- chromosome_name_special_types(lvls, chr_types)
    other <- special$index[!special$type %in% keep_codes]
    if (length(other) == 0L) {
      return("autosomes_only")
    }
    counts <- tabulate(chromosome, nbins = length(lvls))
    if (!any(counts[other] > 0L)) {
      return("autosomes_only")
    }
    # code 1L ("autosome") strictly excludes PAR (code 6L) and all sex/MT types;
    # NA chromosomes are also treated as autosomes (code 1L)
    non_auto1 <- special$index[special$type != 1L]
    has_na <- sum(as.double(counts)) < n_loci
    has_auto1 <- has_na || if (length(non_auto1) == 0L) {
      any(counts > 0L)
    } else {
      any(counts[-non_auto1] > 0L)
    }
    if (has_auto1) {
      return("mixed_with_autosomes")
    }
    return("unknown")
  }
  if (is_int_column(chromosome)) {
    special <- int_chromosome_types(geno, chr_types)
    other_codes <- special$code[!special$type %in% keep_codes]
    if (length(other_codes) == 0L || !any(chromosome %in% other_codes)) {
      return("autosomes_only")
    }
    non_auto1 <- special$code[special$type != 1L]
    has_auto1 <- any(is.na(chromosome) | !(chromosome %in% non_auto1))
    if (has_auto1) {
      return("mixed_with_autosomes")
    }
    return("unknown")
  }
  "unknown"
}

# the type codes of the loci of .x (a genotypes column, as loci_type_index()),
# or NULL if all loci are autosomal (or in a pseudo-autosomal region). Checked
# first on the levels of the chromosomes (or on the cached codes of integer
# chromosomes), so that purely autosomal data cost O(levels) with no
# per-locus allocation
non_autosomal_locus_types <- function(.x) {
  if (isTRUE(attr(.x, "autosomes_only"))) {
    return(NULL)
  }
  chr_types <- attr(.x, "chr_types")
  chromosome <- attr(.x, "loci")$chromosome
  keep_codes <- match(autosomal_types, chromosome_type_levels)
  if (is.factor(chromosome)) {
    # the levels of other types (found without vectors as long as the
    # levels, which can be millions, e.g. the contigs of RAD loci)
    level_types <- chromosome_name_special_types(levels(chromosome), chr_types)
    other <- level_types$index[!level_types$type %in% keep_codes]
    # (levels of other types may be unused, e.g. after selecting loci)
    if ((length(other) == 0) ||
          !any(tabulate(chromosome, nbins = nlevels(chromosome))[other] > 0)) {
      return(NULL)
    }
  } else if (is_int_column(chromosome)) {
    special <- int_chromosome_types(.x, chr_types)
    other_codes <- special$code[!special$type %in% keep_codes]
    # (without codes of other types, the loci are not checked)
    if ((length(other_codes) == 0) || !any(chromosome %in% other_codes)) {
      return(NULL)
    }
  }
  types <- loci_type_index(.x)
  counts <- tabulate(types, nbins = length(chromosome_type_levels))
  if (all(counts[-keep_codes] == 0L)) {
    return(NULL)
  }
  types
}

# mark a gen_tibble or genotypes column as already restricted to autosomal
# loci, optionally replacing its loci table (used by .gt_autosomes_only() so
# nested calls skip re-checking chromosome types)
.set_autosomes_only <- function(.x, loci = NULL) {
  if (inherits(.x, "vctrs_bigSNP")) {
    if (!is.null(loci)) {
      attr(.x, "loci") <- loci
    }
    attr(.x, "autosomes_only") <- TRUE
    return(.x)
  }
  geno <- .x[["genotypes"]]
  if (!is.null(loci)) {
    attr(geno, "loci") <- loci
  }
  attr(geno, "autosomes_only") <- TRUE
  # replace the column on the underlying list so dplyr's `$<-.grouped_df` does
  # not recompute groups and drop empty groups (e.g. filter(.preserve = TRUE))
  attrs <- attributes(.x)
  .x <- unclass(.x)
  .x[["genotypes"]] <- geno
  attributes(.x) <- attrs
  .x
}

# loci columns needed by windows_*(), jackknife_*() and bootstrap_*()
# functions for a given size_unit (handles default vector arguments and
# partial matching safely by falling back to all four numeric/factor columns).
# When `geno` declares positional PAR regions, `"position"` is also kept so
# `.split_par_chromosomes()` can split PAR stretches on X/Z even for "snp"/"cM".
.block_autosome_cols <- function(size_unit, geno = NULL) {
  has_par <- !is.null(geno) && !is.null(attr(geno, "chr_types")$par)
  if (is.character(size_unit) && length(size_unit) >= 1L) {
    if (identical(size_unit[1L], "snp")) {
      return(if (has_par) {
        c("big_index", "chromosome", "position")
      } else {
        c("big_index", "chromosome")
      })
    }
    if (identical(size_unit[1L], "bp")) {
      return(c("big_index", "chromosome", "position"))
    }
    if (identical(size_unit[1L], "cM")) {
      return(if (has_par) {
        c("big_index", "chromosome", "position", "genetic_dist")
      } else {
        c("big_index", "chromosome", "genetic_dist")
      })
    }
  }
  c("big_index", "chromosome", "position", "genetic_dist")
}

# slice a per-locus vector using the `keep` record returned by
# `.gt_autosomes_only(..., return_keep = TRUE)` (NULL when no loci were dropped)
.slice_keep_vec <- function(vec, keep) {
  if (is.null(keep)) {
    return(vec)
  }
  if (!is.null(keep$keep_idx)) {
    vec[keep$keep_idx]
  } else {
    vec[seq.int(keep$keep_start, length.out = keep$n_keep)]
  }
}

# the gen_tibble (or genotypes column) .x restricted to its autosomal loci
# (and those in pseudo-autosomal regions), with a message giving the number
# of loci that are left out, for the functions that assume that loci are on
# diploid autosomes (as PLINK does for, e.g., KING); .x is returned as it is
# if all its loci are autosomal (or if it is not a gen_tibble, e.g. the
# name of a file, which is left to the caller).
#
# When `loci_cols` is given (e.g. "big_index" for C++ kernels that only read
# .gt_fbm_cols(.x), or c("big_index", "chromosome", "position") for windowed
# analyses), only those columns of the loci table are sliced when loci are
# dropped, avoiding copying tens of millions of strings and triggering GC
# sweeps; for `loci_cols = "big_index"`, the kept big_index values are
# extracted directly in C++ without allocating a row-index vector.
.gt_autosomes_only <- function(.x, loci_cols = NULL, return_keep = FALSE) {
  wrap_res <- function(val, keep = NULL) {
    if (return_keep) list(x = val, keep = keep) else val
  }
  if (inherits(.x, "vctrs_bigSNP")) {
    geno <- .x
  } else if (is.data.frame(.x) && ("genotypes" %in% names(.x)) &&
               inherits(.x$genotypes, "vctrs_bigSNP")) {
    geno <- .x$genotypes
  } else {
    return(wrap_res(.x))
  }
  # already restricted to autosomal loci by an outer caller
  if (isTRUE(attr(geno, "autosomes_only"))) {
    return(wrap_res(.x))
  }
  loci <- attr(geno, "loci")
  chromosome <- loci$chromosome
  orig_n_loci <- length(chromosome)
  if (orig_n_loci == 0L) {
    return(wrap_res(.set_autosomes_only(.x)))
  }
  chr_types <- attr(geno, "chr_types")
  keep_codes <- match(autosomal_types, chromosome_type_levels)
  # find the (typically few) chromosome codes that are not autosomal or PAR,
  # without allocating vectors as long as the loci table or chromosome levels
  if (is.factor(chromosome)) {
    lvls <- levels(chromosome)
    special <- chromosome_name_special_types(lvls, chr_types)
    other_idx <- which(!special$type %in% keep_codes)
    if (length(other_idx) == 0L) {
      return(wrap_res(.set_autosomes_only(.x)))
    }
    chr_codes <- unclass(chromosome)
    other_codes <- special$index[other_idx]
    other_types <- special$type[other_idx]
    other_names <- lvls[other_codes]
  } else if (is_int_column(chromosome)) {
    special <- int_chromosome_types(geno, chr_types)
    other_idx <- which(!special$type %in% keep_codes)
    if (length(other_idx) == 0L) {
      return(wrap_res(.set_autosomes_only(.x)))
    }
    chr_codes <- chromosome
    other_codes <- special$code[other_idx]
    other_types <- special$type[other_idx]
    other_names <- special$name[other_idx]
  } else {
    chr <- chromosome_index(geno, chromosome)
    special <- chromosome_name_special_types(chr$names, chr_types)
    other_idx <- which(!special$type %in% keep_codes)
    if (length(other_idx) == 0L) {
      return(wrap_res(.set_autosomes_only(.x)))
    }
    chr_codes <- chr$index
    other_codes <- special$index[other_idx]
    other_types <- special$type[other_idx]
    other_names <- chr$names[other_codes]
  }

  # pseudo-autosomal regions (relevant when a chromosome of type X or Z is
  # among the non-autosomal chromosomes)
  x_code <- match("X", chromosome_type_levels)
  z_code <- match("Z", chromosome_type_levels)
  par <- chr_types$par
  par_start <- numeric(0)
  par_end <- numeric(0)
  par_chr_code <- integer(0)
  position <- NULL
  par_target_code <- x_code
  if (!is.null(par) && any(other_types %in% c(x_code, z_code))) {
    has_x <- any(other_types == x_code)
    has_z <- any(other_types == z_code)
    # XY and ZW cannot coexist among actual loci; if both appear (e.g. an
    # unused factor level), check whether any X locus is actually present
    x_present <- has_x && any(chr_codes %in% other_codes[other_types == x_code])
    if (has_z && !x_present) {
      par_target_code <- z_code
    }
    xz_mask <- other_types == par_target_code
    xz_codes <- other_codes[xz_mask]
    xz_names <- other_names[xz_mask]
    for (i in seq_len(nrow(par))) {
      if (is.na(par$chromosome[i])) {
        # human build boundaries apply only to X
        if (par_target_code == x_code) {
          par_start <- c(par_start, par$start[i])
          par_end <- c(par_end, par$end[i])
          par_chr_code <- c(par_chr_code, NA_integer_)
        }
      } else {
        matched <- xz_codes[xz_names == par$chromosome[i]]
        if (length(matched) > 0L) {
          par_start <- c(par_start, rep(par$start[i], length(matched)))
          par_end <- c(par_end, rep(par$end[i], length(matched)))
          par_chr_code <- c(par_chr_code, matched)
        }
      }
    }
    if (length(par_start) > 0L) {
      position <- loci$position
      if (!is.numeric(position)) {
        position <- as.numeric(position)
      }
    }
  }

  # when the caller only needs big_index (and does not need keep indices to
  # slice an external per-locus vector), extract big_index directly in C++
  # without allocating a row-index vector or slicing any other loci column
  big_index_only <- !return_keep && identical(loci_cols, "big_index") &&
    is.integer(loci$big_index) && is.null(attributes(loci$big_index))
  res <- autosomal_filter_cpp(
    chr = chr_codes,
    other_codes = other_codes,
    other_types = other_types,
    x_code = par_target_code,
    position_sexp = position,
    par_start = par_start,
    par_end = par_end,
    par_chr_code = par_chr_code,
    big_index_sexp = if (big_index_only) loci$big_index else NULL
  )
  if (is.null(res)) {
    return(wrap_res(.set_autosomes_only(.x)))
  }
  if (res$n_keep == 0) {
    stop(
      "there are no autosomal loci (this function only uses autosomes): ",
      "declare the chromosomes to use as autosomes with ",
      "gt_set_chromosome_types()"
    )
  }
  message(
    "Using autosomal loci only: ", res$n_left_out, " loci on ",
    paste(chromosome_type_levels[res$left_out_types], collapse = ", "),
    " are left out (see ?gt_chromosome_types)"
  )
  if (big_index_only) {
    new_loci <- tibble::new_tibble(
      list(big_index = res$big_index),
      nrow = length(res$big_index)
    )
  } else {
    if (is.null(loci_cols)) {
      cols <- unclass(loci)
    } else {
      cols <- unclass(loci)[intersect(loci_cols, names(loci))]
    }
    col_kind <- vapply(cols, function(col) {
      if (!is.object(col) && is.null(attributes(col))) {
        1L
      } else if (
        is.factor(col) &&
          identical(class(col), "factor") &&
          length(attributes(col)) == 2L
      ) {
        2L
      } else {
        0L
      }
    }, integer(1))
    if (is.null(res$keep_idx)) {
      sliced <- slice_loci_cols_cpp(
        cols, col_kind, NULL,
        keep_start = res$keep_start, keep_len = res$n_keep
      )
    } else {
      sliced <- slice_loci_cols_cpp(cols, col_kind, res$keep_idx)
    }
    # columns with custom classes or extra attributes fall back to vctrs
    fallback <- vapply(sliced, is.null, logical(1))
    if (any(fallback)) {
      idx_fallback <- if (is.null(res$keep_idx)) {
        seq.int(res$keep_start, length.out = res$n_keep)
      } else {
        res$keep_idx
      }
      for (j in which(fallback)) {
        sliced[[j]] <- vctrs::vec_slice(cols[[j]], idx_fallback)
      }
    }
    names(sliced) <- names(cols)
    new_loci <- tibble::new_tibble(sliced, nrow = res$n_keep)
  }
  keep_info <- if (return_keep) {
    list(
      keep_idx = res$keep_idx,
      keep_start = res$keep_start,
      n_keep = res$n_keep,
      orig_n_loci = orig_n_loci
    )
  } else {
    NULL
  }
  wrap_res(.set_autosomes_only(.x, loci = new_loci), keep = keep_info)
}

# the declared types of chromosomes of two gen_tibbles that are bound
# together (by rbind()): their union, which must not give two types to a
# chromosome, nor two different sets of pseudo-autosomal regions
merge_chr_types <- function(chr_types_1, chr_types_2) {
  if (is.null(chr_types_1)) {
    return(chr_types_2)
  }
  if (is.null(chr_types_2)) {
    return(chr_types_1)
  }
  types_1 <- chr_types_1$types
  types_2 <- chr_types_2$types
  shared <- intersect(names(types_1), names(types_2))
  if (any(types_1[shared] != types_2[shared])) {
    stop(
      "the gen_tibbles declare different types for some chromosomes ",
      "(see gt_set_chromosome_types())"
    )
  }
  par_1 <- chr_types_1$par
  par_2 <- chr_types_2$par
  if (!is.null(par_1) && !is.null(par_2) && !identical(par_1, par_2)) {
    stop(
      "the gen_tibbles declare different pseudo-autosomal regions ",
      "(see gt_set_chromosome_types())"
    )
  }
  chr_set_1 <- chr_types_1$chr_set
  chr_set_2 <- chr_types_2$chr_set
  if (!is.null(chr_set_1) && !is.null(chr_set_2) &&
        !identical(chr_set_1, chr_set_2)) {
    stop(
      "the gen_tibbles declare different numbers of autosomes (chr_set, ",
      "see gt_set_chromosome_types())"
    )
  }
  list(
    types = c(types_1, types_2[setdiff(names(types_2), shared)]),
    par = if (is.null(par_1)) par_2 else par_1,
    chr_set = if (is.null(chr_set_1)) chr_set_2 else chr_set_1
  )
}

# the sex chromosome types (among X, Y, Z, W) present in `geno` (a
# vctrs_bigSNP), as a character vector in canonical order, or character(0) if
# none. Checked first on the factor levels (or cached integer sidecar) in
# O(levels) so purely autosomal / PAR / MT data do no per-locus allocation.
.sex_chr_types_present <- function(geno) {
  chr_types <- attr(geno, "chr_types")
  chromosome <- attr(geno, "loci")$chromosome
  sex_codes <- match(sex_chromosome_types, chromosome_type_levels)
  if (is.factor(chromosome)) {
    level_types <- chromosome_name_special_types(levels(chromosome), chr_types)
    sex_hit <- level_types$type %in% sex_codes
    if (!any(sex_hit)) {
      return(character(0))
    }
    if (is.null(chr_types$par)) {
      # no PAR boundaries to split X: check which sex-chromosome levels are used
      counts <- tabulate(chromosome, nbins = nlevels(chromosome))
      used <- counts[level_types$index[sex_hit]] > 0L
      present_codes <- sort(unique(level_types$type[sex_hit][used]))
      return(chromosome_type_levels[present_codes])
    }
  } else if (is_int_column(chromosome) && (length(chr_types$types) == 0)) {
    special <- int_chromosome_types(geno)
    sex_hit <- special$type %in% sex_codes
    if (!any(sex_hit)) {
      return(character(0))
    }
    if (is.null(chr_types$par)) {
      codes <- special$code[sex_hit]
      used <- vapply(
        codes,
        function(code) any(chromosome == code, na.rm = TRUE),
        logical(1)
      )
      present_codes <- sort(unique(special$type[sex_hit][used]))
      return(chromosome_type_levels[present_codes])
    }
  }
  types <- loci_type_index(geno)
  present <- tabulate(types, nbins = length(chromosome_type_levels)) > 0L
  chromosome_type_levels[sex_codes[present[sex_codes]]]
}

# Emit a concise message when `gen_tibble` `.x` has sex chromosomes (X, Y, Z,
# W) and `sex` is missing or incomplete. O(levels) when no sex chromosomes are
# present. Used by gen_tibble(), gt_set_chromosome_types(), and gt_as_vcf().
.gt_message_incomplete_sex <- function(.x, vcf = FALSE) {
  n_indiv <- nrow(.x)
  if (n_indiv == 0L) {
    return(invisible(FALSE))
  }
  sex_chrs <- .sex_chr_types_present(.x$genotypes)
  if (length(sex_chrs) == 0L) {
    return(invisible(FALSE))
  }
  if (!"sex" %in% names(.x)) {
    n_unknown <- n_indiv
  } else {
    sex_vals <- tryCatch(.gt_sex(.x), error = function(e) NULL)
    if (is.null(sex_vals)) {
      return(invisible(FALSE))
    }
    n_unknown <- sum(is.na(sex_vals))
  }
  if (n_unknown == 0L) {
    return(invisible(FALSE))
  }
  chr_word <- if (length(sex_chrs) == 1L) {
    "Sex chromosome ("
  } else {
    "Sex chromosomes ("
  }
  chr_lbl <- paste(sex_chrs, collapse = ", ")
  indiv_lbl <- if (n_indiv == 1L) {
    "1 individual"
  } else {
    paste(n_unknown, "of", n_indiv, "individuals")
  }
  if (vcf) {
    message(
      chr_word, chr_lbl, ") detected, but sex is missing for ", indiv_lbl,
      "; their genotypes are written as stored on X/Z and as haploid on ",
      "Y/W (see ?gt_as_vcf)."
    )
  } else {
    subj <- if (n_unknown == 1L) "That individual" else "Those individuals"
    message(
      chr_word, chr_lbl, ") detected, but sex is missing for ", indiv_lbl, ". ",
      subj, " will be ignored on sex chromosomes; see indiv_sex_check() ",
      "and gt_assign_sex()."
    )
  }
  invisible(TRUE)
}

# Resolve an individual-level metadata attribute ("indiv_sex" or "indiv_id")
# attached to a vctrs_bigSNP by `select_loci_if()` or `ld_genotypes_with_ids()`.
# Uses the immutable `indiv_rows` recorded at attachment time so subsetting or
# reordering `genotypes` inside `select_loci_if()` keeps metadata aligned.
.resolve_attached_indiv_attr <- function(geno, attr_name) {
  val <- attr(geno, attr_name)
  if (is.null(val)) {
    return(NULL)
  }
  orig_rows <- attr(geno, "indiv_rows")
  if (is.null(orig_rows)) {
    return(if (length(val) == length(geno)) val else NULL)
  }
  cur_rows <- vctrs::vec_data(geno)
  if (identical(cur_rows, orig_rows)) {
    return(val)
  }
  if (!anyDuplicated(orig_rows)) {
    m <- match(cur_rows, orig_rows)
    if (!anyNA(m)) {
      return(val[m])
    }
  }
  NULL
}

# Build the per-(individual, locus class) ploidy mode plan for per-locus
# kernels (loci_alt_freq(), loci_maf(), loci_missingness()) when `geno` (a
# vctrs_bigSNP) contains non-autosomal loci (`locus_types` from
# non_autosomal_locus_types()). Returns a list with:
# - `locus_class`: 0-based integer vector (0 = autosome/PAR, 1 = X/Z,
#   2 = Y/W, 3 = MT), one entry per locus;
# - `indiv_mode`: an (n_indiv x 4) integer matrix encoding each individual's
#   mode per class (0 = excluded; > 0 = normal of ploidy mode; -1 =
#   pseudohaploid 0/2; <= -2 = hemizygous coded 0 / (-mode) with heterozygous
#   calls treated as missing).
# When X/Y/Z/W loci are present and any individual has unknown sex (or no
# `sex` column is available), unknown-sex individuals are excluded (0) on all
# sex chromosomes (X, Y, Z, W) and one informative message is emitted.
.sex_class_plan <- function(geno, locus_types, tbl = NULL) {
  # which of the 7 chromosome types are present (fast O(m) count)
  present <- tabulate(locus_types, nbins = length(chromosome_type_levels)) > 0L
  # error if both XY and ZW systems appear in the same gen_tibble
  sex_system <- gt_sex_system(which(present))
  # map chromosome_type_levels (autosome, X, Y, Z, W, PAR, MT) to 4 classes:
  # 0 = autosome/PAR, 1 = X/Z, 2 = Y/W, 3 = MT
  type_to_class <- c(0L, 1L, 2L, 1L, 2L, 0L, 3L)
  locus_class <- type_to_class[locus_types]

  has_x <- present[2L] || present[4L]
  has_y <- present[3L] || present[5L]

  n_indiv <- length(geno)
  ploidy <- indiv_ploidy(geno)
  if (anyNA(ploidy)) {
    stop("genotypes contain missing individuals (NA row indices)")
  }
  pseudo <- is_pseudohaploid(geno)

  # autosomal/PAR mode and hemizygous mode for each individual
  base_mode <- as.integer(ploidy)
  if (pseudo) {
    base_mode[ploidy == 1] <- -1L
  }
  hemi_mode <- base_mode
  if (n_indiv > 0L) {
    # diploid/polyploid hemizygous genotypes are stored as 0/p (het -> missing)
    multi <- ploidy > 1
    hemi_mode[multi] <- -as.integer(ploidy[multi])
    # pseudohaploid hemizygous genotypes are stored as 0/2 (het -> missing);
    # true haploids (!pseudo & ploidy == 1) stay +1L (0/1 coded)
    if (pseudo) {
      hemi_mode[ploidy == 1] <- -2L
    }
  }

  x_mode <- integer(n_indiv)
  y_mode <- integer(n_indiv)
  if (has_x || has_y) {
    if (is.null(tbl)) {
      indiv_sex <- .resolve_attached_indiv_attr(geno, "indiv_sex")
      if (!is.null(indiv_sex)) {
        is_column_only <- FALSE
        has_sex_col <- TRUE
        sex <- .gt_sex(list(sex = indiv_sex))
      } else {
        sex <- rep(NA_integer_, n_indiv)
        is_column_only <- TRUE
        has_sex_col <- FALSE
      }
    } else {
      is_column_only <- FALSE
      has_sex_col <- "sex" %in% names(tbl)
      sex <- .gt_sex(tbl)
    }
    heterogametic <- if (sex_system == "ZW") 2L else 1L
    n_unknown <- sum(is.na(sex))
    if (n_indiv > 0L && n_unknown > 0L) {
      .sex_unknown_message(
        n_unknown = n_unknown,
        n_indiv = n_indiv,
        has_sex_col = has_sex_col,
        is_column_only = is_column_only,
        has_x = has_x,
        has_y = has_y,
        sex_system = sex_system
      )
    }
    if (n_indiv > 0L) {
      is_hetero <- sex %in% heterogametic
      is_homo <- !is.na(sex) & !is_hetero
      if (has_x) {
        # homogametic gets full ploidy, heterogametic is hemizygous,
        # unknown sex stays 0L (excluded on X/Z)
        x_mode[is_homo] <- base_mode[is_homo]
        x_mode[is_hetero] <- hemi_mode[is_hetero]
      }
      if (has_y) {
        # homogametic and unknown sex stay 0L (excluded on Y/W)
        y_mode[is_hetero] <- hemi_mode[is_hetero]
      }
    }
  }

  indiv_mode <- cbind(base_mode, x_mode, y_mode, hemi_mode)
  storage.mode(indiv_mode) <- "integer"
  list(locus_class = locus_class, indiv_mode = indiv_mode)
}

# Inform the user once per call how many unknown-sex individuals are ignored on
# sex chromosomes (X/Z and Y/W).
.sex_unknown_message <- function(n_unknown, n_indiv, has_sex_col,
                                 is_column_only, has_x, has_y, sex_system) {
  x_chr <- if (sex_system == "ZW") "Z" else "X"
  y_chr <- if (sex_system == "ZW") "W" else "Y"
  chr_lbl <- paste(c(if (has_x) x_chr, if (has_y) y_chr), collapse = "/")
  all_lbl <- if (n_indiv == 1L) {
    "1 individual was"
  } else {
    paste("all", n_indiv, "individuals were")
  }
  if (is_column_only) {
    message(
      "Sex is not available on the genotypes column alone: ", all_lbl,
      " ignored on ", chr_lbl,
      " (pass the gen_tibble to use its 'sex' column; see indiv_sex_check() ",
      "and gt_assign_sex())."
    )
  } else if (!has_sex_col) {
    message(
      "No 'sex' column found: ", all_lbl, " ignored on ", chr_lbl,
      " (add a 'sex' column, or see indiv_sex_check() and gt_assign_sex())."
    )
  } else if (n_unknown == n_indiv) {
    subj <- if (n_indiv == 1L) {
      "1 individual has unknown sex and was"
    } else {
      paste("All", n_indiv, "individuals have unknown sex and were")
    }
    message(
      subj, " ignored on ", chr_lbl,
      " (see indiv_sex_check() and gt_assign_sex())."
    )
  } else {
    subj <- if (n_unknown == 1L) {
      paste("1 of", n_indiv, "individuals has unknown sex and was")
    } else {
      paste(n_unknown, "of", n_indiv, "individuals have unknown sex and were")
    }
    message(
      subj, " ignored on ", chr_lbl,
      " (see indiv_sex_check() and gt_assign_sex())."
    )
  }
}

# Resolve which loci and sex-aware ploidy plan to use for allele-count
# population genetics functions (Hudson Fst, PBS, Tajima's D, SFS and their
# windowed/jackknife/bootstrap variants).
#
# - Purely autosomal / PAR inputs take the fast O(levels) path and return
#   `plan = NULL` (the caller runs its existing autosomal C++ kernel with zero
#   overhead).
# - When `sex_chromosomes = TRUE` (for chromosome-separated windowed scans),
#   all chromosomes are kept and a class-partitioned `.sex_class_plan()` is
#   returned.
# - When `sex_chromosomes = FALSE` and both autosomal and non-autosomal loci
#   are present, loci are restricted to autosomes + PAR via
#   `.gt_autosomes_only()` (with its standard message) and `plan = NULL`.
# - When no autosomal/PAR loci are present and all loci belong to a single
#   non-autosomal class (X, Z, Y, W or MT), a `.sex_class_plan()` is returned.
# - When multiple classes (PAR included) are mixed without autosomes and
#   `sex_chromosomes = FALSE`, an informative error is raised so distinct
#   effective-population-size classes are never silently pooled.
.gt_allele_count_loci <- function(.x, loci_cols = NULL,
                                  sex_chromosomes = FALSE,
                                  allow_sex_arg = FALSE,
                                  return_keep = FALSE) {
  if (!is.logical(sex_chromosomes) || length(sex_chromosomes) != 1L ||
        is.na(sex_chromosomes)) {
    stop("`sex_chromosomes` must be TRUE or FALSE")
  }
  if (inherits(.x, "vctrs_bigSNP")) {
    geno <- .x
    tbl <- NULL
  } else if (is.data.frame(.x) && ("genotypes" %in% names(.x)) &&
               inherits(.x$genotypes, "vctrs_bigSNP")) {
    geno <- .x$genotypes
    tbl <- .x
  } else {
    return(list(x = .x, plan = NULL, keep = NULL))
  }
  if (isTRUE(attr(geno, "autosomes_only"))) {
    return(list(x = .x, plan = NULL, keep = NULL))
  }
  if (!sex_chromosomes) {
    status <- .fast_autosome_status(geno)
    if (identical(status, "autosomes_only")) {
      return(list(x = .set_autosomes_only(.x), plan = NULL, keep = NULL))
    }
    if (identical(status, "mixed_with_autosomes")) {
      if (return_keep) {
        res <- .gt_autosomes_only(
          .x, loci_cols = loci_cols, return_keep = TRUE
        )
        return(list(x = res$x, plan = NULL, keep = res$keep))
      }
      return(list(
        x = .gt_autosomes_only(.x, loci_cols = loci_cols),
        plan = NULL,
        keep = NULL
      ))
    }
  }
  locus_types <- non_autosomal_locus_types(geno)
  if (is.null(locus_types)) {
    return(list(x = .set_autosomes_only(.x), plan = NULL, keep = NULL))
  }
  present <- tabulate(locus_types, nbins = length(chromosome_type_levels)) > 0L
  if (sex_chromosomes) {
    plan <- .sex_class_plan(geno, locus_types, tbl = tbl)
    return(list(x = .x, plan = plan, keep = NULL))
  }
  if (present[1L]) {
    if (return_keep) {
      res <- .gt_autosomes_only(.x, loci_cols = loci_cols, return_keep = TRUE)
      return(list(x = res$x, plan = NULL, keep = res$keep))
    }
    return(list(
      x = .gt_autosomes_only(.x, loci_cols = loci_cols),
      plan = NULL,
      keep = NULL
    ))
  }
  # without autosomes, PAR loci are a class of their own (e.g. chromosome X
  # with a declared PAR: neither drop its X loci nor pool them with the PAR)
  non_auto_codes <- which(present)
  if (length(non_auto_codes) == 1L) {
    plan <- .sex_class_plan(geno, locus_types, tbl = tbl)
    return(list(x = .x, plan = plan, keep = NULL))
  }
  extra <- if (allow_sex_arg) " or set `sex_chromosomes = TRUE`" else ""
  stop(
    "loci belong to multiple non-autosomal chromosome types (",
    paste(chromosome_type_levels[non_auto_codes], collapse = ", "),
    "): select a single chromosome type with select_loci_if() ",
    "(e.g. loci_chromosome_types(genotypes) == 'X')", extra
  )
}

# For each locus in `loci` (defaulting to `attr(genotypes, "loci")`), return
# the 1-based row index of `attr(genotypes, "chr_types")$par` that contains it
# (0L outside any positional PAR region), or NULL if no locus falls in a
# positional PAR region. Operates on integer chromosome codes without expanding
# character vectors of length m.
.par_region_ids <- function(genotypes, loci = NULL) {
  chr_types <- attr(genotypes, "chr_types")
  par <- chr_types$par
  if (is.null(par) || nrow(par) == 0L) {
    return(NULL)
  }
  if (is.null(loci)) {
    loci <- attr(genotypes, "loci")
  }
  n_loci <- nrow(loci)
  if (n_loci == 0L || !"position" %in% names(loci)) {
    return(NULL)
  }
  x_code <- match("X", chromosome_type_levels)
  z_code <- match("Z", chromosome_type_levels)
  if (is_int_column(loci$chromosome)) {
    # fast exit on integer chromosomes without calling unique()/sidecar_fetch()
    # when no locus sits on an X/Z chromosome
    special <- int_chromosome_types(genotypes, chr_types)
    xz_codes <- special$code[special$type %in% c(x_code, z_code)]
    if (length(xz_codes) == 0L || !any(loci$chromosome %in% xz_codes)) {
      return(NULL)
    }
  }
  chr <- chromosome_index(genotypes, loci$chromosome)
  chr_name_types <- chromosome_name_type_index(chr$names, chr_types)
  xz_chr_idx <- which(chr_name_types %in% c(x_code, z_code))
  if (length(xz_chr_idx) == 0L) {
    return(NULL)
  }
  on_xz <- which(chr$index %in% xz_chr_idx)
  if (length(on_xz) == 0L) {
    return(NULL)
  }
  pos_xz <- loci$position[on_xz]
  chr_xz <- chr$index[on_xz]
  region_xz <- integer(length(on_xz))
  for (i in seq_len(nrow(par))) {
    if (is.na(par$chromosome[i])) {
      target_chr <- xz_chr_idx[chr_name_types[xz_chr_idx] == x_code]
    } else {
      target_chr <- xz_chr_idx[chr$names[xz_chr_idx] == par$chromosome[i]]
    }
    if (length(target_chr) == 0L) {
      next
    }
    in_region <- !is.na(pos_xz) & (chr_xz %in% target_chr) &
      (pos_xz >= par$start[i]) & (pos_xz <= par$end[i])
    region_xz[in_region & region_xz == 0L] <- i
  }
  if (!any(region_xz > 0L)) {
    return(NULL)
  }
  region <- integer(n_loci)
  region[on_xz] <- region_xz
  list(region = region, chr = chr)
}

# Give the PAR loci on a chromosome of type X or Z their own chromosome names
# (PAR1, PAR2, ... for the first, second, ... region declared in `par`, see
# gt_set_chromosome_types()), so that no window or block pools diploid PAR loci
# with sex-linked loci, or spans across separate PAR regions (whether or not
# non-PAR sex-chromosome loci are retained). Disambiguates labels only if they
# collide with an existing chromosome name. Works on integer factor codes to
# avoid expanding a character vector of length m.
.split_par_chromosomes <- function(loci_table, genotypes, plan = NULL) {
  par_info <- .par_region_ids(genotypes, loci = loci_table)
  if (is.null(par_info)) {
    return(loci_table)
  }
  region <- par_info$region
  chr <- par_info$chr
  is_par <- which(region > 0L)
  par_chr_idx <- chr$index[is_par]
  par_reg <- region[is_par]
  # distinct (original chromosome, PAR region) pairs in region order
  pair_df <- unique(data.frame(
    chr_i = par_chr_idx,
    reg = par_reg,
    stringsAsFactors = FALSE
  ))
  pair_df <- pair_df[order(pair_df$reg, pair_df$chr_i), , drop = FALSE]
  reg_counts <- tabulate(pair_df$reg, nbins = max(pair_df$reg))
  new_levels <- chr$names
  pair_level <- integer(nrow(pair_df))
  for (k in seq_len(nrow(pair_df))) {
    r <- pair_df$reg[k]
    orig_name <- chr$names[pair_df$chr_i[k]]
    lbl <- paste0("PAR", r)
    if ((reg_counts[r] > 1L) || (lbl %in% new_levels)) {
      cand <- paste0(orig_name, "_PAR", r)
      suffix <- 1L
      while (cand %in% new_levels) {
        cand <- paste0(orig_name, "_PAR", r, "_", suffix)
        suffix <- suffix + 1L
      }
      lbl <- cand
    }
    new_levels <- c(new_levels, lbl)
    pair_level[k] <- length(new_levels)
  }
  new_idx <- as.integer(chr$index)
  if (nrow(pair_df) == 1L) {
    new_idx[is_par] <- pair_level[1L]
  } else {
    # map each PAR locus to its pair_level
    n_chr <- as.double(length(chr$names))
    pair_key <- as.double(pair_df$reg - 1L) * n_chr + as.double(pair_df$chr_i)
    loc_key <- as.double(par_reg - 1L) * n_chr + as.double(par_chr_idx)
    new_idx[is_par] <- pair_level[match(loc_key, pair_key)]
  }
  loci_table$chromosome <- structure(
    new_idx,
    levels = new_levels,
    class = "factor"
  )
  loci_table
}

# Contiguous chromosome runs for LD pruning and clumping, splitting at
# PAR/non-PAR and PAR1/PAR2 boundaries whenever sex chromosomes or positional
# PAR regions are present (zero overhead on plain autosomal data).
.ld_chrom_runs <- function(geno, loci, plan = NULL, used_id = NULL) {
  chrom <- if (is.null(used_id)) loci$chromosome else loci$chromosome[used_id]
  has_par <- !is.null(attr(geno, "chr_types")$par)
  if (is.null(plan) && !has_par) {
    return(vctrs::vec_unrep(chrom))
  }
  par_info <- if (has_par) .par_region_ids(geno, loci = loci) else NULL
  if (is.null(plan) && is.null(par_info)) {
    return(vctrs::vec_unrep(chrom))
  }
  n <- length(chrom)
  if (n == 0L) {
    return(list(key = chrom, times = integer(0)))
  }
  chr_runs <- vctrs::vec_unrep(chrom)
  if (n == 1L) {
    return(chr_runs)
  }
  cls <- if (is.null(plan)) {
    NULL
  } else if (is.null(used_id)) {
    plan$locus_class
  } else {
    plan$locus_class[used_id]
  }
  reg <- if (is.null(par_info)) {
    NULL
  } else if (is.null(used_id)) {
    par_info$region
  } else {
    par_info$region[used_id]
  }
  chr_ends <- cumsum(chr_runs$times)
  is_break <- logical(n - 1L)
  if (length(chr_ends) > 1L) {
    is_break[chr_ends[-length(chr_ends)]] <- TRUE
  }
  if (!is.null(cls)) {
    is_break <- is_break | (cls[-1L] != cls[-n])
  }
  if (!is.null(reg)) {
    is_break <- is_break | (reg[-1L] != reg[-n])
  }
  starts <- c(1L, which(is_break) + 1L)
  ends <- c(starts[-1L] - 1L, n)
  list(key = chrom[starts], times = ends - starts + 1L)
}

# Warn that blocks of loci are not independent on chromosomes that do not
# recombine (Y, W and MT), where all the loci share a single genealogy.
.warn_nonrecombining_blocks <- function(plan) {
  if (!is.null(plan) && any(plan$locus_class >= 2L)) {
    warning(
      "Y, W and MT do not recombine, so blocks of their loci are not ",
      "independent: the standard errors (or the spread of the bootstrap ",
      "replicates) are underestimated",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Reject diploid-only Fst methods (Nei87, WC84) when computing on sex
# chromosomes or MT.
.check_fst_sex_method <- function(plan, method) {
  if (!is.null(plan) && method != "Hudson") {
    stop(
      "only `method = 'Hudson'` is supported on sex chromosomes and MT ",
      "(Nei87 and WC84 assume diploid genotypes for all individuals)"
    )
  }
  invisible(TRUE)
}
