#' Check the sex of individuals from their sex chromosomes
#'
#' Estimate the sex of each individual from the inbreeding coefficient F of
#' its X chromosome (optionally also using genotypes on the Y chromosome),
#' compare it with the sex recorded in the `sex` column of the `gen_tibble`
#' (as PLINK 1.9's `--check-sex`), and report per-individual sex-chromosome
#' coherence diagnostics.
#'
#' @details Males have a single X chromosome, so their genotypes on X are
#'   homozygous (stored as homozygotes, as in PLINK), and their F on X is
#'   close to 1; females have two, and an F close to 0. F is computed as in
#'   PLINK 1.9 (`--check-sex`, the same F as `--het`): for each individual,
#'   F = (O - E) / (N - E), where N is the number of polymorphic loci on X at
#'   which it is genotyped, O the number of those at which it is homozygous,
#'   and E the number expected under Hardy-Weinberg equilibrium (the sum of
#'   1 - 2pq over those loci, where p is the frequency of the alternate
#'   allele, without a small-sample correction). Loci that are monomorphic
#'   (or with no genotypes) are not used for F. Allele frequencies are
#'   computed as PLINK 1.9 computes them on the X chromosome: from the
#'   founders (individuals with no known parent in the columns `paternal_ID`
#'   and `maternal_ID`, if present), counting one allele for each male (whose
#'   heterozygous genotypes are missing) and two for each other individual.
#'
#'   An individual is male if F is larger than `min_male_xf`, and female if F
#'   is smaller than `max_female_xf`; otherwise (or if it has no genotype on
#'   X), its X-inferred sex is unknown (`NA`). With `ycount = TRUE`, the
#'   number of its non-missing genotypes on the Y chromosome must also be at
#'   least `min_male_ycount` for a male, and at most `max_female_ycount` for
#'   a female, matching PLINK 1.9's `--check-sex ycount`. With
#'   `ycount = "auto"`, both X F and the Y call rate (`max_female_y_rate` and
#'   `min_male_y_rate`) are used whenever Y loci are present. When X loci are
#'   present alongside Y loci and an individual has no usable X F (`f` is
#'   `NaN`, either because its X genotypes are all missing or because all X
#'   loci in the dataset are monomorphic), strong positive Y evidence
#'   (`y_call_rate >= min_male_y_rate`) still infers a male, zero Y calls
#'   gives `"no_data"`, and low or intermediate Y calls
#'   (`0 < y_call_rate < min_male_y_rate`) give `"ambiguous"` (`snp_sex = NA`)
#'   rather than inferring a female from Y absence alone. By contrast, in
#'   genuinely Y-only datasets (with no X loci at all), sex is inferred from
#'   `y_call_rate` alone (`f` is `NaN`), so `y_call_rate <= max_female_y_rate`
#'   (including `0`) infers a female and `y_call_rate >= min_male_y_rate`
#'   infers a male. Only loci of type `"X"` and `"Y"` are used: loci in the
#'   pseudo-autosomal regions should be declared as such (see
#'   [gt_set_chromosome_types()]), as with PLINK's `--split-x`.
#'
#'   In addition to the PLINK 1.9 columns, `indiv_sex_check()` reports
#'   per-individual counts of called and heterozygous genotypes on sex
#'   chromosomes and mtDNA (`n_x_called`, `n_x_het`, and when present
#'   `n_y_called`, `n_y_het`, `y_call_rate` and `n_mt_het`) together with a
#'   `coherence` classification:
#'   * `"ok"`: recorded sex matches genetic sex (across X and Y if both are
#'     present) with zero incoherent calls (no X or Y heterozygotes in the
#'     heterogametic sex, no Y calls in the homogametic sex, and no MT
#'     heterozygotes).
#'   * `"fixable"`: recorded sex matches genetic sex, with sporadic
#'     incoherent calls (> 0) at a rate not exceeding `max_incoherent_rate`
#'     on X and Y (see [gt_fix_sex_genotypes()]).
#'   * `"unassigned"`: recorded sex is `NA`, genetic sex is unambiguously
#'     inferred (coherent across X and Y if both are present), and incoherent
#'     call rates on X and Y do not exceed `max_incoherent_rate` (see
#'     [gt_assign_sex()]).
#'   * `"mismatch"`: recorded sex is known and contradicts unambiguous
#'     genetic sex, or matches unambiguous genetic sex with an incoherent call
#'     rate above `max_incoherent_rate` on X or Y.
#'   * `"ambiguous"`: intermediate X F (`max_female_xf <= f <= min_male_xf`),
#'     intermediate Y call rate (`max_female_y_rate < y_call_rate <
#'     min_male_y_rate`), X and Y signals contradicting each other (e.g.
#'     XXY, XO, contamination or unsplit PAR), or unassigned sex with
#'     incoherent rate above `max_incoherent_rate`.
#'   * `"no_data"`: no usable non-missing genotypes on X/Z or Y/W.
#'
#'   When X/Z loci and heterogametic individuals are present,
#'   `indiv_sex_check()` also performs a locus-level sanity check: if any X/Z
#'   locus is heterozygous in more than 5% of called heterogametic individuals
#'   (with at least 2 heterozygous calls), those loci are attached as the
#'   `"suspicious_x_loci"` attribute on the returned tibble and a message is
#'   emitted (unless `quiet = TRUE`) flagging possible unsplit PARs or
#'   paralogs.
#'
#'   If `.x` has been imputed (see [gt_has_imputed()]), `indiv_sex_check()`
#'   always reads observed genotypes (`CODE_012`) without changing
#'   [gt_uses_imputed()], so imputed genotypes (such as imputed calls on Y/W)
#'   never contaminate sex inference or coherence counts.
#'
#'   **Pseudohaploid (aDNA) individuals**: pseudohaploid genotypes are coded as
#'   homozygotes (`0` or `2`), so X/Z heterozygosity `f` is uninformative and is
#'   returned as `NaN` (pseudohaploid founders contribute one allele copy to X/Z
#'   allele frequencies in mixed datasets). When Y/W loci are present,
#'   pseudohaploid sex is inferred from the Y/W-to-autosome call-rate ratio
#'   (`y_auto_ratio = y_call_rate / auto_call_rate`) whenever autosomal loci are
#'   present — accounting for low sequencing coverage where haploid Y/W call
#'   rate scales linearly with autosomal call rate (`y_auto_ratio >=
#'   min_male_y_ratio` for the heterogametic sex, and `y_auto_ratio <=
#'   max_female_y_ratio` with at least 3 Y/W calls expected in the
#'   heterogametic sex, even at `min_male_y_ratio`, for the homogametic sex:
#'   with the default ratio, the number of Y/W loci times the autosomal call
#'   rate should be at least 10, so that with fewer than 10 Y/W loci no
#'   individual is assigned to the homogametic sex).
#'   Without autosomal loci, the call rate of X/Z is used in the same way (it
#'   is similar to that of Y/W in the heterogametic sex) or, with Y/W loci
#'   only, `y_call_rate`, which can not tell low coverage from the homogametic
#'   sex. Both pure-pseudohaploid and mixed diploid + pseudohaploid
#'   datasets are supported; in mixed datasets, diploid individuals continue to
#'   use X/Z `F` (and Y/W according to `ycount`) while pseudohaploid
#'   individuals use Y/W call-rate ratios.
#'
#'   In ZW systems (e.g. birds), females are the heterogametic sex: Z and W
#'   take the place of X and Y, and a high F on Z or high call rate on W
#'   means a female (the thresholds named after males then apply to females,
#'   and vice versa).
#'
#'   The chromosomes must be recognised as sex chromosomes from their names,
#'   or declared with [gt_set_chromosome_types()] (e.g. PLINK's numeric codes,
#'   with `chr_set = "human"`).
#' @references Purcell S, Neale B, Todd-Brown K, Thomas L, Ferreira MAR,
#'   Bender D, Maller J, Sklar P, de Bakker PIW, Daly MJ, Sham PC (2007)
#'   PLINK: a tool set for whole-genome association and population-based
#'   linkage analyses. American Journal of Human Genetics, 81(3), 559-575.
#'   \doi{10.1086/519795}
#' @param .x a [`gen_tibble`]; if it has a column `sex` (e.g. as read from a
#'   PLINK .fam file), the sex of each individual is checked against it. The
#'   `sex` column can be a factor or a character vector ("female" and "male",
#'   or "F" and "M"), or PLINK's codes (2 for females, 1 for males, 0 for
#'   unknown).
#' @param max_female_xf the largest F of a female (homogametic sex; 0.2 by
#'   default, as in PLINK 1.9).
#' @param min_male_xf the smallest F of a male (heterogametic sex; 0.8 by
#'   default, as in PLINK 1.9).
#' @param ycount controls how Y (or W) chromosome genotypes affect `snp_sex`
#'   and `status`: `FALSE` (default) uses X/Z F alone (matching PLINK 1.9's
#'   `--check-sex`); `TRUE` uses Y/W counts with `max_female_ycount` and
#'   `min_male_ycount` (matching PLINK 1.9's `--check-sex ycount`, or
#'   `y_call_rate` in Y/W-only datasets); `"auto"` uses X/Z F together with
#'   `y_call_rate` whenever Y/W loci are present (and works on Y/W-only
#'   datasets). Note that the `coherence` column always incorporates Y/W
#'   when Y/W loci are present.
#' @param max_female_ycount the largest number of genotypes on Y of a female
#'   (with `ycount = TRUE`; 0 by default, as in PLINK 1.9).
#' @param min_male_ycount the smallest number of genotypes on Y of a male
#'   (with `ycount = TRUE`; 0 by default, as in PLINK 1.9).
#' @param max_female_y_rate the largest Y/W call rate of the homogametic sex
#'   (0.05 by default) used for `coherence` and `ycount = "auto"`.
#' @param min_male_y_rate the smallest Y/W call rate of the heterogametic sex
#'   (0.5 by default) used for `coherence` and `ycount = "auto"`.
#' @param max_female_y_ratio the largest Y/W-to-autosome call-rate ratio of a
#'   homogametic pseudohaploid individual (0.05 by default; Y/W-to-X/Z if
#'   there are no autosomal loci).
#' @param min_male_y_ratio the smallest Y/W-to-autosome call-rate ratio of a
#'   heterogametic pseudohaploid individual (0.3 by default; Y/W-to-X/Z if
#'   there are no autosomal loci).
#' @param max_incoherent_rate maximum allowed rate of incoherent genotypes on
#'   X/Z (heterozygote rate in the heterogametic sex) or Y/W (call rate in
#'   the homogametic sex, heterozygote rate in the heterogametic sex) for an
#'   individual to be classified as `"fixable"` or `"unassigned"` rather than
#'   `"mismatch"` or `"ambiguous"` (0.05 by default).
#' @param quiet boolean; if `TRUE`, suppresses the message about suspicious
#'   X/Z loci with high heterozygosity in heterogametic individuals.
#' @param ... currently unused.
#' @returns a tibble with one row per individual (in the order of `.x`) and
#'   the columns of PLINK's `.sexcheck` file: `id`; `sex`, the recorded sex (a
#'   factor with levels `"female"` and `"male"`; `NA` if unknown, or if `.x`
#'   has no `sex` column); `snp_sex`, the sex estimated from the genotypes;
#'   `status`, `"OK"` if the recorded and estimated sexes are known and the
#'   same, and `"PROBLEM"` otherwise; `f`, the F of the X/Z chromosome (`NaN`
#'   without usable genotypes on X/Z); `y_count` (only when `ycount = TRUE`),
#'   the number of non-missing genotypes on Y/W; plus coherence diagnostics
#'   `n_x_called`, `n_x_het`, (when Y/W loci are present) `n_y_called`,
#'   `n_y_het`, `y_call_rate`, (when pseudohaploid individuals, autosomes and
#'   Y/W loci are all present) `auto_call_rate` and `y_auto_ratio`, (when MT
#'   loci are present) `n_mt_het`, and `coherence`. If any X/Z loci exceed 5%
#'   heterozygosity (with at least 2 heterozygous calls) in heterogametic
#'   individuals, a tibble of those loci is attached as attribute
#'   `"suspicious_x_loci"`.
#' @seealso [gt_assign_sex()], [gt_fix_sex_genotypes()],
#'   [gt_set_chromosome_types()]
#' @export
#' @examples
#' # three females and two males (hemizygous on X, so homozygous), with
#' # five loci on the X chromosome; the last individual is recorded as a
#' # female, but its genotypes are those of a male
#' x_genotypes <- rbind(
#'   c(1, 0, 2, 1, 1),
#'   c(0, 1, 1, 2, 1),
#'   c(1, 1, 0, 1, 2),
#'   c(2, 0, 2, 0, 2),
#'   c(0, 2, 0, 2, 0)
#' )
#' x_loci <- data.frame(
#'   name = paste0("x", 1:5), chromosome = "X", position = 1:5 * 1000,
#'   genetic_dist = 0, allele_ref = "A", allele_alt = "G"
#' )
#' example_gt <- gen_tibble(x_genotypes,
#'   loci = x_loci,
#'   indiv_meta = data.frame(
#'     id = paste0("ind", 1:5),
#'     sex = c("female", "female", "female", "male", "female")
#'   ),
#'   backingfile = tempfile("sex_check_"),
#'   quiet = TRUE
#' )
#' indiv_sex_check(example_gt)
indiv_sex_check <- function(.x, max_female_xf = 0.2, min_male_xf = 0.8,
                            ycount = FALSE, max_female_ycount = 0,
                            min_male_ycount = 0,
                            max_female_y_rate = 0.05,
                            min_male_y_rate = 0.5,
                            max_female_y_ratio = 0.05,
                            min_male_y_ratio = 0.3,
                            max_incoherent_rate = 0.05,
                            quiet = FALSE, ...) {
  rlang::check_dots_empty()
  stopifnot_gen_tibble(.x)
  stopifnot_dip_pseudo(.x)
  validate_sex_check_args(
    max_female_xf = max_female_xf,
    min_male_xf = min_male_xf,
    ycount = ycount,
    max_female_y_rate = max_female_y_rate,
    min_male_y_rate = min_male_y_rate,
    max_female_y_ratio = max_female_y_ratio,
    min_male_y_ratio = min_male_y_ratio,
    max_incoherent_rate = max_incoherent_rate,
    quiet = quiet
  )
  if (is.logical(ycount)) {
    ycount <- unname(ycount)
  }
  # the sex of individuals is checked over all of them, whatever their groups
  .x <- dplyr::ungroup(.x)
  # identify pseudohaploid individuals (ploidy 1 in a pseudohaploid gen_tibble)
  is_pseudo <- is_pseudohaploid(.x) & (indiv_ploidy(.x) == 1)
  has_pseudo <- any(is_pseudo)
  all_pseudo <- nrow(.x) > 0L && all(is_pseudo)

  # identify the sex system (XY or ZW) and indices of X/Z, Y/W and MT loci
  locus_types <- loci_type_index(.x$genotypes)
  sys <- sex_system_info(locus_types)
  check_sex_chr_availability(
    sys, ycount,
    has_pseudo = has_pseudo,
    all_pseudo = all_pseudo,
    quiet = quiet
  )

  # recorded sex (1 for males, 2 for females, NA if unknown)
  recorded_sex <- .gt_sex(.x)

  # block-wise scan of X/Z loci (for PLINK F and all-X coherence counts)
  x_scan <- scan_x_loci(
    .x = .x,
    x_loci = sys$x_loci,
    recorded_sex = recorded_sex,
    heterogametic = sys$heterogametic,
    is_pseudo = is_pseudo
  )
  # without any polymorphic X locus, error if diploids require X or Y is absent
  if (!all_pseudo && x_scan$n_x_used == 0L &&
        (identical(ycount, FALSE) || length(sys$y_loci) == 0L)) {
    stop(
      "the sex check requires at least one polymorphic locus on the X (or ",
      "Z) chromosome"
    )
  }

  # block-wise scan of Y/W and MT loci (for call rates and het counts)
  ymt_scan <- scan_y_mt_loci(
    .x = .x,
    y_loci = sys$y_loci,
    mt_loci = sys$mt_loci
  )
  has_x <- x_scan$n_x_used > 0L
  has_y <- length(sys$y_loci) > 0L
  has_mt <- length(sys$mt_loci) > 0L

  # autosomal call rate for pseudohaploid Y/W-to-autosome ratio (zero overhead
  # when there are no pseudohaploid individuals)
  auto_scan <- NULL
  has_auto <- FALSE
  if (has_pseudo && has_y) {
    auto_loci <- which(
      locus_types %in% match(autosomal_types, chromosome_type_levels)
    )
    if (length(auto_loci) > 0L) {
      has_auto <- TRUE
      auto_scan <- scan_auto_call_rate(.x, auto_loci, ymt_scan$y_call_rate)
    }
  }

  # infer genetic sex from X F and Y call rate / ratio
  inferred <- infer_genetic_sex(
    f = x_scan$f,
    has_x = has_x,
    has_x_loci = length(sys$x_loci) > 0L,
    n_x_called = x_scan$n_x_called,
    y_call_rate = ymt_scan$y_call_rate,
    n_y_called = ymt_scan$n_y_called,
    n_y_loci = length(sys$y_loci),
    n_x_loci = length(sys$x_loci),
    has_y = has_y,
    is_pseudo = is_pseudo,
    has_auto = has_auto,
    auto_call_rate = if (has_auto) auto_scan$auto_call_rate else NULL,
    n_auto_called = if (has_auto) auto_scan$n_auto_called else NULL,
    y_auto_ratio = if (has_auto) auto_scan$y_auto_ratio else NULL,
    heterogametic = sys$heterogametic,
    homogametic = sys$homogametic,
    max_female_xf = max_female_xf,
    min_male_xf = min_male_xf,
    max_female_y_rate = max_female_y_rate,
    min_male_y_rate = min_male_y_rate,
    max_female_y_ratio = max_female_y_ratio,
    min_male_y_ratio = min_male_y_ratio
  )

  # estimate snp_sex according to ycount mode (preserving PLINK 1.9 parity)
  snp_sex <- resolve_snp_sex(
    ycount = ycount,
    inferred = inferred,
    f = x_scan$f,
    n_y_called = ymt_scan$n_y_called,
    has_x_loci = length(sys$x_loci) > 0L,
    is_pseudo = is_pseudo,
    heterogametic = sys$heterogametic,
    homogametic = sys$homogametic,
    max_female_xf = max_female_xf,
    min_male_xf = min_male_xf,
    max_female_ycount = max_female_ycount,
    min_male_ycount = min_male_ycount
  )

  # as PLINK, the status is "OK" only if both sexes are known and the same
  status <- ifelse(
    !is.na(recorded_sex) & !is.na(snp_sex) & (recorded_sex == snp_sex),
    "OK", "PROBLEM"
  )

  # per-individual coherence status combining X, Y and MT diagnostics
  coherence <- classify_sex_coherence(
    recorded_sex = recorded_sex,
    genetic_sex = inferred$genetic_sex,
    no_data = inferred$no_data,
    heterogametic = sys$heterogametic,
    n_x_called = x_scan$n_x_called,
    n_x_het = x_scan$n_x_het,
    has_y = has_y,
    n_y_called = ymt_scan$n_y_called,
    n_y_het = ymt_scan$n_y_het,
    y_call_rate = ymt_scan$y_call_rate,
    has_mt = has_mt,
    n_mt_het = ymt_scan$n_mt_het,
    max_incoherent_rate = max_incoherent_rate
  )

  # assemble output tibble (PLINK columns first, then coherence diagnostics)
  res <- tibble::tibble(
    id = .x$id,
    sex = sex_factor(recorded_sex),
    snp_sex = sex_factor(snp_sex),
    status = status,
    f = x_scan$f
  )
  if (identical(ycount, TRUE)) {
    res$y_count <- as.integer(ymt_scan$n_y_called)
  }
  res$n_x_called <- x_scan$n_x_called
  res$n_x_het <- x_scan$n_x_het
  if (has_y) {
    res$n_y_called <- ymt_scan$n_y_called
    res$n_y_het <- ymt_scan$n_y_het
    res$y_call_rate <- ymt_scan$y_call_rate
  }
  if (has_auto) {
    res$auto_call_rate <- auto_scan$auto_call_rate
    res$y_auto_ratio <- auto_scan$y_auto_ratio
  }
  if (has_mt) {
    res$n_mt_het <- ymt_scan$n_mt_het
  }
  res$coherence <- coherence

  # locus-level sanity check for suspicious X/Z loci (possible PAR or paralogs)
  if (length(sys$x_loci) > 0L) {
    hetero_mask <- (inferred$genetic_sex %in% sys$heterogametic) |
      (is.na(inferred$genetic_sex) & (recorded_sex %in% sys$heterogametic))
    susp <- find_suspicious_x_loci(
      .x = .x,
      x_loci = sys$x_loci,
      hetero_mask = hetero_mask,
      n_x_het = x_scan$n_x_het
    )
    if (!is.null(susp)) {
      attr(res, "suspicious_x_loci") <- susp
      if (!quiet) {
        n_susp <- nrow(susp)
        loc_word <- if (n_susp == 1L) "locus" else "loci"
        message(
          n_susp, " ", loc_word, " on ", sys$x_type, " ",
          if (n_susp == 1L) "has" else "have",
          " >5% heterozygous genotypes in ", sys$hetero_label,
          " individuals (possible unsplit PAR or paralogs); see ",
          "attr(res, \"suspicious_x_loci\")"
        )
      }
    }
  }
  res
}

# validate thresholds and flags passed to indiv_sex_check()
validate_sex_check_args <- function(max_female_xf, min_male_xf, ycount,
                                    max_female_y_rate, min_male_y_rate,
                                    max_female_y_ratio, min_male_y_ratio,
                                    max_incoherent_rate, quiet) {
  valid_ycount <- (is.logical(ycount) && length(ycount) == 1L &&
                     !is.na(ycount)) || identical(ycount, "auto")
  if (!valid_ycount) {
    stop("'ycount' should be FALSE, TRUE, or \"auto\"", call. = FALSE)
  }
  check_scalar_num <- function(val, name, lo = -Inf, hi = Inf) {
    if (!is.numeric(val) || length(val) != 1L || is.na(val) ||
          !is.finite(val) || val < lo || val > hi) {
      stop("'", name, "' should be a single finite number in [", lo, ", ", hi,
        "]",
        call. = FALSE
      )
    }
  }
  check_scalar_num(max_female_xf, "max_female_xf")
  check_scalar_num(min_male_xf, "min_male_xf")
  if (max_female_xf > min_male_xf) {
    stop("'max_female_xf' must be less than or equal to 'min_male_xf'",
      call. = FALSE
    )
  }
  check_scalar_num(max_female_y_rate, "max_female_y_rate", 0, 1)
  check_scalar_num(min_male_y_rate, "min_male_y_rate", 0, 1)
  if (max_female_y_rate >= min_male_y_rate) {
    stop("'max_female_y_rate' must be strictly less than 'min_male_y_rate'",
      call. = FALSE
    )
  }
  check_scalar_num(max_female_y_ratio, "max_female_y_ratio", 0, Inf)
  check_scalar_num(min_male_y_ratio, "min_male_y_ratio", 0, Inf)
  if (max_female_y_ratio >= min_male_y_ratio) {
    stop("'max_female_y_ratio' must be strictly less than 'min_male_y_ratio'",
      call. = FALSE
    )
  }
  check_scalar_num(max_incoherent_rate, "max_incoherent_rate", 0, 1)
  if (!is.logical(quiet) || length(quiet) != 1L || is.na(quiet)) {
    stop("'quiet' should be TRUE or FALSE", call. = FALSE)
  }
  invisible(NULL)
}

# describe the sex-chromosome system and locus indices of a gen_tibble
sex_system_info <- function(locus_types) {
  sex_system <- gt_sex_system(locus_types)
  if (sex_system == "ZW") {
    x_type <- "Z"
    y_type <- "W"
    heterogametic <- 2L
    homogametic <- 1L
    hetero_label <- "female"
  } else {
    x_type <- "X"
    y_type <- "Y"
    heterogametic <- 1L
    homogametic <- 2L
    hetero_label <- "male"
  }
  list(
    system = sex_system,
    x_type = x_type,
    y_type = y_type,
    heterogametic = heterogametic,
    homogametic = homogametic,
    hetero_label = hetero_label,
    x_loci = which(locus_types == match(x_type, chromosome_type_levels)),
    y_loci = which(locus_types == match(y_type, chromosome_type_levels)),
    mt_loci = which(locus_types == match("MT", chromosome_type_levels))
  )
}

# check that the requested sex chromosomes exist for the chosen ycount mode
check_sex_chr_availability <- function(sys, ycount, has_pseudo = FALSE,
                                       all_pseudo = FALSE, quiet = FALSE) {
  if (all_pseudo) {
    if (length(sys$y_loci) == 0L) {
      stop(
        "sex inference for pseudohaploid individuals requires loci on the Y ",
        "(or W) chromosome: name it Y (or W), or declare it with ",
        "gt_set_chromosome_types()"
      )
    }
    return(invisible(NULL))
  }
  if (identical(ycount, FALSE)) {
    if (length(sys$x_loci) == 0L) {
      stop(
        "there are no loci on the X (or Z) chromosome: name it X, or declare ",
        "it with gt_set_chromosome_types()"
      )
    }
  } else {
    if (length(sys$x_loci) == 0L && length(sys$y_loci) == 0L) {
      stop(
        "there are no loci on the X/Y (or Z/W) chromosomes: name them X/Y ",
        "(or Z/W), or declare them with gt_set_chromosome_types()"
      )
    }
    if (identical(ycount, TRUE) && length(sys$y_loci) == 0L) {
      warning("there are no loci on the Y (or W) chromosome")
    }
  }
  if (has_pseudo && length(sys$y_loci) == 0L && !quiet) {
    message(
      "Pseudohaploid individuals cannot be sexed without ", sys$y_type,
      " chromosome loci; their `snp_sex` is set to NA."
    )
  }
  invisible(NULL)
}

# block-wise scan of X/Z loci for PLINK 1.9 F and all-X coherence counts
scan_x_loci <- function(.x, x_loci, recorded_sex, heterogametic,
                        is_pseudo = rep(FALSE, nrow(.x))) {
  fbm <- .gt_get_fbm(.x)
  # always scan observed genotypes (CODE_012) on imputed gen_tibbles so
  # imputed calls never contaminate F or heterozygote counts
  if (gt_has_imputed(.x)) {
    fbm <- fbm$copy(code = bigsnpr::CODE_012)
  }
  rows <- .gt_fbm_rows(.x)
  cols <- show_loci(.x)$big_index
  n_indiv <- length(rows)
  n_x_called <- integer(n_indiv)
  n_x_het <- integer(n_indiv)
  if (length(x_loci) == 0L) {
    return(list(
      f = rep(NaN, n_indiv),
      n_x_called = n_x_called,
      n_x_het = n_x_het,
      n_x_used = 0L
    ))
  }
  # the founders, whose genotypes give the allele frequencies (as in PLINK,
  # individuals with no known parent)
  founder <- rep(TRUE, n_indiv)
  for (parent in c("paternal_ID", "maternal_ID")) {
    if (parent %in% names(.x)) {
      founder <- founder & is.na(.x[[parent]])
    }
  }
  # founders of the heterogametic sex or pseudohaploids count one allele,
  # the others two
  hemizygous_founder <- founder &
    ((recorded_sex %in% heterogametic) | is_pseudo)
  diploid_founder <- founder & !hemizygous_founder

  # accumulators over polymorphic X loci for PLINK 1.9 F
  n_genotyped <- numeric(n_indiv)
  n_het_poly <- numeric(n_indiv)
  exp_hom <- numeric(n_indiv)
  n_x_used <- 0L
  for (block in split_in_blocks(x_loci, bigstatsr::block_size(n_indiv))) {
    geno <- fbm[rows, cols[block], drop = FALSE]
    called_all <- !is.na(geno)
    n_x_called <- n_x_called + as.integer(rowSums(called_all))
    n_x_het <- n_x_het + as.integer(rowSums(geno == 1, na.rm = TRUE))

    # allele frequencies as PLINK 1.9 on X: hemizygous / pseudohaploid founders
    # count one allele (a heterozygous genotype is missing), the others two
    hemi <- geno[hemizygous_founder, , drop = FALSE]
    hemi[hemi == 1] <- NA
    dip <- geno[diploid_founder, , drop = FALSE]
    alt_alleles <- colSums(hemi, na.rm = TRUE) / 2 + colSums(dip, na.rm = TRUE)
    n_alleles <- colSums(!is.na(hemi)) + 2 * colSums(!is.na(dip))
    freq <- alt_alleles / n_alleles
    # monomorphic loci (or loci with no genotypes) are not used for F
    used <- (colSums(called_all) > 0) & (n_alleles > 0) &
      (freq >= 1e-8) & (freq <= 1 - 1e-8)
    if (!any(used)) {
      next
    }
    geno_u <- geno[, used, drop = FALSE]
    freq_u <- freq[used]
    n_x_used <- n_x_used + sum(used)
    # expected homozygosity of each locus (Nei's, without small-sample
    # correction, as PLINK 1.9)
    nei <- 1 - 2 * freq_u * (1 - freq_u)
    genotyped <- !is.na(geno_u)
    n_genotyped <- n_genotyped + rowSums(genotyped)
    n_het_poly <- n_het_poly + rowSums(geno_u == 1, na.rm = TRUE)
    exp_hom <- exp_hom + as.vector(genotyped %*% nei)
  }
  if (n_x_used == 0L) {
    f <- rep(NaN, n_indiv)
  } else {
    # F = (O - E) / (N - E), with O = N - heterozygous genotypes
    f <- (n_genotyped - exp_hom - n_het_poly) / (n_genotyped - exp_hom)
    f[n_genotyped == 0] <- NaN
  }
  # X/Z heterozygosity F is uninformative for pseudohaploid individuals
  f[is_pseudo] <- NaN
  list(
    f = f,
    n_x_called = n_x_called,
    n_x_het = n_x_het,
    n_x_used = as.integer(n_x_used)
  )
}

# fast C++ autosomal call-rate scan for pseudohaploid Y/W-to-autosome ratios
scan_auto_call_rate <- function(.x, auto_loci, y_call_rate) {
  fbm <- .gt_get_fbm(.x)
  if (gt_has_imputed(.x)) {
    fbm <- fbm$copy(code = bigsnpr::CODE_012)
  }
  rows <- .gt_fbm_rows(.x)
  cols <- show_loci(.x)$big_index[auto_loci]
  n_indiv <- length(rows)
  n_auto_na <- gt_ind_hetero(
    BM = fbm,
    rowInd = rows,
    colInd = cols,
    ploidy = rep(2, n_indiv),
    ncores = tidypopgen_cores(),
    block_size = bigstatsr::block_size(n_indiv, 1)
  )[2L, ]
  n_auto_loci <- length(auto_loci)
  n_auto_called <- as.integer(n_auto_loci - n_auto_na)
  auto_call_rate <- n_auto_called / n_auto_loci
  y_auto_ratio <- ifelse(
    auto_call_rate > 0,
    y_call_rate / auto_call_rate,
    NA_real_
  )
  list(
    n_auto_called = n_auto_called,
    auto_call_rate = auto_call_rate,
    y_auto_ratio = y_auto_ratio
  )
}

# block-wise scan of Y/W and MT loci for call counts and heterozygote counts
scan_y_mt_loci <- function(.x, y_loci, mt_loci) {
  fbm <- .gt_get_fbm(.x)
  # always scan observed genotypes (CODE_012) on imputed gen_tibbles so
  # imputed Y/W calls on homogametic individuals never contaminate call rates
  if (gt_has_imputed(.x)) {
    fbm <- fbm$copy(code = bigsnpr::CODE_012)
  }
  rows <- .gt_fbm_rows(.x)
  cols <- show_loci(.x)$big_index
  n_indiv <- length(rows)

  n_y_called <- integer(n_indiv)
  n_y_het <- integer(n_indiv)
  if (length(y_loci) > 0L) {
    for (block in split_in_blocks(y_loci, bigstatsr::block_size(n_indiv))) {
      geno <- fbm[rows, cols[block], drop = FALSE]
      n_y_called <- n_y_called + as.integer(rowSums(!is.na(geno)))
      n_y_het <- n_y_het + as.integer(rowSums(geno == 1, na.rm = TRUE))
    }
    y_call_rate <- n_y_called / length(y_loci)
  } else {
    y_call_rate <- rep(NA_real_, n_indiv)
  }

  n_mt_het <- integer(n_indiv)
  if (length(mt_loci) > 0L) {
    for (block in split_in_blocks(mt_loci, bigstatsr::block_size(n_indiv))) {
      geno <- fbm[rows, cols[block], drop = FALSE]
      n_mt_het <- n_mt_het + as.integer(rowSums(geno == 1, na.rm = TRUE))
    }
  }

  list(
    n_y_called = n_y_called,
    n_y_het = n_y_het,
    y_call_rate = y_call_rate,
    n_mt_het = n_mt_het
  )
}

# infer genetic sex from X F and Y call rate / ratio (diploids & pseudohaploids)
infer_genetic_sex <- function(f, has_x, has_x_loci, n_x_called, y_call_rate,
                              n_y_called, n_y_loci, n_x_loci, has_y, is_pseudo,
                              has_auto, auto_call_rate, n_auto_called,
                              y_auto_ratio, heterogametic, homogametic,
                              max_female_xf, min_male_xf, max_female_y_rate,
                              min_male_y_rate, max_female_y_ratio,
                              min_male_y_ratio) {
  n_indiv <- length(f)
  x_sex <- rep(NA_integer_, n_indiv)
  if (has_x) {
    x_sex[!is.na(f) & (f > min_male_xf)] <- heterogametic
    x_sex[!is.na(f) & is.na(x_sex) & (f < max_female_xf)] <- homogametic
  }
  y_sex <- rep(NA_integer_, n_indiv)
  if (has_y) {
    y_sex[y_call_rate >= min_male_y_rate] <- heterogametic
    y_sex[is.na(y_sex) & (y_call_rate <= max_female_y_rate)] <- homogametic
  }

  genetic_sex <- rep(NA_integer_, n_indiv)
  no_data <- rep(FALSE, n_indiv)
  xy_discordant <- rep(FALSE, n_indiv)
  if (has_x && has_y) {
    no_data <- is.na(f) & (n_y_called == 0L)
    xy_discordant <- !no_data & !is.na(x_sex) & !is.na(y_sex) &
      (x_sex != y_sex)
    # both chromosomes agree on the sex
    agree <- !no_data & !is.na(x_sex) & !is.na(y_sex) & (x_sex == y_sex)
    genetic_sex[agree] <- x_sex[agree]
    # if X has no usable calls but Y strongly signals heterogametic sex
    y_only_hetero <- !no_data & is.na(f) & (y_sex %in% heterogametic)
    genetic_sex[y_only_hetero] <- heterogametic
  } else if (has_x) {
    no_data <- is.na(f)
    genetic_sex <- x_sex
  } else if (has_x_loci) {
    # X/Z loci exist but none is polymorphic (f is NaN for everyone): match
    # the missing-f rule of X+Y datasets — zero Y/W calls is no_data, strong
    # positive Y/W signal infers heterogametic sex, and low/intermediate Y/W
    # calls stay ambiguous rather than inferring homogametic sex
    no_data <- n_y_called == 0L
    genetic_sex <- ifelse(
      !no_data & (y_sex %in% heterogametic),
      heterogametic,
      NA_integer_
    )
  } else {
    # genuinely Y/W-only dataset (no X/Z loci): absent Y/W calls are expected
    # for the homogametic sex
    genetic_sex <- y_sex
  }

  # override pseudohaploid individuals: X F is uninformative (NaN), so infer
  # sex from the ratio of the Y/W call rate to that of the autosomes (or of X/Z
  # without autosomes), or from the Y/W call rate with Y/W loci only
  if (any(is_pseudo)) {
    p_idx <- which(is_pseudo)
    xy_discordant[p_idx] <- FALSE
    if (!has_y) {
      genetic_sex[p_idx] <- NA_integer_
      no_data[p_idx] <- n_x_called[p_idx] == 0L
    } else if (has_auto) {
      p_no_data <- (n_auto_called[p_idx] == 0L) & (n_y_called[p_idx] == 0L) &
        (n_x_called[p_idx] == 0L)
      p_sex <- rep(NA_integer_, length(p_idx))
      has_a <- auto_call_rate[p_idx] > 0
      # positive heterogametic signal (ratio when autosomes called, else rate)
      is_het <- (has_a & !is.na(y_auto_ratio[p_idx]) &
                   (y_auto_ratio[p_idx] >= min_male_y_ratio)) |
        (!has_a & (y_call_rate[p_idx] >= min_male_y_rate))
      # homogametic signal requires enough autosomal coverage to expect at least
      # 3 Y/W calls in a heterogametic individual, even at min_male_y_ratio (so
      # that it has none by chance with probability exp(-3) = 5% at most)
      is_hom <- has_a & !is_het & !is.na(y_auto_ratio[p_idx]) &
        (y_auto_ratio[p_idx] <= max_female_y_ratio) &
        ((n_y_loci * auto_call_rate[p_idx] * min_male_y_ratio) >= 3)
      p_sex[is_het] <- heterogametic
      p_sex[is_hom] <- homogametic
      no_data[p_idx] <- p_no_data
      genetic_sex[p_idx] <- p_sex
    } else if (has_x_loci) {
      # without autosomes, X/Z gives the coverage: the heterogametic sex has a
      # single copy of both X/Z and Y/W, so its two call rates are similar
      p_no_data <- (n_x_called[p_idx] == 0L) & (n_y_called[p_idx] == 0L)
      p_sex <- rep(NA_integer_, length(p_idx))
      x_call_rate <- n_x_called[p_idx] / n_x_loci
      y_x_ratio <- y_call_rate[p_idx] / x_call_rate
      has_x_call <- x_call_rate > 0
      is_het <- (has_x_call & (y_x_ratio >= min_male_y_ratio)) |
        (!has_x_call & (y_call_rate[p_idx] >= min_male_y_rate))
      is_hom <- has_x_call & !is_het & (y_x_ratio <= max_female_y_ratio) &
        ((n_y_loci * x_call_rate * min_male_y_ratio) >= 3)
      p_sex[is_het] <- heterogametic
      p_sex[is_hom] <- homogametic
      no_data[p_idx] <- p_no_data
      genetic_sex[p_idx] <- p_sex
    } else {
      # Y/W loci only: nothing tells low coverage from the homogametic sex
      p_no_data <- rep(FALSE, length(p_idx))
      p_sex <- rep(NA_integer_, length(p_idx))
      p_sex[y_call_rate[p_idx] >= min_male_y_rate] <- heterogametic
      p_sex[!p_no_data & is.na(p_sex) &
              (y_call_rate[p_idx] <= max_female_y_rate)] <- homogametic
      no_data[p_idx] <- p_no_data
      genetic_sex[p_idx] <- p_sex
    }
  }
  list(
    x_sex = x_sex,
    y_sex = y_sex,
    genetic_sex = genetic_sex,
    no_data = no_data,
    xy_discordant = xy_discordant
  )
}

# resolve snp_sex for the requested ycount mode (keeping PLINK 1.9 parity)
resolve_snp_sex <- function(ycount, inferred, f, n_y_called, has_x_loci,
                            is_pseudo, heterogametic, homogametic,
                            max_female_xf, min_male_xf, max_female_ycount,
                            min_male_ycount) {
  if (identical(ycount, FALSE)) {
    snp_sex <- inferred$x_sex
    if (any(is_pseudo)) {
      snp_sex[is_pseudo] <- inferred$genetic_sex[is_pseudo]
    }
    return(snp_sex)
  }
  if (identical(ycount, "auto") || !has_x_loci) {
    return(inferred$genetic_sex)
  }
  # ycount = TRUE with X/Z loci present: exact PLINK 1.9 --check-sex ycount
  # rules for diploids
  snp_sex <- rep(NA_integer_, length(f))
  is_hetero <- !is.na(f) & (f > min_male_xf) & (n_y_called >= min_male_ycount)
  is_homo <- !is.na(f) & !is_hetero & (f < max_female_xf) &
    (n_y_called <= max_female_ycount)
  snp_sex[is_hetero] <- heterogametic
  snp_sex[is_homo] <- homogametic
  if (any(is_pseudo)) {
    p_idx <- which(is_pseudo)
    if (max_female_ycount < min_male_ycount) {
      p_het <- n_y_called[p_idx] >= min_male_ycount
      p_hom <- !inferred$no_data[p_idx] & !p_het &
        (n_y_called[p_idx] <= max_female_ycount)
      snp_sex[p_idx[p_het]] <- heterogametic
      snp_sex[p_idx[p_hom]] <- homogametic
    } else {
      snp_sex[p_idx] <- inferred$genetic_sex[p_idx]
    }
  }
  snp_sex
}

# classify per-individual coherence across X/Z, Y/W and MT
classify_sex_coherence <- function(recorded_sex, genetic_sex, no_data,
                                   heterogametic, n_x_called, n_x_het, has_y,
                                   n_y_called, n_y_het, y_call_rate, has_mt,
                                   n_mt_het, max_incoherent_rate) {
  n_indiv <- length(recorded_sex)
  coherence <- rep("ambiguous", n_indiv)
  coherence[no_data] <- "no_data"

  resolved <- !no_data & !is.na(genetic_sex)
  if (!any(resolved)) {
    return(coherence)
  }
  is_gen_hetero <- genetic_sex == heterogametic
  # incoherent genotype rates on X/Z and Y/W relative to genetic sex
  x_rate <- ifelse(is_gen_hetero & (n_x_called > 0L), n_x_het / n_x_called, 0)
  if (has_y) {
    y_rate <- ifelse(
      is_gen_hetero,
      ifelse(n_y_called > 0L, n_y_het / n_y_called, 0),
      y_call_rate
    )
    y_incoh <- ifelse(is_gen_hetero, n_y_het, n_y_called)
  } else {
    y_rate <- rep(0, n_indiv)
    y_incoh <- integer(n_indiv)
  }
  mt_incoh <- if (has_mt) n_mt_het else integer(n_indiv)
  n_incoh <- ifelse(is_gen_hetero, n_x_het, 0L) + y_incoh + mt_incoh
  xy_exceeds <- (x_rate > max_incoherent_rate) | (y_rate > max_incoherent_rate)

  # unassigned individuals (recorded sex is NA)
  unassigned <- resolved & is.na(recorded_sex)
  coherence[unassigned & !xy_exceeds] <- "unassigned"
  coherence[unassigned & xy_exceeds] <- "ambiguous"

  # individuals with recorded sex contradicting genetic sex
  mismatch <- resolved & !is.na(recorded_sex) & (recorded_sex != genetic_sex)
  coherence[mismatch] <- "mismatch"

  # individuals whose recorded sex matches genetic sex
  matched <- resolved & !is.na(recorded_sex) & (recorded_sex == genetic_sex)
  coherence[matched & xy_exceeds] <- "mismatch"
  coherence[matched & !xy_exceeds & (n_incoh > 0L)] <- "fixable"
  coherence[matched & !xy_exceeds & (n_incoh == 0L)] <- "ok"
  coherence
}

# scan X/Z loci for high heterozygosity in heterogametic individuals (>5% and
# at least 2 het calls), skipping the pass if fewer than 2 total hets exist
find_suspicious_x_loci <- function(.x, x_loci, hetero_mask, n_x_het) {
  hetero_idx <- which(hetero_mask)
  if (length(hetero_idx) < 2L || sum(n_x_het[hetero_idx]) < 2L) {
    return(NULL)
  }
  fbm <- .gt_get_fbm(.x)
  if (gt_has_imputed(.x)) {
    fbm <- fbm$copy(code = bigsnpr::CODE_012)
  }
  rows <- .gt_fbm_rows(.x)[hetero_idx]
  cols <- show_loci(.x)$big_index

  susp_idx <- integer(0)
  susp_het <- integer(0)
  susp_called <- integer(0)
  for (block in split_in_blocks(x_loci, bigstatsr::block_size(length(rows)))) {
    geno <- fbm[rows, cols[block], drop = FALSE]
    loc_called <- colSums(!is.na(geno))
    loc_het <- colSums(geno == 1, na.rm = TRUE)
    hit <- which((loc_called > 0L) & (loc_het >= 2L) &
                   ((loc_het / loc_called) > 0.05))
    if (length(hit) > 0L) {
      susp_idx <- c(susp_idx, block[hit])
      susp_het <- c(susp_het, as.integer(loc_het[hit]))
      susp_called <- c(susp_called, as.integer(loc_called[hit]))
    }
  }
  if (length(susp_idx) == 0L) {
    return(NULL)
  }
  loci_tbl <- show_loci(.x)
  sub_loci <- loci_tbl[susp_idx, c("name", "chromosome", "position"),
    drop = FALSE
  ]
  if (is_int_column(sub_loci$name) && file.exists(loci_sidecar_path(.x))) {
    sub_loci$name <- loci_sidecar_names(.x, sub_loci$name, sub_loci$position)
  }
  if (is_int_column(sub_loci$chromosome) &&
        file.exists(chromosomes_sidecar_path(.x))) {
    sub_loci$chromosome <- chromosome_sidecar_names(.x, sub_loci$chromosome)
  }
  tibble::tibble(
    index = as.integer(susp_idx),
    name = as.character(sub_loci$name),
    chromosome = as.character(sub_loci$chromosome),
    position = sub_loci$position,
    n_het = susp_het,
    n_called = susp_called,
    het_rate = susp_het / susp_called
  )
}

# convert PLINK sex codes (1 male, 2 female, NA unknown) to a standard factor
sex_factor <- function(codes) {
  factor(c("male", "female")[codes], levels = c("female", "male"))
}

# the sex of each individual of a gen_tibble, from its `sex` column: 1 for
# males, 2 for females, and NA if unknown (PLINK's codes, with NA for 0). The
# column can be a factor or a character vector ("male"/"female", "M"/"F", in
# any case, with NA, "", "0", "U" or "unknown" for unknown), or PLINK's codes
# (1, 2, and 0 or NA for unknown); without a sex column, all are unknown
.gt_sex <- function(.x) {
  if (!"sex" %in% names(.x)) {
    return(rep(NA_integer_, nrow(.x)))
  }
  sex <- .x$sex
  if (is.numeric(sex) && !is.factor(sex)) {
    codes <- rep(NA_integer_, length(sex))
    codes[sex %in% 1] <- 1L
    codes[sex %in% 2] <- 2L
    bad <- !is.na(sex) & !(sex %in% c(0, 1, 2, -9))
  } else {
    sex <- tolower(as.character(sex))
    codes <- rep(NA_integer_, length(sex))
    codes[sex %in% c("male", "m", "1")] <- 1L
    codes[sex %in% c("female", "f", "2")] <- 2L
    bad <- !is.na(sex) & !(sex %in% c(
      "male", "m", "1", "female", "f", "2", "", "0", "-9", "u", "unknown"
    ))
  }
  if (any(bad)) {
    stop(
      "the 'sex' column should give 'female' or 'male' (or 'F' and 'M', ",
      "or PLINK's codes 2 and 1), not '", .x$sex[bad][1], "'"
    )
  }
  codes
}

# the sex system of the loci of a gen_tibble (from the codes of their types,
# see loci_type_index()): "ZW" if there are loci on Z or W, and "XY"
# otherwise (it is an error to have both)
gt_sex_system <- function(locus_types) {
  present <- chromosome_type_levels[unique(locus_types)]
  xy <- any(c("X", "Y") %in% present)
  zw <- any(c("Z", "W") %in% present)
  if (xy && zw) {
    stop(
      "the gen_tibble has loci on both X/Y and Z/W chromosomes; declare the ",
      "types of chromosomes with gt_set_chromosome_types()"
    )
  }
  if (zw) "ZW" else "XY"
}

# split a vector of indices into blocks of at most block_size elements
split_in_blocks <- function(x, block_size) {
  if (length(x) == 0) {
    return(list())
  }
  split(x, ceiling(seq_along(x) / block_size))
}
