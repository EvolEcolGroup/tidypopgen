#' Assign genetic sex to individuals from their sex chromosomes
#'
#' Infer the sex of individuals from their X/Z inbreeding coefficient F and
#' Y/W call rate (via [indiv_sex_check()]), check coherence with any already
#' recorded `sex` column, and create or update the `sex` column of the
#' [`gen_tibble`] as a factor with levels `"female"` and `"male"`.
#'
#' @details `gt_assign_sex()` runs [indiv_sex_check()] with `ycount = "auto"`
#'   so that both X/Z and Y/W loci are used whenever present (and Y/W-only
#'   datasets are supported). When X/Z loci are present alongside Y/W loci,
#'   individuals with no usable X/Z F (missing X/Z genotypes or
#'   all-monomorphic X/Z loci) are only assigned when Y/W provides strong
#'   positive evidence (`y_call_rate >= min_male_y_rate`); low or zero Y/W
#'   calls without usable X/Z F remain unassigned (`"ambiguous"` or
#'   `"no_data"`). In genuinely Y/W-only datasets (no X/Z loci), both
#'   `max_female_y_rate` and `min_male_y_rate` are used. It then applies a
#'   coherence gate controlled by `on_mismatch` before updating `.x$sex`:
#'   * `"error"` (default): stops if any individual has a `"mismatch"`
#'     (recorded sex contradicts unambiguous genetic sex, or exceeds
#'     `max_incoherent_rate` on X/Z or Y/W) or X/Z-vs-Y/W discordance (e.g.
#'     XXY, XO, contamination or unsplit PAR), directing the user to
#'     [indiv_sex_check()].
#'   * `"keep"`: keeps the recorded sex of mismatched or discordant
#'     individuals and assigns genetic sex to `"unassigned"` individuals.
#'   * `"overwrite"`: replaces the recorded sex of mismatched individuals with
#'     their inferred genetic sex (`snp_sex`), sets X/Z-vs-Y/W discordant
#'     individuals to `NA`, and assigns `"unassigned"` individuals (other
#'     `"ambiguous"` and `"no_data"` individuals retain their recorded sex).
#'   * `"na"`: sets mismatched and X/Z-vs-Y/W discordant individuals to `NA`,
#'     and assigns `"unassigned"` individuals.
#'
#'   When `fix_incoherent = FALSE` (the default), this is a metadata-only
#'   operation and does not copy the backing file. When `fix_incoherent =
#'   TRUE`, [gt_fix_sex_genotypes()] is called after updating `sex` to erase
#'   sporadic incoherent sex-chromosome genotypes into a new backing file.
#'   Because `sex` is assigned from pre-cleanup genotypes before erasure, a
#'   borderline individual near `min_male_y_rate` may classify as `"ambiguous"`
#'   if [indiv_sex_check()] is re-run on the cleaned object.
#'
#'   When `.x` has imputed genotypes, sex inference always uses observed
#'   genotypes (`CODE_012`) without altering [gt_uses_imputed()].
#'
#'   Works for both diploid and pseudohaploid (aDNA) datasets (and their
#'   mixtures; pseudohaploid individuals are inferred from Y/W call-rate ratios
#'   when Y/W loci are present, see [indiv_sex_check()]), for both XY (male
#'   heterogametic) and ZW (female heterogametic) systems, and preserves
#'   `gen_tbl` and `grouped_gen_tbl` classes, groups and attributes.
#' @param .x a [`gen_tibble`].
#' @param on_mismatch action when recorded sex contradicts genetic sex or when
#'   X/Z and Y/W signals are discordant: `"error"` (default), `"keep"`,
#'   `"overwrite"`, or `"na"`.
#' @param fix_incoherent boolean; if `TRUE`, calls [gt_fix_sex_genotypes()]
#'   after updating `sex` to set sporadic incoherent genotypes to `NA` in a
#'   new backing file.
#' @param backingfile optional backing file prefix passed to
#'   [gt_fix_sex_genotypes()] when `fix_incoherent = TRUE`.
#' @param max_female_xf the largest X/Z F of the homogametic sex (0.2 by
#'   default).
#' @param min_male_xf the smallest X/Z F of the heterogametic sex (0.8 by
#'   default).
#' @param max_female_y_rate the largest Y/W call rate of the homogametic sex
#'   (0.05 by default).
#' @param min_male_y_rate the smallest Y/W call rate of the heterogametic sex
#'   (0.5 by default).
#' @param max_female_y_ratio the largest Y/W-to-autosome call-rate ratio of a
#'   homogametic pseudohaploid individual (0.05 by default; Y/W-to-X/Z if
#'   there are no autosomal loci).
#' @param min_male_y_ratio the smallest Y/W-to-autosome call-rate ratio of a
#'   heterogametic pseudohaploid individual (0.3 by default; Y/W-to-X/Z if
#'   there are no autosomal loci).
#' @param max_incoherent_rate maximum allowed rate of incoherent genotypes on
#'   X/Z or Y/W (0.05 by default); also forwarded to [gt_fix_sex_genotypes()]
#'   when `fix_incoherent = TRUE`.
#' @param reimpute_method method forwarded to [gt_fix_sex_genotypes()] when
#'   `fix_incoherent = TRUE` and `.x` has imputed genotypes: `"mode"`
#'   (default), `"mean0"`, `"random"`, or `"none"`.
#' @param quiet boolean; if `TRUE`, suppresses summary and diagnostic
#'   messages.
#' @param ... currently unused.
#' @returns `.x` with its `sex` column created or updated as a factor with
#'   levels `c("female", "male")` (and with a new backing file if
#'   `fix_incoherent = TRUE` and incoherent genotypes were erased).
#' @seealso [indiv_sex_check()], [gt_fix_sex_genotypes()],
#'   [gt_set_chromosome_types()]
#' @export
#' @examples
#' # three females and two males with missing recorded sex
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
#'   indiv_meta = data.frame(id = paste0("ind", 1:5)),
#'   backingfile = tempfile("assign_sex_"),
#'   quiet = TRUE
#' )
#' example_gt <- gt_assign_sex(example_gt)
#' example_gt$sex
gt_assign_sex <- function(
  .x,
  on_mismatch = c("error", "keep", "overwrite", "na"),
  fix_incoherent = FALSE,
  backingfile = NULL,
  max_female_xf = 0.2,
  min_male_xf = 0.8,
  max_female_y_rate = 0.05,
  min_male_y_rate = 0.5,
  max_female_y_ratio = 0.05,
  min_male_y_ratio = 0.3,
  max_incoherent_rate = 0.05,
  reimpute_method = c("mode", "mean0", "random", "none"),
  quiet = FALSE,
  ...
) {
  rlang::check_dots_empty()
  stopifnot_gen_tibble(.x)
  stopifnot_dip_pseudo(.x)
  on_mismatch <- match.arg(on_mismatch)
  reimpute_method <- match.arg(reimpute_method)
  if (!is.logical(fix_incoherent) || length(fix_incoherent) != 1L ||
        is.na(fix_incoherent)) {
    stop("'fix_incoherent' should be TRUE or FALSE", call. = FALSE)
  }
  if (!is.logical(quiet) || length(quiet) != 1L || is.na(quiet)) {
    stop("'quiet' should be TRUE or FALSE", call. = FALSE)
  }

  # run full sex check with X/Z and Y/W coherence enabled (quiet = TRUE so we
  # emit any suspicious-X hint once with inspect-with-indiv_sex_check wording)
  check <- indiv_sex_check(
    .x = .x,
    max_female_xf = max_female_xf,
    min_male_xf = min_male_xf,
    ycount = "auto",
    max_female_y_rate = max_female_y_rate,
    min_male_y_rate = min_male_y_rate,
    max_female_y_ratio = max_female_y_ratio,
    min_male_y_ratio = min_male_y_ratio,
    max_incoherent_rate = max_incoherent_rate,
    quiet = TRUE
  )

  # detect individuals whose X/Z and Y/W signals contradict each other
  sys <- sex_system_info(loci_type_index(.x$genotypes))
  susp <- attr(check, "suspicious_x_loci")
  if (!quiet && !is.null(susp)) {
    n_susp <- nrow(susp)
    loc_word <- if (n_susp == 1L) "locus" else "loci"
    message(
      n_susp, " ", loc_word, " on ", sys$x_type, " ",
      if (n_susp == 1L) "has" else "have",
      " >5% heterozygous genotypes in ", sys$hetero_label,
      " individuals (possible unsplit PAR or paralogs); inspect with ",
      "indiv_sex_check()"
    )
  }
  xy_discordant <- detect_xy_discordant(
    check = check,
    sex_system = sys$system,
    max_female_xf = max_female_xf,
    min_male_xf = min_male_xf,
    max_female_y_rate = max_female_y_rate,
    min_male_y_rate = min_male_y_rate
  )
  is_mismatch <- check$coherence == "mismatch"

  # apply coherence gate when on_mismatch = "error"
  if (on_mismatch == "error" && (any(is_mismatch) || any(xy_discordant))) {
    stop_on_sex_mismatch(check$id, is_mismatch, xy_discordant, sys$system)
  }

  # build updated sex factor (levels = c("female", "male"))
  old_sex <- check$sex
  new_sex <- old_sex
  is_unassigned <- check$coherence == "unassigned"
  new_sex[is_unassigned] <- check$snp_sex[is_unassigned]

  if (on_mismatch == "overwrite") {
    new_sex[is_mismatch] <- check$snp_sex[is_mismatch]
    new_sex[xy_discordant] <- NA
  } else if (on_mismatch == "na") {
    new_sex[is_mismatch | xy_discordant] <- NA
  }

  # assign column while preserving gen_tbl / grouped_gen_tbl class and groups
  .x <- assign_sex_column(.x, new_sex)

  if (!quiet) {
    emit_assign_sex_summary(old_sex, new_sex)
  }

  # optionally erase sporadic incoherent genotypes into a new backing file
  if (fix_incoherent) {
    precomputed_scan <- if (!gt_has_imputed(.x)) {
      n_indiv <- nrow(.x)
      list(
        n_x_called = check$n_x_called,
        n_x_het = check$n_x_het,
        n_y_called = if ("n_y_called" %in% names(check)) {
          check$n_y_called
        } else {
          integer(n_indiv)
        },
        n_y_het = if ("n_y_het" %in% names(check)) {
          check$n_y_het
        } else {
          integer(n_indiv)
        },
        n_mt_het = if ("n_mt_het" %in% names(check)) {
          check$n_mt_het
        } else {
          integer(n_indiv)
        },
        n_imp_x_het = 0L,
        n_imp_y_homo = 0L,
        n_imp_y_het = 0L,
        n_imp_mt_het = 0L,
        susp_x_idx = integer(0)
      )
    } else {
      NULL
    }
    .x <- gt_fix_sex_genotypes_impl(
      .x = .x,
      backingfile = backingfile,
      max_incoherent_rate = max_incoherent_rate,
      reimpute_method = reimpute_method,
      quiet = quiet,
      warn_suspicious = FALSE,
      precomputed_scan = precomputed_scan,
      precomputed_sys = sys
    )
  }
  .x
}

# format up to max_show IDs for concise diagnostic messages
format_id_preview <- function(ids, max_show = 5L) {
  n <- length(ids)
  shown <- paste(ids[seq_len(min(n, max_show))], collapse = ", ")
  if (n > max_show) {
    paste0(shown, ", ...")
  } else {
    shown
  }
}

# identify individuals with contradicting X/Z and Y/W sex calls
detect_xy_discordant <- function(check, sex_system, max_female_xf, min_male_xf,
                                 max_female_y_rate, min_male_y_rate) {
  n_indiv <- nrow(check)
  if (!("y_call_rate" %in% names(check)) || all(is.na(check$f))) {
    return(rep(FALSE, n_indiv))
  }
  hetero <- if (sex_system == "ZW") "female" else "male"
  homo <- if (sex_system == "ZW") "male" else "female"
  x_call <- ifelse(
    !is.na(check$f) & (check$f > min_male_xf), hetero,
    ifelse(!is.na(check$f) & (check$f < max_female_xf), homo, NA_character_)
  )
  y_call <- ifelse(
    check$y_call_rate >= min_male_y_rate, hetero,
    ifelse(check$y_call_rate <= max_female_y_rate, homo, NA_character_)
  )
  no_data <- (check$n_x_called == 0L) & (check$n_y_called == 0L)
  !no_data & !is.na(x_call) & !is.na(y_call) & (x_call != y_call)
}

# throw an informative error summarising mismatches and X/Y or Z/W discordances
stop_on_sex_mismatch <- function(ids, is_mismatch, xy_discordant,
                                 sex_system = "XY") {
  parts <- character(0)
  if (any(is_mismatch)) {
    m_ids <- ids[is_mismatch]
    parts <- c(
      parts,
      paste0(
        length(m_ids), " sex mismatch",
        if (length(m_ids) == 1L) "" else "es",
        " (", format_id_preview(m_ids), ")"
      )
    )
  }
  if (any(xy_discordant)) {
    d_ids <- ids[xy_discordant]
    chr_pair <- if (identical(sex_system, "ZW")) "Z/W" else "X/Y"
    parts <- c(
      parts,
      paste0(
        length(d_ids), " ", chr_pair, " discordance",
        if (length(d_ids) == 1L) "" else "s",
        " (", format_id_preview(d_ids), ")"
      )
    )
  }
  stop(
    "Found ", paste(parts, collapse = " and "),
    ". Inspect with indiv_sex_check() or set 'on_mismatch' to \"keep\", ",
    "\"overwrite\", or \"na\".",
    call. = FALSE
  )
}

# set .x$sex cleanly while preserving classes, attributes and grouping
assign_sex_column <- function(.x, new_sex) {
  grp_vars <- dplyr::group_vars(.x)
  if ("sex" %in% grp_vars) {
    # re-group if the tibble is grouped by sex so group metadata stays in sync
    grp_drop <- dplyr::group_by_drop_default(.x)
    .x <- dplyr::ungroup(.x)
    .x$sex <- new_sex
    .x <- dplyr::group_by(
      .x,
      dplyr::across(dplyr::all_of(grp_vars)),
      .drop = grp_drop
    )
  } else if (dplyr::is_grouped_df(.x)) {
    # replace or append on the underlying list so dplyr's `$<-.grouped_df` does
    # not recompute groups and drop empty groups (e.g. filter(.preserve = TRUE))
    attrs <- attributes(.x)
    .x <- unclass(.x)
    .x[["sex"]] <- new_sex
    attrs[["names"]] <- names(.x)
    attributes(.x) <- attrs
  } else {
    .x$sex <- new_sex
  }
  # prioritise grouped_gen_tbl/gen_tbl class over sf if sf is present
  obj_class <- class(.x)
  if ("sf" %in% obj_class) {
    if ("grouped_gen_tbl" %in% obj_class) {
      lead <- c("grouped_gen_tbl", "grouped_df", "gen_tbl", "sf")
      class(.x) <- c(lead, obj_class[!obj_class %in% lead])
    } else {
      class(.x) <- c(
        "gen_tbl", "sf", obj_class[!obj_class %in% c("gen_tbl", "sf")]
      )
    }
  }
  .x
}

# report counts of assigned, changed and remaining NA sexes
emit_assign_sex_summary <- function(old_sex, new_sex) {
  newly_assigned <- is.na(old_sex) & !is.na(new_sex)
  n_female <- sum(newly_assigned & (new_sex == "female"))
  n_male <- sum(newly_assigned & (new_sex == "male"))
  changed <- !is.na(old_sex) &
    (is.na(new_sex) | (as.character(old_sex) != as.character(new_sex)))
  n_changed <- sum(changed)
  n_na <- sum(is.na(new_sex))
  message(
    "Assigned sex to ", n_female + n_male, " individuals (",
    n_female, " female, ", n_male, " male); ",
    n_changed, " recorded changed; ",
    n_na, " remaining NA."
  )
  invisible(NULL)
}
