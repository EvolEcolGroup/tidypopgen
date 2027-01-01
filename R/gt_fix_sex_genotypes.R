#' Set sporadic incoherent sex-chromosome and mtDNA genotypes to missing
#'
#' Create a new backing file in which genotypes that are biologically
#' impossible given each individual's recorded `sex` and chromosome type are
#' set to `NA`, without ever modifying the original backing file in place
#' (similar to PLINK's `--set-hh-missing`).
#'
#' @details Using the recorded `sex` column (see [indiv_sex_check()]) and
#'   chromosome types (see [gt_set_chromosome_types()]),
#'   `gt_fix_sex_genotypes()` sets the following genotypes to `NA` in a new
#'   file-backed matrix:
#'   * Heterozygous genotypes (`1`) on X/Z
#'     and Y/W chromosomes of heterogametic individuals (males on X and Y in
#'     XY systems; females on Z and W in ZW systems).
#'   * Any non-missing genotype on Y/W chromosomes of homogametic individuals
#'     (females on Y in XY systems; males on W in ZW systems).
#'   * Heterozygous genotypes on mitochondrial (MT) loci for all individuals,
#'     regardless of `sex`.
#'
#'   Autosomes and pseudo-autosomal regions (PAR) are always left untouched,
#'   as are X/Z and Y/W genotypes of individuals whose `sex` is `NA`.
#'
#'   Before creating any new backing file, `gt_fix_sex_genotypes()` scans
#'   non-autosomal loci block-wise and enforces a safety guard: if any
#'   individual's incoherent genotype rate on X/Z (heterozygote rate among
#'   called X/Z loci in heterogametic individuals) or on Y/W (call rate among
#'   all Y/W loci in homogametic individuals, or heterozygote rate among
#'   called Y/W loci in heterogametic individuals) exceeds
#'   `max_incoherent_rate`, it stops with an error naming the offending
#'   individuals and recommending [indiv_sex_check()]. This guards against
#'   silently erasing valid data caused by sex mismatches, contamination, or
#'   unsplit pseudo-autosomal regions.
#'
#'   If any X/Z locus is heterozygous in more than 5% of called heterogametic
#'   individuals (with at least 2 heterozygous calls), a message is emitted
#'   (unless `quiet = TRUE`) noting possible unsplit PARs or paralogs.
#'
#'   If `.x` has been imputed (i.e. [gt_has_imputed()] is `TRUE`), incoherent
#'   counts and the `max_incoherent_rate` safety guard are always evaluated on
#'   observed genotypes (`CODE_012`). When incoherent observed genotypes or
#'   biologically impossible imputed sex-chromosome/mtDNA genotypes are found,
#'   `reimpute_method` controls how the new backing file handles imputation:
#'   * `"mode"` (default), `"mean0"`, or `"random"`: preserves all existing
#'     autosomal and PAR imputations and re-imputes erased or incoherent
#'     haploid cells (heterogametic X/Z, heterogametic Y/W, and MT) strictly
#'     to homozygotes (`0` or `2`) from observed locus allele frequencies
#'     (following [gt_impute_simple()]'s semantics, without ever imputing a
#'     heterozygote on a haploid locus). Homogametic Y/W cells remain `NA`,
#'     since homogametic individuals do not carry Y/W.
#'   * `"none"`: erases incoherent observed genotypes to `NA`, clears the
#'     imputation metadata on the returned object, and resets `code256` to
#'     `CODE_012`.
#'
#'   If zero incoherent genotypes are found and `backingfile` is `NULL`, `.x`
#'   is returned unchanged without copying the backing file. If `backingfile`
#'   is explicitly provided, the unchanged genotypes are written to that new
#'   backing file.
#' @param .x a [`gen_tibble`].
#' @param backingfile optional path (without extension) for the new backing
#'   files (`.bk`, `.rds` and `.gt`). When `NULL` (default), a unique name
#'   derived from the current backing file is used whenever genotypes are
#'   modified.
#' @param max_incoherent_rate maximum allowed per-individual incoherent
#'   genotype rate on X/Z or Y/W (0.05 by default); exceeding this stops with
#'   an error before writing any files.
#' @param reimpute_method method used to re-impute erased or incoherent
#'   haploid cells when `.x` has imputed genotypes ([gt_has_imputed()] is
#'   `TRUE`): `"mode"` (default), `"mean0"`, `"random"`, or `"none"` (drop
#'   imputation metadata and leave erased cells as `NA`). Ignored when `.x`
#'   has no imputed genotypes.
#' @param quiet boolean; if `TRUE`, suppresses summary and diagnostic
#'   messages.
#' @param ... currently unused.
#' @returns a [`gen_tibble`] backed by a new file-backed matrix with
#'   incoherent sex-chromosome and mtDNA genotypes set to `NA` (or re-imputed
#'   to homozygotes on haploid loci when `.x` is imputed and
#'   `reimpute_method != "none"`), or `.x` unchanged if no incoherent
#'   genotypes are found and `backingfile` is `NULL`. The original backing
#'   file of `.x` is never modified.
#' @seealso [indiv_sex_check()], [gt_assign_sex()], [gt_impute_simple()],
#'   [gt_set_chromosome_types()], [gt_update_backingfile()]
#' @export
#' @examples
#' # two females and two males with one sporadic male X het and one MT het
#' geno <- rbind(
#'   c(1, 0, 1, 2, 0),
#'   c(0, 1, 0, 1, 2),
#'   c(1, 2, 0, 2, 0),
#'   c(0, 2, 1, 0, 1)
#' )
#' loci <- data.frame(
#'   name = c("a1", "x1", "x2", "x3", "mt1"),
#'   chromosome = c("1", "X", "X", "X", "MT"),
#'   position = c(100, 200, 300, 400, 500),
#'   genetic_dist = 0,
#'   allele_ref = "A",
#'   allele_alt = "G"
#' )
#' example_gt <- gen_tibble(geno,
#'   loci = loci,
#'   indiv_meta = data.frame(
#'     id = paste0("ind", 1:4),
#'     sex = c("female", "female", "male", "male")
#'   ),
#'   backingfile = tempfile("fix_sex_"),
#'   quiet = TRUE
#' )
#' # raise max_incoherent_rate only because this tiny example has just 3 X loci
#' fixed_gt <- gt_fix_sex_genotypes(example_gt, max_incoherent_rate = 0.4)
#' show_genotypes(fixed_gt)
gt_fix_sex_genotypes <- function(
  .x,
  backingfile = NULL,
  max_incoherent_rate = 0.05,
  reimpute_method = c("mode", "mean0", "random", "none"),
  quiet = FALSE,
  ...
) {
  rlang::check_dots_empty()
  gt_fix_sex_genotypes_impl(
    .x = .x,
    backingfile = backingfile,
    max_incoherent_rate = max_incoherent_rate,
    reimpute_method = reimpute_method,
    quiet = quiet,
    warn_suspicious = TRUE
  )
}

# internal implementation allowing gt_assign_sex() to suppress duplicate
# suspicious-X messages while still emitting the erasure summary
gt_fix_sex_genotypes_impl <- function(
  .x,
  backingfile = NULL,
  max_incoherent_rate = 0.05,
  reimpute_method = c("mode", "mean0", "random", "none"),
  quiet = FALSE,
  warn_suspicious = TRUE
) {
  stopifnot_gen_tibble(.x)
  stopifnot_dip_pseudo(.x)
  reimpute_method <- match.arg(reimpute_method)
  if (!is.numeric(max_incoherent_rate) || length(max_incoherent_rate) != 1L ||
        is.na(max_incoherent_rate) || !is.finite(max_incoherent_rate) ||
        max_incoherent_rate < 0 || max_incoherent_rate > 1) {
    stop("'max_incoherent_rate' should be a single number in [0, 1]",
      call. = FALSE
    )
  }
  if (!is.logical(quiet) || length(quiet) != 1L || is.na(quiet)) {
    stop("'quiet' should be TRUE or FALSE", call. = FALSE)
  }
  if (!is.null(backingfile)) {
    if (!is.character(backingfile) || length(backingfile) != 1L ||
          is.na(backingfile) || !nzchar(backingfile)) {
      stop("'backingfile' should be a single non-empty path or NULL",
        call. = FALSE
      )
    }
    fbm <- .gt_get_fbm(.x)
    norm <- function(p) normalizePath(p, mustWork = FALSE)
    src_paths <- c(norm(fbm$backingfile), norm(fbm$rds))
    dst_paths <- c(
      norm(backingfile),
      norm(paste0(backingfile, ".bk")),
      norm(paste0(backingfile, ".rds"))
    )
    if (any(dst_paths %in% src_paths)) {
      stop(
        "'backingfile' must differ from the source backing file so the ",
        "original genotypes are never overwritten",
        call. = FALSE
      )
    }
  }

  # identify chromosome types, sex system, recorded sex and imputation state
  sys <- sex_system_info(loci_type_index(.x$genotypes))
  recorded_sex <- .gt_sex(.x)
  was_imputed <- gt_has_imputed(.x)

  # pass 1: scan non-autosomal blocks on observed genotypes for per-individual
  # incoherent counts, locus-level heterogametic X/Z heterozygosity, and (for
  # imputed datasets) any pre-existing incoherent imputed bytes
  scan <- scan_incoherent_sex_genotypes(
    .x = .x,
    sys = sys,
    recorded_sex = recorded_sex,
    was_imputed = was_imputed
  )

  # report suspicious X/Z loci (possible unsplit PAR or paralogs)
  if (warn_suspicious && length(scan$susp_x_idx) > 0L && !quiet) {
    n_susp <- length(scan$susp_x_idx)
    loc_word <- if (n_susp == 1L) "locus" else "loci"
    message(
      n_susp, " ", loc_word, " on ", sys$x_type, " ",
      if (n_susp == 1L) "has" else "have",
      " >5% heterozygous genotypes in ", sys$hetero_label,
      " individuals (possible unsplit PAR or paralogs); inspect with ",
      "indiv_sex_check()"
    )
  }

  # enforce safety guard on observed genotypes before writing any backing file
  check_incoherent_rate_guard(
    ids = .x$id,
    scan = scan,
    sys = sys,
    recorded_sex = recorded_sex,
    max_incoherent_rate = max_incoherent_rate
  )

  is_hetero <- recorded_sex %in% sys$heterogametic
  is_homo <- recorded_sex %in% sys$homogametic
  total_x <- sum(scan$n_x_het[is_hetero])
  total_y_homo <- sum(scan$n_y_called[is_homo])
  total_y_het <- sum(scan$n_y_het[is_hetero])
  total_mt <- sum(scan$n_mt_het)
  total_erased <- total_x + total_y_homo + total_y_het + total_mt
  total_imp_incoh <- scan$n_imp_x_het + scan$n_imp_y_homo +
    scan$n_imp_y_het + scan$n_imp_mt_het

  # fast path when nothing needs erasing or cleaning
  if (total_erased == 0L && total_imp_incoh == 0L) {
    if (is.null(backingfile)) {
      if (!quiet) {
        message(
          "No incoherent sex-chromosome genotypes found; returning original ",
          "gen_tibble unchanged."
        )
      }
      return(.x)
    }
    new_gt <- gt_update_backingfile(
      .x = .x,
      backingfile = backingfile,
      rm_unsorted_dist = FALSE,
      quiet = TRUE
    )
    if (!quiet) {
      message(
        "No incoherent sex-chromosome genotypes found; wrote unchanged ",
        "genotypes to new backing file."
      )
    }
    return(new_gt)
  }

  # validate that missing values can be encoded before writing any files
  if (!anyNA(.gt_get_fbm(.x)$code256)) {
    stop("cannot encode missing values in this backing matrix's code256",
      call. = FALSE
    )
  }

  # pass 2: copy to a brand-new backing file, then erase (and optionally
  # re-impute haploid) incoherent cells in the copy so the original is never
  # modified
  new_gt <- gt_update_backingfile(
    .x = .x,
    backingfile = backingfile,
    rm_unsorted_dist = FALSE,
    quiet = TRUE
  )
  reimpute_active <- was_imputed && (reimpute_method != "none")
  erase_incoherent_blocks(
    new_gt = new_gt,
    sys = sys,
    recorded_sex = recorded_sex,
    totals = list(
      x = total_x,
      y_homo = total_y_homo,
      y_het = total_y_het,
      mt = total_mt,
      imp_x = scan$n_imp_x_het,
      imp_y_homo = scan$n_imp_y_homo,
      imp_y_het = scan$n_imp_y_het,
      imp_mt = scan$n_imp_mt_het
    ),
    was_imputed = was_imputed,
    reimpute_method = if (reimpute_active) reimpute_method else "none"
  )

  # if the input was imputed and reimpute_method == "none", normalize any
  # stale imputed bytes (>= 4) back to observed missing (byte 3), drop
  # imputation metadata, reset code256 to CODE_012, and resave .rds and .gt
  if (was_imputed && !reimpute_active) {
    new_fbm <- .gt_get_fbm(new_gt)
    raw_fbm <- new_fbm$copy(code = as.numeric(0:255))
    na_byte <- as.raw(3L)
    for (block in split_in_blocks(
      seq_len(ncol(new_fbm)), bigstatsr::block_size(nrow(new_fbm))
    )) {
      raw_mat <- raw_fbm[, block, drop = FALSE]
      stale <- raw_mat >= 4L
      if (any(stale)) {
        raw_bytes <- as.raw(raw_mat)
        dim(raw_bytes) <- dim(raw_mat)
        raw_bytes[stale] <- na_byte
        new_fbm[, block] <- raw_bytes
      }
    }
    new_fbm$code256 <- bigsnpr::CODE_012
    attr(new_gt$genotypes, "imputed") <- NULL
    attr(new_gt$genotypes, "imputed_errors") <- NULL
    files <- gt_get_file_names(new_gt)
    saveRDS(new_fbm, files[1])
    attr(new_gt$genotypes, "fbm_md5sum") <- tools::md5sum(files[1])
    gt_save_light(
      new_gt,
      file_name = bigstatsr::sub_bk(files[2], ".gt"),
      quiet = TRUE
    )
  }

  if (!quiet) {
    emit_fix_sex_summary(
      sys = sys,
      total_x = total_x,
      total_y_homo = total_y_homo,
      total_y_het = total_y_het,
      total_mt = total_mt,
      total_imp_incoh = total_imp_incoh,
      was_imputed = was_imputed,
      reimpute_method = reimpute_method,
      bk_path = gt_get_file_names(new_gt)[2]
    )
  }
  new_gt
}

# pass 1: block-wise scan of X/Z, Y/W and MT to count observed incoherent
# genotypes (and, when imputed, any pre-existing incoherent imputed bytes)
scan_incoherent_sex_genotypes <- function(.x, sys, recorded_sex,
                                          was_imputed = FALSE) {
  fbm <- .gt_get_fbm(.x)
  # for imputed datasets, always view observed genotypes through CODE_012 so
  # imputed bytes (4..6) never inflate observed incoherent rates
  obs_fbm <- if (was_imputed) fbm$copy(code = bigsnpr::CODE_012) else fbm
  raw_fbm <- if (was_imputed) fbm$copy(code = as.numeric(0:255)) else NULL
  rows <- .gt_fbm_rows(.x)
  cols <- show_loci(.x)$big_index
  n_indiv <- length(rows)

  is_hetero <- recorded_sex %in% sys$heterogametic
  is_homo <- recorded_sex %in% sys$homogametic

  n_x_called <- integer(n_indiv)
  n_x_het <- integer(n_indiv)
  n_imp_x_het <- 0L
  susp_x_idx <- integer(0)
  if (length(sys$x_loci) > 0L && any(is_hetero)) {
    hetero_idx <- which(is_hetero)
    h_rows <- rows[hetero_idx]
    for (block in split_in_blocks(
      sys$x_loci, bigstatsr::block_size(length(hetero_idx))
    )) {
      geno <- obs_fbm[h_rows, cols[block], drop = FALSE]
      called <- !is.na(geno)
      het <- called & (geno == 1)
      n_x_called[hetero_idx] <- n_x_called[hetero_idx] +
        as.integer(rowSums(called))
      n_x_het[hetero_idx] <- n_x_het[hetero_idx] + as.integer(rowSums(het))
      # locus-level sanity check in the same pass
      loc_called <- colSums(called)
      loc_het <- colSums(het)
      hit <- which((loc_called > 0L) & (loc_het >= 2L) &
                     ((loc_het / loc_called) > 0.05))
      if (length(hit) > 0L) {
        susp_x_idx <- c(susp_x_idx, block[hit])
      }
      if (was_imputed) {
        raw_mat <- raw_fbm[h_rows, cols[block], drop = FALSE]
        n_imp_x_het <- n_imp_x_het + as.integer(sum(raw_mat == 5L))
      }
    }
  }

  n_y_called <- integer(n_indiv)
  n_y_het <- integer(n_indiv)
  n_imp_y_homo <- 0L
  n_imp_y_het <- 0L
  known_idx <- which(is_hetero | is_homo)
  if (length(sys$y_loci) > 0L && length(known_idx) > 0L) {
    k_rows <- rows[known_idx]
    k_is_homo <- is_homo[known_idx]
    k_is_hetero <- is_hetero[known_idx]
    for (block in split_in_blocks(
      sys$y_loci, bigstatsr::block_size(length(known_idx))
    )) {
      geno <- obs_fbm[k_rows, cols[block], drop = FALSE]
      n_y_called[known_idx] <- n_y_called[known_idx] +
        as.integer(rowSums(!is.na(geno)))
      n_y_het[known_idx] <- n_y_het[known_idx] +
        as.integer(rowSums(geno == 1, na.rm = TRUE))
      if (was_imputed) {
        raw_mat <- raw_fbm[k_rows, cols[block], drop = FALSE]
        if (any(k_is_homo)) {
          rm_homo <- raw_mat[k_is_homo, , drop = FALSE]
          n_imp_y_homo <- n_imp_y_homo +
            as.integer(sum(rm_homo >= 4L & rm_homo <= 6L))
        }
        if (any(k_is_hetero)) {
          rm_het <- raw_mat[k_is_hetero, , drop = FALSE]
          n_imp_y_het <- n_imp_y_het + as.integer(sum(rm_het == 5L))
        }
      }
    }
  }

  n_mt_het <- integer(n_indiv)
  n_imp_mt_het <- 0L
  if (length(sys$mt_loci) > 0L && n_indiv > 0L) {
    for (block in split_in_blocks(
      sys$mt_loci, bigstatsr::block_size(n_indiv)
    )) {
      geno <- obs_fbm[rows, cols[block], drop = FALSE]
      n_mt_het <- n_mt_het + as.integer(rowSums(geno == 1, na.rm = TRUE))
      if (was_imputed) {
        raw_mat <- raw_fbm[rows, cols[block], drop = FALSE]
        n_imp_mt_het <- n_imp_mt_het + as.integer(sum(raw_mat == 5L))
      }
    }
  }

  list(
    n_x_called = n_x_called,
    n_x_het = n_x_het,
    n_y_called = n_y_called,
    n_y_het = n_y_het,
    n_mt_het = n_mt_het,
    n_imp_x_het = n_imp_x_het,
    n_imp_y_homo = n_imp_y_homo,
    n_imp_y_het = n_imp_y_het,
    n_imp_mt_het = n_imp_mt_het,
    susp_x_idx = susp_x_idx
  )
}

# stop if any individual exceeds max_incoherent_rate on X/Z or Y/W
check_incoherent_rate_guard <- function(ids, scan, sys, recorded_sex,
                                        max_incoherent_rate) {
  n_indiv <- length(ids)
  is_hetero <- recorded_sex %in% sys$heterogametic
  is_homo <- recorded_sex %in% sys$homogametic
  x_rate <- ifelse(
    is_hetero & (scan$n_x_called > 0L),
    scan$n_x_het / scan$n_x_called,
    0
  )
  if (length(sys$y_loci) > 0L) {
    y_rate <- ifelse(
      is_homo,
      scan$n_y_called / length(sys$y_loci),
      ifelse(
        is_hetero & (scan$n_y_called > 0L),
        scan$n_y_het / scan$n_y_called,
        0
      )
    )
  } else {
    y_rate <- rep(0, n_indiv)
  }
  offending <- which((x_rate > max_incoherent_rate) |
                       (y_rate > max_incoherent_rate))
  if (length(offending) == 0L) {
    return(invisible(NULL))
  }
  show_idx <- offending[seq_len(min(length(offending), 5L))]
  details <- vapply(show_idx, function(i) {
    parts <- character(0)
    if (x_rate[i] > max_incoherent_rate) {
      parts <- c(parts, sprintf("%s: %.1f%%", sys$x_type, 100 * x_rate[i]))
    }
    if (y_rate[i] > max_incoherent_rate) {
      parts <- c(parts, sprintf("%s: %.1f%%", sys$y_type, 100 * y_rate[i]))
    }
    paste0(ids[i], " (", paste(parts, collapse = ", "), ")")
  }, character(1))
  preview <- paste(details, collapse = ", ")
  if (length(offending) > 5L) {
    preview <- paste0(preview, ", ...")
  }
  stop(
    length(offending), " individual",
    if (length(offending) == 1L) " exceeds" else "s exceed",
    " max_incoherent_rate (", max_incoherent_rate, "): ", preview,
    ". This may indicate sex mismatches, contamination, or unsplit PARs; ",
    "inspect with indiv_sex_check().",
    call. = FALSE
  )
}

# draw haploid-safe imputed raw bytes (4 = imputed 0, 6 = imputed 2, never 5)
# from observed allele counts (n_ref, n_alt) at a single locus
impute_haploid_bytes <- function(n_ref, n_alt, n_fill, method, na_byte) {
  n_tot <- n_ref + n_alt
  if (n_tot <= 0) {
    return(rep(na_byte, n_fill))
  }
  p_alt <- n_alt / n_tot
  if (method == "mode") {
    # tie breaks to 0 (byte 4), matching bigsnpr::snp_fastImputeSimple()
    byte <- if (n_alt > n_ref) as.raw(6L) else as.raw(4L)
    return(rep(byte, n_fill))
  }
  if (method == "mean0") {
    # nearest valid haploid genotype {0, 2} to the mean dosage 2 * p_alt
    byte <- if (p_alt >= 0.5) as.raw(6L) else as.raw(4L)
    return(rep(byte, n_fill))
  }
  # method == "random": sample homozygous {0, 2} with probabilities (1 - p, p);
  # avoid ifelse() directly on raw values, which fails in R when n_fill >= 2
  as.raw(ifelse(stats::runif(n_fill) < p_alt, 6L, 4L))
}

# pass 2: erase (and optionally re-impute haploid) incoherent genotypes
# directly in the new FBM's raw bytes
erase_incoherent_blocks <- function(new_gt, sys, recorded_sex, totals,
                                    was_imputed = FALSE,
                                    reimpute_method = "none") {
  new_fbm <- .gt_get_fbm(new_gt)
  na_idx <- which(is.na(new_fbm$code256))
  if (length(na_idx) == 0L) {
    stop("cannot encode missing values in this backing matrix's code256",
      call. = FALSE
    )
  }
  na_byte <- as.raw(na_idx[1L] - 1L)
  # view observed genotypes via CODE_012 when imputed so erased/imputed cells
  # are distinguished cleanly without mutating new_fbm$code256
  obs_fbm <- if (was_imputed) {
    new_fbm$copy(code = bigsnpr::CODE_012)
  } else {
    new_fbm
  }
  raw_fbm <- new_fbm$copy(code = as.numeric(0:255))
  new_rows <- .gt_fbm_rows(new_gt)
  new_cols <- show_loci(new_gt)$big_index
  is_hetero <- recorded_sex %in% sys$heterogametic
  is_homo <- recorded_sex %in% sys$homogametic
  do_reimpute <- was_imputed && (reimpute_method != "none")

  # write na_byte only to masked cells while preserving all other raw bytes
  erase_block <- function(target_rows, block_cols, mask) {
    if (!any(mask)) {
      return(invisible(NULL))
    }
    raw_mat <- raw_fbm[target_rows, block_cols, drop = FALSE]
    raw_bytes <- as.raw(raw_mat)
    dim(raw_bytes) <- dim(raw_mat)
    raw_bytes[mask] <- na_byte
    new_fbm[target_rows, block_cols] <- raw_bytes
    invisible(NULL)
  }

  # re-impute masked haploid cells in a block to homozygous bytes 4 or 6 using
  # locus-level observed allele counts computed by allele_counts_fn(hit_cols)
  reimpute_haploid_block <- function(target_rows, block_cols, mask,
                                     allele_counts_fn) {
    if (!any(mask)) {
      return(invisible(NULL))
    }
    hit_cols <- which(colSums(mask) > 0L)
    counts <- allele_counts_fn(block_cols[hit_cols])
    raw_mat <- raw_fbm[target_rows, block_cols, drop = FALSE]
    raw_bytes <- as.raw(raw_mat)
    dim(raw_bytes) <- dim(raw_mat)
    for (k in seq_along(hit_cols)) {
      j <- hit_cols[k]
      col_mask <- mask[, j]
      raw_bytes[col_mask, j] <- impute_haploid_bytes(
        n_ref = counts$n_ref[k],
        n_alt = counts$n_alt[k],
        n_fill = sum(col_mask),
        method = reimpute_method,
        na_byte = na_byte
      )
    }
    new_fbm[target_rows, block_cols] <- raw_bytes
    invisible(NULL)
  }

  # 1. heterozygous calls on X/Z of heterogametic individuals
  if (totals$x > 0L || (do_reimpute && totals$imp_x > 0L)) {
    hetero_idx <- which(is_hetero)
    t_rows <- new_rows[hetero_idx]
    for (block in split_in_blocks(
      sys$x_loci, bigstatsr::block_size(length(hetero_idx))
    )) {
      b_cols <- new_cols[block]
      geno <- obs_fbm[t_rows, b_cols, drop = FALSE]
      mask <- !is.na(geno) & (geno == 1)
      if (do_reimpute) {
        raw_mat <- raw_fbm[t_rows, b_cols, drop = FALSE]
        mask <- mask | (raw_mat == 5L)
        # sex-aware observed allele counts on X/Z: homogametic diploids count
        # 2 alleles, homogametic pseudohaploids count 1 allele (0.5 * dosage),
        # and heterogametic individuals count 1 allele on valid homozygotes
        is_pseudo <- if (is_pseudohaploid(new_gt)) {
          attr(new_gt$genotypes, "fbm_ploidy")[new_rows] == 1
        } else {
          rep(FALSE, length(new_rows))
        }
        is_homo_dip <- is_homo & !is_pseudo
        is_homo_ph <- is_homo & is_pseudo
        x_counts_fn <- function(h_cols) {
          g_all <- obs_fbm[new_rows, h_cols, drop = FALSE]
          n_alt <- numeric(length(h_cols))
          n_ref <- numeric(length(h_cols))
          if (any(is_homo_dip)) {
            g_hom <- g_all[is_homo_dip, , drop = FALSE]
            n_alt <- n_alt + colSums(g_hom, na.rm = TRUE)
            n_ref <- n_ref + colSums(2 - g_hom, na.rm = TRUE)
          }
          if (any(is_homo_ph)) {
            g_hp <- g_all[is_homo_ph, , drop = FALSE]
            n_alt <- n_alt + colSums(g_hp, na.rm = TRUE) * 0.5
            n_ref <- n_ref + colSums(2 - g_hp, na.rm = TRUE) * 0.5
          }
          if (any(is_hetero)) {
            g_het <- g_all[is_hetero, , drop = FALSE]
            n_alt <- n_alt + colSums(g_het == 2, na.rm = TRUE)
            n_ref <- n_ref + colSums(g_het == 0, na.rm = TRUE)
          }
          list(n_ref = n_ref, n_alt = n_alt)
        }
        reimpute_haploid_block(t_rows, b_cols, mask, x_counts_fn)
      } else {
        erase_block(t_rows, b_cols, mask)
      }
    }
  }

  # 2. any non-missing (or imputed) calls on Y/W of homogametic individuals
  if (totals$y_homo > 0L || (was_imputed && totals$imp_y_homo > 0L)) {
    homo_idx <- which(is_homo)
    t_rows <- new_rows[homo_idx]
    for (block in split_in_blocks(
      sys$y_loci, bigstatsr::block_size(length(homo_idx))
    )) {
      b_cols <- new_cols[block]
      geno <- obs_fbm[t_rows, b_cols, drop = FALSE]
      mask <- !is.na(geno)
      if (was_imputed) {
        raw_mat <- raw_fbm[t_rows, b_cols, drop = FALSE]
        mask <- mask | (raw_mat >= 4L & raw_mat <= 6L)
      }
      # homogametic individuals do not carry Y/W, so erased calls stay NA
      erase_block(t_rows, b_cols, mask)
    }
  }

  # 3. heterozygous calls on Y/W of heterogametic individuals
  if (totals$y_het > 0L || (do_reimpute && totals$imp_y_het > 0L)) {
    hetero_idx <- which(is_hetero)
    t_rows <- new_rows[hetero_idx]
    for (block in split_in_blocks(
      sys$y_loci, bigstatsr::block_size(length(hetero_idx))
    )) {
      b_cols <- new_cols[block]
      geno <- obs_fbm[t_rows, b_cols, drop = FALSE]
      mask <- !is.na(geno) & (geno == 1)
      if (do_reimpute) {
        raw_mat <- raw_fbm[t_rows, b_cols, drop = FALSE]
        mask <- mask | (raw_mat == 5L)
        y_counts_fn <- function(h_cols) {
          g_het <- obs_fbm[t_rows, h_cols, drop = FALSE]
          list(
            n_ref = colSums(g_het == 0, na.rm = TRUE),
            n_alt = colSums(g_het == 2, na.rm = TRUE)
          )
        }
        reimpute_haploid_block(t_rows, b_cols, mask, y_counts_fn)
      } else {
        erase_block(t_rows, b_cols, mask)
      }
    }
  }

  # 4. heterozygous calls on MT for all individuals
  if (totals$mt > 0L || (do_reimpute && totals$imp_mt > 0L)) {
    for (block in split_in_blocks(
      sys$mt_loci, bigstatsr::block_size(length(new_rows))
    )) {
      b_cols <- new_cols[block]
      geno <- obs_fbm[new_rows, b_cols, drop = FALSE]
      mask <- !is.na(geno) & (geno == 1)
      if (do_reimpute) {
        raw_mat <- raw_fbm[new_rows, b_cols, drop = FALSE]
        mask <- mask | (raw_mat == 5L)
        mt_counts_fn <- function(h_cols) {
          g_all <- obs_fbm[new_rows, h_cols, drop = FALSE]
          list(
            n_ref = colSums(g_all == 0, na.rm = TRUE),
            n_alt = colSums(g_all == 2, na.rm = TRUE)
          )
        }
        reimpute_haploid_block(new_rows, b_cols, mask, mt_counts_fn)
      } else {
        erase_block(new_rows, b_cols, mask)
      }
    }
  }
  invisible(NULL)
}

# emit a concise summary of erased (and re-imputed) incoherent genotypes
emit_fix_sex_summary <- function(sys, total_x, total_y_homo, total_y_het,
                                 total_mt, total_imp_incoh, was_imputed,
                                 reimpute_method, bk_path) {
  total <- total_x + total_y_homo + total_y_het + total_mt
  parts <- character(0)
  if (total_x > 0L) {
    parts <- c(parts, paste0(total_x, " ", sys$x_type, " het"))
  }
  if (total_y_homo > 0L) {
    parts <- c(parts, paste0(total_y_homo, " homogametic ", sys$y_type))
  }
  if (total_y_het > 0L) {
    parts <- c(parts, paste0(total_y_het, " ", sys$y_type, " het"))
  }
  if (total_mt > 0L) {
    parts <- c(parts, paste0(total_mt, " MT het"))
  }
  imp_note <- ""
  if (was_imputed) {
    if (reimpute_method == "none") {
      imp_note <- "; cleared imputation metadata"
    } else {
      imp_note <- paste0(
        "; re-imputed haploid cells with method \"", reimpute_method, "\""
      )
    }
  }
  if (total > 0L) {
    message(
      "Set ", total, " incoherent genotype", if (total == 1L) "" else "s",
      " to NA (", paste(parts, collapse = ", "), ")", imp_note,
      " in new backing file: ", bk_path
    )
  } else {
    message(
      "Cleaned ", total_imp_incoh, " incoherent imputed genotype",
      if (total_imp_incoh == 1L) "" else "s", imp_note,
      " in new backing file: ", bk_path
    )
  }
  invisible(NULL)
}
