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
#'   * Heterozygous genotypes (`0 < g < ploidy`, e.g. `1` in diploids) on X/Z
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
#' @param quiet boolean; if `TRUE`, suppresses summary and diagnostic
#'   messages.
#' @param ... currently unused.
#' @returns a [`gen_tibble`] backed by a new file-backed matrix with
#'   incoherent sex-chromosome and mtDNA genotypes set to `NA` (or `.x`
#'   unchanged if no incoherent genotypes are found and `backingfile` is
#'   `NULL`). The original backing file of `.x` is never modified.
#' @seealso [indiv_sex_check()], [gt_assign_sex()],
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
  quiet = FALSE,
  ...
) {
  rlang::check_dots_empty()
  stopifnot_gen_tibble(.x)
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

  # identify chromosome types, sex system, recorded sex and max dosage
  sys <- sex_system_info(loci_type_index(.x$genotypes))
  recorded_sex <- .gt_sex(.x)
  max_dosage <- .gt_max_dosage(.x)

  # pass 1: scan non-autosomal blocks for per-individual incoherent counts
  # and locus-level heterogametic X/Z heterozygosity
  scan <- scan_incoherent_sex_genotypes(
    .x = .x,
    sys = sys,
    recorded_sex = recorded_sex,
    max_dosage = max_dosage
  )

  # report suspicious X/Z loci (possible unsplit PAR or paralogs)
  if (length(scan$susp_x_idx) > 0L && !quiet) {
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

  # enforce safety guard before creating any new backing file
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

  # fast path when nothing needs erasing
  if (total_erased == 0L) {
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

  # pass 2: copy to a brand-new backing file, then erase incoherent cells in
  # the copy so that the original backing file is never modified
  new_gt <- gt_update_backingfile(
    .x = .x,
    backingfile = backingfile,
    rm_unsorted_dist = FALSE,
    quiet = TRUE
  )
  erase_incoherent_blocks(
    new_gt = new_gt,
    sys = sys,
    recorded_sex = recorded_sex,
    max_dosage = max_dosage,
    totals = list(
      x = total_x,
      y_homo = total_y_homo,
      y_het = total_y_het,
      mt = total_mt
    )
  )

  if (!quiet) {
    emit_fix_sex_summary(
      sys = sys,
      total_x = total_x,
      total_y_homo = total_y_homo,
      total_y_het = total_y_het,
      total_mt = total_mt,
      bk_path = gt_get_file_names(new_gt)[2]
    )
  }
  new_gt
}

# pass 1: block-wise scan of X/Z, Y/W and MT to count incoherent genotypes
scan_incoherent_sex_genotypes <- function(.x, sys, recorded_sex, max_dosage) {
  fbm <- .gt_get_fbm(.x)
  rows <- .gt_fbm_rows(.x)
  cols <- show_loci(.x)$big_index
  n_indiv <- length(rows)

  is_hetero <- recorded_sex %in% sys$heterogametic
  is_homo <- recorded_sex %in% sys$homogametic

  n_x_called <- integer(n_indiv)
  n_x_het <- integer(n_indiv)
  susp_x_idx <- integer(0)
  if (length(sys$x_loci) > 0L && any(is_hetero)) {
    hetero_idx <- which(is_hetero)
    h_rows <- rows[hetero_idx]
    h_dosage <- max_dosage[hetero_idx]
    for (block in split_in_blocks(
      sys$x_loci, bigstatsr::block_size(length(hetero_idx))
    )) {
      geno <- fbm[h_rows, cols[block], drop = FALSE]
      called <- !is.na(geno)
      het <- .gt_is_het_matrix(geno, h_dosage)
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
    }
  }

  n_y_called <- integer(n_indiv)
  n_y_het <- integer(n_indiv)
  known_idx <- which(is_hetero | is_homo)
  if (length(sys$y_loci) > 0L && length(known_idx) > 0L) {
    k_rows <- rows[known_idx]
    k_dosage <- max_dosage[known_idx]
    for (block in split_in_blocks(
      sys$y_loci, bigstatsr::block_size(length(known_idx))
    )) {
      geno <- fbm[k_rows, cols[block], drop = FALSE]
      n_y_called[known_idx] <- n_y_called[known_idx] +
        as.integer(rowSums(!is.na(geno)))
      n_y_het[known_idx] <- n_y_het[known_idx] +
        as.integer(rowSums(.gt_is_het_matrix(geno, k_dosage)))
    }
  }

  n_mt_het <- integer(n_indiv)
  if (length(sys$mt_loci) > 0L && n_indiv > 0L) {
    for (block in split_in_blocks(
      sys$mt_loci, bigstatsr::block_size(n_indiv)
    )) {
      geno <- fbm[rows, cols[block], drop = FALSE]
      n_mt_het <- n_mt_het +
        as.integer(rowSums(.gt_is_het_matrix(geno, max_dosage)))
    }
  }

  list(
    n_x_called = n_x_called,
    n_x_het = n_x_het,
    n_y_called = n_y_called,
    n_y_het = n_y_het,
    n_mt_het = n_mt_het,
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

# pass 2: erase incoherent genotypes directly in the new FBM's raw bytes
erase_incoherent_blocks <- function(new_gt, sys, recorded_sex, max_dosage,
                                    totals) {
  new_fbm <- .gt_get_fbm(new_gt)
  na_idx <- which(is.na(new_fbm$code256))
  if (length(na_idx) == 0L) {
    stop("cannot encode missing values in this backing matrix's code256",
      call. = FALSE
    )
  }
  na_byte <- as.raw(na_idx[1L] - 1L)
  raw_fbm <- new_fbm$copy(code = as.numeric(0:255))
  new_rows <- .gt_fbm_rows(new_gt)
  new_cols <- show_loci(new_gt)$big_index
  is_hetero <- recorded_sex %in% sys$heterogametic
  is_homo <- recorded_sex %in% sys$homogametic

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

  # 1. heterozygous calls on X/Z of heterogametic individuals
  if (totals$x > 0L) {
    hetero_idx <- which(is_hetero)
    t_rows <- new_rows[hetero_idx]
    h_dosage <- max_dosage[hetero_idx]
    for (block in split_in_blocks(
      sys$x_loci, bigstatsr::block_size(length(hetero_idx))
    )) {
      b_cols <- new_cols[block]
      geno <- new_fbm[t_rows, b_cols, drop = FALSE]
      erase_block(t_rows, b_cols, .gt_is_het_matrix(geno, h_dosage))
    }
  }

  # 2. any non-missing calls on Y/W of homogametic individuals
  if (totals$y_homo > 0L) {
    homo_idx <- which(is_homo)
    t_rows <- new_rows[homo_idx]
    for (block in split_in_blocks(
      sys$y_loci, bigstatsr::block_size(length(homo_idx))
    )) {
      b_cols <- new_cols[block]
      geno <- new_fbm[t_rows, b_cols, drop = FALSE]
      erase_block(t_rows, b_cols, !is.na(geno))
    }
  }

  # 3. heterozygous calls on Y/W of heterogametic individuals
  if (totals$y_het > 0L) {
    hetero_idx <- which(is_hetero)
    t_rows <- new_rows[hetero_idx]
    h_dosage <- max_dosage[hetero_idx]
    for (block in split_in_blocks(
      sys$y_loci, bigstatsr::block_size(length(hetero_idx))
    )) {
      b_cols <- new_cols[block]
      geno <- new_fbm[t_rows, b_cols, drop = FALSE]
      erase_block(t_rows, b_cols, .gt_is_het_matrix(geno, h_dosage))
    }
  }

  # 4. heterozygous calls on MT for all individuals
  if (totals$mt > 0L) {
    for (block in split_in_blocks(
      sys$mt_loci, bigstatsr::block_size(length(new_rows))
    )) {
      b_cols <- new_cols[block]
      geno <- new_fbm[new_rows, b_cols, drop = FALSE]
      erase_block(new_rows, b_cols, .gt_is_het_matrix(geno, max_dosage))
    }
  }
  invisible(NULL)
}

# emit a concise summary of erased incoherent genotypes
emit_fix_sex_summary <- function(sys, total_x, total_y_homo, total_y_het,
                                 total_mt, bk_path) {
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
  message(
    "Set ", total, " incoherent genotype", if (total == 1L) "" else "s",
    " to NA (", paste(parts, collapse = ", "), ") in new backing file: ",
    bk_path
  )
  invisible(NULL)
}
