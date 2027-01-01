#' Simple imputation based on allele frequencies
#'
#' This function provides a very simple imputation algorithm for `gen_tibble`
#' objects by using the mode, mean or sampling from the allele frequencies. Each
#' locus is imputed independently (and thus linkage information is ignored).
#'
#' This function is a wrapper around [bigsnpr::snp_fastImputeSimple()], which
#' imputes the whole file backing matrix (FBM). The allele frequencies used to
#' impute each locus are therefore estimated from all the individuals in the
#' FBM, so the `gen_tibble` must contain all of them (in any order). If some
#' individuals have been removed (e.g. with `filter()`), use
#' [gt_update_backingfile()] to resave the FBM with only the individuals in the
#' `gen_tibble` before imputing.
#'
#' As each locus is imputed independently, the `gen_tibble` does not need to
#' contain all the loci in the FBM: the loci that have been removed (e.g. with
#' [select_loci()]) are also imputed, but they do not affect the imputation of
#' the loci in the `gen_tibble`. If only a few of the loci in the FBM are kept,
#' resaving the FBM with [gt_update_backingfile()] first avoids the time spent
#' imputing loci that are not used.
#'
#' When sex chromosomes (X, Y, Z, W) or mtDNA (MT) are present (see
#' [gt_chromosome_types()]), imputation is sex-aware: hemizygous cells
#' (heterogametic individuals on X/Z and Y/W, and all individuals on MT) are
#' imputed strictly to homozygotes (0 or 2) from sex-aware observed allele
#' frequencies, homogametic individuals on X/Z use sex-aware diploid
#' frequencies, and homogametic individuals on Y/W as well as individuals with
#' unknown `sex` on X/Y/Z/W are left `NA`.
#'
#' @param x a [gen_tibble] with missing data
#' @param method one of
#' - 'mode': the most frequent genotype
#' - 'mean0': the mean rounded to the nearest integer
#' - 'random': randomly sample a genotype based on the observed
#'    allele frequencies
#' @param n_cores the number of cores to be used.
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @returns a [gen_tibble] with imputed genotypes
#' @export
#' @seealso [bigsnpr::snp_fastImputeSimple()] which this function wraps.
#' @examplesIf all(rlang::is_installed(c("RhpcBLASctl", "data.table")))
#' \dontshow{
#' data.table::setDTthreads(2)
#' RhpcBLASctl::blas_set_num_threads(2)
#' RhpcBLASctl::omp_set_num_threads(2)
#' }
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # Impute the gen_tibble
#' example_gt <- example_gt %>% gt_impute_simple()
#'
#' # And we can check it has been imputed
#' example_gt %>% gt_has_imputed()
gt_impute_simple <- function(
  x,
  method = c("mode", "mean0", "random"),
  n_cores = tidypopgen_cores()
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  method <- match.arg(method)

  if (n_cores > 1) {
    # Remove checking for two levels of parallelism
    .old_opt <- getOption("bigstatsr.check.parallel.blas", TRUE)
    options(bigstatsr.check.parallel.blas = FALSE)
    on.exit(options(bigstatsr.check.parallel.blas = .old_opt), add = TRUE)
  }

  # bigsnpr imputes all the rows and columns of the FBM. Loci are imputed
  # independently, so loci that are not in the gen_tibble are imputed but do
  # not change the loci that are; the allele frequencies, on the other hand,
  # are estimated from all the rows, so the gen_tibble must contain each
  # individual of the FBM exactly once (in any order)
  fbm_rows <- .gt_fbm_rows(x)
  if (
    length(fbm_rows) != nrow(attr(x$genotypes, "fbm")) ||
      anyDuplicated(fbm_rows) > 0
  ) {
    stop(
      "The individuals in the gen_tibble do not match the rows of the file ",
      "backing matrix. The imputation estimates the allele frequencies from ",
      "all the individuals in the file backing matrix, not only those in the ",
      "gen_tibble, so the file backing matrix has to be resaved first: use ",
      "gt_update_backingfile() to create a new file backing matrix with only ",
      "the individuals in the gen_tibble, and then impute it."
    )
  }

  if (gt_has_imputed(x)) {
    stop("object x is already imputed; use `gt_set_imputed(x, set = TRUE)`")
  }
  # imputed values would be stored in the bytes used by phased genotypes
  if (is_phased(x)) {
    stop(
      "phased genotypes can not be imputed; to impute the genotypes ",
      "without their phase, read the data with gen_tibble()"
    )
  }

  # imputation needs diploid (or pseudohaploid) data; diploid individuals
  # stored with the code256 of data of higher ploidy (e.g. selected from
  # mixed-ploidy data) can be stored as diploid data
  stopifnot_dip_pseudo(x)
  stopifnot_diploid_code256(x)
  if (
    !identical(attr(x$genotypes, "fbm")$code256, bigsnpr::CODE_012)
  ) {
    # nolint start
    if (
      identical(
        attr(x$genotypes, "fbm")$code256,
        bigsnpr::CODE_IMPUTE_PRED
      ) ||
        identical(
          attr(x$genotypes, "fbm")$code256,
          bigsnpr::CODE_DOSAGE
        )
    ) {
      # nolint end
      stop("object x is already imputed, but attr(x, 'imputed') is null")
    } else {
      stop("object x uses a code256 that is not compatible with imputation")
    }
  }

  # detect non-autosomal loci before imputing (O(levels) fast path for
  # purely autosomal data)
  locus_types <- non_autosomal_locus_types(x$genotypes)
  plan <- if (!is.null(locus_types)) {
    .sex_class_plan(x$genotypes, locus_types, tbl = x)
  } else {
    NULL
  }

  attr(x$genotypes, "fbm") <- bigsnpr::snp_fastImputeSimple(
    attr(x$genotypes, "fbm"),
    method = method,
    ncores = n_cores
  )

  has_pseudo <- is_pseudohaploid(x) &&
    any(attr(x$genotypes, "fbm_ploidy")[fbm_rows] == 1)

  if (!is.null(plan) || has_pseudo) {
    if (is.null(plan)) {
      base_mode <- ifelse(
        attr(x$genotypes, "fbm_ploidy")[fbm_rows] == 1, -1L, 2L
      )
      cls_vec <- integer(count_loci(x))
      im_mat <- matrix(base_mode, nrow = length(fbm_rows), ncol = 1L)
      classes <- 0L
    } else {
      cls_vec <- plan$locus_class
      im_mat <- plan$indiv_mode
      classes <- if (has_pseudo) c(0L, 1L, 2L, 3L) else c(1L, 2L, 3L)
    }
    impute_sex_loci_simple(
      fbm = attr(x$genotypes, "fbm"),
      fbm_rows = fbm_rows,
      fbm_cols = .gt_fbm_cols(x),
      locus_class = cls_vec,
      indiv_mode = im_mat,
      method = method,
      classes = classes
    )
  }

  attr(x$genotypes, "imputed") <- "simple"
  # prioritise "gen_tbl" class over "sf"
  obj_class <- class(x)
  if ("sf" %in% obj_class) {
    obj_class <-
      c("gen_tbl", "sf", obj_class[!obj_class %in% c("gen_tbl", "sf")])
    class(x) <- obj_class
  }
  gt_set_imputed(x, set = FALSE)
  x
}

# Re-impute non-autosomal loci (X/Z, Y/W, MT) — and autosomal/PAR loci when
# pseudohaploid individuals are present — in-place after
# bigsnpr::snp_fastImputeSimple() so sex-specific and pseudohaploid ploidy
# are respected:
# - excluded individuals (mode == 0: homogametic Y/W, unknown sex on X/Y/Z/W)
#   have imputed bytes (>= 4) reset to missing (byte 3);
# - hemizygous and pseudohaploid individuals (mode <= -2 or -1) are imputed
#   strictly to homozygous bytes 4 or 6 from sex/ploidy-aware observed allele
#   counts (never heterozygote byte 5);
# - diploid individuals (mode == 2) are imputed from sex/ploidy-aware observed
#   frequencies (diploid genotype counts for "mode", allele frequency for
#   "mean0" and "random").
impute_sex_loci_simple <- function(fbm, fbm_rows, fbm_cols, locus_class,
                                   indiv_mode, method,
                                   classes = c(1L, 2L, 3L),
                                   report_mask = NULL) {
  obs_fbm <- fbm$copy(code = bigsnpr::CODE_012)
  raw_fbm <- fbm$copy(code = as.numeric(0:255))
  na_byte <- as.raw(3L)
  n_filled <- 0L

  for (cls in classes) {
    loci_idx <- which(locus_class == cls)
    if (length(loci_idx) == 0L) {
      next
    }
    modes <- indiv_mode[, cls + 1L]
    excl_idx <- which(modes == 0L)
    hemi_idx <- which(modes <= -2L)
    homo_dip_idx <- which(modes == 2L)
    homo_pseudo_idx <- which(modes == -1L)

    for (block in split_in_blocks(
      loci_idx, bigstatsr::block_size(length(fbm_rows))
    )) {
      b_cols <- fbm_cols[block]
      raw_mat <- raw_fbm[fbm_rows, b_cols, drop = FALSE]
      obs_mat <- obs_fbm[fbm_rows, b_cols, drop = FALSE]
      # cells that were missing before imputation (byte 3 or imputed 4..6)
      was_miss <- raw_mat >= 3L
      if (!any(was_miss)) {
        next
      }
      raw_bytes <- as.raw(raw_mat)
      dim(raw_bytes) <- dim(raw_mat)

      # 1. Reset excluded individuals (homogametic Y/W, unknown sex X/Y/Z/W)
      if (length(excl_idx) > 0L) {
        ex_mask <- was_miss[excl_idx, , drop = FALSE]
        if (any(ex_mask)) {
          sub_b <- raw_bytes[excl_idx, , drop = FALSE]
          sub_b[ex_mask] <- na_byte
          raw_bytes[excl_idx, ] <- sub_b
        }
      }

      # 2. Compute sex-aware observed allele counts across eligible rows
      n_b <- length(b_cols)
      n_ref <- numeric(n_b)
      n_alt <- numeric(n_b)
      if (length(homo_dip_idx) > 0L) {
        g_hd <- obs_mat[homo_dip_idx, , drop = FALSE]
        n_alt <- n_alt + colSums(g_hd, na.rm = TRUE)
        n_ref <- n_ref + colSums(2 - g_hd, na.rm = TRUE)
      }
      if (length(homo_pseudo_idx) > 0L) {
        g_hp <- obs_mat[homo_pseudo_idx, , drop = FALSE]
        n_alt <- n_alt + colSums(g_hp, na.rm = TRUE) * 0.5
        n_ref <- n_ref + colSums(2 - g_hp, na.rm = TRUE) * 0.5
      }
      if (length(hemi_idx) > 0L) {
        g_he <- obs_mat[hemi_idx, , drop = FALSE]
        n_alt <- n_alt + colSums(g_he == 2, na.rm = TRUE)
        n_ref <- n_ref + colSums(g_he == 0, na.rm = TRUE)
      }
      filled_col <- logical(n_b)

      # 3. Hemizygous (and pseudohaploid X/Z/auto) rows: strictly {4, 6}
      haploid_idx <- c(hemi_idx, homo_pseudo_idx)
      if (length(haploid_idx) > 0L) {
        for (k in seq_len(n_b)) {
          h_miss <- which(was_miss[haploid_idx, k])
          if (length(h_miss) > 0L) {
            imp_b <- impute_haploid_bytes(
              n_ref = n_ref[k],
              n_alt = n_alt[k],
              n_fill = length(h_miss),
              method = method,
              na_byte = na_byte
            )
            raw_bytes[haploid_idx[h_miss], k] <- imp_b
            if (any(imp_b != na_byte)) {
              filled_col[k] <- TRUE
            }
          }
        }
      }

      # 4. Homogametic diploid rows: diploid {4, 5, 6}
      if (length(homo_dip_idx) > 0L) {
        g_hd <- obs_mat[homo_dip_idx, , drop = FALSE]
        for (k in seq_len(n_b)) {
          d_miss <- which(was_miss[homo_dip_idx, k])
          if (length(d_miss) == 0L) {
            next
          }
          n_tot <- n_ref[k] + n_alt[k]
          if (n_tot <= 0) {
            raw_bytes[homo_dip_idx[d_miss], k] <- na_byte
            next
          }
          p_alt <- n_alt[k] / n_tot
          if (method == "mode") {
            col_g <- g_hd[, k]
            cnts <- c(
              sum(col_g == 0, na.rm = TRUE),
              sum(col_g == 1, na.rm = TRUE),
              sum(col_g == 2, na.rm = TRUE)
            )
            if (sum(cnts) > 0L) {
              best <- which.max(cnts) - 1L
              byte <- as.raw(4L + best)
            } else {
              byte <- if (p_alt > 0.5) as.raw(6L) else as.raw(4L)
            }
            raw_bytes[homo_dip_idx[d_miss], k] <- byte
          } else if (method == "mean0") {
            raw_bytes[homo_dip_idx[d_miss], k] <- as.raw(
              4L + as.integer(round(2 * p_alt))
            )
          } else {
            draws <- stats::rbinom(length(d_miss), size = 2L, prob = p_alt)
            raw_bytes[homo_dip_idx[d_miss], k] <- as.raw(4L + draws)
          }
          filled_col[k] <- TRUE
        }
      }

      fbm[fbm_rows, b_cols] <- raw_bytes
      if (is.null(report_mask)) {
        n_filled <- n_filled + sum(filled_col)
      } else {
        n_filled <- n_filled + sum(filled_col & report_mask[block])
      }
    }
  }
  invisible(n_filled)
}
