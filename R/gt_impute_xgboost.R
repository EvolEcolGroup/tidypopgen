#' Imputation based XGBoost
#'
#' This function provides a simple imputation algorithm for `gen_tibble`
#' objects based on local XGBoost models.
#'
#' This function is a wrapper around [bigsnpr::snp_fastImpute()]. The error
#' rates from the xgboost, if appended, can be retrieved with
#' `attr(x$genotypes, "imputed_errors")` where `x` is the `gen_tibble`.
#'
#' The local models only use neighbours on the same chromosome. A locus with no
#' other locus of its chromosome among the `size` columns on either side in the
#' file backing matrix (e.g. a contig, or a pseudo-autosomal region, with a
#' single locus) is not modelled: its missing genotypes are given its most
#' common genotype (that of each sex on sex chromosomes, as in
#' [gt_impute_simple()] with `method = "mode"`), with a message, and its error
#' estimate is `NA`.
#'
#' When sex chromosomes (X, Y, Z, W) or mtDNA (MT) are present (see
#' [gt_chromosome_types()]), pseudo-autosomal regions are separated from
#' non-PAR X/Z when fitting local models, homogametic Y/W and unknown-sex
#' X/Y/Z/W cells are left `NA`, and any imputed heterozygotes on hemizygous
#' cells (heterogametic X/Z and Y/W, and all MT) are resolved to the modal
#' homozygote from sex-aware observed allele frequencies.
#'
#' @param x a [gen_tibble] with missing data
#' @param alpha Type-I error for testing correlations. Default is `1e-4`.
#' @param size Number of neighbour SNPs to be possibly included in the model
#'   imputing this particular SNP. Default is `200`.
#' @param p_train Proportion of non missing genotypes that are used for training
#'   the imputation model while the rest is used to assess the accuracy of
#'   this imputation model. Default is `0.8`.
#' @param n_cor Number of rows that are used to estimate correlations.
#'   Default uses them all.
#' @param seed An integer, for reproducibility. Default doesn't use seeds.
#' @param n_cores the number of cores to be used.
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param append_error boolean, should the xgboost error estimates be appended
#' as an attribute to the genotype column of
#' the gen_tibble. If TRUE (the default), a matrix of two rows (the number
#' of missing values, and the error estimate) and as many columns as the number
#' of loci will be appended to the gen_tibble.
#' attr(missing_gt$genotypes, "imputed_errors")
#' @returns a [gen_tibble] with imputed genotypes
#' @export
#' @seealso [bigsnpr::snp_fastImpute()] which this function wraps.
#' @examplesIf rlang::is_installed(c("xgboost", "RhpcBLASctl", "data.table"))
#' \dontshow{
#' data.table::setDTthreads(2)
#' RhpcBLASctl::blas_set_num_threads(2)
#' RhpcBLASctl::omp_set_num_threads(2)
#' }
#' example_gt <- load_example_gt("gen_tbl")
#'
#' # Impute the gen_tibble
#' example_gt <- example_gt %>% gt_impute_xgboost()
#'
#' # And we can check it has been imputed
#' example_gt %>% gt_has_imputed()
gt_impute_xgboost <- function(
  x,
  alpha = 1e-4,
  size = 200,
  p_train = 0.8,
  n_cor = nrow(x),
  seed = NA,
  n_cores = tidypopgen_cores(),
  append_error = TRUE
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  # xgboost (from version 3) runs parts of its work, such as its predictions,
  # on OpenMP's default number of threads (all the cores) rather than on the
  # threads that bigsnpr gives it: make that default n_cores during the call
  local_omp_threads(n_cores)
  if (n_cores > 1) {
    # Remove checking for two levels of parallelism
    .old_opt <- getOption("bigstatsr.check.parallel.blas", TRUE)
    options(bigstatsr.check.parallel.blas = FALSE)
    on.exit(options(bigstatsr.check.parallel.blas = .old_opt), add = TRUE)
  }

  if (nrow(x) != nrow(attr(x$genotypes, "fbm")) ||
        anyDuplicated(.gt_fbm_rows(x)) > 0) {
    stop(
      "The number of individuals in the gen_tibble does not match the",
      " number of rows in the file backing matrix. Before imputing, use",
      " gt_update_backingfile to update your file backing matrix."
    )
  }

  if (count_loci(x) != ncol(attr(x$genotypes, "fbm")) ||
        anyDuplicated(.gt_fbm_cols(x)) > 0) {
    stop(
      "The number of loci in the gen_tibble does not match the number of ",
      "columns in the file backing matrix. Before imputing, use ",
      "gt_update_backingfile to update your file backing matrix."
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
  fbm_rows <- .gt_fbm_rows(x)
  fbm_cols <- .gt_fbm_cols(x)
  has_pseudo <- is_pseudohaploid(x) &&
    any(attr(x$genotypes, "fbm_ploidy")[fbm_rows] == 1)

  # the chromosomes need to be in the order of the columns of the FBM, which
  # is not necessarily the order of the loci table; when positional PAR regions
  # are declared on X/Z, give each (chromosome, PAR region) a distinct integer
  # code so local models never mix PAR and non-PAR loci or PAR1 and PAR2
  loci_tbl <- show_loci(x)
  infos_chr <- integer(count_loci(x))
  chr_int <- cast_chromosome_to_int(loci_tbl$chromosome)
  par_info <- .par_region_ids(x$genotypes, loci = loci_tbl)
  if (!is.null(par_info)) {
    is_par <- which(par_info$region > 0L)
    par_key <- paste(par_info$chr$index[is_par], par_info$region[is_par],
      sep = ":"
    )
    chr_int[is_par] <- max(c(0L, chr_int), na.rm = TRUE) +
      match(par_key, unique(par_key))
  }
  infos_chr[fbm_cols] <- chr_int

  # bigsnpr::snp_fastImpute() crashes in xgboost when a locus has too few
  # observed (non-NA) genotypes for both train and validation splits
  # (floor(p_train * n_obs) < 1 or n_obs - floor(p_train * n_obs) < 1), e.g.
  # Y/W loci on an all-female dataset. Identify such loci before calling
  # snp_fastImpute(), and also skip whole chromosomes with zero eligible
  # missing genotypes (never masking individual complete predictor loci on a
  # chromosome where neighbours do have eligible missing genotypes).
  fbm <- attr(x$genotypes, "fbm")
  n_fbm_rows <- nrow(fbm)
  bs_fbm <- as.integer(min(bigstatsr::block_size(n_fbm_rows, 1), 1e7))
  n_miss_all <- .loci_n_missing(
    fbm,
    rows = seq_len(n_fbm_rows),
    cols = seq_len(ncol(fbm)),
    n_cores = n_cores,
    block_size = bs_fbm
  )
  miss_rate_all <- n_miss_all / n_fbm_rows
  n_obs_all <- n_fbm_rows - n_miss_all
  n_train_all <- floor(p_train * n_obs_all)
  too_few_obs <- which(
    !is.na(infos_chr) &
      (n_obs_all < 2L | n_train_all < 1 | (n_obs_all - n_train_all) < 1)
  )
  # whole chromosomes with zero eligible missing cells need no xgboost training
  skip_complete_cols <- integer(0)
  if (!is.null(plan)) {
    bs_elig <- as.integer(min(bigstatsr::block_size(length(fbm_rows), 1), 1e7))
    elig_miss_loci <- grouped_missingness_classes_cpp(
      BM = fbm,
      rowInd = fbm_rows,
      colInd = fbm_cols,
      groupIds = integer(length(fbm_rows)),
      ngroups = 1L,
      locusClass = plan$locus_class,
      indivMode = plan$indiv_mode,
      ncores = n_cores,
      as_counts = TRUE,
      block_size = bs_elig,
      int_counts = TRUE
    )
    elig_miss_fbm <- integer(ncol(fbm))
    elig_miss_fbm[fbm_cols] <- as.integer(elig_miss_loci)
    # group active chromosomes (excluding already-masked too_few_obs)
    active_chr <- infos_chr
    active_chr[too_few_obs] <- NA_integer_
    valid_chr_vals <- unique(active_chr[!is.na(active_chr)])
    for (cv in valid_chr_vals) {
      c_cols <- which(active_chr == cv)
      c_miss <- elig_miss_fbm[c_cols]
      if (!any(!is.na(c_miss) & c_miss > 0L)) {
        skip_complete_cols <- c(skip_complete_cols, c_cols)
      }
    }
  }
  infos_chr[c(too_few_obs, skip_complete_cols)] <- NA_integer_

  # xgboost stops without predictors: leave out the loci that have none (bigsnpr
  # ignores loci whose chromosome is NA), and impute them separately below
  no_predictors <- loci_without_predictors(infos_chr, size)
  infos_chr[no_predictors] <- NA_integer_
  infos <- bigsnpr::snp_fastImpute(
    fbm, # this needs subsetting
    infos.chr = infos_chr,
    alpha = alpha,
    size = size,
    p.train = p_train,
    n.cor = n_cor,
    seed = seed,
    ncores = n_cores
  )
  # record missingness proportions in infos[1, ] for skipped complete chroms
  if (length(skip_complete_cols) > 0L) {
    infos[1, skip_complete_cols] <- miss_rate_all[skip_complete_cols]
  }
  fallback_cols <- sort(unique(c(no_predictors, too_few_obs)))
  if (length(fallback_cols) > 0L) {
    if (is.null(plan) && !has_pseudo) {
      fill_most_common_genotype(
        fbm, infos, fallback_cols,
        report_cols = no_predictors
      )
    } else {
      infos[1, fallback_cols] <- miss_rate_all[fallback_cols]
      if (is.null(plan)) {
        base_mode <- ifelse(
          attr(x$genotypes, "fbm_ploidy")[fbm_rows] == 1, -1L, 2L
        )
        cls_vec <- integer(count_loci(x))
        im_mat <- matrix(base_mode, nrow = length(fbm_rows), ncol = 1L)
        fb_classes <- 0L
      } else {
        cls_vec <- plan$locus_class
        im_mat <- plan$indiv_mode
        fb_classes <- c(0L, 1L, 2L, 3L)
      }
      alone <- which(fbm_cols %in% fallback_cols)
      no_pred_mask <- fbm_cols[alone] %in% no_predictors
      n_filled <- impute_sex_loci_simple(
        fbm = fbm,
        fbm_rows = fbm_rows,
        fbm_cols = fbm_cols[alone],
        locus_class = cls_vec[alone],
        indiv_mode = im_mat,
        method = "mode",
        classes = fb_classes,
        report_mask = no_pred_mask,
        n_cores = n_cores
      )
      if (n_filled > 0L) {
        message(
          "The missing genotypes of ", n_filled,
          if (n_filled == 1L) " locus" else " loci",
          " without neighbours on the same chromosome were imputed with the ",
          "most common genotype"
        )
      }
    }
  }

  if (!is.null(plan) || has_pseudo) {
    if (is.null(plan)) {
      base_mode <- ifelse(
        attr(x$genotypes, "fbm_ploidy")[fbm_rows] == 1, -1L, 2L
      )
      cls_vec <- integer(count_loci(x))
      im_mat <- matrix(base_mode, nrow = length(fbm_rows), ncol = 1L)
      clean_classes <- 0L
    } else {
      cls_vec <- plan$locus_class
      im_mat <- plan$indiv_mode
      clean_classes <- if (has_pseudo) c(0L, 1L, 2L, 3L) else c(1L, 2L, 3L)
    }
    clean_imputed_sex_loci_xgboost(
      fbm = fbm,
      fbm_rows = fbm_rows,
      fbm_cols = fbm_cols,
      locus_class = cls_vec,
      indiv_mode = im_mat,
      classes = clean_classes
    )
  }

  attr(x$genotypes, "imputed") <- "xgboost"
  if (append_error) {
    attr(x$genotypes, "imputed_errors") <- infos[]
  }
  # TODO add a message if append_error = FALSE - something like
  # “an FBM has been generated in the temp directory,
  # and this can be found here : ...”
  gt_set_imputed(x, set = FALSE)
  x
}

# Columns of the FBM without predictors for bigsnpr::snp_fastImpute(): those
# with no other locus of their chromosome among the `size` columns on either
# side. Columns whose chromosome is NA are left out, as bigsnpr ignores them.
# @param infos_chr the integer code of the chromosome of each column
# @param size the number of neighbours on either side
# @returns the (sorted) indices of the columns without predictors
# @keywords internal
# @noRd
loci_without_predictors <- function(infos_chr, size) {
  # the columns of each chromosome next to each other, in increasing order
  cols <- order(infos_chr, na.last = NA)
  near_next <- diff(infos_chr[cols]) == 0L & diff(cols) <= size
  sort(cols[!(c(FALSE, near_next) | c(near_next, FALSE))])
}

# Give the missing genotypes of some columns of the FBM the most common genotype
# of the column, in the bytes of imputed genotypes (4 to 6), and store their
# proportion in the first row of `infos`, as bigsnpr::snp_fastImpute() does.
# Ties go to the lowest dosage, as in bigsnpr::snp_fastImputeSimple(); columns
# without any genotype stay missing.
# @param fbm the FBM.code256 of the genotypes (with bigsnpr::CODE_012)
# @param infos the FBM returned by bigsnpr::snp_fastImpute()
# @param cols the indices of the columns
# @returns NULL, invisibly
# @keywords internal
# @noRd
fill_most_common_genotype <- function(fbm, infos, cols, report_cols = cols) {
  n_filled <- 0L
  for (block in split_in_blocks(cols, bigstatsr::block_size(nrow(fbm)))) {
    geno <- fbm[, block, drop = FALSE]
    is_missing <- is.na(geno)
    infos[1, block] <- colMeans(is_missing)
    counts <- cbind(
      colSums(geno == 0, na.rm = TRUE),
      colSums(geno == 1, na.rm = TRUE),
      colSums(geno == 2, na.rm = TRUE)
    )
    hit <- which(colSums(is_missing) > 0L & rowSums(counts) > 0L)
    if (length(hit) == 0L) {
      next
    }
    bytes <- 3L + max.col(counts[hit, , drop = FALSE], ties.method = "first")
    geno <- geno[, hit, drop = FALSE]
    cells <- which(is.na(geno), arr.ind = TRUE)
    geno[cells] <- bytes[cells[, 2]]
    raw_bytes <- as.raw(geno)
    dim(raw_bytes) <- dim(geno)
    fbm[, block[hit]] <- raw_bytes
    n_filled <- n_filled + sum(block[hit] %in% report_cols)
  }
  if (n_filled > 0L) {
    message(
      "The missing genotypes of ", n_filled,
      if (n_filled == 1L) " locus" else " loci",
      " without neighbours on the same chromosome were imputed with the most ",
      "common genotype"
    )
  }
  invisible(NULL)
}

# Post-clean non-autosomal (and pseudohaploid autosomal/PAR) imputed cells
# after bigsnpr::snp_fastImpute():
# - reset excluded rows (mode == 0: homogametic Y/W, unknown sex X/Y/Z/W) back
#   to byte 3 (NA);
# - replace any imputed heterozygote (byte 5) on hemizygous or pseudohaploid
#   rows (mode <= -2 or mode == -1) with the modal homozygote (byte 4 or 6)
#   from sex/ploidy-aware observed allele counts.
clean_imputed_sex_loci_xgboost <- function(fbm, fbm_rows, fbm_cols,
                                           locus_class, indiv_mode,
                                           classes = c(1L, 2L, 3L)) {
  obs_fbm <- fbm$copy(code = bigsnpr::CODE_012)
  raw_fbm <- fbm$copy(code = as.numeric(0:255))
  na_byte <- as.raw(3L)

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
    haploid_idx <- c(hemi_idx, homo_pseudo_idx)

    for (block in split_in_blocks(
      loci_idx, bigstatsr::block_size(length(fbm_rows))
    )) {
      b_cols <- fbm_cols[block]
      raw_mat <- raw_fbm[fbm_rows, b_cols, drop = FALSE]
      changed <- FALSE
      raw_bytes <- NULL

      # 1. Reset excluded individuals' imputed bytes (>= 4) to NA
      if (length(excl_idx) > 0L) {
        ex_mask <- raw_mat[excl_idx, , drop = FALSE] >= 4L
        if (any(ex_mask)) {
          raw_bytes <- as.raw(raw_mat)
          dim(raw_bytes) <- dim(raw_mat)
          sub_b <- raw_bytes[excl_idx, , drop = FALSE]
          sub_b[ex_mask] <- na_byte
          raw_bytes[excl_idx, ] <- sub_b
          changed <- TRUE
        }
      }

      # 2. Replace imputed heterozygotes (byte 5) on hemizygous and
      #    pseudohaploid cells
      if (length(haploid_idx) > 0L) {
        het_mask <- raw_mat[haploid_idx, , drop = FALSE] == 5L
        if (any(het_mask)) {
          if (is.null(raw_bytes)) {
            raw_bytes <- as.raw(raw_mat)
            dim(raw_bytes) <- dim(raw_mat)
          }
          hit_cols <- which(colSums(het_mask) > 0L)
          obs_sub <- obs_fbm[fbm_rows, b_cols[hit_cols], drop = FALSE]
          n_ref <- numeric(length(hit_cols))
          n_alt <- numeric(length(hit_cols))
          if (length(homo_dip_idx) > 0L) {
            g_hd <- obs_sub[homo_dip_idx, , drop = FALSE]
            n_alt <- n_alt + colSums(g_hd, na.rm = TRUE)
            n_ref <- n_ref + colSums(2 - g_hd, na.rm = TRUE)
          }
          if (length(homo_pseudo_idx) > 0L) {
            g_hp <- obs_sub[homo_pseudo_idx, , drop = FALSE]
            n_alt <- n_alt + colSums(g_hp, na.rm = TRUE) * 0.5
            n_ref <- n_ref + colSums(2 - g_hp, na.rm = TRUE) * 0.5
          }
          if (length(hemi_idx) > 0L) {
            g_he <- obs_sub[hemi_idx, , drop = FALSE]
            n_alt <- n_alt + colSums(g_he == 2, na.rm = TRUE)
            n_ref <- n_ref + colSums(g_he == 0, na.rm = TRUE)
          }
          for (k in seq_along(hit_cols)) {
            j <- hit_cols[k]
            h_rows <- haploid_idx[which(het_mask[, j])]
            raw_bytes[h_rows, j] <- impute_haploid_bytes(
              n_ref = n_ref[k],
              n_alt = n_alt[k],
              n_fill = length(h_rows),
              method = "mode",
              na_byte = na_byte
            )
          }
          changed <- TRUE
        }
      }

      if (changed) {
        fbm[fbm_rows, b_cols] <- raw_bytes
      }
    }
  }
  invisible(NULL)
}

# Make OpenMP's default number of threads (omp_get_max_threads(), used by
# code that does not give its number of threads, such as parts of xgboost)
# at most n_cores until `envir` exits; a default already at most n_cores is
# left as it is. tidypopgen's own OpenMP code always gives its number of
# threads, so it is not affected. Set with RhpcBLASctl, which shares the
# OpenMP runtime of the packages in the session (nothing is done without
# OpenMP).
# @param n_cores the number of cores the function uses (from check_n_cores())
# @param envir the frame whose exit restores the default
# @returns the default before, invisibly (NA if unknown)
# @keywords internal
# @noRd
local_omp_threads <- function(n_cores, envir = parent.frame()) {
  old <- tryCatch(RhpcBLASctl::omp_get_max_threads(), error = function(e) NA)
  if (length(old) != 1 || is.na(old) || old <= n_cores) {
    return(invisible(old))
  }
  RhpcBLASctl::omp_set_num_threads(n_cores)
  # restore the default when envir exits (add = TRUE keeps its own on.exit()
  # code)
  do.call(base::on.exit,
    list(bquote(RhpcBLASctl::omp_set_num_threads(.(old))), add = TRUE),
    envir = envir
  )
  invisible(old)
}
