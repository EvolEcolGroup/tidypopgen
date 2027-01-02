#' Create a Quality Control report for loci
#'
#' Return QC information to assess loci (MAF, missingness and HWE test). For
#' pseudohaploid data, HWE test is not calculated.
#'
#' The MAF and the missingness are always computed across all individuals:
#' grouping only affects the HWE test, which is computed within each group.
#' When genotypes are coded as 0, 1, 2 or missing (raw or imputed calls), all
#' statistics are computed in a single pass over the genotypes. With
#' `hwe = FALSE`, `qc_report_loci()` thus gives both the MAF and the
#' missingness of each locus, identical to [loci_maf()] and
#' [loci_missingness()] on the ungrouped data, reading the genotypes once
#' rather than twice (e.g. to filter loci on both with [select_loci_if()]).
#'
#' @param .x a [`gen_tibble`] object.
#' @param hwe boolean, whether to compute the HWE exact test (the default).
#'   It is never computed for pseudohaploid data.
#' @param n_cores number of cores to be used, it defaults to
#'   [tidypopgen_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param ... currently unused
#' @returns a tibble with columns `snp_id`, `maf`, `missingness`, and (for
#'   diploid data with `hwe = TRUE`) `hwe_p`. When sex chromosomes (X, Y, Z, W)
#'   or mtDNA (MT) are present (see [gt_chromosome_types()]), all statistics use
#'   sex-specific / haploid ploidy (`hwe_p` uses the Graffelman & Weir exact
#'   test on X/Z and is `NA` on Y/W/MT), and an extra column `n_het_haploid`
#'   reports the number of heterozygous genotypes observed in hemizygous
#'   individuals at each locus.
#' @rdname qc_report_loci
#' @export
#' @examples
#' # Create a gen_tibble of lobster genotypes
#' bed_file <-
#'   system.file("extdata", "lobster", "lobster.bed", package = "tidypopgen")
#' example_gt <- gen_tibble(bed_file,
#'   backingfile = tempfile("lobsters"),
#'   quiet = TRUE
#' )
#'
#' # Get a QC report for the loci
#' example_gt %>% qc_report_loci()
#'
#' # Only MAF and missingness (in a single pass over the genotypes), e.g. to
#' # filter loci on both
#' loci_qc <- example_gt %>% qc_report_loci(hwe = FALSE)
#' example_gt %>%
#'   select_loci_if(loci_qc$maf >= 0.05 & loci_qc$missingness <= 0.2)
#'
#' # Group by population to calculate HWE within populations
#' example_gt <- example_gt %>% group_by(population)
#' example_gt %>% qc_report_loci()
#'
qc_report_loci <- function(.x, hwe = TRUE, n_cores = tidypopgen_cores(),
                           ...) {
  UseMethod("qc_report_loci", .x)
}

#' @export
#' @rdname qc_report_loci
qc_report_loci.gen_tbl <- function(.x, hwe = TRUE,
                                   n_cores = tidypopgen_cores(), ...) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()

  if (show_ploidy(.x) == -2) {
    qc_report <- qc_report_loci_pseudohaploid(.x, n_cores = n_cores)
    return(qc_report)
  }

  stopifnot_diploid(.x$genotypes)
  if (!hwe) {
    # only maf and missingness (in a single pass over the genotypes, unless
    # they are dosages)
    qc_report <- qc_report_loci_stats(.x, hwe = FALSE, n_cores = n_cores)
    class(qc_report) <- c("qc_report_loci", class(qc_report))
    return(qc_report)
  }
  message(paste(
    "This gen_tibble is not grouped. For Hardy-Weinberg equilibrium,",
    "`qc_report_loci()` will assume individuals are part of the same",
    "population and HWE test p-values will be calculated across all",
    "individuals. If you wish to calculate HWE p-values within",
    "populations or groups, please use`group_by()` before calling",
    "`qc_report_loci()`."
  ))
  # compute maf, missingness and hwe (treating all individuals as a single
  # group)
  qc_report <- qc_report_loci_stats(.x, hwe = TRUE, n_cores = n_cores)
  class(qc_report) <- c("qc_report_loci", class(qc_report))
  return(qc_report)
}

qc_report_loci_pseudohaploid <- function(.x, n_cores, ...) {
  rlang::check_dots_empty()
  # maf and missingness are computed across all individuals, without HWE
  qc_report <- qc_report_loci_stats(ungroup(.x),
    hwe = FALSE,
    n_cores = n_cores
  )
  class(qc_report) <- c("qc_report_loci", class(qc_report))
  return(qc_report)
}

#' Compute the statistics for qc_report_loci
#'
#' Internal function that computes the minor allele frequency and missingness
#' of each locus across all individuals and, if `hwe = TRUE`, the HWE exact
#' test p-value (mid-p) within each group, returning the smallest p-value
#' across groups (a single group for an ungrouped `gen_tibble`). When
#' genotypes are coded as 0, 1, 2 or missing (raw or imputed calls), all
#' statistics are computed in a single pass over the genotypes by
#' `loci_qc_cpp()`, rather than reading the genotypes once for each
#' statistic; otherwise (e.g. dosages), or for a single individual, it falls
#' back on [loci_maf()], [loci_missingness()] and [loci_hwe()].
#'
#' @param .x a [`gen_tibble`] object, possibly grouped.
#' @param hwe boolean, whether the HWE test should be computed.
#' @param n_cores number of cores to be used.
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @returns a tibble with columns `snp_id`, `maf`, `missingness` and (if
#'   `hwe = TRUE`) `hwe_p`, the smallest p-value across groups.
#' @keywords internal
#' @noRd
qc_report_loci_stats <- function(.x, hwe, n_cores) {
  geno_fbm <- .gt_get_fbm(.x)
  # group of each individual (all in one group if not grouped)
  if (inherits(.x, "grouped_df")) {
    group_ids <- dplyr::group_indices(.x)
    # number the non-empty groups from 1 to k, so that empty groups (from
    # group_by(.drop = FALSE), or filter()/slice() with .preserve = TRUE) do
    # not enter the smallest hwe p-value, as loci_hwe() gives them NA
    group_ids <- match(group_ids, sort(unique(group_ids)))
    n_groups <- length(unique(group_ids))
  } else {
    group_ids <- rep(1L, nrow(.x))
    n_groups <- 1L
  }
  code256 <- geno_fbm$code256
  int_codes <- all(
    is.na(code256) |
      (code256 >= 0 & code256 <= 255 & code256 == trunc(code256))
  )
  locus_types <- non_autosomal_locus_types(.x$genotypes)
  has_non_auto <- !is.null(locus_types)
  n_hwe_groups <- NULL
  if (int_codes && nrow(.x) > 1 && !has_non_auto) {
    # purely autosomal/PAR fast path: single pass over the genotypes
    qc_stats <- loci_qc_cpp(
      BM = geno_fbm,
      rowInd = .gt_fbm_rows(.x),
      colInd = .gt_fbm_cols(.x),
      groupIds = group_ids - 1L,
      ngroups = n_groups,
      ploidy = indiv_ploidy(.x),
      hwe = hwe,
      midp = TRUE,
      ncores = n_cores,
      block_size = bigstatsr::block_size(nrow(.x), 1)
    )
  } else if (int_codes && nrow(.x) > 1 && has_non_auto) {
    # class-aware single pass over the genotypes (emits any unknown-sex
    # message once and computes sex-aware maf, missingness, hwe_p and
    # n_het_haploid)
    plan <- .sex_class_plan(.x$genotypes, locus_types, tbl = .x)
    qc_stats <- loci_qc_classes_cpp(
      BM = geno_fbm,
      rowInd = .gt_fbm_rows(.x),
      colInd = .gt_fbm_cols(.x),
      groupIds = group_ids - 1L,
      ngroups = n_groups,
      locusClass = plan$locus_class,
      indivMode = plan$indiv_mode,
      hwe = hwe,
      midp = TRUE,
      ncores = n_cores,
      block_size = bigstatsr::block_size(nrow(.x), 1)
    )
    if (hwe && inherits(.x, "grouped_df")) {
      n_hwe_groups <- qc_stats$n_hwe_groups
    }
  } else {
    # fallback for continuous dosages or a single individual: compute each
    # statistic separately (suppressing duplicate unknown-sex messages)
    ungrouped <- dplyr::ungroup(.x)
    qc_stats <- list(
      maf = loci_maf(ungrouped, n_cores = n_cores),
      missingness = suppressMessages(
        loci_missingness(ungrouped, n_cores = n_cores)
      )
    )
    if (hwe) {
      if (inherits(.x, "grouped_df")) {
        hwe_list <- suppressMessages(
          loci_hwe(.x, type = "list", n_cores = n_cores)
        )
        if (length(hwe_list) == 0L) {
          n_hwe_groups <- integer(count_loci(.x))
          qc_stats$hwe_p <- rep(NA_real_, count_loci(.x))
        } else {
          n_hwe_groups <- Reduce(`+`, lapply(hwe_list, function(v) !is.na(v)))
          qc_stats$hwe_p <- do.call(pmin, c(hwe_list, na.rm = TRUE))
          qc_stats$hwe_p[n_hwe_groups == 0L] <- NA_real_
        }
      } else {
        qc_stats$hwe_p <- suppressMessages(
          loci_hwe(ungrouped, n_cores = n_cores)
        )
      }
    }
    if (has_non_auto) {
      # continuous dosages / single-individual fallback: count the
      # heterozygous calls of hemizygous individuals, in blocks of loci
      plan <- suppressMessages(
        .sex_class_plan(.x$genotypes, locus_types, tbl = .x)
      )
      # (with dosages, only the hard calls, i.e. byte 1, plus byte 5 when the
      # code256 carries the CODE_DOSAGE prefix 0, 1, 2, NA, 0, 1, 2: a dosage
      # of 1.00 is not a heterozygous call, matching is_hemizygous_het_byte())
      is_het <- code256 %in% 1
      if (!int_codes) {
        has_dosage_prefix <- length(code256) >= 7L &&
          identical(as.numeric(code256[1:3]), c(0, 1, 2)) &&
          is.na(code256[4]) &&
          identical(as.numeric(code256[5:7]), c(0, 1, 2))
        keep_het <- if (has_dosage_prefix) c(2L, 6L) else 2L
        is_het[-keep_het] <- FALSE
      }
      het_fbm <- geno_fbm$copy(code = as.numeric(is_het))
      fbm_rows <- .gt_fbm_rows(.x)
      fbm_cols <- .gt_fbm_cols(.x)
      qc_stats$n_het_haploid <- integer(count_loci(.x))
      for (cls in 1:3) {
        hemi_rows <- which(plan$indiv_mode[, cls + 1L] <= -2L)
        if (length(hemi_rows) == 0L) {
          next
        }
        for (block in split_in_blocks(
          which(plan$locus_class == cls), bigstatsr::block_size(nrow(.x))
        )) {
          qc_stats$n_het_haploid[block] <- as.integer(colSums(
            het_fbm[fbm_rows[hemi_rows], fbm_cols[block], drop = FALSE]
          ))
        }
      }
    }
  }
  qc_report <- tibble::tibble(
    snp_id = loci_names(.x),
    maf = qc_stats$maf,
    missingness = qc_stats$missingness
  )
  if (hwe) {
    qc_report$hwe_p <- qc_stats$hwe_p
  }
  if (has_non_auto) {
    qc_report$n_het_haploid <- qc_stats$n_het_haploid
  }
  if (!is.null(n_hwe_groups)) {
    attr(qc_report, "n_hwe_groups") <- n_hwe_groups
  }
  qc_report
}

#' @export
#' @rdname qc_report_loci
qc_report_loci.grouped_gen_tbl <- function(.x, hwe = TRUE,
                                           n_cores = tidypopgen_cores(),
                                           ...) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()

  if (show_ploidy(.x) == -2) {
    qc_report <- qc_report_loci_pseudohaploid(.x, n_cores = n_cores)
    return(qc_report)
  }

  stopifnot_diploid(.x$genotypes)
  if (!hwe) {
    # groups are only used for HWE: maf and missingness are computed across
    # all individuals, as for the ungrouped gen_tibble
    return(qc_report_loci(ungroup(.x), hwe = FALSE, n_cores = n_cores))
  }

  # Find the number of groups tested for HWE (empty groups, which only exist
  # if the user asked for them, are not tested)
  pops <- sum(lengths(dplyr::group_rows(.x)) > 0)

  # Calculate maf and missingness across all individuals, and the smallest
  # hwe p-value across groups (in a single pass over the genotypes)
  qc_report <- qc_report_loci_stats(.x, hwe = TRUE, n_cores = n_cores)
  # Bonferroni correction of the smallest p-value, capped at 1 (on sex
  # chromosomes, multiply by the number of groups actually tested at each
  # locus; haploid Y/W/MT remain NA)
  n_hwe_groups <- attr(qc_report, "n_hwe_groups")
  attr(qc_report, "n_hwe_groups") <- NULL
  mult <- if (is.null(n_hwe_groups)) pops else n_hwe_groups
  qc_report$hwe_p <- pmin(1, qc_report$hwe_p * mult)
  class(qc_report) <- c("qc_report_loci", class(qc_report))
  return(qc_report)
}

#' Autoplots for `qc_report_loci` objects
#'
#' For `qc_report_loci`, the following types of plots are available:
#' - `overview`: an UpSet plot, giving counts of snps over the threshold for
#' missingness, minor allele frequency, and Hardy-Weinberg equilibrium P-value,
#' and visualising the interaction between these.
#' - `all`: a four panel plot, containing `missing high maf`, `missing low maf`,
#' `hwe`, and `significant hwe` plots
#' - `missing`: a histogram of proportion of missing data
#' - `missing low maf`: a histogram of the proportion of missing data for
#' snps with low minor allele frequency
#' - `missing high maf`:a histogram of the proportion of missing data for
#' snps with high minor allele frequency
#' - `maf`: a histogram of minor allele frequency
#' - `hwe`: a histogram of HWE exact test p-values
#' - `significant hwe`: a histogram of significant HWE exact test p-values
#'
#' `autoplot` produces simple plots to quickly inspect an object. They are not
#' customisable; we recommend that you use `ggplot2` to produce publication
#' ready plots.
#'
#' @param object an object of class `qc_report_loci`
#' @param type the type of plot (one of `overview`, `all`, `missing`,
#' `missing low maf`, `missing high maf`, `maf`, `hwe`, and `significant hwe`)
#' @param maf_threshold default 0.05, a threshold for the accepted rate of minor
#'   allele frequency of loci
#' @param miss_threshold default 0.01, a threshold for the accepted rate of
#'   missingness per loci
#' @param hwe_p default 0.01, a threshold of significance for Hardy-Weinberg
#'   exact p-values
#' @param ... not currently used.
#' @returns a `ggplot2` object
#' @export
#' @examples
#' # Create a gen_tibble
#' bed_file <-
#'   system.file("extdata", "related", "families.bed", package = "tidypopgen")
#' example_gt <- gen_tibble(bed_file,
#'   backingfile = tempfile("families"),
#'   quiet = TRUE,
#'   valid_alleles = c("1", "2")
#' )
#'
#' loci_report <- example_gt %>% qc_report_loci()
#'
#' # Plot the QC report overview
#' autoplot(loci_report, type = "overview")
#'
#' # Plot the QC report all
#' autoplot(loci_report, type = "all")
#'
#' # Plot missing data
#' autoplot(loci_report, type = "missing")
#'
#' # Plot missing with low maf
#' autoplot(loci_report, type = "missing low maf", maf_threshold = 0.05)
#'
#' # Plot missing with high maf
#' autoplot(loci_report, type = "missing high maf", maf_threshold = 0.05)
#'
#' # Plot maf
#' autoplot(loci_report, type = "maf", maf_threshold = 0.05)
#'
#' # Plot hwe
#' autoplot(loci_report, type = "hwe", hwe_p = 0.01)
#'
#' # Plot significant hwe
#' autoplot(loci_report, type = "significant hwe", hwe_p = 0.01)
#'
autoplot.qc_report_loci <- function(
  object,
  type = c(
    "overview",
    "all",
    "missing",
    "missing low maf",
    "missing high maf",
    "maf",
    "hwe",
    "significant hwe"
  ),
  maf_threshold = 0.05,
  miss_threshold = 0.01,
  hwe_p = 0.01,
  ...
) {
  type <- match.arg(type)

  rlang::check_dots_empty()

  if (type == "overview") {
    report_plot <- autoplot_l_qc_overview(
      object,
      maf_threshold = maf_threshold,
      miss_threshold = miss_threshold,
      hwe_p_low_thresh = hwe_p
    )
  } else if (type == "all") {
    report_plot <-
      autoplot_l_qc_all(
        object,
        maf_threshold = maf_threshold,
        miss_threshold = miss_threshold,
        hwe_p_low_thresh = hwe_p,
        hwe_p_vertical_line = hwe_p
      )
  } else if (type == "missing") {
    report_plot <- autoplot_l_qc_missing(object,
      miss_threshold = miss_threshold
    )
  } else if (type == "missing low maf") {
    report_plot <-
      autoplot_l_qc_missing(
        object,
        maf_low_thresh = maf_threshold,
        miss_threshold = miss_threshold
      )
  } else if (type == "missing high maf") {
    report_plot <-
      autoplot_l_qc_missing(
        object,
        maf_high_thresh = maf_threshold,
        miss_threshold = miss_threshold
      )
  } else if (type == "maf") {
    report_plot <- autoplot_l_qc_maf(object, maf_threshold = maf_threshold)
  } else if (type == "hwe") {
    report_plot <- autoplot_l_qc_hwe(object, hwe_p_vertical_line = hwe_p)
  } else if (type == "significant hwe") {
    report_plot <- autoplot_l_qc_hwe(object,
      hwe_p_low_thresh = hwe_p,
      hwe_p_vertical_line = hwe_p
    )
  }

  return(report_plot)
}

autoplot_l_qc_all <- function(
  object,
  maf_threshold,
  miss_threshold,
  hwe_p_low_thresh,
  hwe_p_vertical_line,
  ...
) {
  # Missingness (according to MAF thresholds)
  miss_high_maf_plot <- autoplot_l_qc_missing(
    object,
    miss_threshold = miss_threshold,
    maf_high_thresh = maf_threshold
  )
  miss_low_maf_plot <- autoplot_l_qc_missing(
    object,
    miss_threshold = miss_threshold,
    maf_low_thresh = maf_threshold
  )

  miss_maf_plots <- patchwork::wrap_plots(
    miss_high_maf_plot +
      miss_low_maf_plot
  )


  if ("hwe_p" %in% colnames(object)) {
    # Hardy Weinberg exact test p-val distribution
    hwe_all_plot <- autoplot_l_qc_hwe(object,
      hwe_p_vertical_line = hwe_p_vertical_line
    )
    hwe_low_plot <- autoplot_l_qc_hwe(
      object = object,
      hwe_p_vertical_line = hwe_p_vertical_line,
      hwe_p_low_thresh = hwe_p_low_thresh
    )

    hwe_plots <- patchwork::wrap_plots(hwe_all_plot, hwe_low_plot)

    combined_plots <- miss_maf_plots / hwe_plots
  } else {
    combined_plots <- miss_maf_plots
  }
  return(combined_plots)
}


autoplot_l_qc_overview <- function(
  object,
  maf_threshold,
  miss_threshold,
  hwe_p_low_thresh,
  ...
) {
  # check that the ellipses are empty
  if (length(list(...)) > 0) {
    stop("no additional arguments should be provided for this plot")
  }
  if (any(is.na(object$maf)) || any(is.na(object$missingness))) {
    message(paste(
      "One or more loci are missing for every individual.",
      "These will be removed from the QC report plot."
    ))
    # remove completely missing loci from object
    object <- object[!is.na(object$maf) & !is.na(object$missingness), ]
  }

  qc_report <- data.frame(
    Missing = object$missingness < miss_threshold,
    MAF = object$maf > maf_threshold
  )
  # if including HWE (loci where HWE is not applicable, e.g. Y/W/MT, are
  # treated as passing rather than introducing NA into upset_plot)
  if ("hwe_p" %in% colnames(object)) {
    qc_report$HWE <- is.na(object$hwe_p) | (object$hwe_p >= hwe_p_low_thresh)
  }
  final_plot_overview <- upset_plot(qc_report,
    bar_colour = "#66C2A5",
    dot_colour = "#66C2A5",
    set_bar_colour = "#FC8D62"
  )
  return(final_plot_overview)
}


autoplot_l_qc_maf <- function(object, maf_threshold, ...) {
  # Minor allele frequency distribution
  maf <- ggplot2::ggplot(object, ggplot2::aes(x = .data$maf)) +
    ggplot2::geom_histogram(binwidth = 0.01, fill = "#66C2A5") +
    ggplot2::labs(
      x = "Minor allele frequency",
      y = "Number of SNPs",
      title = "Minor allele frequency distribution"
    ) +
    ggplot2::geom_vline(xintercept = maf_threshold, lty = 2, col = "red")
  return(maf)
}

#' Internal plotting function for hwe
#'
#' @param object an object of class `qc_report_loci`
#' @param hwe_p_vertical_line the p-value threshold for the vertical line
#' @param hwe_p_low_thresh the p-value threshold to subset the loci
#' @param ... not currently used.
#' @returns a `ggplot2` object
#' @keywords internal
#' @noRd
autoplot_l_qc_hwe <- function(object,
                              hwe_p_vertical_line,
                              hwe_p_low_thresh = NULL,
                              ...) {
  # check ellipses are empty
  rlang::check_dots_empty()

  if (!"hwe_p" %in% colnames(object)) {
    stop(
      "Hardy-Weinberg equilibrium test not available for ",
      "pseudohaploid data."
    )
  }

  # drop loci without an HWE p-value (e.g. haploid Y/W/MT loci)
  object <- object[!is.na(object$hwe_p), ]
  hwe_p_vertical_line <- -log10(hwe_p_vertical_line)

  object$hwe_p_log <- -log10(object$hwe_p)
  # subset if necessary
  if (!is.null(hwe_p_low_thresh)) {
    object <- object[object$hwe_p < hwe_p_low_thresh, ]
    plot_title <- paste("HWE exact p-value <", hwe_p_low_thresh)
  } else {
    plot_title <- "Hardy-Weinberg exact test"
  }
  # Hardy Weinberg exact test p-val distribution
  hwe_plot <- ggplot2::ggplot(object, ggplot2::aes(x = .data$hwe_p_log)) +
    ggplot2::geom_histogram(binwidth = 0.5, fill = "#66C2A5") +
    ggplot2::labs(
      x = expression("-log"[10] * " of HWE exact p-value"),
      y = "Number of SNPs",
      title = plot_title
    ) +
    ggplot2::geom_vline(xintercept = hwe_p_vertical_line, lty = 2, col = "red")
  return(hwe_plot)
}

#' Internal missingness plot function
#'
#' @param object an object of class `qc_report_loci`
#' @param miss_threshold a threshold for the accepted rate of missingness per
#' loci
#' @param maf_low_thresh a threshold for the accepted rate of minor allele
#' frequency of loci
#' @param maf_high_thresh a threshold for the accepted rate of minor allele
#' frequency of loci
#' @param ... not currently used.
#' @returns a `ggplot2` object
#' @keywords internal
#' @noRd
autoplot_l_qc_missing <- function(
  object,
  miss_threshold,
  maf_low_thresh = NULL,
  maf_high_thresh = NULL,
  ...
) {
  # check ellipses are empty
  rlang::check_dots_empty()

  # subset if necessary
  if (!is.null(maf_low_thresh)) {
    object <- subset(object, object$maf <= maf_low_thresh)
    plot_title <- paste("SNPs with MAF <", maf_low_thresh)
  } else if (!is.null(maf_high_thresh)) {
    object <- subset(object, object$maf > maf_high_thresh)
    plot_title <- paste("SNPs with MAF >", maf_high_thresh)
  } else {
    plot_title <- "SNP missingness"
  }

  missing_plot <- ggplot2::ggplot(object, ggplot2::aes(x = .data$missingness)) +
    ggplot2::geom_histogram(
      position = "dodge",
      binwidth = 0.005,
      fill = "#66C2A5"
    ) +
    ggplot2::labs(
      x = "Proportion of missing data",
      y = "Number of SNPs",
      title = plot_title
    ) +
    ggplot2::geom_vline(xintercept = miss_threshold, lty = 2, col = "red") +
    ggplot2::scale_color_brewer(palette = "Dark2")
  return(missing_plot)
}

# a data frame that has lost the class of its tibble (e.g. a gen_tibble
# returned by pick() or reframe()): restore the class and dispatch again
#' @export
#' @noRd
qc_report_loci.data.frame <- function(.x, ...) {
  qc_report_loci(restore_genotypes_tbl(.x, "qc_report_loci"), ...)
}

# a grouped data frame that has lost the class of its tibble (e.g. a grouped
# gen_tibble returned by summarise()): restore the class and dispatch again
#' @export
#' @noRd
qc_report_loci.grouped_df <- function(.x, ...) {
  qc_report_loci(restore_genotypes_tbl(.x, "qc_report_loci"), ...)
}
