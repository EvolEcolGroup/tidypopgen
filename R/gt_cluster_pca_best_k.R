#' Find the best number of clusters based on principal components
#'
#' This function selects the best k value based on a chosen metric and
#' criterion. It is equivalent to plotting the metric against the *k* values,
#' and selecting the *k* that fulfills a given criterion (see details for an
#' explanation of each criterion). This function simply adds an element 'best_k'
#' to the `gt_cluster_pca` returned by [gt_cluster_pca()]. The choice can be
#' over-ridden simply by assigning a different value to that element (e.g. for
#' an object x and a desired *k* of 8, simply use `x$best_k <- 8`)
#'
#' The analysis of data simulated under various population genetics models (see
#' reference) suggested an ad-hoc rule for the selection of the optimal number
#' of clusters. First important result is that BIC seems more efficient than AIC
#' and WSS to select the appropriate number of clusters (see example). The rule
#' of thumb consists in increasing K until it no longer leads to an appreciable
#' improvement of fit (i.e., to a decrease of BIC). In the most simple models
#' (island models), BIC decreases until it reaches the optimal K, and then
#' increases. In these cases, the best rule amounts to choosing the lowest K. In
#' other models such as stepping stones, the decrease of BIC often continues
#' after the optimal K, but is much less steep, so a change in slope can be
#' taken as an indication of where the best *k* lies.
#'
#' This function provides a programmatic way to select *k*. Note that it is
#' highly recommended to look at the graph of BIC versus the numbers of
#' clusters, to understand and validate the programmatic selection. The criteria
#' available in this function are:
#' - "diffNgroup": differences between successive values of the summary
#' statistics (by default, BIC) are split into two groups using a Ward's
#' clustering method (see ?hclust), to differentiate sharp decrease from mild
#' decreases or increases. The retained K is the one before the first group
#' switch. This criterion appears to work well for island/hierarchical models,
#' and decently for isolation by distance models, albeit with some instability.
#' It can be confounded by an initial, very sharp decrease of the test
#' statistics. IF UNSURE ABOUT THE CRITERION TO USE, USE THIS ONE.
#' - "min": the model with the minimum summary statistics (as specified by
#' stat argument, BIC by default) is retained. Is likely to work for simple
#' island model, using BIC. It is likely to fail in models relating to stepping
#' stones, where the BIC always decreases (albeit by a small amount) as K
#' increases. In general, this approach tends to over-estimate the number of
#' clusters.
#' - "goesup": the selected model is the K after which increasing the number
#' of clusters leads to increasing the summary statistics. Suffers from
#' inaccuracy, since i) a steep decrease might follow a small 'bump' of increase
#' of the statistics, and ii) increase might never happen, or happen after
#' negligible decreases. Is likely to work only for clear-cut island models.
#' - "smoothNgoesup": a variant of "goesup", in which the summary statistics
#' is first smoothed using a lowess approach. Is meant to be more accurate than
#' "goesup" as it is less prone to stopping to small 'bumps' in the decrease of
#' the statistics.
#' - "goodfit": another criterion seeking a good fit with a minimum number
#' of clusters. This approach does not rely on differences between successive
#' statistics, but on absolute fit. It selects the model with the smallest K so
#' that the overall fit is above a given threshold.
#'
#' @references Jombart T, Devillard S and Balloux F (2010) Discriminant analysis
#'   of principal components: a new method for the analysis of genetically
#'   structured populations. BMC Genetics 11:94. doi:10.1186/1471-2156-11-94
#'
#' @param x a `gt_cluster_pca` object obtained with [gt_cluster_pca()]
#' @param stat a statistics, one of "BIC", "AIC" or "WSS"
#' @param criterion one of "diffNgroup", "min", "goesup", "smoothNgoesup",
#'   "goodfit", see details for a discussion of each approach.
#' @param quiet boolean on whether to silence outputting information to the
#'   screen (defaults to FALSE)
#' @returns a 'gt_cluster_pca' object with an added element 'best_k'
#' @export
#' @examples
#' # Create a gen_tibble of lobster genotypes
#' bed_file <-
#'   system.file("extdata", "lobster", "lobster.bed", package = "tidypopgen")
#' lobsters <- gen_tibble(bed_file,
#'   backingfile = tempfile("lobsters"),
#'   quiet = TRUE
#' )
#'
#' # Remove monomorphic loci
#' lobsters <- lobsters %>% select_loci_if(loci_maf(genotypes) > 0)
#'
#' # Create PCA object
#' pca <- gt_pca(lobsters)
#'
#' # Run clustering on the first 10 PCs
#' cluster_pca <- gt_cluster_pca(
#'   x = pca,
#'   n_pca = 10,
#'   k_clusters = c(1, 5),
#'   method = "kmeans",
#'   n_iter = 1e5,
#'   n_start = 10,
#'   quiet = FALSE
#' )
#'
#' # Find best K through minimum BIC
#' cluster_pca <- gt_cluster_pca_best_k(cluster_pca,
#'   stat = "BIC",
#'   criterion = "min",
#'   quiet = FALSE
#' )
#' # Best K is stored in the object
#' cluster_pca$best_k
gt_cluster_pca_best_k <- function(
  x,
  stat = c("BIC", "AIC", "WSS"),
  criterion = c(
    "diffNgroup",
    "min",
    "goesup",
    "smoothNgoesup",
    "goodfit"
  ),
  quiet = FALSE
) {
  if (!inherits(x, "gt_cluster_pca")) {
    stop(paste(
      "'x' should be a 'gt_cluster_pca' object generated",
      "with 'gt_cluster_pca()'"
    ))
  }

  stat <- match.arg(stat)
  criterion <- match.arg(criterion)
  vals <- x$clusters[[stat]]
  n_k <- length(vals)
  if (n_k < 1L) {
    stop("'x' does not contain any clustering results for '", stat, "'")
  }

  # when the statistic never goes up, the best k is probably larger than those
  # tested
  no_increase <- function(x) {
    warning(
      "'", stat, "' does not increase over the values of k that were tested, ",
      "so the k with its lowest value is used: try larger values of k",
      call. = FALSE
    )
    which.min(x)
  }

  if (criterion == "min") {
    n_clust <- which.min(vals)
  }
  if (criterion == "goesup") {
    if (n_k < 2L) {
      stop("criterion 'goesup' requires at least 2 values of k")
    }
    ## temp <- diff(myStat) #nolint
    ## n_clust <- which.max( which( (temp-min(temp))<max(temp)/1e4)) #nolint
    up <- which(diff(vals) > 0)
    n_clust <- if (length(up) > 0L) up[1] else no_increase(vals)
  }
  if (criterion == "goodfit") {
    temp <- min(vals) + 0.1 * (max(vals) - min(vals))
    idx <- which(vals < temp)
    if (length(idx) == 0L) {
      n_clust <- which.min(vals)
    } else {
      n_clust <- max(1L, idx[1] - 1L)
    }
  }
  if (criterion == "diffNgroup") {
    if (n_k < 3L) {
      stop("criterion 'diffNgroup' requires at least 3 values of k")
    }
    d_vals <- diff(vals)
    temp <- stats::cutree(
      stats::hclust(stats::dist(d_vals), method = "ward.D"),
      k = 2
    )
    goodgrp <- which.min(tapply(d_vals, temp, mean))
    n_clust <- max(which(temp == goodgrp)) + 1L
  }
  if (criterion == "smoothNgoesup") {
    if (n_k < 3L) {
      stop("criterion 'smoothNgoesup' requires at least 3 values of k")
    }
    temp <- vals
    temp[2:(n_k - 1L)] <- vapply(
      seq_len(n_k - 2L),
      function(i) mean(vals[c(i, i + 1L, i + 2L)]),
      numeric(1)
    )
    up <- which(diff(temp) > 0)
    n_clust <- if (length(up) > 0L) up[1] else no_increase(temp)
  }
  # n_clust is the position in the vector of k values; get the actual k
  n_clust <- x$clusters$k[n_clust]
  if (!quiet) {
    message(
      "Using ",
      stat,
      " with criterion ",
      criterion,
      ": ",
      n_clust,
      " clusters"
    )
  }
  x$best_k <- n_clust
  return(x)
}
