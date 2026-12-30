#' Autoplots for `gt_admix` objects
#'
#' For `gt_admix`, the following types of plots are available:
#' - `cv`: the cross-validation error for each value of `k` (each run is
#'   plotted as a point, with a line connecting the mean across runs for each
#'   `k`)
#' - `barplot` a standard barplot of the admixture proportions
#'
#' `autoplot` produces simple plots to quickly inspect an object. They are not
#' customisable; we recommend that you use `ggplot2` to produce publication
#' ready plots.
#'
#' This autoplot will automatically rearrange individuals according to their id
#' and any grouping variables if an associated 'data' gen_tibble is provided. To
#' avoid any automatic re-sorting of individuals, set `arrange_by_group` and
#' `arrange_by_indiv` to FALSE. See `autoplot.q_matrix` for further details.
#'
#' @param object an object of class `gt_admixture`
#' @param type the type of plot (one of "cv", and "barplot")
#' @param k the value of `k` to plot (for `barplot` type only)
#' @param run the run to plot (for `barplot` type only)
#' @param ... additional arguments to be passed to autoplot method for
#'   q_matrices [autoplot_q_matrix()], used when type is `barplot`.
#' @returns a `ggplot2` object
#' @name autoplot_gt_admix
#' @export
#' @examples
#' # Read example gt_admix object
#' admix_obj <-
#'   readRDS(system.file("extdata", "anolis", "anole_adm_k3.rds",
#'     package = "tidypopgen"
#'   ))
#' # Cross-validation plot
#' autoplot(admix_obj, type = "cv")
#'
#' # Basic barplot
#' autoplot(admix_obj, k = 3, run = 1, type = "barplot")
#'
#' # Barplot with individuals arranged by Q proportion
#' # (using additional arguments, see `autoplot.q_matrix` for details)
#' autoplot(admix_obj,
#'   k = 3, run = 1, type = "barplot", annotate_group = TRUE,
#'   arrange_by_group = TRUE, arrange_by_indiv = TRUE,
#'   reorder_within_groups = TRUE
#' )
#'
autoplot.gt_admix <- function(
  object,
  type = c("cv", "barplot"),
  k = NULL,
  run = NULL,
  ...
) {
  type <- match.arg(type)
  if (type == "cv") {
    if (is.null(object$cv)) {
      stop("No cross validation error available")
    }

    cv_df <- data.frame(k = object$k, cv = object$cv)
    # connect the mean across runs for each k (rather than raw rows, which
    # draws vertical bars within k and connects arbitrary runs between k)
    k_mean <- stats::aggregate(cv ~ k, data = cv_df, FUN = mean)
    # the algorithm can be missing (e.g. after combining objects)
    y_lab <- if (identical(object$algorithm, "SNMF")) {
      "Cross-Entropy"
    } else {
      "Cross validation error"
    }
    plt <- ggplot2::ggplot(cv_df, ggplot2::aes(x = .data$k, y = .data$cv)) +
      ggplot2::geom_point() +
      ggplot2::scale_x_continuous(breaks = k_mean$k) +
      ggplot2::labs(x = "k", y = y_lab)
    if (nrow(k_mean) > 1L) {
      plt <- plt + ggplot2::geom_line(data = k_mean)
    }
    plt
  } else if (type == "barplot") {
    # check that k is specified
    if (is.null(k)) {
      stop("You must specify a value for k")
    }
    # check that run is specified
    if (is.null(run)) {
      stop("You must specify a value for run")
    }
    # get the Q matrix for the specified k and run
    q <- get_q_matrix(object, k = k, run = run)
    autoplot(q, ...)
  }
}
