#' Autoplots for `indiv_roh` objects
#'
#' Plots of runs of homozygosity found by
#' [windows_indiv_roh()], equivalent to the plots of `detectRUNS`. Runs are
#' coloured (or split) by group if the [`gen_tibble`] was grouped. The
#' following types of plots are available:
#' - `runs`: the runs of each individual along each chromosome (as
#'   [detectRUNS::plot_Runs()]);
#' - `stacked`: the runs of each group stacked along each chromosome, one run
#'   per line, ordered by start (as [detectRUNS::plot_StackedRuns()]);
#' - `coverage`: the percentage of individuals of each group in a run along
#'   each chromosome (as [detectRUNS::plot_SnpsInRuns()] and
#'   [detectRUNS::plot_manhattanRuns()], computed from the runs rather than
#'   at each locus);
#' - `froh`: the inbreeding coefficient F_ROH, the total length of the runs
#'   of an individual over the length of the genome, or of the chromosomes in
#'   `chromosome` (with `froh_by = "individual"`, one point per individual, by
#'   group), or of each chromosome
#'   (with `froh_by = "chromosome"`, the mean of each group) (as
#'   [detectRUNS::plot_InbreedingChr()]); the length of a chromosome is its
#'   largest position, as in `detectRUNS`;
#' - `violin`: the distribution of the total (or mean, see `method`) length of
#'   the runs of each individual, by group (as [detectRUNS::plot_ViolinRuns()]);
#' - `length_class`: the percentage of runs in each class of length, by group
#'   (as [detectRUNS::plot_DistributionRuns()]).
#'
#' Individuals with no runs count in `coverage`, `froh` and `violin` (with no
#' runs, or a length of 0).
#'
#' If X or Z was searched for runs (see `sex_chromosomes` in
#' [windows_indiv_roh()]), `coverage` and `froh` only count, outside its
#' pseudo-autosomal regions, the individuals that were searched there (females
#' on X, males on Z), as [gt_roh_loci()] and [gt_roh_froh()] do.
#'
#' `autoplot` produces simple plots to quickly inspect an object. They are not
#' customisable; we recommend that you use `ggplot2` to produce publication
#' ready plots.
#'
#' @param object an object of class `indiv_roh`, as returned by
#'   [windows_indiv_roh()]
#' @param type the type of plot (`runs`, `stacked`, `coverage`, `froh`,
#'   `violin` or `length_class`)
#' @param chromosome the chromosomes to plot (by default, all those with runs).
#'   For `froh`, F_ROH is then the length of the runs on these chromosomes over
#'   the length of these chromosomes
#' @param froh_by for `froh`, whether to plot F_ROH of each individual over
#'   the chromosomes plotted (`individual`), or the mean F_ROH of each group on
#'   each chromosome (`chromosome`)
#' @param method for `violin`, whether to plot the total (`sum`) or the mean
#'   (`mean`) length of the runs of each individual
#' @param classes for `length_class`, the lower bounds of the classes of length
#'   of the runs, in Mb (the last class has no upper bound)
#' @param ... not currently used.
#' @returns a `ggplot2` object
#' @export
#' @examples
#' # a simulated dataset of three populations with increasing inbreeding
#' bed_file <- system.file("extdata", "roh", "roh_sim.bed",
#'   package = "tidypopgen"
#' )
#' sim_gt <- gen_tibble(bed_file, backingfile = tempfile(), quiet = TRUE)
#' sim_roh <- windows_indiv_roh(sim_gt %>% group_by(population))
#'
#' autoplot(sim_roh, type = "runs", chromosome = "3")
#' autoplot(sim_roh, type = "coverage")
#' autoplot(sim_roh, type = "froh")
#' autoplot(sim_roh, type = "length_class")
autoplot.indiv_roh <- function(
  object,
  type = c("runs", "stacked", "coverage", "froh", "violin", "length_class"),
  chromosome = NULL,
  froh_by = c("individual", "chromosome"),
  method = c("sum", "mean"),
  classes = c(0, 2, 4, 8, 16),
  ...
) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  froh_by <- match.arg(froh_by)
  method <- match.arg(method)

  runs <- .roh_runs_with_group(object)
  individuals <- .roh_individuals(object)
  chromosome_length <- attr(object, "chromosome_length")
  # whether each individual was searched on X/Z (NULL if X/Z was not used)
  xz_attr <- attr(object, "xz_eligible")
  indiv_attr <- attr(object, "individuals")
  xz_eligible <- if (!is.null(xz_attr) && !is.null(indiv_attr)) {
    xz_attr[match(individuals$id, as.character(indiv_attr$id))]
  } else {
    NULL
  }
  if (is.null(chromosome_length)) {
    # (attributes are lost by some operations on the runs; the largest end
    # of a run is then used as the length of each chromosome)
    chromosome_length <- runs %>%
      dplyr::group_by(.data$chromosome) %>%
      dplyr::summarise(length_bp = max(.data$end))
  }
  # the chromosomes to plot
  if (!is.null(chromosome)) {
    if (!all(chromosome %in% as.character(runs$chromosome))) {
      stop("chromosome should be among the chromosomes with runs")
    }
    runs <- runs[as.character(runs$chromosome) %in% chromosome, ]
    chromosome_length <- chromosome_length[
      as.character(chromosome_length$chromosome) %in% chromosome,
    ]
  }
  run_word <- "Runs of homozygosity"

  if (type == "runs") {
    # one line per individual (ordered by group), one segment per run
    runs$id <- factor(as.character(runs$id), levels = individuals$id)
    p <- ggplot2::ggplot(runs) +
      ggplot2::geom_segment(
        ggplot2::aes(
          x = .data$start / 1e6, xend = .data$end / 1e6,
          y = .data$id, yend = .data$id, colour = .data$group
        ),
        linewidth = 2
      ) +
      ggplot2::facet_wrap(~ chromosome, scales = "free_x") +
      ggplot2::labs(
        x = "Position (Mb)", y = "Individual", colour = "Group",
        title = run_word
      )
  } else if (type == "stacked") {
    # each run on its own line, ordered by start, within each chromosome
    # and group
    runs <- runs %>%
      dplyr::arrange(.data$chromosome, .data$group, .data$start) %>%
      dplyr::group_by(.data$chromosome, .data$group) %>%
      dplyr::mutate(line = dplyr::row_number()) %>%
      dplyr::ungroup()
    p <- ggplot2::ggplot(runs) +
      ggplot2::geom_segment(
        ggplot2::aes(
          x = .data$start / 1e6, xend = .data$end / 1e6,
          y = .data$line, yend = .data$line, colour = .data$group
        )
      ) +
      ggplot2::facet_grid(group ~ chromosome, scales = "free") +
      ggplot2::labs(
        x = "Position (Mb)", y = "Runs", colour = "Group",
        title = run_word
      )
  } else if (type == "coverage") {
    coverage <- .roh_coverage(runs, individuals,
      xz_eligible = xz_eligible,
      xz_chromosomes = attr(object, "xz_chromosomes"),
      xz_par = attr(object, "xz_par")
    )
    p <- ggplot2::ggplot(coverage) +
      ggplot2::geom_step(ggplot2::aes(
        x = .data$position / 1e6, y = .data$pct, colour = .data$group
      ), na.rm = TRUE) +
      ggplot2::facet_grid(~ chromosome, scales = "free_x", space = "free_x") +
      ggplot2::labs(
        x = "Position (Mb)", y = "Individuals in a run (%)",
        colour = "Group", title = run_word
      )
  } else if (type == "froh") {
    if (froh_by == "individual") {
      # F_ROH over the selected chromosomes, for every individual
      froh <- .roh_total_length(runs, individuals, "sum")
      genome_length <- sum(as.numeric(chromosome_length$length_bp))
      if (!is.null(xz_eligible)) {
        # X/Z was only searched in some individuals (as in gt_roh_froh())
        xz_chroms <- attr(object, "xz_chromosomes")
        xz_par_length <- attr(object, "xz_par_length")
        cl_chr <- as.character(chromosome_length$chromosome)
        cl_len <- as.numeric(chromosome_length$length_bp)
        is_xz <- cl_chr %in% xz_chroms
        par_len <- if (!is.null(xz_par_length)) {
          sum(as.numeric(xz_par_length[xz_chroms %in% cl_chr]))
        } else {
          0
        }
        genome_length <- ifelse(
          xz_eligible[match(froh$id, individuals$id)],
          sum(cl_len),
          sum(cl_len[!is_xz]) + par_len
        )
        genome_length[genome_length == 0] <- NA
      }
      froh$froh <- froh$length_bp / genome_length
      p <- ggplot2::ggplot(froh, ggplot2::aes(
        x = .data$group, y = .data$froh, colour = .data$group
      )) +
        ggplot2::geom_boxplot(outlier.shape = NA, na.rm = TRUE) +
        ggplot2::geom_jitter(width = 0.2, height = 0, na.rm = TRUE) +
        ggplot2::labs(
          x = "Group", y = "F_ROH", colour = "Group",
          title = "Inbreeding from runs of homozygosity (F_ROH)"
        )
    } else {
      # mean F_ROH of each group on each chromosome (individuals with no
      # run on a chromosome count as 0)
      n_indiv <- table(individuals$group)
      froh <- runs %>%
        dplyr::group_by(.data$group, .data$chromosome) %>%
        dplyr::summarise(
          length_bp = sum(.data$length_bp), .groups = "drop"
        ) %>%
        dplyr::left_join(chromosome_length,
          by = "chromosome", suffix = c("", "_chromosome")
        )
      froh$froh <- froh$length_bp / froh$length_bp_chromosome /
        as.numeric(n_indiv[as.character(froh$group)])
      if (!is.null(xz_eligible)) {
        # X/Z was only searched in some individuals (NA in gt_roh_froh())
        by_chrom <- gt_roh_froh(object, by = "chromosome")
        by_chrom$group <- .roh_group_labels(by_chrom)
        by_chrom <- by_chrom %>%
          dplyr::group_by(.data$group, .data$chromosome) %>%
          dplyr::summarise(
            froh = mean(.data$froh, na.rm = TRUE), .groups = "drop"
          )
        froh$froh <- by_chrom$froh[match(
          paste(froh$group, froh$chromosome),
          paste(by_chrom$group, by_chrom$chromosome)
        )]
      }
      p <- ggplot2::ggplot(froh, ggplot2::aes(
        x = .data$chromosome, y = .data$froh, fill = .data$group
      )) +
        ggplot2::geom_col(position = "dodge") +
        ggplot2::labs(
          x = "Chromosome", y = "Mean F_ROH", fill = "Group",
          title = "Inbreeding from runs of homozygosity (F_ROH) by chromosome"
        )
    }
  } else if (type == "violin") {
    totals <- .roh_total_length(runs, individuals, method)
    p <- ggplot2::ggplot(totals, ggplot2::aes(
      x = .data$group, y = .data$length_bp / 1e6, fill = .data$group
    )) +
      ggplot2::geom_violin() +
      ggplot2::geom_jitter(width = 0.1, height = 0, size = 0.5) +
      ggplot2::labs(
        x = "Group",
        y = paste(
          if (method == "sum") "Total" else "Mean",
          "length of runs per individual (Mb)"
        ),
        fill = "Group", title = run_word
      )
  } else if (type == "length_class") {
    if (!is.numeric(classes) || length(classes) < 1 || is.unsorted(classes)) {
      stop("classes should be increasing lower bounds of the classes, in Mb")
    }
    labels <- c(
      paste0(utils::head(classes, -1), "-", classes[-1]),
      paste0(">", classes[length(classes)])
    )
    runs$class <- cut(runs$length_bp / 1e6,
      breaks = c(classes, Inf), labels = labels, right = FALSE
    )
    pct <- runs %>%
      dplyr::filter(!is.na(.data$class)) %>%
      dplyr::count(.data$group, .data$class) %>%
      dplyr::group_by(.data$group) %>%
      dplyr::mutate(pct = 100 * .data$n / sum(.data$n)) %>%
      dplyr::ungroup()
    p <- ggplot2::ggplot(pct, ggplot2::aes(
      x = .data$class, y = .data$pct, fill = .data$group
    )) +
      ggplot2::geom_col(position = "dodge") +
      ggplot2::labs(
        x = "Length of runs (Mb)", y = "Runs (%)", fill = "Group",
        title = run_word
      )
  }
  p + ggplot2::theme_minimal()
}

# The runs, with a `group` column (a factor): the label of the group of each
# run if the runs were found on a grouped gen_tibble (the grouping variables
# are the columns before `id`), otherwise "all"
.roh_runs_with_group <- function(object) {
  object <- tibble::as_tibble(object)
  object$group <- .roh_group_labels(object)
  object
}

# All the individuals (from the `individuals` attribute, or else those with
# runs), with their group as in .roh_runs_with_group(), ordered by group
.roh_individuals <- function(object) {
  individuals <- attr(object, "individuals")
  if (is.null(individuals)) {
    individuals <- tibble::as_tibble(object)[
      ,
      seq_len(match("id", names(object)))
    ]
    individuals <- individuals[!duplicated(individuals$id), ]
  }
  individuals$group <- .roh_group_labels(individuals)
  individuals$id <- as.character(individuals$id)
  individuals[order(individuals$group), c("id", "group")]
}

# the label of the group of each row (columns before `id`), as a factor with
# the groups in order
.roh_group_labels <- function(x) {
  group_cols <- names(x)[seq_len(match("id", names(x)) - 1)]
  if (length(group_cols) == 0) {
    return(factor(rep("all", nrow(x))))
  }
  if (length(group_cols) == 1 && is.factor(x[[group_cols]])) {
    return(droplevels(x[[group_cols]]))
  }
  keys <- dplyr::arrange(dplyr::distinct(x[group_cols]),
    dplyr::across(dplyr::everything())
  )
  factor(.group_labels(x[group_cols]), levels = .group_labels(keys))
}

# The total (or mean) length of the runs of every individual, with 0 for
# individuals with no runs
.roh_total_length <- function(runs, individuals, method) {
  per_indiv <- runs %>%
    dplyr::mutate(id = as.character(.data$id)) %>%
    dplyr::group_by(.data$id) %>%
    dplyr::summarise(length_bp = if (method == "sum") {
      sum(.data$length_bp)
    } else {
      mean(.data$length_bp)
    })
  res <- individuals
  res$length_bp <- per_indiv$length_bp[match(res$id, per_indiv$id)]
  res$length_bp[is.na(res$length_bp)] <- 0
  res
}

# The percentage of the individuals of each group that are in a run, along
# each chromosome: a step function that changes at the start and after the
# end of each run. On X/Z (xz_chromosomes), it is the percentage of the
# individuals that were searched for runs: all of them in the PAR (xz_par, the
# start and end of each region), and those in xz_eligible elsewhere (NA if
# there are none)
.roh_coverage <- function(runs, individuals, xz_eligible = NULL,
                          xz_chromosomes = NULL, xz_par = NULL) {
  n_indiv <- table(individuals$group)
  # (`after` is TRUE for the changes that come after a position)
  events <- dplyr::bind_rows(
    tibble::tibble(
      group = runs$group, chromosome = runs$chromosome,
      position = runs$start, change = 1, after = FALSE
    ),
    tibble::tibble(
      group = runs$group, chromosome = runs$chromosome,
      position = runs$end, change = -1, after = TRUE
    )
  )
  if (!is.null(xz_eligible)) {
    # the number of individuals searched also changes at the ends of the PAR
    lines <- dplyr::distinct(events, .data$group, .data$chromosome)
    par_of_line <- lapply(seq_len(nrow(lines)), function(i) {
      par <- xz_par[xz_par$chromosome == as.character(lines$chromosome[i]), ]
      tibble::tibble(
        lines[rep(i, 2 * nrow(par)), ],
        position = c(par$start, par$end), change = 0,
        after = rep(c(FALSE, TRUE), each = nrow(par))
      )
    })
    events <- dplyr::bind_rows(events, par_of_line)
  }
  events <- events %>%
    dplyr::arrange(
      .data$group, .data$chromosome, .data$position, .data$after
    ) %>%
    dplyr::group_by(.data$group, .data$chromosome) %>%
    dplyr::mutate(n = cumsum(.data$change)) %>%
    dplyr::ungroup()
  n_searched <- as.numeric(n_indiv[as.character(events$group)])
  if (!is.null(xz_eligible)) {
    chromosome <- as.character(events$chromosome)
    on_xz <- chromosome %in% xz_chromosomes
    in_par <- rep(FALSE, nrow(events))
    for (i in seq_len(nrow(xz_par))) {
      before_end <- events$position < xz_par$end[i] |
        (events$position == xz_par$end[i] & !events$after)
      after_start <- events$position >= xz_par$start[i]
      in_par <- in_par |
        (chromosome == xz_par$chromosome[i] & after_start & before_end)
    }
    n_eligible <- table(individuals$group[xz_eligible])
    only_eligible <- on_xz & !in_par
    n_searched[only_eligible] <-
      as.numeric(n_eligible[as.character(events$group[only_eligible])])
    n_searched[n_searched == 0] <- NA
  }
  events$pct <- 100 * events$n / n_searched
  if (!is.null(xz_eligible)) {
    # on X/Z, only the value reached after all the changes at a position
    last_change <- !duplicated(
      events[c("group", "chromosome", "position", "after")],
      fromLast = TRUE
    )
    events <- events[last_change | !on_xz, ]
  }
  events
}
