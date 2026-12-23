#' Compute the site frequency spectrum of each population
#'
#' Compute the one-dimensional site frequency spectrum (SFS) of each
#' population, i.e. the number of loci with 0, 1, 2, ... copies of the
#' derived (or minor) allele. Missing genotypes are dealt with as in
#' `easySFS` (which relies on `dadi`), so that the spectra can be used for
#' demographic inference with `dadi`, `moments` or `fastsimcoal2`. See
#' [pairwise_pop_sfs()] for the joint spectra of pairs of populations, and
#' [nwise_pop_sfs()] for the joint spectrum of all populations.
#'
#' @details
#' **Missing data.** Because of missing genotypes, the number of allele
#' copies called at a locus varies from locus to locus. Each population is
#' therefore projected down to a fixed number of allele copies, `n_proj`
#' (Marth et al. 2004; Gutenkunst et al. 2009): a locus with \eqn{n} called
#' allele copies, \eqn{k} of which are derived, contributes to cell
#' \eqn{j} of the spectrum the hypergeometric probability of drawing \eqn{j}
#' derived copies when sampling `n_proj` of its \eqn{n} copies without
#' replacement. Loci with fewer than `n_proj` called copies are dropped. Each
#' locus is thus spread over several cells, and the spectrum contains
#' fractional numbers of sites. This is the approach of `easySFS` (with the
#' `-a` option, i.e. using all loci).
#'
#' **Choosing the projection.** Projecting to more allele copies gives more
#' resolution (more segregating sites, especially rare variants), but drops
#' more loci with missing data. Following the advice of the `dadi` manual and
#' `easySFS`, use [pop_sfs_preview()] to compute the number of segregating
#' sites for each possible projection, and choose a value that keeps most
#' segregating sites. If `n_proj` is not given, each population is projected
#' to the number of allele copies that maximises its number of segregating
#' sites (the `best` projection in [pop_sfs_preview()]).
#'
#' **Folding and polarisation.** Unless `folded = FALSE`, the spectrum is
#' folded (i.e. it counts copies of the minor allele), as the ancestral allele
#' is not usually known. An unfolded spectrum counts copies of the derived
#' allele. By default (`ancestral = NULL`), the reference allele is taken to
#' be ancestral, as in `easySFS`, so that the spectrum counts copies of the
#' alternate allele: this is only meaningful if the alleles of the
#' `gen_tibble` are polarised (note that some operations, such as merging
#' datasets with [rbind()], can swap the reference and alternate alleles).
#' Otherwise, `ancestral` gives the ancestral allele of each locus (e.g.
#' from an outgroup, or the `AA` field of a vcf), either as a column of the
#' loci table or as a vector: loci whose ancestral allele is the alternate
#' allele are polarised (copies of the reference allele are counted), and
#' loci whose ancestral allele is missing (`NA`) or is neither of their two
#' alleles are dropped, as in `dadi`. Alleles are compared ignoring case.
#' Polarisation does not change a folded spectrum, so `ancestral` is ignored
#' (with a warning) when `folded = TRUE`.
#'
#' **Masked cells.** As in `dadi`, the corners of the spectrum (sites
#' monomorphic in the projected sample) are masked, and so are the cells that
#' were folded out in a folded spectrum. They are reported in the `masked`
#' column (or the `mask` attribute), but keep their values.
#'
#' Each spectrum only uses the loci that have enough called allele copies in
#' its own populations. Diploid, polyploid, mixed-ploidy and pseudohaploid
#' data are supported: each individual contributes as many allele copies as
#' its ploidy (one for pseudohaploids). When both autosomes and sex
#' chromosomes / MT are present, only autosomal (and PAR) loci are used so
#' different effective-population-size classes are not pooled; on a subset
#' containing a single non-autosomal class (X, Z, Y, W or MT), allele copies
#' use sex-specific / haploid ploidy (see [gt_chromosome_types()]). The
#' spectrum is computed from the genotypes currently in use: if the
#' `gen_tibble` uses imputed genotypes (see [gt_set_imputed()]), these are
#' treated as called genotypes, so you will usually want to use
#' `gt_set_imputed(x, FALSE)` first.
#'
#' Note that `easySFS` samples a single SNP per `CHROM` (i.e. per RAD locus)
#' by default; to do the same, thin the loci (e.g. with [select_loci()])
#' before computing the spectra.
#'
#' @references Marth GT, Czabarka E, Murvai J, Sherry ST (2004) The allele
#'   frequency spectrum in genome-wide human variation data reveals signals of
#'   differential demographic history in three large world populations.
#'   Genetics 166: 351-372.
#'
#'   Gutenkunst RN, Hernandez RD, Williamson SH, Bustamante CD (2009)
#'   Inferring the joint demographic history of multiple populations from
#'   multidimensional SNP frequency data. PLoS Genetics 5: e1000695.
#'
#'   Overcast I. easySFS. \url{https://github.com/isaacovercast/easySFS}
#' @param .x a [`gen_tibble`] (grouped by population, or ungrouped to compute
#'   a single spectrum for all individuals), or a vector of class
#'   `vctrs_bigSNP` (usually the `genotypes` column of a [`gen_tibble`]).
#' @param n_proj the number of allele copies to project each population to:
#'   either a single value used for all populations, a vector with one value
#'   per population (in the order of the groups), or a vector named with the
#'   group labels. If `NULL` (the default), each population is projected to
#'   the number of allele copies that maximises its number of segregating
#'   sites (see [pop_sfs_preview()]).
#' @param folded boolean, whether to fold the spectrum (the default, as the
#'   ancestral allele is not usually known). If `FALSE`, the spectrum is
#'   polarised with `ancestral`.
#' @param ancestral the ancestral allele of each locus, used to polarise
#'   unfolded spectra: either the name of a column of the loci table (see
#'   [show_loci()]), or a character vector with one allele per locus (in the
#'   order of the loci table). Loci whose ancestral allele is missing (`NA`)
#'   or is neither of their alleles are dropped. If `NULL` (the default), the
#'   reference allele is taken to be ancestral, as in `easySFS`. Ignored, with
#'   a warning, for folded spectra.
#' @param type the type of object to return, either "tidy" (the default) or
#'   "array".
#' @param n_cores number of cores to be used, it defaults to
#'   [tidypopgen_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param block_size maximum number of loci read at once.
#' @param ... other arguments passed to specific methods, currently unused.
#' @returns If `type = "tidy"`, a tibble with one row per cell of the
#'   spectrum of each population, with the columns:
#'   - `group` (or one column per grouping variable, if the data are grouped
#'   by more than one variable), absent for ungrouped data;
#'   - `allele_count`: the number of copies of the derived allele (for an
#'   unfolded spectrum: the alternate allele, unless the loci are polarised
#'   with `ancestral`) or of the minor allele (for a folded spectrum);
#'   - `n_sites`: the (projected) number of sites;
#'   - `masked`: whether the cell is masked (see details).
#'
#'   The projection of each population is stored in the attribute `n_proj`.
#'   The tibble has class `pop_sfs_tbl`, and can be plotted with
#'   [autoplot()][autoplot_sfs].
#'   If `type = "array"`, a list of `sfs` objects (one per population, named
#'   by the group labels), or a single `sfs` object for ungrouped data. An
#'   `sfs` object is an array of the numbers of sites, with attributes
#'   giving its `mask`, the population labels (`pop_ids`), `n_proj`, whether
#'   it is `folded`, and the number of loci used (`n_loci`), dropped for
#'   lack of called allele copies (`n_loci_dropped`), and dropped because
#'   their ancestral allele is unknown (`n_loci_unpolarised`, only with
#'   `ancestral`). Use [tidy()] to turn it into a tibble.
#' @rdname pop_sfs
#' @export
#' @examplesIf all(rlang::is_installed(c("RhpcBLASctl", "data.table")))
#' \dontshow{
#' data.table::setDTthreads(2)
#' RhpcBLASctl::blas_set_num_threads(2)
#' RhpcBLASctl::omp_set_num_threads(2)
#' }
#' example_gt <- load_example_gt("grouped_gen_tbl")
#'
#' # Preview the number of segregating sites for each projection
#' example_gt %>% pop_sfs_preview()
#'
#' # Compute the folded spectra, projecting each population to 2 copies
#' example_gt %>% pop_sfs(n_proj = 2)
#'
#' # Project each population to a different number of copies
#' example_gt %>% pop_sfs(n_proj = c(pop1 = 4, pop2 = 2, pop3 = 2))
#'
#' # Unfolded spectra, as arrays
#' example_gt %>% pop_sfs(n_proj = 2, folded = FALSE, type = "array")
#'
#' # Unfolded spectra, polarised with the ancestral allele of each locus (the
#' # locus with an unknown ancestral allele is dropped)
#' show_loci(example_gt)
#' example_gt %>%
#'   pop_sfs(
#'     n_proj = 2, folded = FALSE,
#'     ancestral = c("T", "C", "C", "G", NA, "T")
#'   )
pop_sfs <- function(.x, ...) {
  UseMethod("pop_sfs", .x)
}

#' @export
#' @rdname pop_sfs
pop_sfs.tbl_df <- function(
  .x,
  n_proj = NULL,
  folded = TRUE,
  ancestral = NULL,
  type = c("tidy", "array"),
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(nrow(.x), 1),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()
  # TODO this is a hack to deal with the class being dropped when going
  # through group_map
  stopifnot_has_genotypes(.x)
  if (!inherits(.x$genotypes, "vctrs_bigSNP")) {
    # genotypes of another package: hand the column over to its method
    return(pop_sfs(
      .x$genotypes,
      n_proj = n_proj, folded = folded, ancestral = ancestral, type = type,
      n_cores = n_cores, block_size = block_size
    ))
  }
  sel <- .gt_allele_count_loci(
    .x,
    loci_cols = .sfs_autosome_cols(ancestral, folded)
  )
  .pop_sfs(sel$x,
    n_proj = n_proj, folded = folded, ancestral = ancestral, type = type,
    n_cores = n_cores, block_size = block_size, plan = sel$plan
  )
}

#' @export
#' @rdname pop_sfs
pop_sfs.vctrs_bigSNP <- function(
  .x,
  n_proj = NULL,
  folded = TRUE,
  ancestral = NULL,
  type = c("tidy", "array"),
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(length(.x), 1),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()
  sel <- .gt_allele_count_loci(
    .x,
    loci_cols = .sfs_autosome_cols(ancestral, folded)
  )
  .pop_sfs(sel$x,
    n_proj = n_proj, folded = folded, ancestral = ancestral, type = type,
    n_cores = n_cores, block_size = block_size, plan = sel$plan
  )
}

#' @export
#' @rdname pop_sfs
pop_sfs.grouped_gen_tbl <- function(
  .x,
  n_proj = NULL,
  folded = TRUE,
  ancestral = NULL,
  type = c("tidy", "array"),
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(nrow(.x), 1),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()
  sel <- .gt_allele_count_loci(
    .x,
    loci_cols = .sfs_autosome_cols(ancestral, folded)
  )
  .pop_sfs(sel$x,
    n_proj = n_proj, folded = folded, ancestral = ancestral, type = type,
    n_cores = n_cores, block_size = block_size, plan = sel$plan
  )
}

# the work of pop_sfs(), for a vctrs_bigSNP or a (grouped) gen_tibble
.pop_sfs <- function(.x, n_proj, folded, ancestral, type, n_cores,
                     block_size, plan = NULL) {
  type <- match.arg(type, c("tidy", "array"))
  .sfs_check_folded(folded)
  data <- .sfs_set_ancestral(
    .sfs_data(.x, plan = plan), ancestral,
    folded = folded
  )
  spectra_def <- as.list(seq_len(data$n_groups))
  if (is.null(n_proj)) {
    # count the configurations of all loci with at least one called copy,
    # and choose the projections from them: configurations with fewer
    # copies than the projection are then dropped when projecting, so we
    # only need a single pass over the genotypes
    configs <- .sfs_config_counts(data,
      spectra = spectra_def,
      min_n = rep(1L, data$n_groups),
      n_cores = n_cores,
      block_size = block_size
    )
    n_proj <- .sfs_n_proj(NULL, data,
      n_cores = n_cores,
      block_size = block_size,
      configs_1d = configs
    )
  } else {
    n_proj <- .sfs_check_n_proj(n_proj, data$max_n)
    configs <- .sfs_config_counts(data,
      spectra = spectra_def,
      min_n = n_proj,
      n_cores = n_cores,
      block_size = block_size
    )
  }
  spectra <- .sfs_from_configs(configs, spectra_def, n_proj,
    folded = folded,
    n_cores = n_cores
  )
  names(spectra) <- data$labels

  if (type == "array") {
    if (is.null(data$groups)) {
      return(spectra[[1]])
    }
    return(spectra)
  }
  cells <- lapply(spectra, .sfs_cells, count_names = "allele_count")
  if (is.null(data$groups)) {
    res <- cells[[1]]
  } else {
    res <- .bind_group_rows(cells, data$groups)
  }
  .sfs_tidy_attributes(res, n_proj, folded, class = "pop_sfs_tbl")
}

#' Preview the projections of the site frequency spectrum
#'
#' For each population, compute the number of segregating sites in its
#' site frequency spectrum projected to each possible number of allele
#' copies (from 2 to the number of allele copies of the population), as the
#' `--preview` option of `easySFS`. This is used to choose `n_proj` in
#' [pop_sfs()], [pairwise_pop_sfs()] and [nwise_pop_sfs()]: projecting to more
#' allele copies gives more resolution (more segregating sites, especially
#' rare variants), but drops more loci with missing data. The `dadi` manual
#' recommends maximising the number of segregating sites, while keeping a
#' reasonable sample size.
#'
#' The number of segregating sites for a projection to \eqn{p} copies is
#' the expected number of loci that are polymorphic in a sample of \eqn{p}
#' copies drawn without replacement from the called copies of each locus
#' (loci with fewer than \eqn{p} called copies are dropped), i.e. the sum of
#' the cells of the projected spectrum that are not corners. It is the same
#' for the folded and unfolded spectrum. If unfolded spectra are polarised
#' with `ancestral` (see [pop_sfs()]), give the same `ancestral` here, so that
#' the loci without a known ancestral allele are left out of the preview, as
#' they are of the spectra.
#'
#' @param .x a [`gen_tibble`], grouped by population (or ungrouped, to treat
#'   all individuals as a single population), or a vector of class
#'   `vctrs_bigSNP` (usually the `genotypes` column of a [`gen_tibble`]).
#' @param ancestral the ancestral allele of each locus (see [pop_sfs()]): if
#'   given, the loci whose ancestral allele is unknown are left out.
#' @param n_cores number of cores to be used, it defaults to
#'   [tidypopgen_cores()].
#'   `0` uses all the available cores (see [tidypopgen_cores()]).
#' @param block_size maximum number of loci read at once.
#' @param ... other arguments passed to specific methods, currently unused.
#' @returns a tibble with columns `group` (or one column per grouping
#'   variable, if the data are grouped by more than one variable; absent for
#'   ungrouped data), `n_proj` (the number of allele copies of the
#'   projection), `n_seg_sites` (the number of segregating sites, not rounded)
#'   and `n_loci` (the number of loci with at least `n_proj` called allele
#'   copies), and `best`, which is `TRUE` for the projection that maximises
#'   the number of segregating sites (the largest one in case of ties), used
#'   by default by [pop_sfs()], [pairwise_pop_sfs()] and [nwise_pop_sfs()].
#'   The tibble has class `sfs_preview_tbl`, and can be plotted with
#'   [autoplot()][autoplot_sfs].
#' @seealso [pop_sfs()]
#' @rdname pop_sfs_preview
#' @export
#' @examples
#' example_gt <- load_example_gt("grouped_gen_tbl")
#'
#' example_gt %>% pop_sfs_preview()
#'
#' # the projection chosen for each population
#' example_gt %>%
#'   pop_sfs_preview() %>%
#'   dplyr::filter(best)
#'
#' # plot the number of segregating sites for each projection
#' example_gt %>%
#'   pop_sfs_preview() %>%
#'   autoplot()
pop_sfs_preview <- function(.x, ...) {
  UseMethod("pop_sfs_preview", .x)
}

#' @export
#' @rdname pop_sfs_preview
pop_sfs_preview.tbl_df <- function(
  .x,
  ancestral = NULL,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(nrow(.x), 1),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()
  stopifnot_has_genotypes(.x)
  if (!inherits(.x$genotypes, "vctrs_bigSNP")) {
    # genotypes of another package: hand the column over to its method
    return(pop_sfs_preview(
      .x$genotypes,
      ancestral = ancestral, n_cores = n_cores, block_size = block_size
    ))
  }
  sel <- .gt_allele_count_loci(
    .x,
    loci_cols = .sfs_autosome_cols(ancestral, folded = FALSE)
  )
  .pop_sfs_preview(sel$x,
    ancestral = ancestral, n_cores = n_cores, block_size = block_size,
    plan = sel$plan
  )
}

#' @export
#' @rdname pop_sfs_preview
pop_sfs_preview.vctrs_bigSNP <- function(
  .x,
  ancestral = NULL,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(length(.x), 1),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()
  sel <- .gt_allele_count_loci(
    .x,
    loci_cols = .sfs_autosome_cols(ancestral, folded = FALSE)
  )
  .pop_sfs_preview(sel$x,
    ancestral = ancestral, n_cores = n_cores, block_size = block_size,
    plan = sel$plan
  )
}

#' @export
#' @rdname pop_sfs_preview
pop_sfs_preview.grouped_gen_tbl <- function(
  .x,
  ancestral = NULL,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(nrow(.x), 1),
  ...
) {
  # the number of cores (0 for all the available cores)
  n_cores <- check_n_cores(n_cores)
  rlang::check_dots_empty()
  sel <- .gt_allele_count_loci(
    .x,
    loci_cols = .sfs_autosome_cols(ancestral, folded = FALSE)
  )
  .pop_sfs_preview(sel$x,
    ancestral = ancestral, n_cores = n_cores, block_size = block_size,
    plan = sel$plan
  )
}

# the work of pop_sfs_preview(), for a vctrs_bigSNP or a (grouped) gen_tibble
.pop_sfs_preview <- function(.x, ancestral, n_cores, block_size, plan = NULL) {
  data <- .sfs_set_ancestral(.sfs_data(.x, plan = plan), ancestral)
  configs <- .sfs_config_counts(data,
    spectra = as.list(seq_len(data$n_groups)),
    min_n = rep(1L, data$n_groups),
    n_cores = n_cores,
    block_size = block_size
  )
  previews <- .sfs_preview_from_configs(configs, data$max_n)
  if (is.null(data$groups)) {
    res <- tibble::as_tibble(previews[[1]])
  } else {
    res <- .bind_group_rows(previews, data$groups)
  }
  # a class for autoplot()
  class(res) <- c("sfs_preview_tbl", class(res))
  res
}

# a grouped data frame that has lost the class of its tibble (e.g. a grouped
# gen_tibble returned by summarise()): restore the class and dispatch again
#' @export
#' @noRd
pop_sfs.grouped_df <- function(.x, ...) {
  pop_sfs(restore_genotypes_tbl(.x, "pop_sfs"), ...)
}

#' @export
#' @noRd
pop_sfs_preview.grouped_df <- function(.x, ...) {
  pop_sfs_preview(restore_genotypes_tbl(.x, "pop_sfs_preview"), ...)
}

# check the folded argument
.sfs_check_folded <- function(folded) {
  if (!is.logical(folded) || length(folded) != 1 || is.na(folded)) {
    stop("`folded` should be TRUE or FALSE")
  }
  invisible(TRUE)
}

# add the projections and folding to a tidy spectrum, as attributes, and a
# class (used by autoplot())
.sfs_tidy_attributes <- function(res, n_proj, folded, class = NULL) {
  attr(res, "n_proj") <- n_proj
  attr(res, "folded") <- folded
  if (!is.null(class)) {
    class(res) <- c(class, class(res))
  }
  res
}
