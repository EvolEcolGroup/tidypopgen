# internal functions that make life easier
.gt_fbm_cols <- function(.x) {
  show_loci(.x)$big_index
}

.gt_fbm_rows <- function(.x) {
  vctrs::vec_data(.x$genotypes)
}

.gt_get_fbm <- function(.x) {
  # if this is a tibble with a genotypes column
  if (inherits(.x, "tbl_df")) {
    fbm <- if ("genotypes" %in% names(.x)) attr(.x$genotypes, "fbm") else NULL
  } else {
    fbm <- attr(.x, "fbm")
  }
  if (is.null(fbm)) {
    stop("Missing FBM backing for genotypes; ensure `.x` has attr 'fbm'.")
  }
  fbm
}

# a simple tidier for dist matrices
# tidy.dist is deprecated, and often we have a full matrix rather
# than a dist object
tidy_dist_matrix <- function(mat) {
  if (!inherits(mat, "matrix")) {
    stop("mat should be a matrix")
  }
  xy <- tibble::as_tibble(dist_matrix_pairs(mat))
  # add a class to indicate this is a pairwise tibble
  class(xy) <- c("pairwise_tbl", class(xy))
  return(xy)
}

# the pairs of items of a matrix (i < j), as a list of vectors item1, item2
# and value (the columns of tidy_dist_matrix()), so that the pairs of several
# matrices can be combined without making a tibble for each
dist_matrix_pairs <- function(mat) {
  n <- ncol(mat)
  # indices of all pairs (i < j), in the same order as utils::combn(n, 2),
  # i.e. (1,2), (1,3), ..., (1,n), (2,3), ...; using integer indices avoids
  # building a character matrix of names and matching names to index mat
  # (there are no pairs with fewer than two individuals)
  n_first <- max(n - 1L, 0L)
  index1 <- rep.int(seq_len(n_first), rev(seq_len(n_first)))
  index2 <- sequence(rev(seq_len(n_first))) + index1
  # (the names of an empty matrix are NULL, which would drop the columns)
  item_names <- if (n == 0) character(0) else colnames(mat)
  list(
    item1 = item_names[index1],
    item2 = item_names[index2],
    value = mat[cbind(index1, index2)]
  )
}

# stop if not diploid
stopifnot_diploid <- function(x) {
  if (inherits(x, "tbl_df")) {
    stopifnot_gen_tibble(x)
    x <- x$genotypes
  }
  if (abs(attr(x, "ploidy")) != 2) {
    stop("this function only works on diploid data")
  }
  if (attr(x, "ploidy") == -2) {
    rows <- vctrs::vec_data(x)
    rows <- rows[!is.na(rows)]
    if (length(rows) > 0L && any(attr(x, "fbm_ploidy")[rows] != 2)) {
      stop("this function only works on diploid data")
    }
  }
}

# stop if the backing matrix of x stores genotypes with the code256 of data
# of higher ploidy than diploid (e.g. the diploids of mixed-ploidy data keep
# the code256 of the FBM they come from), for the functions that need the
# code256 of diploid data; gt_update_backingfile() writes diploid
# individuals to a new backing matrix with that code (only use it after
# checking that the individuals are diploid or pseudohaploid)
stopifnot_diploid_code256 <- function(x) {
  if (any(.gt_get_fbm(x)$code256 > 2, na.rm = TRUE)) {
    stop(
      "the genotypes of these diploid individuals are stored with the code ",
      "of data of higher ploidy (as when they are selected from mixed-ploidy ",
      "data): use gt_update_backingfile() to store them as diploid data first",
      call. = FALSE
    )
  }
}

# whether a code256 decodes some bytes to fractional dosages (e.g.
# bigsnpr::CODE_DOSAGE)
has_fractional_codes <- function(code256) {
  any(is.finite(code256) & (code256 != round(code256)))
}

# stop if the backing matrix of x decodes fractional (non-integer) dosages
stopifnot_integer_code256 <- function(x, what = "this function") {
  if (has_fractional_codes(.gt_get_fbm(x)$code256)) {
    stop(
      what, " needs integer genotype calls, not fractional dosages",
      call. = FALSE
    )
  }
}

# stop if fbm, the matrix of an existing file that is about to become (or to be
# loaded as) a gen_tibble, can store fractional dosages: gen_tibbles only hold
# genotype calls (most functions count genotypes or alleles). These are the
# only ways in which such a matrix could reach the other functions, as the
# readers of the other formats write their own integer codes
# @param fbm the FBM.code256
# @param file the file, for the error
stop_if_fractional_fbm <- function(fbm, file) {
  if (has_fractional_codes(fbm$code256)) {
    stop(
      "the genotypes of ", file, " are stored with a code for fractional ",
      "dosages (e.g. bigsnpr::CODE_DOSAGE, used for BGEN files and for ",
      "imputation with mean dosages), but a gen_tibble can only hold ",
      "genotype calls (whole numbers of copies of the alternate allele): ",
      "convert the dosages to genotype calls first",
      call. = FALSE
    )
  }
}

# stop if not diploid or pseudohaploid
stopifnot_dip_pseudo <- function(x) {
  if (inherits(x, "tbl_df")) {
    stopifnot_gen_tibble(x)
    x <- x$genotypes
  }
  if (abs(attr(x, "ploidy")) != 2) {
    stop("this function only works on diploid or pseudohaploid data")
  }
}


is_diploid_only <- function(x) {
  if (inherits(x, "tbl_df")) {
    stopifnot_gen_tibble(x)
    (attr(x$genotypes, "ploidy") == 2)
  } else {
    (attr(x, "ploidy") == 2)
  }
}

is_pseudohaploid <- function(x) {
  if (inherits(x, "tbl_df")) {
    stopifnot_gen_tibble(x)
    (attr(x$genotypes, "ploidy") == -2)
  } else {
    (attr(x, "ploidy") == -2)
  }
}

# refresh the top-level ploidy label of a genotypes column (a vctrs_bigSNP)
# from the individuals that it holds. vec_restore.vctrs_bigSNP() calls it
# whenever vctrs rebuilds the column from a subset of its individuals, so
# every way of dropping individuals refreshes the label: `[`, filter(),
# slice(), group_split(), the subsets of grouped computations,
# vctrs::vec_slice() of the column, and the package functions that use them.
# It is also called after individuals are combined or assigned (vctrs
# rebuilds the combination with the label of all the individuals, see
# .gt_common_ploidy(), and the `[<-` and `[[<-` methods for vctrs_bigSNP set
# such a label before calling it). The label is refined from the ploidy of
# the individuals held (their "fbm_ploidy"):
# - pseudohaploid (-2): reset to diploid (2) if no pseudohaploid
#   individuals remain (pseudohaploid is a data-quality flag, not a
#   ploidy value, so it is only ever reset to 2, never to whatever
#   fbm_ploidy the remaining individuals happen to have)
# - mixed ploidy (0): reset to that single ploidy if the remaining
#   individuals now all happen to share the same one
# - a single ploidy (diploid or polyploid) is kept while it describes all
#   the individuals held, as it always does after a subset; if individuals
#   of another ploidy were assigned to the column with vctrs::vec_assign()
#   (e.g. by dplyr::rows_update(), or by `x[i, ] <- y` on a gen_tibble),
#   which rebuilds the column with the label of the column assigned to, the
#   label is computed as for mixed ploidy (0). Pseudohaploids can not be
#   assigned in this way to genotypes that are not pseudohaploid (see
#   vec_cast.vctrs_bigSNP.vctrs_bigSNP()), so individuals of ploidy 1 added
#   to diploids are haploids, and 0 is right.
# With no individuals left (e.g. the prototypes of vctrs, which have no
# rows), the label is left untouched. For an FBM whose rows all have the same
# ploidy ("fbm_ploidy_single", see .gt_set_fbm_ploidy()), the label can not
# be stale, and nothing is done (the standard diploid case costs nothing);
# otherwise, the cost is one lookup per individual held (no pass over the
# genotypes).
.gt_refresh_ploidy <- function(x) {
  # a single-ploidy FBM (computed here for objects without the flag, which
  # gt_load() adds to objects saved before it existed)
  single <- attr(x, "fbm_ploidy_single")
  if (is.null(single)) {
    single <- .gt_is_single_ploidy(attr(x, "fbm_ploidy"))
  }
  if (isTRUE(single)) {
    return(x)
  }
  ploidy <- attr(x, "ploidy")
  # a missing label is left as it is
  if (length(ploidy) != 1) {
    return(x)
  }
  # the ploidy of each individual held: fbm_ploidy covers all the rows of
  # the FBM, and the data of the column are the rows it holds (unclass()
  # gives them without the S3 dispatch of vctrs::vec_data())
  remaining_ploidy <- attr(x, "fbm_ploidy")[unclass(x)]
  # missing rows (NA, e.g. added by a join) are not individuals
  remaining_ploidy <- remaining_ploidy[!is.na(remaining_ploidy)]
  if (length(remaining_ploidy) == 0) {
    return(x)
  }
  if (ploidy == -2) {
    # pseudohaploid: diploid once no pseudohaploid individual remains
    if (min(remaining_ploidy) == 2) {
      attr(x, "ploidy") <- 2
    }
  } else if (ploidy == 0 || any(remaining_ploidy != ploidy)) {
    # mixed, or a single ploidy that no longer describes all the
    # individuals: the single ploidy shared by all the remaining individuals,
    # or mixed
    unique_ploidy <- unique(remaining_ploidy)
    new_ploidy <- if (length(unique_ploidy) == 1) unique_ploidy else 0
    if (new_ploidy != ploidy) {
      attr(x, "ploidy") <- new_ploidy
    }
  }
  x
}

# stop if the gen_tibble is flagged as containing pseudohaploid data
# (heterozygosity is undefined when only one allele was observed). Trusts
# the ploidy label rather than inspecting which individuals are currently
# selected: any subset of individuals resets the label to diploid once no
# pseudohaploid individual remains (see .gt_refresh_ploidy()), so the label
# is only -2 while some individuals are still flagged as pseudohaploid
# (rerun gt_pseudohaploid() to test them again).
stopifnot_no_pseudohaploid <- function(x) {
  if (is_pseudohaploid(x)) {
    stop(
      "this function does not support pseudohaploid data; ",
      "if you think all pseudohaploid individuals have been ",
      "already removed, rerun gt_pseudohaploid() on your tibble"
    )
  }
}

# evaluate `code` with the temporary FBMs of bigstatsr and bigsnpr in a
# private directory, which is deleted on exit.
#
# bigstatsr's FBM() names its temporary backing files with
# `tempfile(tmpdir = getOption("FBM.dir"))` and appends ".bk". tempfile()
# only checks that the bare name is free, not "<name>.bk", and its random
# suffix has 31 bits, so a new name can match one of the .bk files already in
# the directory (a birthday collision); FBM() then fails with
# "File '<name>.bk' already exists". bigsnpr's snp_clumping() (used by
# snp_autoSVD()) creates a temporary FBM for each chromosome and never
# removes it, so data with many contigs (e.g. the 1341 scaffolds of the
# anolis example) leave thousands of .bk files in tempdir(), and each later
# temporary FBM of the session risks a clash. A fresh, empty directory for
# each call avoids any clash with earlier files, and the leaked files are
# deleted with it. The private directory is made inside the directory set by
# the user for temporary FBMs (`options(FBM.dir)`, `tempdir()` by default),
# e.g. a scratch volume with room for large matrices.
#
# Only use it around code whose value holds no FBM (the FBMs created in the
# private directory are deleted on exit).
# @param code the code to evaluate (lazily, in the caller's frame)
# @returns the value of `code`
# @keywords internal
# @noRd
with_private_fbm_dir <- function(code) {
  local_private_fbm_dir()
  # force the promise now that FBM.dir points to the private directory
  code
}

# the same as with_private_fbm_dir(), for the rest of the calling function:
# the private directory is deleted, and FBM.dir restored, when `envir` exits
# (as withr::local_*() functions). Call it once the function has made any
# FBM that it returns (or only on the paths that return no FBM).
# @param envir the frame whose exit deletes the directory
# @returns the path of the private directory, invisibly
# @keywords internal
# @noRd
local_private_fbm_dir <- function(envir = parent.frame()) {
  # tempfile() checks the bare name, which here is the directory itself, so
  # the directory is new and empty; it is made inside FBM.dir, so that
  # temporary FBMs stay where the user wants them (bigstatsr sets FBM.dir to
  # tempdir() when it is loaded)
  parent_dir <- getOption("FBM.dir", default = tempdir())
  fbm_dir <- tempfile("fbm_tmp_", tmpdir = parent_dir)
  # (an FBM.dir that does not exist, or can not be written to, would
  # otherwise only give an unclear error when the first FBM is made)
  if (!dir.create(fbm_dir, showWarnings = FALSE)) {
    stop(
      "could not create a directory for temporary backing files in '",
      parent_dir, "' (set with options(FBM.dir = ...))",
      call. = FALSE
    )
  }
  old_opts <- options(FBM.dir = fbm_dir)
  # register the clean up in the caller's frame (with add = TRUE, so as not to
  # replace its own on.exit() code); on Windows unlink() can fail on files
  # still mapped, but names drawn in the directory still cannot clash with
  # files elsewhere
  cleanup <- bquote({
    options(.(old_opts))
    unlink(.(fbm_dir), recursive = TRUE)
  })
  do.call(base::on.exit, list(cleanup, add = TRUE), envir = envir)
  invisible(fbm_dir)
}

# Missing genotypes ------------------------------------------------------------
#
# Some analyses (those of bigsnpr and bigstatsr: randomised and partial SVD,
# matrix products) need complete genotypes. A full pass
# over the genotypes just to check them would cost as much as some of these
# analyses, so the genotypes are checked on a sample, as bigsnpr does
# (stopifnot_no_missing()), and, where an analysis makes a full pass anyway,
# exactly on its results (e.g. scaling_lookup()). bigsnpr's own sampled
# check is turned off (local_no_bigstatsr_checks()), and all these errors
# come from stop_missing_genotypes(), so that they read the same.

# Stop because the genotypes used by a function have missing values.
# @param what the name of the function that needs complete genotypes (with
#   its brackets), for the message
# @param hint an alternative to imputation, appended to the message
# @param imputed_auto whether the function uses imputed genotypes
#   automatically (otherwise the gen_tibble must be set to use them)
# @keywords internal
# @noRd
stop_missing_genotypes <- function(what, hint = NULL, imputed_auto = TRUE) {
  stop(
    what, " needs complete or imputed genotypes, but some genotypes are ",
    "missing: impute them (e.g. with gt_impute_simple())",
    if (imputed_auto) {
      ", and the imputed genotypes are used automatically"
    } else {
      ", and set the gen_tibble to use them (gt_set_imputed(x, set = TRUE))"
    },
    if (!is.null(hint)) paste0("; ", hint),
    call. = FALSE
  )
}

# Whether the genotypes used by x (after any switch to imputed genotypes)
# have missing values, counted at all the loci, or at a sample of them.
# Like bigstatsr's assert_noNA(), the sample is only part of the genotypes,
# but only of the individuals and loci that x uses (the backing matrix can
# also hold individuals and loci, with missing genotypes, that x no longer
# uses): all the individuals, at evenly spaced loci (no random numbers, so
# that the user's seed is left alone), for about `max_genotypes` genotypes
# and at least 100 loci.
# @param x a gen_tibble, or its genotypes column
# @param loci the indices of the loci of x that are used (all of them by
#   default)
# @param max_genotypes the size of the sample (Inf to count all the loci)
# @param n_cores the number of cores
# @keywords internal
# @noRd
any_missing_genotypes <- function(x, loci = NULL, max_genotypes = Inf,
                                  n_cores = 1) {
  if (!inherits(x, "vctrs_bigSNP")) {
    stopifnot_gen_tibble(x)
    x <- x$genotypes
  }
  # the rows (individuals) and columns (loci) of the backing matrix used by x
  rows <- vctrs::vec_data(x)
  cols <- attr(x, "loci")$big_index
  if (!is.null(loci)) {
    cols <- cols[loci]
  }
  if (length(rows) == 0 || length(cols) == 0) {
    return(FALSE)
  }
  # a sample of evenly spaced loci, with all the individuals
  n_sample <- min(
    length(cols),
    max(100, ceiling(max_genotypes / length(rows)))
  )
  if (n_sample < length(cols)) {
    cols <- cols[unique(round(seq(1, length(cols), length.out = n_sample)))]
  }
  # count the missing genotypes at each locus
  n_na <- .loci_n_missing(
    .gt_get_fbm(x),
    rows = rows, cols = cols, n_cores = n_cores
  )
  any(n_na > 0)
}

# Stop if a sample of the genotypes used by x has missing values (see
# any_missing_genotypes(); about 1e6 genotypes, which takes milliseconds).
# Missing genotypes at a few loci can escape it, so the help pages ask for
# all of them to be imputed (or the loci removed) first.
# @param x a gen_tibble, or its genotypes column
# @param what,hint as in stop_missing_genotypes()
# @param loci,n_cores as in any_missing_genotypes()
# @keywords internal
# @noRd
stopifnot_no_missing <- function(x, what, hint = NULL, loci = NULL,
                                 n_cores = 1) {
  if (any_missing_genotypes(x,
    loci = loci, max_genotypes = 1e6,
    n_cores = n_cores
  )) {
    stop_missing_genotypes(what, hint = hint)
  }
  invisible(TRUE)
}

# Turn off the argument checks of bigstatsr and bigsnpr (their option
# "bigstatsr.check.args") until `envir` exits. Their check for missing
# values (assert_noNA()) samples the whole backing matrix, not the rows and
# columns that the analysis uses, and so gives false errors on a gen_tibble
# that no longer uses some individuals or loci with missing genotypes; the
# genotypes are checked with stopifnot_no_missing() instead. The other
# checks are of indices, which tidypopgen builds, and of the number of cores,
# which comes from the user: it is kept, with bigparallelr::assert_cores()
# (call it after setting bigstatsr.check.parallel.blas, as bigstatsr would).
# @param envir the frame whose exit restores the option
# @param n_cores the number of cores that the function will use (NULL if it
#   does not use several)
# @keywords internal
# @noRd
local_no_bigstatsr_checks <- function(envir = parent.frame(), n_cores = NULL) {
  if (!is.null(n_cores)) {
    bigparallelr::assert_cores(n_cores)
  }
  old_opts <- options(bigstatsr.check.args = FALSE)
  # restore the option when envir exits (add = TRUE keeps its own on.exit()
  # code)
  do.call(base::on.exit, list(bquote(options(.(old_opts))), add = TRUE),
    envir = envir
  )
  invisible(old_opts)
}

# The number of cores that a function will use, from its argument `n_cores`:
# a whole number of at least 1, or 0 for all the cores available to the
# process, as counted by parallelly::availableCores() (the logical CPUs that
# the process may run on, limited by cgroups, job schedulers such as Slurm,
# option mc.cores, and R CMD check's limit of 2 cores). More cores than
# option bigstatsr.ncores.max (by default, all the cores of the machine) is
# an error, as in bigstatsr. Every exported function with `n_cores` calls it
# first, so that the OpenMP kernels (where num_threads(0) would mean all the
# cores of the machine), bigstatsr and the BLAS always get at least 1.
# @param n_cores the argument given by the user
# @returns the number of cores, an integer of at least 1
# @keywords internal
# @noRd
check_n_cores <- function(n_cores) {
  # a single number, not missing, whole and not negative
  valid <- is.numeric(n_cores) && length(n_cores) == 1 &&
    !is.na(n_cores) && n_cores >= 0 && n_cores == round(n_cores)
  if (!valid) {
    stop(
      "'n_cores' should be a whole number of at least 1, ",
      "or 0 for all the available cores",
      call. = FALSE
    )
  }
  # 0: all the cores available to this process
  if (n_cores == 0) {
    n_cores <- parallelly::availableCores()
  }
  # at most the cores allowed by bigstatsr (option set by bigparallelr when
  # it is loaded; all the cores of the machine by default)
  max_cores <- getOption(
    "bigstatsr.ncores.max",
    parallelly::availableCores(methods = "system")
  )
  if (!is.na(max_cores) && n_cores > max_cores) {
    stop(
      "'n_cores' (", n_cores, ") is more than the ", max_cores,
      " cores of this machine (option bigstatsr.ncores.max)",
      call. = FALSE
    )
  }
  as.integer(n_cores)
}

# Limit the threads of the BLAS that R uses to n_cores until `envir` exits,
# so that its matrix products (e.g. dsyrk and dgemm in gt_pca() and
# predict(), and eigen()) use no more cores than the function was given; a
# BLAS already on at most n_cores threads is left as it is. The threads are
# set with RhpcBLASctl (through bigparallelr), which knows OpenBLAS, Intel
# MKL and FlexiBLAS; with other libraries (R's reference BLAS, on one thread;
# Apple Accelerate, whose threads cannot be changed while R runs), it does
# nothing. (With an OpenMP build of OpenBLAS, setting its threads also sets
# the default number of OpenMP threads of the session, which is restored with
# them; tidypopgen's OpenMP code always gives its number of threads.)
# @param n_cores the number of cores the function uses (from check_n_cores())
# @param envir the frame whose exit restores the BLAS threads
# @returns the number of threads of the BLAS before, invisibly (NA if
#   unknown)
# @keywords internal
# @noRd
local_blas_threads <- function(n_cores, envir = parent.frame()) {
  old <- tryCatch(bigparallelr::get_blas_ncores(), error = function(e) NA)
  if (length(old) != 1 || is.na(old) || old <= n_cores) {
    return(invisible(old))
  }
  bigparallelr::set_blas_ncores(n_cores)
  # restore the threads when envir exits (add = TRUE keeps its own on.exit()
  # code)
  do.call(base::on.exit,
    list(bquote(bigparallelr::set_blas_ncores(.(old))), add = TRUE),
    envir = envir
  )
  invisible(old)
}

# The scaling of the SVDs of bigstatsr and bigsnpr (big_SVD(),
# big_randomSVD() and snp_autoSVD()), computed once for all the loci of x and
# then looked up, rather than computed by the SVD functions themselves:
# - it checks that the genotypes used are complete: for the default
#   snp_scaleBinom(), on a sample first (see stopifnot_no_missing()), then
#   exactly, at no extra cost, as a missing genotype gives a missing centre
#   and scale; for a scaling given by the user, which need not depend on the
#   genotypes (e.g. big_scale(center = FALSE, scale = FALSE)), by counting
#   the missing genotypes at all the loci (one more pass over the genotypes):
#   a missing genotype that the sample missed would otherwise reach the SVD;
# - with n_cores > 1, big_randomSVD() computes the scaling of each block of
#   loci in a worker of a PSOCK cluster, which waits forever for the others
#   if one of them fails (on missing genotypes, or on bigstatsr's own check
#   for missing values in the products, which samples the whole backing
#   matrix); and a worker that finds a zero scale can leave another one
#   waiting forever. Here, these errors are raised before the SVD starts;
# - the workers do not inherit the options of the session: the lookup turns
#   off bigstatsr's checks (see local_no_bigstatsr_checks()), as it is the
#   first thing each worker runs (in the session itself, the option is
#   already off, and restored when the calling function exits).
# Scalings such as bigsnpr::snp_scaleBinom() and bigstatsr::big_scale() are
# computed locus by locus, so looking them up gives the same values.
# @param x a gen_tibble
# @param fun_scaling a scaling function, e.g. bigsnpr::snp_scaleBinom()
# @param what,hint as in stop_missing_genotypes()
# @param check_zero whether loci with a zero scale (monomorphic loci) give
#   an error now (as the SVD would), or are left to the SVD function (e.g.
#   snp_autoSVD() removes them before its SVD)
# @param n_cores the number of cores (for a scaling with an `ncores`
#   argument, such as snp_scaleBinom(), and for counting missing genotypes)
# @param custom_scaling whether fun_scaling was given by the user (rather
#   than the default snp_scaleBinom()): the missing genotypes are then
#   counted at all the loci, as the scaling need not reveal them
# @returns a scaling function, with the arguments of fun_scaling
# @keywords internal
# @noRd
scaling_lookup <- function(x, fun_scaling, what, hint = NULL,
                           check_zero = TRUE, n_cores = 1,
                           custom_scaling = FALSE) {
  stopifnot_gen_tibble(x)
  if (custom_scaling) {
    # a scaling given by the user need not depend on the genotypes, so a
    # missing genotype at a locus left out of a sample would go unnoticed,
    # and make the SVD fail, or, with n_cores > 1, leave the workers of the
    # randomised SVD waiting forever: count them at all the loci
    if (any_missing_genotypes(x, n_cores = n_cores)) {
      stop_missing_genotypes(what, hint = hint)
    }
  } else {
    # a sampled check first; the default scaling then checks all the loci
    # (a missing genotype gives a missing centre and scale, see below)
    stopifnot_no_missing(x, what, hint = hint, n_cores = n_cores)
  }
  ind_col <- .gt_fbm_cols(x)
  # the scaling of all the loci of x (in parallel, if the function can)
  args <- list(.gt_get_fbm(x), ind.row = .gt_fbm_rows(x), ind.col = ind_col)
  if ("ncores" %in% names(formals(fun_scaling))) {
    args$ncores <- n_cores
  }
  ms <- tryCatch(do.call(fun_scaling, args), error = function(e) {
    # some scalings (e.g. big_scale()) fail on missing genotypes with a
    # cryptic error, as bigstatsr's own check is off: count them, only now
    if (any_missing_genotypes(x, n_cores = n_cores)) {
      stop_missing_genotypes(what, hint = hint)
    }
    stop(e)
  })
  # missing genotypes give a missing centre or scale (snp_scaleBinom())
  if (anyNA(ms$center) || anyNA(ms$scale)) {
    stop_missing_genotypes(what, hint = hint)
  }
  # (bigstatsr's message, and its tolerance, see bigstatsr:::any_near0())
  if (check_zero && any(abs(ms$scale) < 1e-8)) {
    stop(
      "Some variables have zero scaling; remove them before attempting ",
      "to scale.",
      call. = FALSE
    )
  }
  center <- ms$center
  scale <- ms$scale
  scaling <- function(X, ind.row, ind.col) { # nolint: object_name_linter
    # (in a worker, the option stays off until the cluster is stopped)
    options(bigstatsr.check.args = FALSE)
    # the loci asked for, among those of x
    i <- match(ind.col, ind_col)
    data.frame(center = center[i], scale = scale[i])
  }
  # the function is sent to the workers: keep its environment small, without
  # the namespace of tidypopgen (which the workers would have to load)
  environment(scaling) <- list2env(
    list(center = center, scale = scale, ind_col = ind_col),
    parent = baseenv()
  )
  scaling
}
