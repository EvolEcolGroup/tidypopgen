#' Number of cores used by tidypopgen
#'
#' `tidypopgen_cores()` returns the number of cores that tidypopgen's
#' functions use by default (the default of their argument `n_cores`);
#' `tidypopgen_cores(n_cores)` sets it for the rest of the session.
#'
#' @details
#' `n_cores` is a whole number of at least 1, or `0` for all the cores
#' available to R, as counted by [parallelly::availableCores()]: the logical
#' CPUs that the process may run on, limited by CPU affinity (e.g. `taskset`),
#' cgroups, job schedulers such as Slurm, the option `mc.cores` and the limit
#' of 2 cores of `R CMD check`. More cores than the machine has (option
#' `bigstatsr.ncores.max`) is an error.
#'
#' Until it is set, the default is [bigstatsr::nb_cores()]: all the physical
#' cores of a CPU with more logical than physical cores (hyperthreading), and
#' otherwise all the available cores but one, which is left for the rest of
#' the system (e.g. 3 on a laptop with 4 cores, or 1 in a process limited to
#' 2 cores). `tidypopgen_cores(n_cores)` sets the option
#' `tidypopgen.n_cores`, which can also be set directly (e.g. in an
#' `.Rprofile`); `tidypopgen_cores(NULL)` goes back to
#' [bigstatsr::nb_cores()]. A few functions run on one core unless given
#' `n_cores`: [gt_admixture()] and [gt_extract_f2()], which were not faster
#' with more, and [gt_snmf()], as LEA does.
#'
#' `n_cores` is the number of threads of tidypopgen's compiled code (with
#' OpenMP), and the number of cores given to the functions of bigstatsr and
#' bigsnpr that tidypopgen calls (some of which run separate R processes; see
#' [gt_pca()]). During [gt_pca()], [pairwise_grm()] with `method = "plink"`,
#' [predict.gt_pca()], [gt_pcadapt()] and [gt_dapc()], it also limits the
#' threads of the BLAS library that R uses for matrix algebra (with OpenBLAS,
#' Intel MKL or FlexiBLAS; Apple Accelerate's threads cannot be changed while
#' R runs), which are restored afterwards. It does not limit:
#' * the BLAS in other code (e.g. matrix products in your own scripts), which
#'   uses its own threads: set them with the `RhpcBLASctl` package, or the
#'   environment variable `OPENBLAS_NUM_THREADS` before starting R;
#' * the threads of `data.table`, used to read some text files (see
#'   [data.table::setDTthreads()]).
#'
#' When several tidypopgen calls run at the same time (in several R
#' processes, or with e.g. [parallel::mclapply()]), give each of them an
#' `n_cores` (or set `tidypopgen_cores()` in each process) such that the
#' total does not exceed the cores available.
#'
#' @param n_cores the number of cores that functions use by default: a whole
#'   number of at least 1, `0` for all the available cores, or `NULL` for
#'   [bigstatsr::nb_cores()]. If missing, the current default is returned.
#' @returns With no argument, the number of cores that functions use by
#'   default. With `n_cores`, the previous setting (`NULL` if there was
#'   none), invisibly.
#' @seealso [bigstatsr::nb_cores()], [parallelly::availableCores()]
#' @export
#' @examples
#' # the default number of cores
#' tidypopgen_cores()
#' # use 2 cores, then go back to the default
#' old <- tidypopgen_cores(2)
#' tidypopgen_cores()
#' tidypopgen_cores(old)
tidypopgen_cores <- function(n_cores) {
  # without an argument: the number of cores to use by default
  if (missing(n_cores)) {
    n_cores <- getOption("tidypopgen.n_cores")
    if (is.null(n_cores)) {
      return(bigstatsr::nb_cores())
    }
    # (0 is resolved here, so that the cores available are counted when
    # they are used)
    return(check_n_cores(n_cores))
  }
  # with an argument: check it (0 stays 0, see above), and set the option
  if (!is.null(n_cores)) {
    check_n_cores(n_cores)
  }
  old <- options(tidypopgen.n_cores = n_cores)
  invisible(old$tidypopgen.n_cores)
}
