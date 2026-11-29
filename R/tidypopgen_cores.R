#' Number of cores used by tidypopgen
#'
#' Functions that can run in parallel have an argument `n_cores`, the number
#' of cores they may use.
#'
#' @details
#' `n_cores` is a whole number of at least 1, or `0` for all the cores
#' available to R, as counted by [parallelly::availableCores()]: the logical
#' CPUs that the process may run on, limited by CPU affinity (e.g. `taskset`),
#' cgroups, job schedulers such as Slurm, the option `mc.cores` and the limit
#' of 2 cores of `R CMD check`. More cores than the machine has (option
#' `bigstatsr.ncores.max`) is an error.
#'
#' Most functions default to [bigstatsr::nb_cores()]: all the physical cores
#' of a CPU with more logical than physical cores (hyperthreading), and
#' otherwise all the available cores but one, which is left for the rest of
#' the system (e.g. 3 on a laptop with 4 cores, or 1 in a process limited to
#' 2 cores). Functions that read files, and some others, default to 1 (see
#' their help).
#'
#' `n_cores` is the number of threads of tidypopgen's compiled code (with
#' OpenMP), and the number of cores given to the functions of bigstatsr and
#' bigsnpr that tidypopgen calls (some of which run separate R processes; see
#' [gt_pca()]). It does not limit:
#' * the BLAS library that R uses for matrix algebra (e.g. in [gt_pca()] with
#'   an optimised BLAS such as OpenBLAS), which uses its own threads: set them
#'   with the `RhpcBLASctl` package, or the environment variable
#'   `OPENBLAS_NUM_THREADS` before starting R;
#' * the threads of `data.table`, used to read some text files (see
#'   [data.table::setDTthreads()]).
#'
#' When several tidypopgen calls run at the same time (in several R
#' processes, or with e.g. [parallel::mclapply()]), give each of them an
#' `n_cores` such that the total does not exceed the cores available: by
#' default, each call uses [bigstatsr::nb_cores()] cores.
#'
#' @seealso [bigstatsr::nb_cores()], [parallelly::availableCores()]
#' @name tidypopgen_cores
#' @examples
#' # the default number of cores
#' bigstatsr::nb_cores()
#' # all the cores available to this process (what n_cores = 0 uses)
#' parallelly::availableCores()
NULL
