# Number of cores used by tidypopgen

`tidypopgen_cores()` returns the number of cores that tidypopgen's
functions use by default (the default of their argument `n_cores`);
`tidypopgen_cores(n_cores)` sets it for the rest of the session.

## Usage

``` r
tidypopgen_cores(n_cores)
```

## Arguments

- n_cores:

  the number of cores that functions use by default: a whole number of
  at least 1, `0` for all the available cores, or `NULL` for
  [`bigstatsr::nb_cores()`](https://rdrr.io/pkg/bigparallelr/man/nb_cores.html).
  If missing, the current default is returned.

## Value

With no argument, the number of cores that functions use by default.
With `n_cores`, the previous setting (`NULL` if there was none),
invisibly.

## Details

`n_cores` is a whole number of at least 1, or `0` for all the cores
available to R, as counted by
[`parallelly::availableCores()`](https://parallelly.futureverse.org/reference/availableCores.html):
the logical CPUs that the process may run on, limited by CPU affinity
(e.g. `taskset`), cgroups, job schedulers such as Slurm, the option
`mc.cores` and the limit of 2 cores of `R CMD check`. More cores than
the machine has (option `bigstatsr.ncores.max`) is an error.

Until it is set, the default is
[`bigstatsr::nb_cores()`](https://rdrr.io/pkg/bigparallelr/man/nb_cores.html):
all the physical cores of a CPU with more logical than physical cores
(hyperthreading), and otherwise all the available cores but one, which
is left for the rest of the system (e.g. 3 on a laptop with 4 cores, or
1 in a process limited to 2 cores). `tidypopgen_cores(n_cores)` sets the
option `tidypopgen.n_cores`, which can also be set directly (e.g. in an
`.Rprofile`); `tidypopgen_cores(NULL)` goes back to
[`bigstatsr::nb_cores()`](https://rdrr.io/pkg/bigparallelr/man/nb_cores.html).
A few functions run on one core unless given `n_cores`:
[`gt_admixture()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_admixture.md)
and
[`gt_extract_f2()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_extract_f2.md),
which were not faster with more, and
[`gt_snmf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_snmf.md),
as LEA does.

`n_cores` is the number of threads of tidypopgen's compiled code (with
OpenMP), and the number of cores given to the functions of bigstatsr and
bigsnpr that tidypopgen calls (some of which run separate R processes;
see
[`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)).
During
[`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md),
[`pairwise_grm()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_grm.md)
with `method = "plink"`,
[`predict.gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/predict_gt_pca.md),
[`gt_pcadapt()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pcadapt.md)
and
[`gt_dapc()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_dapc.md),
it also limits the threads of the BLAS library that R uses for matrix
algebra (with OpenBLAS, Intel MKL or FlexiBLAS; Apple Accelerate's
threads cannot be changed while R runs), which are restored afterwards.
It does not limit:

- the BLAS in other code (e.g. matrix products in your own scripts),
  which uses its own threads: set them with the `RhpcBLASctl` package,
  or the environment variable `OPENBLAS_NUM_THREADS` before starting R;

- the threads of `data.table`, used to read some text files (see
  [`data.table::setDTthreads()`](https://rdrr.io/pkg/data.table/man/openmp-utils.html)).

When several tidypopgen calls run at the same time (in several R
processes, or with e.g.
[`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html)),
give each of them an `n_cores` (or set `tidypopgen_cores()` in each
process) such that the total does not exceed the cores available.

## See also

[`bigstatsr::nb_cores()`](https://rdrr.io/pkg/bigparallelr/man/nb_cores.html),
[`parallelly::availableCores()`](https://parallelly.futureverse.org/reference/availableCores.html)

## Examples

``` r
# the default number of cores
tidypopgen_cores()
#> [1] 3
# use 2 cores, then go back to the default
old <- tidypopgen_cores(2)
tidypopgen_cores()
#> [1] 2
tidypopgen_cores(old)
```
