# Thread management: n_cores, OpenMP, the BLAS

How tidypopgen decides how many cores a call uses, and how that was checked.
tidypopgen runs in parallel in three ways: its own OpenMP kernels (every
`#pragma omp parallel` in `src/` takes `num_threads(ncores)` from R), the
functions of bigstatsr and bigsnpr (OpenMP, or PSOCK workers), and the BLAS
that R links for matrix algebra (OpenBLAS, MKL, Accelerate), which has its
own thread pool; a few dependencies add their own threads (xgboost, LEA,
admixtools, data.table). The argument `n_cores` of every parallel function
sets them; its default is `tidypopgen_cores()` (`R/tidypopgen_cores.R`, also
the user-facing help), and it is checked by `check_n_cores()`
(`R/gt_helper_functions.R`). The measurement scripts are in
`dev_notes/thread_management/`. Branch `thread_management` (from `dev` at
`d72ba056`, after #253), 29 November 2026.

## Design decisions

| decision | alternatives considered | why | date | decided by |
|---|---|---|---|---|
| Every exported function with `n_cores` checks it first (`check_n_cores()`): a whole number >= 1, or `0` for all the available cores (`parallelly::availableCores()`: affinity, cgroups, Slurm, `mc.cores`, `R CMD check`'s 2); more than `bigstatsr.ncores.max` is an error | no check (0 reached `num_threads(0)`, i.e. all the cores of the machine; a negative value broke); a check at each C++ entry | one place, before C++, bigstatsr and the BLAS | 2026-11-29 | Andrea (0 = all), Claude |
| A session setting, `tidypopgen_cores(n)` (option `tidypopgen.n_cores`), read by every default (`n_cores = tidypopgen_cores()`); unset, `bigstatsr::nb_cores()` | `options()` only, with `getOption(..., nb_cores())` as every default (long usage lines); none (`options(mc.cores)` lowers `nb_cores()` to k - 1 and misses the default-1 functions) | one call sets every function, the BLAS included (through the cap) | 2026-11-29 | Andrea |
| The default stays `bigstatsr::nb_cores()` (all physical cores with hyperthreading, all minus one without: 3 of 4 on the laptop, 23 of 24 on manica01) | all available cores (one more thread; but a statically scheduled kernel waits for a thread that shares its core with other work) | Andrea kept bigstatsr's rule; `0` asks for all | 2026-11-29 | Andrea |
| `n_cores` caps the BLAS (min(n_cores, its threads), restored on exit: `local_blas_threads()`) during `gt_pca("partial")`, `pairwise_grm("plink")`, `predict.gt_pca()`, `gt_pcadapt()`, `gt_dapc()` and the random SVD's process | leave the BLAS to the user (bigstatsr's choice: `assert_cores()` refuses two levels) | since #253, `engine = "auto"` uses the BLAS whenever it is optimised, so `n_cores` limited little of the PCA (2.7 cores at `n_cores = 1`); side-by-side calls oversubscribed | 2026-11-29 | Andrea (pcadapt, DAPC, random SVD added by Claude, same rule) |
| `n_cores` added to the ten functions that ran on `nb_cores()` without it | document only | control, not speed (they used 2.5-2.8 of the 3 default cores) | 2026-11-29 | Andrea |
| The functions that defaulted to 1 move to `tidypopgen_cores()`: readers, LD clumping and pruning, both imputations, `gt_pca_randomSVD()`, `gt_pca_autoSVD()`, `gt_pcadapt()`, `predict.gt_pca()` | keep 1 | 1.2-2.3x faster on 3 cores (Numbers) | 2026-11-29 | Andrea |
| `gt_admixture()`, `gt_extract_f2()` and `gt_snmf()` (new `n_cores`, LEA's `CPU`) stay at 1 | `tidypopgen_cores()` | ADMIXTURE `-j3` 0.75x, f2 1.02x on the test data; sNMF not measured (LEA's default) | 2026-11-29 | Andrea |
| OADP projection on one process | `n_cores` PSOCK workers (bigsnpr's `OADP_proj()`) | the workers took 3.6 s for a 0.4 s projection (800 individuals) | 2026-11-29 | Andrea |
| xgboost (3.x, through bigsnpr) gets OpenMP's default threads set to `n_cores` during `gt_impute_xgboost()` (`local_omp_threads()`, RhpcBLASctl to Imports) | leave it | it used 2.7 cores at `n_cores = 1` for ~4% speed (its predictions ignore the `nthread` bigsnpr gives) | 2026-11-29 | Claude (bug) |
| bigstatsr's two-levels check stays on for products given by the user on 3 cores or more | off whenever `n_cores > 1` | the user's products run in PSOCK workers, each with a BLAS on its default threads | 2026-11-29 | Andrea |
| Eigen never starts threads of its own (`-DEIGEN_DONT_PARALLELIZE`) | `Eigen::setNbThreads(1)` | done in #253 (C++ review): with `n_cores = 1`, Eigen ran its products on 2.5-2.8 of 4 cores | 2026-11-28 | #253 |

## How it works

- **Where threads come from.**
  - OpenMP: each region in `src/` uses the `ncores` passed from R; no BLAS
    call runs inside a region; the BLAS loops decode blocks on one thread
    (`gt_grm_plink.cpp`, `gt_pca_project.cpp`, see `gt_pca.md`); nested
    regions (`sfs_cpp.cpp`) never exceed `ncores`.
  - bigstatsr/bigsnpr: OpenMP with the `ncores` given;
    `big_randomSVD()` with a user product function (n_cores - 1 workers),
    `snp_autoSVD()` (n_cores - 1 workers: `n_cores = 2` gives it no
    parallelism), and admixtools' `afs_to_f2()` (forks) start processes.
  - The BLAS: its own pool (all cores by default), capped by
    `local_blas_threads()` where tidypopgen uses it; set through
    bigparallelr's wrappers of RhpcBLASctl (OpenBLAS, MKL, FlexiBLAS; not
    Apple Accelerate, not R's reference BLAS, which has one thread).
  - OpenMP's default threads (`omp_get_max_threads()`), used by code that
    gives no thread count (xgboost 3): capped by `local_omp_threads()` in
    `gt_impute_xgboost()`; tidypopgen's own regions always give theirs.
  - `data.table::fread()` (`.bim`, `.fam`, sidecars) uses its own threads.
- **No two levels at once.** Groups, windows, chromosomes, bootstraps and
  jackknife blocks run one after another, each in parallel inside; no
  bigstatsr worker runs the BLAS with the default arguments.
- **`n_cores` resolution.** Default `tidypopgen_cores()`: the option
  `tidypopgen.n_cores` if set (0 resolved when used), else `nb_cores()`;
  then `check_n_cores()` at the entry of each exported function (72 of them
  plus the ten new ones) gives an integer >= 1 to everything below.
- **Tests.** `tests/testthat/setup.R` sets option `mc.cores = 2` (so
  `nb_cores()` is 1 and `n_cores = 0` is 2) and limits the BLAS, OpenMP and
  data.table to 2 threads (CRAN allows 2); `test_tidypopgen_cores.R` (the
  setting and the defaults), the BLAS cap (`test_gt_pca.R`, with mocked
  `grm_plink()`/`pca_project()`), xgboost's OpenMP default
  (`test_gt_impute_xgboost.R`), LEA's `CPU` (`test_gt_snmf.R`), the
  two-levels check (`test_gt_pca.R`), and 1 vs 2 cores in each family of
  the ten functions.

## Numbers

### Cores used per call, before (dev `d72ba056`)

laptopX1 (i7-10510U, 4 cores, no SMT), 29 Nov 2026, -O2 install, OpenBLAS
(pthreads, 4 threads by default), `nb_cores()` = 3; simulated data of
`prepare_data.R` (800 diploids in 4 populations, 150,000 loci, 5% missing
genotypes where needed). CPU time of the process tree (cgroup `cpu.stat`)
divided by the elapsed time, over calls repeated for at least 2 s.

| function (case) | n_cores = 1 | 2 | default (3) | no n_cores (nb_cores = 3) |
|---|---|---|---|---|
| loci_alt_freq_grouped | 0.99 | 1.61 | 1.98 | – |
| indiv_inbreeding | – | – | – | 2.8 |
| pairwise_grm_wg17 | 1 | 1.95 | 2.91 | – |
| pairwise_grm_plink | 2.98 | 3.45 | 3.43 | – |
| pop_fst | – | – | – | 2.81 |
| pairwise_pop_fst | 1 | 1.89 | 2.54 | – |
| nwise_pop_pbs | – | – | – | 1.22 |
| windows_pairwise_pop_fst | – | – | – | 2.61 |
| windows_nwise_pop_pbs | – | – | – | 2.65 |
| windows_pop_tajimas_d | – | – | – | 2.54 |
| jackknife_pairwise_pop_fst | – | – | – | 2.66 |
| jackknife_nwise_pop_pbs | – | – | – | 2.62 |
| jackknife_pop_tajimas_d | – | – | – | 2.6 |
| windows_indiv_roh | 1.03 | 1.95 | 2.87 | – |
| qc_report_indiv | – | – | – | 2.61 |
| qc_report_loci | 0.99 | 1.92 | 2.8 | – |
| gt_pca_blas | 2.66 | 3.2 | 3.45 | – |
| gt_pca_internal | 1.06 | 2 | 2.91 | – |
| gt_pca_random | 1 | 1.84 | 2.8 | – |
| gt_pca_autoSVD | 1 | 1 | 1 | – |
| loci_alt_freq | 1.01 | 1.96 | 2.7 | – |
| loci_missingness | 1.01 | 1.8 | 2.48 | – |
| loci_hwe | 1 | 1.87 | 2.76 | – |
| loci_pi | 1 | 1.92 | 2.85 | – |
| indiv_het_obs | 1 | 1.99 | 2.99 | – |
| indiv_missingness | 1 | 1.89 | 1.67 | – |
| pairwise_ibs | 1 | 1.66 | 1.93 | – |
| pairwise_king | 1 | 1.95 | 2.81 | – |
| pairwise_allele_sharing | 1 | 1.95 | 2.92 | – |
| pairwise_dist | 0.68 | 1.26 | 1.51 | – |
| pop_het_obs | 1.06 | 2.12 | 3 | – |
| pop_het_exp | 1.01 | 1.94 | 3.01 | – |
| pop_fis | 1 | 1.91 | 2.97 | – |
| pop_fis_wg17 | 1 | 1.89 | 2.65 | – |
| pop_global_stats | 1 | 1.94 | 3 | – |
| pop_tajimas_d | 1.01 | 1.92 | 2.82 | – |
| gt_dapc | 1.24 | 2.14 | 2.72 | – |

### Speed of the functions that defaulted to 1 (dev `d72ba056`)

Same machine and data (VCFs and backing files on the internal SSD; the
SVD-based cases on the first 30,000 loci; `gt_impute_xgboost()` on 300 loci;
ADMIXTURE on 20,000 loci, K = 3); n_cores 1 vs 3, medians of 3 runs in the
order A B B A A B, each in its own process; laptop, indicative.

| function (case) | 1 core: s (range) | cores used | 3 cores: s (range) | cores used | speed-up |
|---|---|---|---|---|---|
| loci_ld_clump | 3.87 (3.79-4.16) | 1.0 | 1.70 (1.69-1.93) | 3.0 | 2.27 |
| gt_impute_simple | 1.47 (1.39-1.51) | 1.0 | 0.72 (0.50-1.48) | 2.1 | 2.04 |
| gt_pca_randomSVD | 30.73 (30.62-31.68) | 1.0 | 17.07 (16.94-17.20) | 2.9 | 1.80 |
| gt_concat_vcfs | 3.88 (3.45-4.33) | 1.0 | 2.15 (2.09-2.23) | 2.5 | 1.80 |
| gt_pcadapt | 0.73 (0.73-0.77) | 1.6 | 0.41 (0.40-0.45) | 3.1 | 1.78 |
| gt_merge_vcfs | 3.11 (2.92-3.64) | 1.0 | 1.82 (1.79-2.52) | 2.4 | 1.71 |
| gen_tibble_vcf_gz | 2.81 (2.77-2.83) | 1.0 | 1.73 (1.59-1.75) | 2.4 | 1.63 |
| gen_tibble_vcf | 2.21 (2.04-2.26) | 1.0 | 1.49 (1.48-1.61) | 2.2 | 1.48 |
| gt_pca_autoSVD | 72.93 (71.53-78.53) | 1.0 | 54.03 (51.58-56.38) | 2.0 | 1.35 |
| gt_impute_xgboost | 9.60 (9.40-9.88) | 2.7 | 7.75 (7.62-7.86) | 2.7 | 1.24 |
| loci_ld_prune | 0.97 (0.97-0.97) | 1.0 | 0.82 (0.80-0.82) | 1.8 | 1.18 |
| predict_least_squares | 1.01 (0.92-1.21) | 3.1 | 0.94 (0.93-1.09) | 3.1 | 1.07 |
| predict_simple | 0.76 (0.64-1.42) | 3.2 | 0.74 (0.66-0.75) | 3.2 | 1.03 |
| gt_extract_f2 | 0.57 (0.56-0.57) | 1.0 | 0.56 (0.56-0.56) | 1.1 | 1.02 |
| gen_tibble_bed | 2.11 (2.10-2.16) | 0.8 | 2.13 (2.12-2.19) | 0.8 | 0.99 |
| gt_admixture | 67.67 (67.02-68.76) | 1.0 | 90.08 (87.55-101.87) | 2.8 | 0.75 |
| predict_oadp | 0.43 (0.42-0.45) | 2.2 | 3.55 (3.48-3.60) | 2.9 | 0.12 |

### Cores used per call, after (branch `41430ff6`)

Same machine and data, -O2 install of `41430ff6` (the package code of
`bdaf0690`); the SVD-based cases, OADP, xgboost, ADMIXTURE and f2 on the
first 30,000 loci (one call each, no untimed call first); readers on the
SSD. `default` is now `tidypopgen_cores()` (3) for every function except
`gt_admixture()` and `gt_extract_f2()` (1). With `n_cores = 1` every
function uses at most 1.06 cores (before: `pairwise_grm("plink")` 2.98,
`gt_pca(engine = "blas")` 2.66, `predict()` 3.1, OADP 2.2,
`gt_impute_xgboost()` 2.7, `gt_pcadapt()` 1.6, `gt_dapc()` 1.24), and none
exceeds its `n_cores`.

| function (case) | n_cores = 1 | 2 | default (3) |
|---|---|---|---|
| loci_alt_freq | 1 | 1.96 | 2.7 |
| loci_alt_freq_grouped | 0.99 | 1.63 | 2.08 |
| loci_missingness | 1.01 | 1.87 | 2.69 |
| loci_hwe | 1.01 | 1.62 | 2.1 |
| loci_pi | 1.01 | 1.96 | 3.05 |
| loci_ld_clump | 1 | 1.88 | 2.96 |
| loci_ld_prune | 1 | 1.48 | 1.84 |
| indiv_het_obs | 1 | 1.99 | 3.02 |
| indiv_missingness | 1.01 | 1.99 | 2.97 |
| indiv_inbreeding | 0.98 | 1.95 | 2.83 |
| pairwise_ibs | 0.99 | 1.67 | 1.96 |
| pairwise_king | 0.99 | 1.95 | 2.87 |
| pairwise_allele_sharing | 1 | 1.92 | 2.67 |
| pairwise_grm_wg17 | 1 | 1.95 | 2.92 |
| pairwise_grm_plink | 1 | 2.02 | 2.97 |
| pairwise_dist | 0.69 | 1.27 | 1.64 |
| pop_het_obs | 1.01 | 1.95 | 3 |
| pop_het_exp | 1.01 | 2 | 2.97 |
| pop_fis | 1.01 | 1.95 | 3.02 |
| pop_fis_wg17 | 1 | 1.92 | 2.81 |
| pop_fst | 1 | 1.92 | 2.82 |
| pop_global_stats | 1.01 | 2 | 3 |
| pairwise_pop_fst | 1.01 | 1.94 | 3.03 |
| nwise_pop_pbs | 1 | 1.14 | 1.24 |
| pop_tajimas_d | 1.01 | 1.94 | 2.95 |
| windows_pairwise_pop_fst | 1.01 | 1.9 | 2.65 |
| windows_nwise_pop_pbs | 1.01 | 1.86 | 2.73 |
| windows_pop_tajimas_d | 1 | 1.86 | 2.48 |
| jackknife_pairwise_pop_fst | 1.06 | 2.01 | 2.72 |
| jackknife_nwise_pop_pbs | 1.05 | 2.02 | 2.74 |
| jackknife_pop_tajimas_d | 1.01 | 1.82 | 2.62 |
| windows_indiv_roh | 1.03 | 2.03 | 2.97 |
| qc_report_indiv | 0.99 | 1.91 | 2.67 |
| qc_report_loci | 1.01 | 1.96 | 2.94 |
| gt_pca_blas | 1 | 1.99 | 2.84 |
| gt_pca_internal | 1 | 1.97 | 2.9 |
| predict_least_squares | 1 | 1.77 | 2.49 |
| predict_simple | 1 | 1.84 | 2.61 |
| gt_dapc | 1 | 1.91 | 2.29 |
| gt_impute_simple | 0.98 | 1.99 | 2.95 |
| gen_tibble_bed | 0.6 | 0.74 | 0.82 |
| gen_tibble_vcf | 0.82 | 1.56 | 2.3 |
| gen_tibble_vcf_gz | 0.95 | 1.8 | 2.48 |
| gt_merge_vcfs | 1 | 1.53 | 2.12 |
| gt_concat_vcfs | 1 | 1.88 | 2.3 |
| gt_pca_random | 0.98 | 1.91 | 2.86 |
| gt_pca_autoSVD | 1.01 | 1.01 | 1.94 |
| gt_pca_randomSVD | 1 | 1.89 | 2.86 |
| gt_pcadapt | 1 | 2.1 | 2.94 |
| predict_oadp | 1 | 1.47 | 1.84 |
| gt_impute_xgboost | 1 | 1.83 | 2.64 |
| gt_admixture | 1.02 | 1.97 | 1.02 |
| gt_extract_f2 | 0.99 | 1.04 | 1 |

To reproduce (laptop, -O2 installs into separate libraries, see the
scripts' headers): `Rscript prepare_data.R <lib> <data>`,
`Rscript prepare_vcf.R <lib> <data> <SSD folder>`,
`run_threads.sh <lib> <data> <out.csv> [cases]`,
`run_speed.sh <lib> <data> <out.csv> 1 3 <cases>`.

## Open questions

- ADMIXTURE was slower with `-j3` on 800 x 20,000 loci (K = 3): is it faster
  on larger data (e.g. HGDP650, 100k+ loci), and should `gt_admixture()`
  then default to `tidypopgen_cores()`? A desktop run would settle it.
- `gen_tibble()` of a `.bed` gained nothing from 3 cores here (2.1 s, of
  which the parallel decoding is a small part); on the baboon data (166M
  loci) the parallel reader helped (43.7 -> 28.3 s on 8 cores).
- `gt_extract_f2()`: admixtools forks `n_cores` workers and leaves its
  doParallel backend registered for the session; it was not faster here.
- Re-measure the speed table on manica01 (P-cores) for numbers worth
  quoting.
