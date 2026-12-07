# PCA with missing genotypes: `gt_pca()` and `predict()`

`gt_pca()` (branch `pca_missing`; first written as `gt_pca_grm()`, commit
`a665a5ea`, renamed in `35114d3c`) is the single PCA function of tidypopgen.
`method = "partial"` (the default) computes a PCA from a `gen_tibble` with
missing genotypes, without imputation, as `plink --pca` (PLINK 1.9) does.
`method = "random"` is the randomised SVD of the old
`gt_pca_randomSVD()`, for very large numbers of individuals, and needs
complete or imputed genotypes. `gt_pca_partialSVD()` and
`gt_pca_randomSVD()` are soft-deprecated (lifecycle); `gt_pca_autoSVD()`
stays, as bigsnpr's LD-aware algorithm. It was written for NORNE (ancient
DNA, up to 95% missing calls per individual), whose paper attributes its
robustness to missingness to PLINK's estimator.
`pairwise_grm(method = "plink")` returns the same matrix. `predict()`
projects new individuals, with missing genotypes, by least squares (the
default) or as PLINK does.

## The estimator

PLINK 1.9's variance-standardised relationship matrix (`--make-rel`):
`G_ij = sum_l z_il z_jl / n_ij`, with `z = (g - 2p) / sqrt(2p(1 - p))` for
valid genotypes and 0 for missing ones, and `n_ij` the number of loci valid
in both individuals. Checked against PLINK v1.9.0 (27 Sep 2026, conda env
`plink19` on laptopX1):

- `--make-rel square` is reproduced to 5e-6 (PLINK writes 6 digits), with up
  to 97% missing genotypes;
- monomorphic loci count in `n_ij` but add nothing to the sum (PLINK warns);
- pairs with no shared locus are `nan` in PLINK, and `--pca` then returns
  zero eigenvalues: `gt_pca()` stops with an error instead;
- `--pca` eigenvectors are reproduced to 5e-7 and eigenvalues to 2e-6.

Imputation is not equivalent: on 400 simulated individuals with 0-80%
missing genotypes, NORNE on imputed PCs (mode, rounded mean, random) split
populations by missingness (10-12 communities instead of 6-8), while PLINK's
estimator gave errors independent of an individual's missingness (see
`rnorne/dev_notes/pca_missing.md`).

## How it works

1. Alternate allele frequencies with `loci_alt_freq()`.
2. Denominator first (since 29 Nov 2026, branch `grm_single_precision`): the
   missing genotypes are counted in one parallel pass; if there are any,
   `pw_bitpacked_counts<PwValid>` (popcount of the valid planes) counts the
   loci genotyped in both individuals, and the pairs with none (attribute
   `n_empty`). `gt_pca()` passes `stop_empty = TRUE`: with such pairs,
   `grm_plink_cpp()` returns a 0 x 0 matrix at once and `gt_pca()` stops
   with its error, before the products (on the full AADR, after about 90 s
   rather than 825 s); `pairwise_grm()` keeps them as `NaN`.
3. Numerator: blocks of loci are decoded into standardised values and
   `G += Z Z^T` is accumulated (lower triangle), with one of three engines
   (`engine` argument, `src/gt_grm_plink.cpp`):
   - `"blas"`: `dsyrk` from the BLAS that R uses, in double precision, on
     the BLAS's own threads; blocks decoded into doubles on one thread (an
     OpenMP fill between BLAS calls left OpenMP threads spinning against
     OpenBLAS's);
   - `"blas_single"` (29 Nov 2026): OpenBLAS's `sgemm`, looked up at run time
     (`dladdr()` on R's `dsyrk`, `dlopen(RTLD_NOLOAD)`, `dlsym()`) in the
     library that provides R's `dsyrk`, only for OpenBLAS 0.3.10 or later in
     a build for threads (`openblas_get_config()`,
     `openblas_get_parallel()` 1 or 2); not on Windows. Single precision for
     sub-blocks of 1,024 loci, added to the double accumulator, over tiles
     of the lower triangle (256 columns x 256 rows, or 128 rows when that
     gives fewer than 64 tiles: a function of n only), shared among the
     package's OpenMP threads (dynamic schedule; at most OpenBLAS's
     MAX_THREADS at once), each calling `sgemm` on one thread into its own
     buffer and adding it to `G`; OpenBLAS's threads
     are set to one meanwhile (`GrmBlasThreads`, restored afterwards, also
     after an interrupt), as OpenBLAS advises for programs that call it from
     several threads;
   - `"internal"`: Eigen's matrix products (RcppEigen, LinkingTo), in
     single precision for sub-blocks of 1,024 loci, added to the double
     accumulator; OpenMP over panels of 256 columns, each product on its
     own thread (Eigen's own threads are off: `-DEIGEN_DONT_PARALLELIZE` in
     `src/Makevars`; until 28 Nov 2026, with `n_cores = 1`, Eigen ran each
     product on threads of its own, and the GRM differed from that of more
     cores; its thread count is shared by every package in the process, so
     a call to `Eigen::setNbThreads()` elsewhere could change it).
   With the two single-precision engines, the blocks are decoded in
   parallel straight into floats (since 29 Nov 2026), and the GRM is the
   same whatever `n_cores`.
   `"auto"` uses `"blas_single"` when it is available
   (`grm_blas_single_available()`), otherwise `"blas"` when R's BLAS is a
   known optimised library (`blas_is_optimised()` on
   `extSoftVersion()[["BLAS"]]`, symbolic links resolved), and `"internal"`
   otherwise (until 28 Nov 2026 it timed `"blas"` and `"internal"` on a
   512 x 512 product once per session and kept the faster). The default of
   `engine` is the option `tidypopgen.grm_engine`, or `"auto"`;
   `pairwise_grm(method = "plink")` takes the same argument, and `gt_pca()`
   returns the engine used as `engine`.
4. Top-k eigenvectors with `RSpectra::eigs_sym(which = "LA")` (the matrix can
   have negative eigenvalues with missing data); full `eigen()` if
   `k > n / 4`.
5. Loadings `v = Z^T u / d` in a second pass, so that the object works with
   `predict()`, `augment_loci()` and the loadings plots
   (`grm_loadings_cpp()`): OpenMP on `n_cores` threads over tasks of 256
   loci (counted from the first locus), each decoded into the thread's own
   buffer and multiplied by `u` with Eigen in double precision, whatever the
   engine, so that the loadings are the same whatever `n_cores`,
   `block_size` and the engine. Until 28 Nov 2026 the blocks were decoded on
   one thread and multiplied with the engine of the GRM, and `n_cores` was
   ignored.

A custom `fun_scaling` (as in `gt_pca_partialSVD()`) gives the centre and
scale instead of step 1; it is called on the FBM, so a function that reads
the genotypes needs complete or imputed ones (`gt_pca()` says so when it
fails), but one that returns fixed values works with missing genotypes (the
PLINK projection test uses this to standardise with PLINK's frequencies).

## Projection: `predict()`

`pca_project_cpp()` (`src/gt_pca_project.cpp`, commit `26584148`) makes one
pass over the loci of the new individuals, in blocks: it decodes the
standardised genotypes `Z` (missing as 0) and the indicators of missing
genotypes `M`, and accumulates `XV += Z V` and `Miss += M W`, with `W` the
products of the loadings of each locus (`K(K+1)/2` columns), as matrix
products with the BLAS or Eigen, as chosen by `grm_use_blas("auto")`
(`predict()` has no `engine` argument: the BLAS when R's BLAS is an
optimised library, Eigen otherwise). It also returns the row sums of
squares (for OADP) and the number of missing genotypes of each individual.
The methods (`project_method`):

- `"least_squares"` (default since `bcb3fb12`, with `lsq_pcs` = all the
  components): for each individual, `solve(crossprod(V) - Miss_i, XV_i)`,
  the least squares fit on the loci it has (smartpca's `lsqproject`).
  Individuals genotyped at fewer loci than components, or with a nearly
  singular system (`solve(tol = 1e-10)`), get `NA` with a warning: the
  difference `crossprod(V) - Miss_i` can look invertible when it is not.
- `"plink"` (`cb8b5af4`): `XV_i` divided by the proportion of loci genotyped.
- `"simple"`: `XV`; `"OADP"`: bigsnpr's `OADP_proj()` on `XV`.
- `"none"`: `bigstatsr::big_prodMat()` (complete or imputed genotypes only).

PLINK 1.9's projection (individuals outside `--pca-cluster-names` or
`--pca-clusters`), read in its source (`plink_calc.c`) and checked against
its output: with `v` the unit eigenvectors and `lambda` the eigenvalues of
the reference GRM, `w = Z_ref^T v / sqrt(lambda)` and
`PC_j = (z_j . w) / (sqrt(lambda) (M - m_j))`, with `M` the number of loci and
`m_j` those missing in individual j. In tidypopgen's units this is the
simple projection divided by the proportion of loci genotyped, and PLINK's
`.eigenvec` values are our scores divided by `d`. PLINK standardises with
the frequencies of all the individuals in its run, reference and projected,
and refuses monomorphic loci with `--pca-cluster-names` (the fixture uses
`--mac 1`). With those frequencies (a fixed `fun_scaling`), `"plink"` matches
PLINK to 5e-7 (`data-raw/validate/create_plink_pca_test_data.R`, test
"predict(project_method = 'plink') matches PLINK 1.9").

## Decisions (17 Nov 2026, Claude, with Andrea)

- **Name and scope** (Andrea): first `gt_pca_grm()`, with the relationship
  matrix also available from `pairwise_grm(method = "plink")`; then a
  single `gt_pca()` with `method = "partial"` (PLINK's estimator, no
  imputation) and `"random"` (randomised SVD, an error without complete or
  imputed genotypes: Claude suggested an error rather than Andrea's
  warning, since the method cannot run), deprecating `gt_pca_partialSVD()`
  and `gt_pca_randomSVD()`, which give the same results as `gt_pca()` on
  imputed data.
- **Projection default** (Andrea, after the simulation below):
  `"least_squares"` on all components for every projection, with or
  without missing genotypes, made fast by the blocked kernel; `"plink"` as
  the option that reproduces PLINK. Least squares fits each individual on
  the loadings of the loci it has, so it also corrects when those loci are
  not representative (another SNP panel, missingness that depends on
  frequency, few loci); `"plink"` assumes they are.
- **Two engines** (Andrea asked for speed with and without OpenBLAS): with
  an optimised BLAS, `dsyrk` runs near the CPU's peak (~90-120 GFLOPS on the
  laptop); R's reference BLAS (default on Windows and CRAN macOS builds)
  runs at ~1.8 GFLOPS. Eigen's portable SSE2 kernels give 43 GFLOPS in
  double and 82 in single precision.
  (28 Nov 2026, Andrea, after the C++ code review: `"auto"` no longer times
  the two engines, which agree only to about 1e-7, so that with close speeds
  its choice, and the last digits of the PCA, could change between sessions;
  it uses the BLAS when R's BLAS is a known optimised library (OpenBLAS,
  MKL, Accelerate/vecLib, BLIS, ATLAS, ArmPL, AOCL, FlexiBLAS) and the
  internal engine otherwise, so that the choice depends only on the
  installation.)
- **Single precision only in the internal engine**: R's BLAS interface and
  reference BLAS have no `ssyrk`, so a single-precision BLAS path is not
  portable. Eigen's float products over at most 1,024 loci, summed in
  double, keep the GRM within ~1e-7 (relative) and PLINK's eigenvectors
  within 5.3e-7.
- **Serial block fill**: an OpenMP fill between BLAS calls left OpenMP
  threads spinning against OpenBLAS's (49% of cycles in `libgomp` with 1,000
  individuals); filling on one thread halved the time for that case.
- **Block size** ~128 MB (1,024-16,384 loci): fewer switches between the
  fill and the BLAS, and more efficient products.
- **Tried and dropped**: a tiled (cache-blocked) popcount kernel for many
  individuals: as fast as the existing kernel once built at -O2 (it only
  helped an -O0 build). AVX2/FMA compilation of the Eigen kernel: needs
  non-portable flags (a CRAN NOTE) and run-time dispatch; not done.

## Analyses that need complete genotypes (18 Nov 2026, laptop)

(The commits cited in this section and the next were on `pca_missing_checks`,
squash-merged into `pca_missing` as `e4b5a46a` (#232); their hashes are only
in the local branch `pca_missing_checks` on laptopX1.)

CodeRabbit (PR #231) found that the `gt_pcadapt()` example ran pcadapt on
the scores of a PCA with missing genotypes. That PCA was `"partial"`, which
uses imputed genotypes only if the `gen_tibble` is set to use them.

### Inventory

- **Need a PCA of complete or imputed genotypes:** none, since later on 18
  Nov (see "DAPC and pcadapt with missing genotypes"). Until then,
  `gt_pcadapt()` and `gt_dapc()` (also through a `gt_cluster_pca`, which
  keeps the attributes of its PCA) stopped with `stopifnot_complete_pca()`,
  now removed.
- **Need complete or imputed raw genotypes:** all of these switch to the
  imputed genotypes when they exist.

  | Function | Engine | Check |
  |---|---|---|
  | `loci_ld_clump()` (until 19 Nov: it now handles missing genotypes, see `ld_missing.md`) | `snp_clumping` | sampled, `stopifnot_no_missing()` |
  | `gt_pcadapt()` (its `x`) | `snp_pcadapt` | sampled |
  | `gt_pca(method = "random")`, `gt_pca_randomSVD()` | `big_randomSVD` | sampled, then exact through the scaling (`scaling_lookup()`) for scalings that depend on the genotypes (the default) |
  | `gt_pca_partialSVD()` | `big_SVD` | the same |
  | `gt_pca_autoSVD()` | `snp_autoSVD` | the same |
  | `gt_pca(fun_scaling = <fn>)` | the custom scaling | exact (NA in the scaling) |
  | `predict(project_method = "none")` | `big_prodMat` | exact (NA in the product) |

- **Handle missing genotypes themselves** (no change): the `pairwise_*()`,
  `indiv_*()`, `loci_*()`, `pop_*()`, `windows_*()` and `jackknife_*()`
  functions, `gt_pca(method = "partial")`, the ROH functions, and
  `gt_admixture()`, `gt_snmf()` and `gt_extract_f2()` (through the external
  tools). Since 19 Nov, also `gt_dapc()`, `gt_pcadapt()` (see below),
  `loci_ld_clump()` and the new `loci_ld_prune()` (see `ld_missing.md`).

### What was wrong with bigsnpr's check

- **A small sample of the whole matrix.** bigstatsr's `assert_noNA()`
  (through `check_args()`) samples 5 runs of 101 genotypes, about 5 loci,
  from the **whole backing matrix**, not from `ind.row`/`ind.col`. A
  `gen_tibble` filtered to the 133 complete loci of `example-missing.bed`
  always failed `loci_ld_clump()` and `gt_pca_partialSVD()` with "You can't
  have missing values". This is what the old TODO in `test_gt_pca.R` was
  about ("missing values are detected even when excluded"), worked around
  with `gt_update_backingfile()`.
- **Hangs in parallel.** With `n_cores > 1`, `big_randomSVD()` computes the
  scaling and the products in PSOCK workers, which do not inherit the
  session's options, and its main task waits on the workers in a busy loop.
  When a worker fails (on that false check, on an `NA` scale, or after
  another worker found a zero scale), the SVD waits forever. tidypopgen
  1.0.0.9010 hung like this on the filtered data with 2 cores.
- **Silent wrong results** when the check misses missing genotypes (shown
  with the check turned off): `snp_clumping()` kept 392 of 500 loci, against
  35 after imputation, and `snp_pcadapt()` gave statistics with no `NA`.
  (Correction, later on 18 Nov: bigsnpr's `multLinReg` skips missing
  genotypes, so those pcadapt statistics were computed on the individuals
  genotyped at each locus, as in the pcadapt package: not wrong, only
  different from those of imputed genotypes.)

### Decisions (Andrea, 18 Nov 2026)

- **Attributes** `imputed` and `missing` on `gt_pca` objects, rather than one
  character attribute. `missing` comes for free from the count of missing
  genotypes in `grm_plink_cpp()`. PCAs without the attributes (from
  earlier versions) are accepted, since their methods needed complete data.
- **No full pass over the genotypes just to check them** (too expensive).
  - Use a sample, as bigsnpr does, but of the rows and loci in use only:
    all the individuals, at evenly spaced loci, about 1e6 genotypes and at
    least 100 loci. The sample is deterministic, so the seed is untouched.
  - Or reuse a pass that the method makes anyway. The SVDs compute the
    scaling once in the session; `NA` there is an exact check, and the
    workers only look values up, so they can no longer fail.
  - Or count, only after an error, e.g. after a custom scaling fails.
- **bigsnpr's own check is off** (`bigstatsr.check.args = FALSE`, restored
  on exit, and set in the workers by the scaling lookup). Its other
  assertions are of indices, which tidypopgen builds itself, and of the
  number of cores, which is kept (`bigparallelr::assert_cores()` in
  `local_no_bigstatsr_checks()`).
- **Clumping and pcadapt keep only the sampled check** (Andrea). Missing
  genotypes that escape it give silently wrong results, as with bigsnpr
  before; their help pages say so. (For pcadapt, those genotypes are left
  out of the test of their locus; see the correction above.)
- **One wording**: every missing-genotype error comes from
  `stop_missing_genotypes()` ("<fn> needs complete or imputed genotypes, but
  some genotypes are missing: impute them ...").
- **#179** ("You can't have missing values in 'U'" from `snp_pcadapt()`)
  was not about missing genotypes. It was loci with the same genotype in
  every individual (in its anolis test, 27 loci heterozygous in all 138
  individuals), whose statistics are undefined. After that error,
  `gt_pcadapt()` now counts them (one pass, only then) and names them.
- **Vignette a03** imputes the anoles again, and sets the imputed genotypes
  only for the PCA (DAPC needs a complete PCA; ADMIXTURE and sNMF still get
  the missing genotypes). Undone later on 18 Nov, when DAPC came to work on
  the PCA of missing genotypes.

### Verification (18 Nov 2026, laptop)

- **Fix tests:** a separate agent checked that each fix's tests fail on the
  code before it and pass on the fix. Some fail only because an error
  message changed. The agent's review found:
  - a missed `gt_dapc()` caller (`test_vcf_int.R`);
  - scalings that ignore the genotypes;
  - the lost check of `n_cores`.

  All three were fixed in their own commits.
- **Run on the laptop:** the affected test files (`test_gt_pca`,
  `test_loci_ld_clump`, `test_gt_pcadapt`, `test_gt_dapc_and_tidiers`,
  `test_gt_impute_*`, `test_pairwise_grm`, `test_gen_tibble_phased`,
  `test_vcf_int`), the examples of the changed help pages, the a03 vignette
  and `lintr::lint_package()`. The lint gives only "no visible global
  function" notes for internal functions.
- **Left for the desktop** (Andrea, 18 Nov: no big tests on the laptop):
  - the full test suite;
  - all examples;
  - all vignettes;
  - timing `stopifnot_no_missing()` on 1,000 x 300k loci (it should take
    milliseconds).
- **Flaky test, before this branch:** "adjusting roll_size fixes
  gt_pca_autoSVD problem" draws random genotypes without `set.seed()`. It
  failed once with the roll_size error; 0 of 90 seeds reproduced it. It now
  sets a seed (`c6088bf5`).

## DAPC and pcadapt with missing genotypes (18 Nov 2026, laptop)

Andrea asked for a DAPC that works on the PCA of missing genotypes (method
`"partial"`, PLINK's estimator), with particular care for the loadings of
the loci (the loadings plots used to find the loci that contribute most to
differentiation), and to check a suggestion from Copilot (regress each locus
on the scores, over the individuals genotyped at it), then for pcadapt in
the same branch. With complete or imputed genotypes
(`attr(pca, "missing")` is `FALSE`), both functions keep their earlier code
path and give the same results.

### Analysis

Checked numerically in small simulations (inline R): 200 individuals, 4
populations (F_ST 0.03), ~3,000 loci, 40 loci made differentiated in
population 1.

- **DAPC sample space: no change.** The LDA (`MASS::lda`) only uses the
  scores `u d`, which the PCA gives with or without missing genotypes.
- **Locus loadings.** `var.load = V[, 1:n_pca] %*% A` (`A` the LDA
  scaling). With complete data, `V` is exactly the matrix of the least
  squares coefficients of each standardised locus on an intercept and the
  scores `u d` (largest difference 4e-16). The generalisation: regress each
  locus on `[1, (u d)[, 1:n_pca]]` over the individuals genotyped at it,
  giving `B`, and `var.load = B A`. It equals `V A` with complete data.
- **The PCA's loadings are biased with missing genotypes.**
  `v = Z0^T u / d` (missing genotypes as 0) shrinks each locus by the
  fraction of individuals genotyped there, and is distorted when
  missingness differs between groups. LD1 loadings (`n_pca = 3`), against
  those of the complete data:

  | Missingness | Estimator | cor. with complete | shrinkage, most / least missing loci | planted loci in the top 40 (complete: 25) |
  |---|---|---|---|---|
  | per locus, 0-70% | missing as 0 | 0.885 | 0.41 | 18 |
  | | regression | 0.899 | 0.97 | 18 |
  | 70% in pop. 1, 10% in others | missing as 0 | 0.48 | 0.83 | 0 |
  | | regression | 0.66 | 0.99 | 3 |

  With the planted loci 60% missing, and loci ranked by their contribution
  over all LD axes, missing-as-0 found 0 of the 40 in the top 40, the
  regression 12 (complete data: 15). Dividing `v` by the fraction genotyped
  corrects the shrinkage of each locus, but not missingness that depends on
  the population (1 against 9 planted loci).
- **Copilot's suggestion.** Right: PCA of the GRM, then LDA, for the
  individuals; per-locus regression on the individuals genotyped, in place
  of the loadings; the link with pcadapt. To fix: regress the standardised
  genotype `z`, not the raw one (which multiplies the loadings by
  `sqrt(2p(1-p))`); on the scores `u d`, not `u` (which gives `D V`); with
  an intercept (`z` is centred with the frequency of the genotyped
  individuals); on the `n_pca` components of the DAPC; then multiply by
  `A`. Its other suggestion, `g ~ LD1 + LD2 + ...`, estimates a different
  quantity (see below). "Never needs imputed genotypes" is true, but the
  regression needs the genotypes when the DAPC is run, which the `gt_pca`
  object does not keep.
- **pcadapt needs no new kernel.** `snp_pcadapt()` computes, for each locus
  and component, the t-score of a simple regression on the scores over the
  individuals genotyped at that locus (`multLinReg` skips byte code 3), then
  the robust Mahalanobis distance (`dist_ogk`) and genomic control: the
  pcadapt package does the same. Planted loci in the top 40 of the
  statistic (`K = 3`):

  | Missingness | PCA of missing genotypes, bigsnpr's t-scores | same, multiple regression | impute (mode), PCA, pcadapt |
  |---|---|---|---|
  | complete | 18 | 17 | 18 |
  | per individual, 0-80% | 16 | 16 | 12 |
  | 70% in pop. 1, 10% in others | 10 | 8 | 0 |
  | planted loci 60% missing | 4 | 4 | 1 |

### How it works

- `grm_loci_lsq_cpp()` (`src/gt_grm_plink.cpp`, next to
  `grm_loadings_cpp()`): the standardised genotype of a locus takes one value
  per genotype, so `X_O^T z_O` only needs the sums of the regressors over
  the individuals with genotypes 1 and 2 (those with genotype 0 are the
  totals minus the rest), and `X_O^T X_O = X^T X - sum over the missing
  individuals of w_i` (`w_i` the products `x_ia x_ib`, a <= b, whose first
  q entries are `x_i`). Each locus reads its bytes once and accumulates
  these, in parallel over loci (OpenMP), with no BLAS or Eigen products. The
  rows of `W` are padded to an even length and added two at a time with
  `__restrict` pointers, so that GCC emits SSE2 adds at -O2. Each locus then
  solves its q x q system by Cholesky (Eigen `LLT`):
  - `NA` when fewer individuals than coefficients are genotyped (the
    intercept's entry of the system counts them), or when `rcond()` is
    below 1e-10 (the tolerance of `predict()`'s least squares);
  - only the coefficients of the scores are returned (m x `n_pca`, the size
    of `v`).
- `loci_lsq_loadings()` (`R/gt_dapc.R`) checks that `data` has the
  individuals of the PCA (in order) and its loci (`pca_match_loci()`, taken
  out of `predict.gt_pca()`), switches imputed genotypes off, and regresses
  on `u sqrt(n)`, whose columns have the norm of the intercept, so that the
  `rcond()` test is about the individuals genotyped and not about the scale
  of the scores; the coefficients are then rescaled to `u d`.
- `gt_dapc(data = , n_cores = )`: with a PCA of missing genotypes and
  `loadings_by_locus = TRUE`, an error without `data`; `var.contr` leaves out
  `NA` loadings.
- `gt_pcadapt()`: with a PCA of missing genotypes, tests the genotypes the
  PCA used (imputed genotypes off, no sampled check); otherwise as before.
  After any error of `snp_pcadapt()`, `stopifnot_variable_loci()` counts the
  genotypes (`big_counts()`) and names the loci with a single genotype among
  the genotyped individuals or fewer than 3 genotyped (with `k = 1` these
  make `snp_pcadapt()` fail in its genomic control, "invalid 'xmin'
  value").

### Decisions (18 Nov 2026)

- **Regression, not the PCA's loadings, for the DAPC loadings of a PCA of
  missing genotypes** (Claude, from the analysis; Andrea approved the plan).
- **Without `data`: an error** (Andrea, as Claude recommended), rather than
  skipping the locus loadings or falling back on the biased ones.
- **Examples and vignette a03 without imputation** (Andrea). In a03, 44 of
  3,249 anole loci are genotyped in only 1 or 2 of 46 individuals and get
  `NA` loadings, with a warning that the vignette explains (since 19 Nov,
  with `max_missing`: 84 loci, with more than half their genotypes missing,
  get `NA` loadings without a warning).
- **pcadapt in this branch** (Andrea). bigsnpr's simple-regression t-scores
  are kept (Claude): they match the pcadapt package, a multiple regression
  was no better in the simulations, and it would change results on complete
  data.
- **Only the DAPC loadings** (Andrea): the regression on the LD axes is
  recorded below as a possible extra output.
- `stopifnot_complete_pca()` had no caller left and was removed.
- **A minimum of genotyped individuals per locus, as a fraction:
  `max_missing`** (Andrea, 19 Nov 2026, from Claude's options after the
  review). In `gt_dapc()` and `gt_pcadapt()`, loci with more than a fraction
  `max_missing` (default 0.5) of their genotypes missing get `NA` loadings
  or statistics; pcadapt also needs 3 genotyped individuals (its t-scores
  are of simple regressions on each component; `k + 2` at first, `e103fc6b`).
  Alternatives: a count (`min_genotyped = 20`),
  or both. Why a fraction: the noise of a locus's loading, relative to a
  complete locus, grows as sqrt(n / n_genotyped), so which loci dominate
  depends on the fraction genotyped; a count of 20 is too weak on 1,000
  individuals and, below 20 individuals, makes every incomplete locus `NA`.
  On the anolis data (46 individuals), a count of 10 left loci genotyped in
  16-19 at the top of LD1 (11 times the 99th percentile); `max_missing = 0.5`
  gives `NA` to 84 of 3,249 loci, and the top loci are genotyped in 42-46
  (largest loading 1.02 times the 99th percentile); pcadapt's top loci are
  genotyped in 24-46 (largest -log10 p 9.2, against 1,539 before). Commits
  `e5ad3272`, `e7976d6b`, `af55bd5a` on `codereview_missing`.
- **`gt_pcadapt()` tests locus by locus also with a PCA of complete
  genotypes** when `x` has missing genotypes and no imputed ones (Andrea,
  19 Nov 2026; it stopped before), with the same `max_missing` and minimum
  of 3 genotyped individuals (`b335d314`).
- **The randomised SVDs use at most `n_cores` cores** (Andrea, 19 Nov 2026,
  after the CI failure of #231): bigstatsr's parallel SVD runs
  `1 + ncores` processes. `gt_pca(method = "random")` with the default
  products runs the sequential SVD with the products on `n_cores` OpenMP
  threads (one process); with products given by the user, and in
  `gt_pca_autoSVD()`, bigstatsr gets `n_cores - 1` cores (1 below 3). On
  HGDP650 (1,043 individuals, 488,797 complete loci, k = 10, 4 P-cores of
  manica01, 3 runs each, 19 Nov 2026): threads 15.1 s, parallel SVD on
  1 + 4 processes 17.2 s, on 1 + 3 processes 20.9 s; identical singular
  values. Alternative rejected: always `n_cores - 1` (slower, and one core
  with `n_cores = 2`). Commit `70f7f572`. To reproduce: time
  `bigstatsr::big_randomSVD()` on the same data with `ncores = 4`; with
  `ncores = 1` and `fun.prod`/`fun.cprod` wrapping `big_prodVec()` and
  `big_cprodVec()` with `ncores = 4`; and with `ncores = 3`, each pinned to
  4 cores (`taskset -c 0-3`).
- **No minimum for the PCA itself** (Claude, 19 Nov 2026; Andrea asked):
  each pair of individuals is compared over the loci genotyped in both, and
  removing the anolis loci genotyped in fewer than 10, 20 or 30 individuals
  leaves PC1-5 unchanged (|r| >= 0.9999); the PCA's loadings (missing as 0,
  as PLINK) shrink sparse loci rather than inflate them.

### Possible extra output: coefficients on the LD axes

Regressing each locus on the LD scores (`z ~ LD1 + LD2 + ...`) gives, since
the LD scores are uncorrelated, the covariance of the locus with each axis
divided by the variance of the axis: a structure coefficient (correlation
with the axis, up to a constant per axis), not DAPC's discriminant weight.
With complete data and `V`, `A` as above, it is proportional to
`V D^2 A` per axis, against `V A` for `var.load`. In the simulations, the
two rank loci almost alike (correlation ~0.99 of absolute values) but are
not equal, and their scales differ. It could be offered later (e.g.
`tidy(matrix = "structure")`), computed with the same kernel on the LD
scores; for Andrea to decide.

### Tried and dropped

- **Blocks of doubles and matrix products** (the first version of
  `grm_loci_lsq_cpp()`, as in `pca_project_cpp()`): decode `Z` and the
  indicators of missing genotypes `M` for blocks of loci, then `Z^T X` and
  `M^T W` with the BLAS or Eigen. On HGDP650 with 44% missing genotypes it
  took about 8.6 s of `gt_dapc()`'s 10 s: perf showed the single-threaded
  decoding into two n x nb double matrices (16 bytes per genotype), thin
  `dgemm` products, and OpenMP threads spinning during the decoding. Reading
  the bytes directly (above) took 4.3 s, and 3.4 s with paired adds.

## Numbers

### PCA

laptopX1 (i7-10510U, 4 cores, 15 GB), 17 Nov 2026, R 4.6.1, -O2 builds
(checked with `check_build.sh`), PLINK v1.9.0 `--threads 4`, `n_cores = 4`,
k = 10; medians of 3 balanced runs (laptop: indicative only). Simulated data
(4 populations, F = 0.02), complete or with per-individual missing rates
uniform in 0-90% (45% on average).

| Data | PLINK 1.9 | gt_pca, OpenBLAS | gt_pca, reference BLAS (Eigen) | gt_pca_partialSVD, OpenBLAS |
|---|---|---|---|---|
| 4,000 x 100k, missing | 61.6 s | 31.8 s | 39.1 s | (needs imputation) |
| 4,000 x 100k, complete | 45.4 s | 33.4 s* | | 47.6 s |
| 1,000 x 300k, missing | 12.6 s | 7.8 s | | (needs imputation) |
| 1,000 x 300k, complete | 8.3 s | 6.9 s | 12.0 s | 11.0 s |

\* measured before the serial fill and the larger blocks (which gained 10%
at 4,000 individuals and 1.7-1.9x at 1,000).

With the reference BLAS, `gt_pca_partialSVD()` took 195 s on 1,000 x 300k
(one run), and `gt_pca(engine = "blas")` 113 s (one run, before the
serial fill). Profile of the BLAS engine at 4,000 x 100k: 58% `dgemm`
kernel, 12% popcount, 1% fill.

Reproduce: the scripts (`make_data.R`, `run_method.R`, `run_bench.sh`) were
in `/media/andrea/annex/tmp/claude/tidypopgen/bench_grm/` on laptopX1; the
reference BLAS was loaded with
`LD_PRELOAD=/usr/lib/x86_64-linux-gnu/blas/libblas.so.3`. Install each
version with `R CMD INSTALL --preclean` (leftover -O0 objects from
`load_all()` are otherwise reused).

### Projection

Accuracy: the simulated NORNE test data (400 individuals, 8 populations;
rnorne's `norne_sim`), with a PCA (k = 6) of 80 complete reference
individuals, and the other 320 projected with 20, 40, 60 or 80% of their
genotypes missing (random over loci). The truth is the simple projection of
their complete genotypes (for PLINK, its projection of the complete
genotypes); medians by missing rate of the shrinkage (the ratio of the norms
of the projected and true scores) and of the error (the distance between
them, divided by the median norm of the true scores) (17 Nov 2026,
laptopX1; the script was
`/media/andrea/annex/tmp/claude/rnorne/pca_compare/projection/compare_projection.R`):

| Method | Shrinkage, 20 -> 80% missing | Error, 20 -> 80% missing |
|---|---|---|
| simple (and OADP, worse) | 0.80 -> 0.21 | 0.22 -> 0.81 |
| impute (mode), then simple | 0.86 -> 0.62 | 0.19 -> 0.50 |
| least squares | 1.00 -> 1.05 | 0.10 -> 0.43 |
| simple / observed fraction, reference frequencies (`"plink"`) | ~1 | 0.10 -> 0.43 |
| PLINK 1.9 (frequencies of all individuals) | 1.00 -> 1.11 | 0.15 -> 0.59 |

Speed of the blocked kernel (`26584148`): 1,000 individuals x 300,000 loci,
45% missing, projected on 10 PCs (laptopX1, 4 cores, OpenBLAS, -O2, medians
of 3 balanced runs): simple 8.1 -> 3.9 s, least squares 15.3 -> 5.4 s;
outputs identical (relative differences 1e-14).

### DAPC and pcadapt on HGDP650 with missing genotypes

HGDP650 after removing monomorphic loci (1,043 individuals, 643,685 loci,
0.09% missing), with missing genotypes added at random loci with
per-individual rates uniform in 0-0.9 (seed 42), then the loci still
polymorphic: 643,591 loci, 44% missing (0.07-90% per individual). Six
regions as groups (`n_pca` = 5 by default), `gt_pca(k = 10)`,
`gt_pcadapt(k = 5)`, `n_cores = 4`. The old route (the only one before
this branch): `gt_impute_simple(method = "mode")`, `gt_set_imputed()`, then
PCA, DAPC and pcadapt, from an install of `d00d726b`. The new route: the
same on the genotypes with missing values (`gt_dapc(data = )`), from an
install of `f26da1f7`. laptopX1 (4 cores, OpenBLAS, R 4.6.1, -O2 builds
checked with `check_build.sh`), 18 Nov 2026; medians (min-max) of 3
balanced runs, each on a fresh copy of the backing files (imputation
writes into them). Indicative only (laptop).

| Step | old: impute, PCA of imputed | new: PCA of missing genotypes |
|---|---|---|
| imputation | 3.3 s (3.3-4.0) | - |
| PCA | 10.2 s (10.1-11.7) | 14.2 s (12.8-14.8) |
| DAPC | 1.4 s (1.3-1.6) | 5.2 s (5.2-5.6) |
| pcadapt | 5.7 s (5.7-6.5) | 6.6 s (6.3-6.8) |
| total | 20.6 s (20.4-23.7) | 26.2 s (24.6-26.6) |

With the first version of the kernel, the DAPC took 10.1 s (9.5-10.1) and
the new route 29.6 s. After `f26da1f7`, the paired adds (`16445878`) took
the regression alone from 4.28 to 3.35 s (minimum of 3). The DAPC step
alone, re-timed on 19 Nov (same data and laptop, 3 balanced runs; old: an
install of `d00d726b`, imputation and DAPC timed, PCA of the imputed
genotypes in between; new: the checkout at `dd165da5` built at -O2): old
imputation 2.68 s (2.65-2.71) + DAPC 1.21 s (1.20-1.21) = 3.88 s
(3.86-3.91), new DAPC 3.92 s (3.88-3.92): the same. The PCA of
missing genotypes costs about 4 s more than that of complete genotypes
(the count of loci genotyped in both individuals).

Breakdown by operation (19 Nov, same data and laptop, 2 balanced runs per
route, `scripts/breakdown.R`: the internal functions called by `gt_pca()`,
`gt_dapc()` and `gt_pcadapt()`, from the checkout at `a5e07677` built at
-O2; medians (min-max)). The laptop warmed up during the runs (the old
route's GRM took 6.1 s in the first run, 9.0 s in the last), so the
values are indicative; the ranking of the operations is not in doubt.

| Operation | old (imputed) | new (missing genotypes) |
|---|---|---|
| imputation (mode) | 1.6 (1.6-1.6) | - |
| PCA: allele frequencies | 0.10 | 0.14 |
| PCA: GRM (with the count of loci genotyped in both, new only) | 7.5 (6.1-9.0) | 10.4 (8.1-12.7) |
| PCA: eigenvectors (RSpectra, k = 10) | 0.01 | 0.01 |
| PCA: loadings (`grm_loadings_cpp()`) | 1.7 (1.4-2.0) | 1.8 (1.5-2.0) |
| DAPC: locus regression (`grm_loci_lsq_cpp()`) | - | 3.8 (3.4-4.2) |
| DAPC: the rest (LDA, var.load, var.contr) | 1.0 | 0.9 |
| pcadapt: t-scores (bigsnpr's `multLinReg`) | 4.8 (4.2-5.4) | 5.9 (5.8-5.9) |
| pcadapt: robust distance (`bigutilsr::dist_ogk`) | 1.6 (1.4-1.7) | 1.6 (1.6-1.6) |

The largest costs: the GRM (and its count of pairs genotyped, about 2-3 s
of the new route's), pcadapt's t-scores, and the DAPC regression.
`multLinReg` does 3K multiply-adds per genotyped individual per locus;
the accumulation used by `grm_loci_lsq_cpp()` (sums of the scores by
genotype, totals minus the missing ones) would need about K adds per
genotype 1 or 2 and 2K per missing genotype, a candidate if pcadapt needs
to be faster.

Accuracy, against the same analysis (old route) on the original data
(0.09% missing):

| | old: impute, PCA of imputed | new: PCA of missing genotypes |
|---|---|---|
| PC1-4, correlation with the complete data | 0.55, 0.00, 0.03, 0.03 | 1.000 each |
| DAPC assignments as with complete data | 75.6% | 99.4% |
| assignments to the right region (complete: 95.6%) | 73.1% | 95.4% |
| locus contributions, rank correlation (top-1000 overlap) | 0.65 (387) | 0.93 (653) |
| pcadapt scores, rank correlation (top-1000 overlap) | 0.69 (439) | 0.93 (606) |

With imputation, missingness takes over the components after the first.
The new route costs about 25% more time on this data and gives the results
of the complete data; the old one does not. pcadapt takes about half the
time of the PCA, so a faster reimplementation was not considered.

Reproduce: the scripts (`prepare.R`, `mask_dev.R`, `run.R`, `driver.sh`,
`compare.R`, `kernel_only.R`) are in
`/media/andrea/annex/tmp/claude/tidypopgen/bench_dapc/scripts/` on
laptopX1 (`driver.sh` expects the installs in `lib_old` and `lib_new` and
the masked data in `prepared_miss` next to it).
The article `vignettes/articles/missing_data.Rmd` shows the same contrast
on simulated data.

## Single precision with OpenBLAS, and the AADR (29 Nov 2026)

Andrea asked for the next big speed gain, as `gt_pca()` took several
minutes on the AADR. Branch `grm_single_precision` (from `dev` at
`da92c727`); scripts in `dev_notes/gt_pca/`.

### Where the time went

manica01 (i9-13900, 8 P-cores pinned, OpenBLAS 0.3.26 pthreads, R 4.5.2),
-O2 install of `dev` 1.1.0.9003, `k = 10`, one run each, phases timed from
R (`pca_breakdown.R`) and split inside the GRM with `perf record`
timestamps:

| Step | AADR, all (17,468 x 1,233,013, 46.8% missing) | AADR, individuals with >= 30,000 loci genotyped (16,161, 42.5% missing) |
|---|---|---|
| allele frequencies | 3.6 s | 0.9 s |
| GRM products (`dsyrk`, decoding on one thread) | 739 s | 685 s |
| GRM count of loci genotyped in both (popcount) | 85 s | 73 s |
| NaN check in R | 4.7 s | 3.9 s |
| eigenvectors (RSpectra) | failed | 1.9 s |
| loadings | | 14.8 s |
| total | (825 s of GRM, then an error) | 782 s |

- The products are 88% of the time; the popcount 9%. Their cost grows
  with n^2 m (3.2e14 flops for 16,161 individuals: `dsyrk` ran at
  470 GFLOPS, 82% of its rate in a stand-alone benchmark).
- On all the individuals, 15,612 pairs among the 1,307 with fewer than
  30,000 loci share no locus (`miss.R`; 52 individuals have fewer than
  1,000 loci, the fewest 6): `gt_pca()` stops with its error, but only
  after the whole GRM. Fixed by counting first (`e922e07a`).
- Monomorphic loci are 0.4% of the AADR's: nothing to gain by skipping them.

### Decisions

| Decision | Alternatives | Why | Date | By |
|---|---|---|---|---|
| Single precision for the products, as a new engine `"blas_single"`, chosen by `"auto"` when available; `"blas"` stays double | keep double; an option only | 1.8x on the products, accuracy far below the sampling noise (below) | 29 Nov | Andrea |
| `engine` also in `pairwise_grm(method = "plink")`, and the option `tidypopgen.grm_engine` | per call only | the same matrix; double precision once per session | 29 Nov | Andrea |
| Count the loci genotyped in both first, stop on empty pairs before the products | a check of genotyped counts in R | exact, and the popcount is needed anyway | 29 Nov | Andrea (plan) |
| Tiles shared among the package's OpenMP threads, each calling `sgemm` on one OpenBLAS thread | one `ssyrk` on OpenBLAS's threads; cap the BLAS at the P-cores of hybrid CPUs (the plan Andrea approved) | faster everywhere, uses the E-cores instead of being held up by them, needs no detection of core types, and the GRM is the same for any `n_cores` (the cap would also have lost on laptops with many more E- than P-cores) | 29 Nov | Claude; confirmed by Andrea, 30 Nov |
| OpenBLAS >= 0.3.10, builds for threads only; not MKL, BLIS, Accelerate, FlexiBLAS, nor Windows | `ssyrk_` from any BLAS via `dlsym(RTLD_DEFAULT)` | concurrent calls are only known to be safe there (OpenBLAS fixed races between concurrent callers in 0.3.4-0.3.10, and in 0.3.34 between multi-threaded level-3 calls; single-threaded builds need `USE_LOCKING`); the threads of the others would need other controls | 29 Nov | Claude; confirmed by Andrea, 30 Nov |
| Tiles of 256 x 256, or 128 rows below 64 tiles | panels of 256 columns (as Eigen); one tile size | with few individuals the panels were too few for the threads (below) | 29 Nov | Claude |
| At most MAX_THREADS (from `openblas_get_config()`, else 25) threads call `sgemm` at once | no limit | OpenBLAS's pool of buffers (at least 50, and 2 x MAX_THREADS) is fixed, each single-threaded call holds one, and more calls than buffers stop the program: R would have died with `n_cores` above 128 on Debian's build (CodeRabbit, #257) | 30 Nov | Claude |

### Numbers

Stand-alone benchmarks on manica01 (`syrk_bench.c`, `eigen_bench.cpp`,
`accum_bench.c`; blocks of 1,024 loci; GFLOPS of the useful products):

| | 1 P-core | 8 P-cores | 23 threads (the default `n_cores` on manica01) | 16 E-cores |
|---|---|---|---|---|
| `dsyrk` (OpenBLAS's threads), 17,468 | 79 | 573 | 496 | 412 |
| `ssyrk` (OpenBLAS's threads), 17,468 | 159 | 1018 | 930-960 | 748 |
| Eigen float, SSE2 (the internal engine) | 44 | 312 | 538 | |
| Eigen float, built with -mavx2 -mfma | 140 | 546 | 564 | |

- P- and E-cores together are power-limited: `dsyrk` on the 8 P-cores
  and, at the same time, on the 16 E-cores gave 345 + 290 GFLOPS, against
  573 on the P-cores alone. OpenBLAS gives each thread an equal share, so
  16 threads (8 P + 8 E) ran at 413 GFLOPS, slower than 8.
- Adding single-precision products to the double GRM (`accum_bench.c`),
  GFLOPS on 8 P-cores / 23 threads:

  | individuals | `dsyrk` | `ssyrk` whole, then added | panels, BLAS threads | panels, own threads | tiles 256 | tiles 128 |
  |---|---|---|---|---|---|---|
  | 1,043 | 445 / 458 | | | 305 / 169 | 599 / 366 | 572 / 576 |
  | 3,764 | 469 / 510 | | | 979 / 492 | 984 / 1193 | 862 / 1205 |
  | 17,468 | 517-539 / 466-479 | 694 / 655 | 761 / 685 | 810-820 / 849-865 | 856 / 1108 | 827 / 1063 |

- OpenBLAS's rounding depends on the shape of each product: the GRM's
  checksums differ between panels and tiles and between tile sizes, and
  are identical for any number of threads.
- Accuracy (`acc_float.R`): the internal engine (single precision, the
  scheme of `"blas_single"`) against `dsyrk` on the 16,161 AADR
  individuals: GRM entries differ by at most 4.4e-7 (RMS 2.2e-9), about
  1/2,000 of their sampling noise (1/sqrt(n_ij), median 1.8e-3);
  eigenvalues 1-10 by at most 1.1e-8 (relative); PC scores by 2e-8 (PC1)
  to 1.6e-6 (PC10) of each PC's standard deviation (1 - correlation at most
  1e-14). The internal engine took 864 s on 23 threads (SSE2 Eigen),
  slower than `dsyrk` on 8 P-cores.
- A/B of `gt_pca(k = 10)` (`ab_window.sh`, `ab_run.R`, `compare.R`),
  manica01, 29 Nov 21:48-23:03, the other sessions' jobs paused; -O2
  installs of `dev` (`da92c727`) and the branch at `ee57b965` (before the
  blocks of whole sub-blocks; the builds were made from the same code
  before the branch was rebased onto `dev` `28d374d9`, which only added
  notes); the AADR sets were rows of the full AADR (17,468 x 1,233,013)
  read in place (`make_data.R` meant to make compact copies, but did not
  keep the result of `gt_update_backingfile()`: found by CodeRabbit, fixed
  in the script), as users filter it, so each pass over the genotypes
  reads all 21.5 GB (the branch makes one more, to count the missing
  genotypes first); HGDP650 a copy of the gen_tibble of the KING timings;
  medians (min-max), A B B A A B where short:

  | data | threads | `dev` (`"blas"`) | branch (`"blas_single"`) | ratio |
  |---|---|---|---|---|
  | HGDP650 (1,043 x 643,733) | 8 P | 3.09 s (3.07-3.09) | 2.31 s (2.29-2.31) | 0.75 |
  | AADR, 4,000 of the 16,161 (1,233,013 loci) | 8 P | 56.8 s (56.5-57.5) | 34.6 s (34.2-34.7) | 0.61 |
  | AADR, 16,161 (>= 30,000 loci) | 8 P | 781.5 s (781.3-781.8, 2 runs) | 537.1 s (536.6-537.5, 2 runs) | 0.69 |
  | AADR, 16,161 | 23 (default `n_cores`) | 835.6 s (1 run) | 392.0 s (1 run) | 0.47 |

  - The branch with `engine = "blas"` gave outputs identical to `dev` (HGDP,
    4,000), and with `"internal"` too (3-7% faster: 9.30 -> 9.02 s, 83.5 ->
    77.7 s, from the parallel decoding).
  - Single precision against `dev`'s double: eigenvalues within 1.6e-8
    (relative); scores within 1.7e-6 (HGDP), 8.7e-7 (4,000) and 5.7e-7
    (16,161) of each PC's standard deviation.
  - With 8 and 23 threads the branch's PCAs differ by 2e-15 (the eigen
    solver's products, on OpenBLAS's threads); its GRM does not change.
  - The 16,161 individuals took 537 s instead of about 420: their default
    block, 1,038 loci, had a sub-block of 14 loci, a whole extra pass over
    the GRM per block. Fixed in `22e00578` (blocks of whole sub-blocks of
    1,024 loci with the single-precision engines; it changes the internal
    engine's last digits when the block size is not a multiple of 1,024).
    Re-timed in a second window:
- Second A/B (`ab_window2.sh`, `compare2.R`), manica01, 29 Nov 23:07-23:47,
  the other sessions' jobs paused; the branch at `22e00578` against the
  same `dev` build; raw data in `gt_pca/results_2026-11-29/`:

  | data | threads | `dev` (`"blas"`) | branch (`"blas_single"`) | ratio |
  |---|---|---|---|---|
  | HGDP650 | 8 P | 3.11 s (3.10-3.11) | 2.31 s (2.30-2.34) | 0.74 |
  | AADR, 4,000 | 8 P | 57.3 s (55.8-57.4) | 34.0 s (33.7-34.0) | 0.59 |
  | AADR, 16,161 | 8 P | 782.2 s (1 run) | 458.1 s (458.0-458.3, 2 runs) | 0.59 |
  | AADR, 16,161 | 23 | 835.6 s (first window) | 310.7 s (1 run) | 0.37 |

  `dev` on the 16,161 individuals took 781.3-782.2 s in the two windows
  and the breakdown, so the 23-thread ratio across windows holds. Single
  precision against double: eigenvalues within 1.9e-9 (relative) on the
  AADR, scores within 1.5e-6 (HGDP), 1.2e-6 (4,000) and 6.1e-7 (16,161) of
  each PC's standard deviation. Of the 458 s, the products take about
  360 s by difference (3.2e14 flops at about 890 GFLOPS) and the count of loci
  genotyped in both 73 s, now the next target.
- PLINK 1.9 and 2 compute their GRM and eigenvectors in double precision
  (1.9: lookup tables of doubles, `incr_dists_r()`, then LAPACK `dsyevr`;
  2: `dsyrk`, with the same correction for missing genotypes, counted over
  the loci with missing calls only), and write 6 significant digits.

## Open questions

- Re-time on Windows.
- The internal engine (users with R's reference BLAS: Windows and CRAN's
  macOS builds) is now the slowest: Eigen compiled for AVX2 and FMA ran at
  140 GFLOPS on one core against 44 for SSE2, but only 546 on 8 cores (its
  panels scale poorly). A hand-written AVX2/FMA single-precision kernel,
  chosen at run time with the target attribute (as KING's), with tiles as
  `"blas_single"`, would bring them to about OpenBLAS's speed without
  compiler flags (Eigen cannot be dispatched at run time: its packet types
  are chosen by macros, and an AVX2 copy in one file would share inline
  functions with the others).
- `"blas_single"` with MKL (threads per call with
  `mkl_set_num_threads_local()`), Apple Accelerate, BLIS and FlexiBLAS
  (Fedora's default), and on Windows (`GetProcAddress()` on `Rblas.dll`).
- The count of loci genotyped in both (73 s of 782 s on the AADR; about
  15% once the products are in single precision) uses the scalar popcount:
  an AVX2 kernel for `PwValid`, as KING's, could halve it. PR #259
  (`speed_pairwise`, 30 Nov) adds one (`PwAvx2Ops<PwValid>`, identical
  counts); once #257 and #259 are both in `dev`, time the AADR's count
  (`gt_pca/pca_breakdown.R`) against the 73 s above.
- `"blas"` with the default `n_cores` on a hybrid CPU (23 threads on
  manica01) runs `dsyrk` at 496 GFLOPS, against 573 on the 8 P-cores:
  OpenBLAS's equal shares wait for the E-cores. Left as it is
  (`"blas_single"` is the default where this matters).
- The same popcount kernel serves `pairwise_ibs()`, `pairwise_king()` and
  `pairwise_allele_sharing()`; they were not re-profiled here.
- Done (29 Nov 2026): single precision with OpenBLAS, `"blas_single"` (see
  "Single precision with OpenBLAS, and the AADR").
- Least squares and `"plink"` were compared only with missingness random
  over loci; a simulation with missingness concentrated on loci with large
  loadings would show the expected advantage of least squares.
- `gt_pcadapt()` could drop the loci with the same genotype in every
  individual (with `NA` statistics, as the `pcadapt` package does) instead
  of stopping, now that loci above `max_missing` get `NA` statistics.
- `gt_pcadapt()` counts the missing genotypes in one more pass: +4% on
  HGDP650 with a PCA of missing genotypes (2.88 s to 3.00 s, k = 5,
  4 P-cores, 19 Nov 2026, manica01); since `b335d314`, also with complete
  data. bigsnpr's `multLinReg()` could return the counts if it is replaced
  by our own t-scores.
- DAPC and pcadapt with missing genotypes: re-time the whole routes on the
  desktop (manica01), with the paired adds (`16445878`), and on data with
  more typical missingness (a few %), where the regression mostly sums the
  regressors of genotypes 1 and 2.
- The regression on the LD axes (structure coefficients) as an extra output
  of `gt_dapc()`: for Andrea to decide (see "Possible extra output").
- `predict()` for `gt_dapc` objects (adegenet's needs the PCA's
  information, which the object does not keep).
- The posterior probabilities of DAPC do not account for the noisier scores
  of individuals with many missing genotypes; a weighting by missingness
  could be explored.

## Pseudohaploid GRM diagonal (6 Dec 2026, branch `pca_pseudohaploid_diag`)

In `gt_pca(method = "partial")`, pseudohaploids are coded `0`/`2` and scaled
by the diploid SD $\sqrt{2 p_l (1 - p_l)}$ (with $p_l$ counting 1 allele per
pseudohaploid). Off-diagonal GRM entries are unbiased for all pair types, but
the pseudohaploid self-term has expectation $E[G_{ii}^{\text{ph}}] = 2 - 1/W$
instead of $1 + F_{ST}^{(i)} - 1/W$ (extra $+1$ binomial variance from drawing
one allele instead of two). On an axis with GRM eigenvalue $\mu = \lambda + 1$,
a $+1$ diagonal excess inflates pseudohaploid scores relative to diploids of
identical ancestry by $(\mu - 1) / (\mu - 2)$ — small on strong PCs, but large
on moderate/weak PCs — and inflates `square_frobenius = m * sum(diag(G))`,
underestimating `% variance explained`.

### Exact identity with GCTA's diagonal formula

GCTA's unbiased diploid diagonal summand is
$h(g, p) = (g^2 - (1 + 2p)g + 2p^2) / (2p(1 - p))$. For any `0`/`2` genotype:

$$h(0, p) = \frac{p}{1 - p} = \frac{z^2}{2}, \qquad h(2, p) = \frac{1 - p}{p} = \frac{z^2}{2}.$$

Thus replacing a pseudohaploid's $z_{il}^2$ by GCTA's $h(g_{il}, p_l)$ is
**algebraically identical** to halving its GRM diagonal (`G_ii / 2`), verified
numerically to `< 1e-12` in double precision (`test_gt_pca.R`). Compared against
the other options:

- `"none"` (`G_ii`, PLINK 1.9): bias $+(1 - F_{ST}^{(i)})$, ~8x diploid
  variance at rare variants, deflates `% variance explained`.
- `"minus_one"` (`G_ii - 1`): bias $-F_{ST}^{(i)}$, keeps full 8x variance
  (can go negative, doubles the linear ascertainment shift), breaks under
  custom `fun_scaling` or monomorphic loci.
- **`"half"` (`G_ii / 2`, recommended):** same $-F_{ST}^{(i)}$ bias, **4x lower
  variance** than `"minus_one"`, strictly $\ge 0$, preserves the exact diploid
  linear ascertainment shift, works with custom `fun_scaling` and monomorphic
  loci, and costs $O(n)$ microseconds in R (zero extra C++ passes, zero effect
  on diploid-only datasets).
- `"one"` (`1`): zero variance (immune to extreme diagonal spikes), but erases
  genuine population-specific linear ascertainment variation on real panels.

### Real-data results (manica01, 6 Dec 2026)

Run with `dev_notes/gt_pca/test_pseudohaploid_diag.R` (`lib_pca_pseudohaploid_diag`
`-O2`, `NC = 8`, `K = 20`, `ENGINE = "auto"`). Raw tables in
`dev_notes/gt_pca/ph_diag_results/`. Reference truth: true diploid PCs (for
HGDP650 and AADR-DG conversions) and `predict(project_method = "least_squares")`
of ancients onto modern diploid PCs (for NearEastPublic and full AADR).

| dataset | window | `none` (cancor / nRMSE_ph / infl) | `minus_one` | **`half` (`G_ii / 2`)** | `one` |
|---|---|---|---|---|---|
| HGDP650 50% ph, 0–80% miss | PC4–10 | 0.994 / 0.146 / 1.19 | 0.999 / 0.060 / 0.99 | **0.999 / 0.049 / 0.98** | 0.997 / 0.082 / 0.99 |
| (1,043 × 644k) | PC11–20 | 0.866 / 0.677 / 1.45 | 0.989 / 0.192 / 0.95 | **0.995 / 0.124 / 0.96** | 0.942 / 0.336 / 1.01 |
| HGDP650 90% ph, 0–80% miss | PC11–20 | 0.887 / 0.530 / 1.43 | 0.892 / 0.451 / 0.95 | **0.988 / 0.145 / 0.98** | 0.809 / 0.551 / 1.02 |
| AADR-DG 50% ph, 0–80% miss | PC4–10 | 0.764 / 0.695 / 1.16 | 0.894 / 0.438 / 0.99 | **0.991 / 0.139 / 0.98** | 0.846 / 0.508 / 1.00 |
| (1,000 × 190k) | PC11–20 | 0.493 / 1.369 / 3.10 | 0.724 / 0.867 / 1.31 | **0.805 / 0.733 / 1.10** | 0.470 / 1.293 / 1.08 |
| AADR-DG 90% ph, 0–80% miss | PC4–10 | 0.881 / 0.407 / 1.15 | 0.946 / 0.256 / 0.98 | **0.978 / 0.202 / 1.01** | 0.814 / 0.543 / 1.01 |
| NearEastPublic joint vs lsq (1,145 × 568k, 269 ph) | PC1–3 | 0.364 / 2.449 / 2.63 (`max u^2` 0.64) | 0.392 / 2.287 / 2.19 | **0.638 / 1.566 / 2.35** (`max u^2` 0.095) | 0.675 / 1.368 / 2.23 (`max u^2` 0.019) |
| Full AADR joint vs lsq (16,161 × 1.23M, 12,397 ph) | PC1–3 | 0.834 / 0.391 (`var` PC1–10: 7.46%) | 0.834 / 0.391 (13.78%) | **0.834 / 0.390 (12.68%)** | 0.834 / 0.390 (11.73%) |

Summary: **`"half"` beats `"none"`, `"minus_one"`, and `"one"` across all
controlled real-data benchmarks** (cutting PC11–20 error 3.7–5.5x on HGDP650
and raising AADR-DG PC4–10 canonical correlation from 0.764 to 0.991), rescues
NearEastPublic's top PCs from ancient diagonal spikes (`diag_ph_max` 11.39 →
5.69), and fixes `% variance explained` on full AADR (7.46% → 12.68% for
PC1–10) while leaving diploid-only PCA 100% unchanged. `"one"` collapses on
real panels with population structure (HGDP650 90% ph PC11–20 `cancor = 0.809`,
worse than `"none"`).

### Decisions for Andrea (`[decide]`)

1. **Default for `pseudohaploid_diag` in `gt_pca(method = "partial")`:**
   Prototype keeps `pseudohaploid_diag = c("none", "half", "minus_one", "one")`
   defaulting to `"none"` for backwards compatibility. Recommended: make
   `"half"` the default (diploid-only PCAs are untouched; mixed/pseudohaploid
   PCAs gain accurate variance explained and unbiased moderate/weak PCs).
2. **API surface:** Keep all 4 options or simplify to `pseudohaploid_diag = c("half", "none")`? Recommended: simplify to `c("half", "none")` (or keep `"one"` only as an option for extreme low-coverage ancient outliers).
