# Principal Component Analysis for `gen_tibble` objects

Computes the leading principal components of the genotypes of a
`gen_tibble`, with one of two methods. `method = "partial"` (the
default) is exact and handles missing genotypes as `plink --pca` (PLINK
1.9) does, without imputation; `method = "random"` needs complete or
imputed genotypes, but much less memory, for very large numbers of
individuals. For datasets with linkage disequilibrium,
[`gt_pca_autoSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_autoSVD.md)
implements the algorithm of `bigsnpr`, which removes regions of
long-range LD and outliers.

## Usage

``` r
gt_pca(
  x,
  k = 10,
  method = c("partial", "random"),
  fun_scaling = NULL,
  n_cores = tidypopgen_cores(),
  block_size = NULL,
  engine = getOption("tidypopgen.grm_engine", "auto"),
  tol = 1e-04,
  verbose = FALSE,
  fun_prod = bigstatsr::big_prodVec,
  fun_cprod = bigstatsr::big_cprodVec,
  total_var = TRUE,
  pseudohaploid_diag = c("half", "none")
)
```

## Arguments

- x:

  a `gen_tbl` object, with diploid (or pseudohaploid) genotypes

- k:

  the number of principal components to compute. Default is `10`.

- method:

  `"partial"` (the default) or `"random"` (see Methods).

- fun_scaling:

  `NULL` (the default) for the binomial scaling, or a scaling function
  (see Scaling).

- n_cores:

  the number of cores. With `"partial"`, they read the genotypes, count
  the loci genotyped in both individuals, run the internal matrix
  products and compute the loadings of the loci (with either engine; the
  results are the same whatever the number of cores); the BLAS
  (`engine = "blas"`, and the eigenvectors) uses at most `n_cores`
  threads during the call (with `engine = "blas_single"`, one thread in
  each of the `n_cores` threads). With `"random"`, they run the matrix
  products of
  [`bigstatsr::big_prodVec()`](https://privefl.github.io/bigstatsr/reference/big_prodVec.html)
  and
  [`bigstatsr::big_cprodVec()`](https://privefl.github.io/bigstatsr/reference/big_cprodVec.html)
  (in one process); with other `fun_prod` or `fun_cprod`, the parallel
  SVD of
  [`bigstatsr::big_randomSVD()`](https://privefl.github.io/bigstatsr/reference/big_randomSVD.html)
  runs on `n_cores - 1` workers and one more process that coordinates
  them (or on one core, with fewer than 3 cores); as the workers run
  these functions, bigstatsr's check of two levels of parallelism
  applies (see
  [`bigparallelr::assert_cores()`](https://rdrr.io/pkg/bigparallelr/man/assert_cores.html)).
  `0` uses all the available cores (see
  [`tidypopgen_cores()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidypopgen_cores.md)).

- block_size:

  for `"partial"`, the number of loci decoded at a time (each block
  takes 8 bytes per individual and locus). By default, blocks of about
  128 MB (between 1,024 and 16,384 loci).

- engine:

  for `"partial"`, the matrix products: `"auto"`, `"blas"` (double
  precision), `"blas_single"` or `"internal"` (single precision; see
  Speed). The default is the option `tidypopgen.grm_engine` if it is set
  (e.g. `options(tidypopgen.grm_engine = "blas")` for double precision
  in every call of the session, also in
  [`pairwise_grm()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_grm.md)),
  and `"auto"` otherwise.

- tol:

  for `"random"`, the precision parameter of
  [`RSpectra::svds()`](https://rdrr.io/pkg/RSpectra/man/svds.html).
  Default is `1e-4`.

- verbose:

  for `"random"`, should some progress be printed? Default is `FALSE`.

- fun_prod:

  for `"random"`, a function that takes 6 arguments (in this order): a
  matrix-like object `X`, a vector `x`, a vector of row indices
  `ind.row` of `X`, a vector of column indices `ind.col` of `X`, a
  vector of column centers (corresponding to `ind.col`), and a vector of
  column scales (corresponding to `ind.col`), and computes the product
  of `X` (subsetted and scaled) with `x`. Default is
  [`bigstatsr::big_prodVec()`](https://privefl.github.io/bigstatsr/reference/big_prodVec.html).

- fun_cprod:

  for `"random"`, the same as `fun_prod`, but for the *transpose* of
  `X`. Default is
  [`bigstatsr::big_cprodVec()`](https://privefl.github.io/bigstatsr/reference/big_cprodVec.html).

- total_var:

  a boolean indicating whether to compute the total variance, needed for
  the proportion of variance explained by each component (see
  [`gt_pca_tidiers`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidy_gt_pca.md)).
  Default is `TRUE`.

- pseudohaploid_diag:

  for `"partial"`, how to treat the GRM diagonal entries of
  pseudohaploid individuals (marked by
  [`gt_pseudohaploid()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pseudohaploid.md)):
  `"half"` (the default: halve their diagonal entries, equal to GCTA's
  diagonal summand for 0/2 genotypes) or `"none"` (raw PLINK 1.9
  diagonal). See Pseudohaploids.

## Value

a `gt_pca` object, which is a subclass of `big_SVD`; this is an S3 list
with elements:

- `d`, the singular values (the eigenvalues of the GRM are `d^2 / m`,
  with `m` the number of loci, as given by `plink --pca`)

- `u`, the scores for each sample on each component (the left singular
  vectors, i.e. the eigenvectors of the GRM)

- `v`, the loadings (the right singular vectors; with missing genotypes
  and `"partial"`, \\Z^T u / d\\, with missing genotypes as 0)

- `center`, the centering vector

- `scale`, the scaling vector

- `method`, `"partial"` or `"random"`

- `engine`, with `"partial"`, the engine of the matrix products:
  `"blas_single"`, `"blas"` or `"internal"` (see Speed)

- `pseudohaploid_diag`, with `"partial"`, the diagonal adjustment used
  for pseudohaploid individuals (`"half"` or `"none"`)

- `call`, the call to the function

- `loci`, the loci used

- `square_frobenius`, the total variance (with `total_var = TRUE`; with
  missing genotypes and `"partial"`, the number of loci times the trace
  of the GRM)

Two attributes record the genotypes that the PCA was computed on:

- `imputed`, `TRUE` if the PCA used imputed genotypes

- `missing`, `TRUE` if the genotypes had missing values (only possible
  with `"partial"`)

PCAs made by earlier versions of `tidypopgen` do not have these
attributes; their methods needed complete or imputed genotypes.

## Note

Rather than accessing elements of a `gt_pca` object directly, it is
better to use `tidy` and `augment`. See
[`gt_pca_tidiers`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidy_gt_pca.md).

## Methods

Both methods compute the leading eigenvectors of the genetic
relationship matrix (GRM) of the standardised genotypes \\z\_{il}\\ (by
default \\z\_{il} = (g\_{il} - 2p_l) / \sqrt{2p_l(1-p_l)}\\, with
\\g\_{il}\\ the number of alternate alleles and \\p_l\\ their
frequency):

- `"partial"` computes the GRM, then its leading eigenvectors (an exact,
  truncated decomposition). It is the method of choice up to some tens
  of thousands of individuals: the GRM takes 8 bytes per pair of
  individuals (0.2 GB for 5,000 individuals, 3.2 GB for 20,000), and the
  time grows with the square of the number of individuals and linearly
  with the number of loci.

- `"random"` runs
  [`bigstatsr::big_randomSVD()`](https://privefl.github.io/bigstatsr/reference/big_randomSVD.html),
  which never builds the GRM: it multiplies blocks of the genotypes by
  vectors until the components converge (to `tol`), with memory linear
  in the numbers of individuals and loci. It is slower than `"partial"`
  (e.g. 175 s against 31 s on 1,043 individuals and 643,733 loci), but
  works with any number of individuals.

With complete (or imputed) genotypes, both give the singular value
decomposition of the standardised genotypes, and `"partial"` gives the
same results as the former
[`gt_pca_partialSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_partialSVD.md).

## Missing genotypes

With `method = "partial"`, missing genotypes do not need to be imputed:
as in PLINK 1.9 (`plink --make-rel`, which `plink --pca` decomposes),
each pair of individuals is compared over the loci genotyped in both,
\$\$G\_{ij} = \frac{1}{n\_{ij}} \sum_l z\_{il} z\_{jl},\$\$ with
\\z\_{il} = 0\\ when \\g\_{il}\\ is missing, \\n\_{ij}\\ the number of
loci genotyped in both individuals, and allele frequencies from the
genotyped individuals. This keeps individuals with many missing
genotypes (e.g. ancient DNA) in place, whereas imputation pulls them
towards the centre of the PCA, or makes missingness an axis of its own.
The results match those of PLINK 1.9, also with very high missingness.
Imputed genotypes are used only if the `gen_tibble` is set to use them
(with
[`gt_set_imputed()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_set_imputed.md)).
Pairs of individuals with no locus genotyped in both have no defined
relationship and give an error: remove the individuals with the most
missing genotypes (see
[`indiv_missingness()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_missingness.md)).
With missing genotypes, the GRM is not necessarily positive
semi-definite; only its largest (positive) eigenvalues are used.

With `method = "random"`, the genotypes must be complete or imputed (see
[`gt_impute_simple()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_simple.md));
imputed genotypes are used automatically when they exist.

The PCA records which genotypes it used (see Value). With missing
genotypes,
[`gt_pcadapt()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pcadapt.md)
tests each locus on the individuals genotyped at it, and
[`gt_dapc()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_dapc.md)
estimates the loadings of the loci without counting missing genotypes as
0 (for which it needs the `gen_tibble`).

## Scaling

`fun_scaling = NULL` (the default) uses the binomial scaling above, as
[`bigsnpr::snp_scaleBinom()`](https://privefl.github.io/bigsnpr/reference/snp_scaleBinom.html)
(and PLINK) do, with the allele frequencies of the genotyped
individuals. A function that returns a centre and a scale for each
locus, such as
[`bigsnpr::snp_scaleAlpha()`](https://privefl.github.io/bigsnpr/reference/snp_scaleBinom.html)
or
[`bigstatsr::big_scale()`](https://privefl.github.io/bigstatsr/reference/big_scale.html),
can be used instead. A scaling computed from the genotypes (such as
these) needs complete or imputed genotypes, and so does any scaling with
`"random"` (one that does not depend on the genotypes, e.g.
`big_scale(center = FALSE, scale = FALSE)`, works with missing genotypes
with `"partial"`). With `"partial"`, loci with a zero scale (monomorphic
loci) add nothing to the GRM, but are counted in \\n\_{ij}\\, as in
PLINK (filter them out first); with `"random"`, they give an error.

## Pseudohaploids

Pseudohaploid individuals (see
[`gt_pseudohaploid()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pseudohaploid.md))
are coded 0 or 2, and enter the PCA as homozygous diploids, as in PLINK
and `smartpca` with pseudohaploid ancient DNA: half their dosage is
their allele frequency, as for diploids, while the allele frequencies of
the default scaling count one allele per pseudohaploid (as
[`loci_alt_freq()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md)
does). With diploid scaling \\\sqrt{2 p_l (1 - p_l)}\\, their
off-diagonal GRM entries are unbiased estimates of pairwise relatedness,
but their diagonal self-terms have expectation 2 rather than \\1 +
F\_{ST}^{(i)}\\ (extra binomial sampling variance from drawing one
allele instead of two). With `method = "partial"`, `pseudohaploid_diag`
controls how these diagonal entries are handled:

- `"half"` (the default): halve the pseudohaploid diagonal entries
  (\\G\_{ii} / 2\\). For 0/2 genotypes this equals GCTA's diagonal
  summand \\(g\_{il}^2 - (1 + 2p_l) g\_{il} + 2p_l^2) / (2p_l(1 -
  p_l))\\ averaged over genotyped loci (expectation 1 under
  Hardy-Weinberg equilibrium, non-negative, and compatible with
  monomorphic loci and custom scalings). It leaves diploid-only PCAs
  unchanged while preventing the +1 diagonal excess from inflating
  pseudohaploid scores on weaker components or deflating
  `square_frobenius`.

- `"none"`: keep the raw diagonal (as PLINK 1.9 does).

## Speed

With `method = "partial"`, the matrix products of the GRM take most of
the time (their cost grows with the square of the number of
individuals), and one of three engines runs them:

- `engine = "blas_single"`: the single-precision products of the BLAS
  library that R uses, when it is OpenBLAS (version 0.3.10 or later,
  built for threads, as in most Linux distributions; not on Windows).
  The products of panels of the GRM are shared among `n_cores` threads
  (at most as many as OpenBLAS was built for, e.g. 64), each running
  OpenBLAS on one thread, so that cores of different speeds (e.g. the
  performance and efficiency cores of recent Intel CPUs) are all used,
  and the results are the same whatever the number of cores.

- `engine = "blas"`: the double-precision products of the BLAS library
  that R uses, fastest when it is an optimised one (OpenBLAS, MKL, Apple
  Accelerate), but slow with R's reference BLAS (the default on Windows
  and in the CRAN builds of R for macOS).

- `engine = "internal"`: the vectorised single-precision products of the
  Eigen library, on `n_cores` threads, which do not depend on the BLAS
  and are many times faster than R's reference BLAS.

The single-precision engines compute blocks of up to 1,024 loci, summed
in double precision. They are about twice as fast as double precision,
and change the GRM by about 1e-7 (relative), well below the 6
significant digits that PLINK writes and far below the sampling noise of
the GRM: on 16,161 individuals of the AADR (1.2 million loci, 42% of the
genotypes missing), the scores of the first 10 components differed from
those of double precision by at most 2e-6 of their standard deviation.
`engine = "auto"` uses `"blas_single"` when it is available, otherwise
`"blas"` when R uses a known optimised BLAS library (OpenBLAS, MKL,
Apple Accelerate or vecLib, BLIS, ATLAS, Arm Performance Libraries, AMD
AOCL, or FlexiBLAS, as named by
[`base::extSoftVersion()`](https://rdrr.io/r/base/extSoftVersion.html)),
and `"internal"` otherwise: the choice depends only on the installation,
so that it, and the last digits of the results, are the same in every
session. The engine used is returned in the element `engine` of the
result. The number of loci genotyped in both individuals is counted on
bit-packed genotypes, as in PLINK, before the products. On a laptop with
4 cores and OpenBLAS (`engine = "blas"`), 4,000 individuals and 100,000
loci with 45% missing genotypes took 32 s (62 s with PLINK 1.9), and
1,000 individuals and 300,000 complete loci 7 s (8 s with PLINK, 11 s
with the former
[`gt_pca_partialSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_partialSVD.md));
with R's reference BLAS (`engine = "internal"`), 39 s and 12 s. On
16,161 individuals of the AADR (1.2 million loci, 42% of the genotypes
missing), on an Intel i9-13900 with OpenBLAS, `k = 10` took 782 s with
`"blas"` and 458 s with `"blas_single"` on its 8 performance cores, and
836 s and 311 s on all its 23 cores.

## References

Purcell S. et al. (2007) PLINK: a tool set for whole-genome association
and population-based linkage analyses. American Journal of Human
Genetics 81: 559-575.

Chang C.C. et al. (2015) Second-generation PLINK: rising to the
challenge of larger and richer datasets. GigaScience 4: 7.

Privé F., Luu K., Blum M.G.B., McGrath J.J. and Vilhjálmsson B.J. (2020)
Efficient toolkit implementing best practices for principal component
analysis of population genetic data. Bioinformatics 36: 4449-4457.

Yang J., Benyamin B., McEvoy B.P. et al. (2010) Common SNPs explain a
large proportion of the heritability for human height. Nature Genetics
42: 565-569.

## See also

[`pairwise_grm()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_grm.md)
with `method = "plink"` for the GRM itself;
[`gt_pca_autoSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_autoSVD.md)
for data with linkage disequilibrium.

Other gt_pca_functions:
[`gt_pca_autoSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_autoSVD.md),
[`gt_pca_partialSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_partialSVD.md),
[`gt_pca_randomSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_randomSVD.md)

## Examples

``` r
example_gt <- load_example_gt("gen_tbl")
# the example has missing genotypes, which are compared pairwise
gt_pca(example_gt, k = 2)
#>  === PCA of gen_tibble object ===
#> Method: [1] "partial"
#> 
#> Genotypes: with missing genotypes (compared pairwise) 
#> 
#> Call ($call):gt_pca(x = example_gt, k = 2)
#> 
#> Eigenvalues ($d):
#>  4.099 3.372 
#> 
#> Principal component scores ($u):
#>  matrix with 7 rows (individuals) and 2 columns (axes) 
#> 
#> Loadings (Principal axes) ($v):
#>  matrix with 6 rows (SNPs) and 2 columns (axes) 
#> 

# three simulated populations, with up to 90% missing genotypes
set.seed(1)
sim_gt <- gt_simulate_bn(
  n_indiv = c(20, 20, 20), n_loci = 2000, fst = 0.1,
  missing = rep(seq(0, 0.9, length.out = 20), 3)
)
sim_pca <- gt_pca(sim_gt, k = 2, n_cores = 1)
autoplot(sim_pca, type = "scores")


# the random method needs complete or imputed genotypes, without
# monomorphic loci
sim_gt <- select_loci_if(sim_gt, loci_maf(genotypes) > 0)
sim_gt <- gt_impute_simple(sim_gt, method = "mode")
gt_pca(sim_gt, k = 2, method = "random")
#>  === PCA of gen_tibble object ===
#> Method: [1] "random"
#> 
#> Genotypes: imputed 
#> 
#> Call ($call):gt_pca(x = sim_gt, k = 2, method = "random")
#> 
#> Eigenvalues ($d):
#>  88.074 82.408 
#> 
#> Principal component scores ($u):
#>  matrix with 60 rows (individuals) and 2 columns (axes) 
#> 
#> Loadings (Principal axes) ($v):
#>  matrix with 1970 rows (SNPs) and 2 columns (axes) 
#> 
```
