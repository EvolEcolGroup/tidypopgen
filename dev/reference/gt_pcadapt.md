# pcadapt analysis on a `gen_tibble` object

pcadapt is an algorithm that detects genetic markers under selection. It
is based on the principal component analysis (PCA) of the genotypes of
the individuals. The method is described in Luu et al. (2017). See the R
package `pcadapt`, which provides extensive documentation and examples.

## Usage

``` r
gt_pcadapt(x, pca, k, n_cores = tidypopgen_cores(), max_missing = 0.5)
```

## Arguments

- x:

  A `gen_tibble` object, of diploid or pseudohaploid individuals.

- pca:

  a
  [`gt_pca`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  object, as returned by
  [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md),
  of the individuals of `x` (see Details for missing genotypes).

- k:

  Number of principal components to use in the analysis.

- n_cores:

  Number of cores to use (also the most threads of the BLAS during the
  call). `0` uses all the available cores (see
  [`tidypopgen_cores()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidypopgen_cores.md)).

- max_missing:

  the largest fraction of missing genotypes at a locus for it to be
  tested (see Details); loci with more get `NA` statistics. Default is
  `0.5`. The fraction is that given by
  [`loci_missingness()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_missingness.md)
  without imputed genotypes; it is zero when the imputed genotypes are
  used (with a PCA of complete or imputed genotypes, see Details).

## Value

An object of subclass `gt_pcadapt`, a subclass of `mhtest`.

## Details

The statistics are those of
[`bigsnpr::snp_pcadapt()`](https://privefl.github.io/bigsnpr/reference/snp_pcadapt.html):
for each locus, the t-scores of the regressions of its genotypes on each
of the `k` principal components, their robust Mahalanobis distance (as
[`bigutilsr::dist_ogk()`](https://rdrr.io/pkg/bigutilsr/man/covrob_ogk.html);
with `k = 1`, the squared deviation of the t-score from the median of
the t-scores of all the loci tested), and the genomic control of these
statistics
([`bigsnpr::snp_gc()`](https://privefl.github.io/bigsnpr/reference/snp_gc.html)).
tidypopgen computes them with its own code: the t-scores read each
genotype once, and sum the scores only over the individuals with a
genotype other than 0 and over those with a missing genotype (bigsnpr
does 3 `k` multiply-adds for every genotype); the robust scales of the
distance are computed in parallel, with faster medians. The distances
are identical to bigutilsr's for the same t-scores, and the t-scores
equal bigsnpr's up to rounding (with the same compiler, they are
identical for loci without missing genotypes; with missing genotypes,
their sums are made in another order).

The genotypes tested are those that the PCA was computed on:

- with a PCA of genotypes with missing values (the default method of
  [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md),
  which compares individuals over the loci genotyped in both, as PLINK
  does), the genotypes of `x` with their missing values; imputed
  genotypes are not used.

- with a PCA of complete or imputed genotypes, the imputed genotypes of
  `x` if it has any (see
  [`gt_impute_simple()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_simple.md);
  they are used automatically), and otherwise its genotypes with their
  missing values.

With missing genotypes, each locus is tested on the individuals
genotyped at it, as in the `pcadapt` package. Loci with more than a
fraction `max_missing` of their genotypes missing (by default, more than
half), or genotyped in fewer than 3 individuals (the minimum for a
t-score), are not tested, and get `NA` statistics: with few individuals
genotyped, their t-scores have heavy tails, which the normal
approximation of `bigsnpr` turns into tiny p-values at the top of the
rankings of the loci.

Loci with the same genotype in every individual genotyped can not be
tested, and give an error.

## References

Luu, K., Bazin, E., & Blum, M. G. B. (2017). pcadapt: an R package to
perform genome scans for selection based on principal component
analysis. Molecular Ecology Resources, 17(1), 67–77.
[doi:10.1111/1755-0998.12592](https://doi.org/10.1111/1755-0998.12592)

Maronna, R. A., & Zamar, R. H. (2002). Robust estimates of location and
dispersion for high-dimensional datasets. Technometrics, 44(4), 307–317.
[doi:10.1198/004017002188618509](https://doi.org/10.1198/004017002188618509)

## See also

[`bigsnpr::snp_pcadapt()`](https://privefl.github.io/bigsnpr/reference/snp_pcadapt.html),
whose statistics this function computes.

## Examples

``` r
# Create a gen_tibble of lobster genotypes
bed_file <-
  system.file("extdata", "lobster", "lobster.bed", package = "tidypopgen")
lobsters <- gen_tibble(bed_file,
  backingfile = tempfile("lobsters"),
  quiet = TRUE
)

# Remove monomorphic loci
lobsters <- lobsters %>% select_loci_if(loci_maf(genotypes) > 0)

# Create PCA object (the lobsters have some missing genotypes, which do not
# need to be imputed)
pca <- gt_pca(lobsters)

# Create a gt_pcadapt object
gt_pcadapt(lobsters, pca, k = 2)
#>           score
#> 1    0.58054988
#> 2    0.12131893
#> 3  215.18237003
#> 4    4.48526787
#> 5    0.06706402
#> 6    2.13585673
#> 7    2.39635932
#> 8    2.33494580
#> 9   50.63330662
#> 10   4.01310685
#> 11   4.12089606
#> 12   0.91567553
#> 13   3.97057225
#> 14 138.05011686
#> 15   3.83712642
#> 16  26.90323555
#> 17   0.26122213
#> 18   1.04418591
#> 19   0.28843216
#> 20   0.84002704
#> 21   1.72747258
#> 22   0.40665508
#> 23   0.90453399
#> 24   2.29034647
#> 25   4.72826466
#> 26   1.14631964
#> 27   1.46418567
#> 28   2.72772643
#> 29   2.23665313
#> 30   0.28558124
#> 31   0.91121608
#> 32   3.71697374
#> 33  15.83286309
#> 34   2.67432519
#> 35  35.06453551
#> 36   1.40605298
#> 37   0.64705610
#> 38   4.39315171
#> 39   6.53495740
#> 40   1.72321733
#> 41   0.74649668
#> 42   2.72917755
#> 43  13.27948325
#> 44   5.96234602
#> 45   1.58124418
#> 46   0.78726595
#> 47  32.11468700
#> 48  21.85760349
#> 49   3.60347975
#> 50   4.38596142
#> 51   1.85495406
#> 52   0.90653586
#> 53   3.37280611
#> 54   0.27205931
#> 55 161.54441043
#> 56   0.85163086
#> 57  26.72050752
#> 58   2.17608309
#> 59   0.99594776
#> 60   5.23593986
#> 61   1.14845324
#> 62   3.96900086
#> 63   2.14224124
#> 64   2.25963697
#> 65   0.08252523
#> 66   0.27861649
#> 67 105.19177867
#> 68   7.72671341
#> 69  60.70943010
#> 70   0.73361265
#> 71   1.04241703
#> 72   2.00152818
#> 73   0.83499467
#> 74   0.20873301
#> 75   1.52070615
#> 76   1.72136694
#> 77   1.25694253
#> 78 422.17411975
#> 79 141.35137136
```
