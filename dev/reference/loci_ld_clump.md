# Clump loci based on a Linkage Disequilibrium threshold

This function uses clumping to remove SNPs at high LD. When used with
its default options, clumping based on MAF is similar to standard
pruning (as done by PLINK with "–indep-pairwise (size+1) 1 thr.r2", but
it results in a better spread of SNPs over the chromosome; see
[`loci_ld_prune()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_prune.md)
for pruning as in PLINK. The algorithm is that of
[`bigsnpr::snp_clumping()`](https://privefl.github.io/bigsnpr/reference/snp_clumping.html):
the loci of each chromosome are visited in order of importance (`S`),
and a locus is kept unless its squared correlation with a more important
locus that is kept, within the window, is above `thr_r2`. See
https://privefl.github.io/bigsnpr/articles/pruning-vs-clumping.html for
more information on the differences between pruning and clumping.

## Usage

``` r
loci_ld_clump(.x, .col = "genotypes", ...)

# S3 method for class 'tbl_df'
loci_ld_clump(.x, .col = "genotypes", ...)

# S3 method for class 'vctrs_bigSNP'
loci_ld_clump(
  .x,
  .col = "genotypes",
  S = NULL,
  thr_r2 = 0.2,
  size = 100/thr_r2,
  exclude = NULL,
  use_positions = TRUE,
  min_shared = 2,
  insufficient = c("keep", "remove"),
  pca = NULL,
  n_pca = NULL,
  n_cores = tidypopgen_cores(),
  return_id = FALSE,
  ...
)
```

## Arguments

- .x:

  a
  [`gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  object

- .col:

  the column to be used when a tibble (or grouped tibble is passed
  directly to the function). This defaults to "genotypes" and can only
  take that value. There is no need for the user to set it, but it is
  included to resolve certain tidyselect operations.

- ...:

  currently not used.

- S:

  A vector of loci statistics which express the importance of each SNP
  (the more important is the SNP, the greater should be the
  corresponding statistic).  
  For example, if `S` follows the standard normal distribution, and
  "important" means significantly different from 0, you must use
  `abs(S)` instead.  
  **If not specified, MAFs are computed and used.**

- thr_r2:

  Threshold over the squared correlation between two SNPs. Default is
  `0.2`.

- size:

  For one SNP, window size around this SNP to compute correlations.
  Default is `100 / thr_r2` for clumping (0.2 -\> 500; 0.1 -\> 1000; 0.5
  -\> 200). If `use_positions = FALSE`, this is a window in number of
  SNPs, otherwise it is a window in kb (genetic distance). Ideally, use
  positions, as they provide a more sensible approach.

- exclude:

  Vector of SNP indices to exclude anyway. For example, can be used to
  exclude long-range LD regions (see Price et al. 2008). Another use can
  be for thresholding with respect to p-values associated with `S`. The
  indices are those of the loci of `.x` (whole numbers between 1 and the
  number of loci); a logical vector with one value per locus (`TRUE` for
  the loci to exclude) also works. Other values are an error.

- use_positions:

  boolean, if TRUE (the default), `size` is in kb, if FALSE size is the
  number of SNPs.

- min_shared:

  the minimum number of individuals genotyped at both loci for their r^2
  to be used. Default is `2`, as in PLINK (with fewer, r^2 is
  undefined).

- insufficient:

  what to do with pairs of loci genotyped together in fewer than
  `min_shared` individuals: `"keep"` (the default) both loci, or
  `"remove"` the less important one, as if they were linked. With `pca`,
  a locus genotyped in too few individuals to fit its regression is kept
  with `"keep"`, and removed with `"remove"` (unless alone on its
  chromosome, which is always kept).

- pca:

  optional
  [`gt_pca`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  object (from
  [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md))
  or numeric matrix with one row per individual (e.g. PC scores, or a
  `Q` matrix from
  [`get_q_matrix()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/get_q_matrix.md))
  to adjust r^2 for population structure (see Details). Default is
  `NULL` (unadjusted r^2).

- n_pca:

  number of leading columns of `pca` to use; `NULL` (the default) uses
  all columns.

- n_cores:

  number of cores to be used. `0` uses all the available cores (see
  [`tidypopgen_cores()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidypopgen_cores.md)).

- return_id:

  boolean on whether the id of SNPs to keep should be returned. It
  defaults to FALSE, which returns a vector of booleans (TRUE or FALSE)

## Value

a boolean vector indicating whether the SNP should be kept (if
'return_id = FALSE', the default), else a vector of SNP indices to be
kept (if 'return_id = TRUE')

## Details

Missing genotypes do not need to be imputed: as in PLINK (`--r2`,
`--indep-pairwise`), the squared correlation (r^2) of the allele counts
of two loci is computed over the individuals genotyped at both. With
complete (or imputed) genotypes, the results are those of
[`bigsnpr::snp_clumping()`](https://privefl.github.io/bigsnpr/reference/snp_clumping.html).
Pairs of loci genotyped together in fewer than `min_shared` individuals
have no reliable r^2: by default, both loci are kept (as in PLINK, for
which r^2 is then undefined); with `insufficient = "remove"`, the less
important locus is removed, as if they were linked. The pairs of loci
whose r^2 is undefined because a locus does not vary over the
individuals genotyped at both are not linked. Imputed genotypes are used
only if the `gen_tibble` is set to use them (see
[`gt_set_imputed()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_set_imputed.md)).

**Pseudohaploid individuals** (marked with
[`gt_pseudohaploid()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pseudohaploid.md),
e.g. ancient DNA with a single read drawn at each locus): a
pseudohaploid genotype is one allele, drawn at each locus from either of
the two chromosomes, independently of the next locus. The squared
correlation of their genotypes is then about a quarter of the r^2 of the
diploid genotypes of the same individuals (the covariance of two loci is
halved, their variances are not), so that linked loci would rarely pass
`thr_r2`. When the individuals include pseudohaploid ones, r^2 is
instead the squared covariance of the genotypes (pseudohaploid genotypes
counted as 0 or 2) divided by the variances expected from the allele
frequencies, 2 p (1 - p) at each locus (capped at 1): it estimates the
r^2 of diploid genotypes for pseudohaploid and diploid individuals
alike, and their mixtures. Within a population, it equals PLINK's r^2 on
diploid data; with population structure (excess homozygosity), it is
somewhat larger. In a test with 295 present-day genomes made
pseudohaploid, PLINK's r^2 found 4% of the pairs of loci with r^2 above
0.4 in the diploid data, and this r^2 96%
(`dev_notes/ld_pseudohaploid.md`). With diploid individuals only, r^2 is
PLINK's.

**Population structure and admixture** (`pca`): population structure
correlates unlinked loci whose allele frequencies differ across
populations or ancestry (the two-locus Wahlund effect; Nei and Li 1973),
causing standard clumping to clump unlinked markers. With `pca` (a
[`gt_pca`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
object from
[`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md),
or a numeric matrix of scores or ancestry proportions such as a `Q`
matrix from
[`get_q_matrix()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/get_q_matrix.md)),
each locus is regressed by least squares on an intercept and the first
`n_pca` columns over its genotyped individuals, and r^2 is the squared
correlation of the residuals over the individuals genotyped at both loci
(Mangin et al. 2012; Li et al. 2023; Bercovich et al. 2025; `PCAone`
matches on complete data, whereas it mean-imputes missing genotypes).
`pca` is typically a PCA of all the loci to be clumped, after quality
control and before clumping (e.g.
[`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
on the same `gen_tibble`), as in `PCAone` (Li et al. 2023), with `n_pca`
chosen from plots of the scores. Include only components capturing
population structure (not relatives, local LD blocks or inversions;
Price et al. 2008) via `n_pca`; `pca` need not use the same loci as
`.x`, and collinear columns (e.g. the last column of `Q`) are dropped
automatically. With pseudohaploid individuals, their squared residuals
are weighted by `1 / 2` in the variance denominator (with r^2 capped at
`1`). Collinear scores among the individuals genotyped at a locus are
dropped from its regression, and loci genotyped in too few individuals
to fit it follow `insufficient`. The adjustment is the same as for
pruning: see the Details of
[`loci_ld_prune()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_prune.md)
for why pseudohaploid squared residuals are weighted, when collinear
scores are dropped, and which loci cannot be estimated.

**Sex chromosomes and mtDNA:** when non-autosomal loci are present (see
[`gt_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)),
genotypes are encoded with sex-specific / haploid ploidy (for both
unadjusted and `pca`-adjusted LD, as well as the default MAF ranking):
on X/Z, homogametic individuals keep diploid 0/1/2 allele counts,
heterogametic individuals are coded 0/2 (with heterozygous calls treated
as missing; equivalent to PLINK 1.9's `--ld-xchr 2`, see
[`loci_ld_prune()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_prune.md)),
and individuals with unknown `sex` are excluded (with a message); on
Y/W, only heterogametic individuals are used (coded 0/1); on MT, all
individuals are coded 0/1 (with heterozygous calls treated as missing).
Autosomal and PAR loci are unaffected.

**Memory:** as in PLINK, r^2 is computed on genotypes packed as bits (64
individuals per word), which takes 3 bits per genotype. Clumping packs
one chromosome at a time, or small chromosomes on all the cores at once
up to 64 MB (e.g. about 1.1 GB for a chromosome of 100,000 loci of
30,000 individuals). With `pca`, a cache of the residuals of loci with
missing genotypes takes up to 64 MB more (or 8 bytes per individual per
core, if that is more).

## References

Privé F., Aschard H., Ziyatdinov A. and Blum M.G.B. (2018) Efficient
analysis of large-scale genome-wide data with two R packages: bigstatsr
and bigsnpr. Bioinformatics 34: 2781-2787.
[doi:10.1093/bioinformatics/bty185](https://doi.org/10.1093/bioinformatics/bty185)

Nei M. and Li W.-H. (1973) Linkage disequilibrium in subdivided
populations. Genetics 75: 213-219.
[doi:10.1093/genetics/75.1.213](https://doi.org/10.1093/genetics/75.1.213)

Price A.L., Weale M.E., Patterson N. et al. (2008) Long-range LD can
confound genome scans in admixed populations. American Journal of Human
Genetics 83: 132-135.
[doi:10.1016/j.ajhg.2008.06.005](https://doi.org/10.1016/j.ajhg.2008.06.005)

Mangin B., Siberchicot A., Nicolas S., Doligez A., This P. and
Cierco-Ayrolles C. (2012) Novel measures of linkage disequilibrium that
correct the bias due to population structure and relatedness. Heredity
108: 285-291.
[doi:10.1038/hdy.2011.73](https://doi.org/10.1038/hdy.2011.73)

Li Z., Meisner J. and Albrechtsen A. (2023) Fast and accurate
out-of-core PCA framework for large scale biobank data. Genome Research
33: 1599-1608.
[doi:10.1101/gr.277525.122](https://doi.org/10.1101/gr.277525.122)

Bercovich U., Rasmussen M.S., Li Z., Wiuf C. and Albrechtsen A. (2025)
Measuring linkage disequilibrium and improvement of pruning and clumping
in structured populations. Genetics 229: iyaf009.
[doi:10.1093/genetics/iyaf009](https://doi.org/10.1093/genetics/iyaf009)

## See also

[`bigsnpr::snp_clumping()`](https://privefl.github.io/bigsnpr/reference/snp_clumping.html),
whose algorithm this function follows;
[`loci_ld_prune()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_prune.md)
for pruning as in PLINK;
[`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
and
[`get_q_matrix()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/get_q_matrix.md)
for `pca`.

## Examples

``` r
# (the example has missing genotypes, which do not need to be imputed)
example_gt <- load_example_gt("gen_tbl")

# To return a boolean vector indicating whether the SNP should be kept
example_gt %>% loci_ld_clump()
#> [1]  TRUE  TRUE FALSE  TRUE  TRUE FALSE
# To return a vector of SNP indices to be kept
example_gt %>% loci_ld_clump(return_id = TRUE)
#> [1] 1 2 4 5
# Ancestry-adjusted clumping accounting for the top 2 principal components
pca <- gt_pca(example_gt, k = 3, n_cores = 1)
example_gt %>% loci_ld_clump(pca = pca, n_pca = 2, n_cores = 1)
#> [1]  TRUE FALSE FALSE FALSE  TRUE FALSE
```
