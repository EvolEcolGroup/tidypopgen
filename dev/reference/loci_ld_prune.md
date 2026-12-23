# Prune loci based on a Linkage Disequilibrium threshold, as PLINK

This function prunes loci in LD as `plink --indep-pairwise` (PLINK 1.9)
does, and returns the same loci. A window of `window_size` loci (or of
`window_size` kb, with `window_in_kb = TRUE`) moves along each
chromosome by `step_size` loci. Within each window, pairs of loci whose
squared correlation (r^2) is above `thr_r2` are found in order, and the
locus with the lower minor allele frequency of each pair is removed (the
later one when their frequencies are equal), until no such pair remains.
Loci with no variance (e.g. monomorphic loci) are removed, as in PLINK;
but, also as in PLINK, a locus alone on its chromosome, or alone in the
first window of its chromosome (with a window in kb), is kept even if it
has no variance. Clumping
([`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md))
gives a better spread of loci along the chromosomes.

## Usage

``` r
loci_ld_prune(.x, .col = "genotypes", ...)

# S3 method for class 'tbl_df'
loci_ld_prune(.x, .col = "genotypes", ...)

# S3 method for class 'vctrs_bigSNP'
loci_ld_prune(
  .x,
  .col = "genotypes",
  window_size,
  step_size,
  thr_r2,
  window_in_kb = FALSE,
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

- window_size:

  the size of the window: a number of loci (at least 2), or, with
  `window_in_kb = TRUE`, a distance in kb.

- step_size:

  the number of loci by which the window moves (PLINK recommends 1 with
  windows in kb). With a window of a number of loci, it should not be
  larger than `window_size`.

- thr_r2:

  the threshold of r^2 above which two loci are linked (at least 0, and
  less than 1).

- window_in_kb:

  boolean: is `window_size` a distance in kb (`TRUE`), or a number of
  loci (`FALSE`, the default)?

- min_shared:

  the minimum number of individuals genotyped at both loci for their r^2
  to be used. Default is `2`, as in PLINK (with fewer, r^2 is
  undefined).

- insufficient:

  what to do with pairs of loci genotyped together in fewer than
  `min_shared` individuals: `"keep"` (the default) both loci, or
  `"remove"` the one with the lower minor allele frequency, as if they
  were linked. With `pca`, a locus genotyped in too few individuals to
  fit its regression is kept with `"keep"`, and removed with `"remove"`
  (unless alone on its chromosome).

- pca:

  optional
  [`gt_pca`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  object (from
  [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md))
  or numeric matrix with one row per individual (e.g. PC scores, or a
  `Q` matrix from
  [`get_q_matrix()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/get_q_matrix.md))
  to adjust r^2 for population structure (see Details). Default is
  `NULL` (unadjusted PLINK r^2).

- n_pca:

  number of leading columns of `pca` to use; `NULL` (the default) uses
  all columns.

- n_cores:

  number of cores to be used: chromosomes are pruned in parallel, each
  on one core (as PLINK prunes each chromosome on its own); the loci
  kept do not depend on `n_cores`. `0` uses all the available cores (see
  [`tidypopgen_cores()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidypopgen_cores.md)).

- return_id:

  boolean on whether the id of SNPs to keep should be returned. It
  defaults to FALSE, which returns a vector of booleans (TRUE or FALSE)

## Value

a boolean vector indicating whether each locus is kept (as the loci of
`plink --indep-pairwise` in the `.prune.in` file), or a vector of the
indices of the loci kept (with `return_id = TRUE`)

## Details

Missing genotypes do not need to be imputed: as in PLINK, r^2 is the
squared correlation of the allele counts of two loci over the
individuals genotyped at both. Pairs of loci genotyped together in fewer
than `min_shared` individuals have no reliable r^2: by default, they are
not considered linked (as in PLINK, for which r^2 is then undefined);
with `insufficient = "remove"`, the locus with the lower minor allele
frequency is removed, as if they were linked. Imputed genotypes are used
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
so standard LD pruning disproportionately removes high-\\F\_{ST}\\
markers. With `pca` (a
[`gt_pca`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
object from
[`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md),
or a numeric matrix of scores or ancestry proportions such as a `Q`
matrix from
[`get_q_matrix()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/get_q_matrix.md)),
each locus is regressed by least squares on an intercept and the first
`n_pca` columns over the individuals genotyped at that locus, and r^2 is
the squared correlation of the residuals over the individuals genotyped
at both loci (Mangin et al. 2012; Li et al. 2023; Bercovich et al. 2025;
`PCAone` matches on complete data, whereas it mean-imputes missing
genotypes). As in `PCAone` (Li et al. 2023), `pca` is typically a PCA of
all the loci to be pruned, after quality control and before pruning
(e.g.
[`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
on the same `gen_tibble`), with `n_pca` chosen from plots of the scores.
Include only components capturing population structure (not relatives,
local LD blocks or inversions; Price et al. 2008) via `n_pca`; `pca`
need not use the same loci as `.x`, and collinear columns (such as the
last column of `Q`) are dropped automatically. With pseudohaploid
individuals, weighting their squared residuals by `1 / 2` in the
variance denominator (with r^2 capped at `1`) removes both the 4-fold
deflation and the excess-homozygosity bias. Loci with no raw genotype
variance are still pruned as monomorphic. When the scores of the
individuals genotyped at a locus are collinear (e.g. a locus not
genotyped in a whole population, with near-hard ancestry proportions
from a `Q` matrix), the collinear directions (along which the scores
vary by less than about 1e-6 of their largest spread) are dropped from
its regression, much as [`lm()`](https://rdrr.io/r/stats/lm.html) drops
collinear columns. Loci genotyped in no more individuals than the
regression has coefficients cannot be estimated, and have no r^2 with
any locus: they are kept with `insufficient = "keep"`, and removed with
`insufficient = "remove"` (unless alone on their chromosome: such loci
are always kept). The coefficients are counted over all the individuals:
an intercept and one per column of `pca` used, less the columns
collinear over all the individuals (such as the last column of `Q`),
even if more directions are dropped at a locus.

**Memory:** as in PLINK, r^2 is computed on genotypes packed as bits (64
individuals per word), which takes 3 bits per genotype. Pruning packs at
most one chromosome at a time, or 64 MB if that is more (e.g. about 1.1
GB for 100,000 loci of 30,000 individuals), and often only the loci of a
window on each core. With `pca`, a cache of the residuals of loci with
missing genotypes takes up to 64 MB more (or 8 bytes per individual per
core, if that is more).

**Sex chromosomes and mtDNA:** when non-autosomal loci are present (see
[`gt_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)),
genotypes are encoded with sex-specific / haploid ploidy (for both
unadjusted and `pca`-adjusted LD, as well as the MAF ranking): on X/Z,
homogametic individuals keep diploid 0/1/2 allele counts, heterogametic
individuals are coded 0/2 (with heterozygous calls treated as missing;
equivalent to PLINK 1.9's `--ld-xchr 2`), so that both sexes have the
same expected dosage and r^2 does not depend on which allele is the
reference, and individuals with unknown `sex` are excluded (with a
message); on Y/W, only heterogametic individuals are used (coded 0/1);
on MT, all individuals are coded 0/1 (with heterozygous calls treated as
missing). Autosomal and PAR loci are unaffected.

Differences from PLINK: all individuals are used (PLINK uses only
founders); and loci on chromosome "0" (unplaced) are pruned as those of
any other chromosome, whereas PLINK ignores them and lists them in
neither its *.prune.in* nor its *.prune.out* file (so that `--extract`
with *.prune.in* drops them, but `--exclude` with *.prune.out* keeps
them).

## References

Purcell S. et al. (2007) PLINK: a tool set for whole-genome association
and population-based linkage analyses. American Journal of Human
Genetics 81: 559-575.
[doi:10.1086/519795](https://doi.org/10.1086/519795)

Chang C.C. et al. (2015) Second-generation PLINK: rising to the
challenge of larger and richer datasets. GigaScience 4: 7.
[doi:10.1186/s13742-015-0047-8](https://doi.org/10.1186/s13742-015-0047-8)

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

[`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md)
for clumping;
[`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
and
[`get_q_matrix()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/get_q_matrix.md)
for `pca`.

## Examples

``` r
# (the example has missing genotypes, which do not need to be imputed)
example_gt <- load_example_gt("gen_tbl")

# as plink --indep-pairwise 4 1 0.2
example_gt %>% loci_ld_prune(window_size = 4, step_size = 1, thr_r2 = 0.2)
#> [1]  TRUE  TRUE FALSE  TRUE  TRUE FALSE
# the indices of the loci kept
example_gt %>%
  loci_ld_prune(window_size = 4, step_size = 1, thr_r2 = 0.2,
    return_id = TRUE
  )
#> [1] 1 2 4 5
# ancestry-adjusted pruning accounting for the top 2 principal components
pca <- gt_pca(example_gt, k = 3, n_cores = 1)
example_gt %>%
  loci_ld_prune(
    window_size = 4, step_size = 1, thr_r2 = 0.2,
    pca = pca, n_pca = 2, n_cores = 1
  )
#> [1]  TRUE FALSE FALSE FALSE  TRUE FALSE
```
