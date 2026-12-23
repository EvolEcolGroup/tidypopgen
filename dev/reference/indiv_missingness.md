# Estimate individual missingness

Estimate missingness for each individual (i.e. the proportion or count
of missing genotypes in an individual).

## Usage

``` r
indiv_missingness(
  .x,
  as_counts,
  block_size,
  n_cores = tidypopgen_cores(),
  sex_chromosomes = FALSE,
  ...
)

# S3 method for class 'tbl_df'
indiv_missingness(
  .x,
  as_counts = FALSE,
  block_size = bigstatsr::block_size(nrow(.x), 1),
  n_cores = tidypopgen_cores(),
  sex_chromosomes = FALSE,
  ...
)

# S3 method for class 'grouped_gen_tbl'
indiv_missingness(
  .x,
  as_counts = FALSE,
  block_size = bigstatsr::block_size(nrow(.x), 1),
  n_cores = tidypopgen_cores(),
  sex_chromosomes = FALSE,
  ...
)

# S3 method for class 'vctrs_bigSNP'
indiv_missingness(
  .x,
  as_counts = FALSE,
  block_size = bigstatsr::block_size(length(.x), 1),
  n_cores = tidypopgen_cores(),
  sex_chromosomes = FALSE,
  ...
)
```

## Arguments

- .x:

  a vector of class `vctrs_bigSNP` (usually the `genotypes` column of a
  [`gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  object), or a
  [`gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  (grouped or not).

- as_counts:

  boolean defining whether the count of missing genotypes (rather than
  the proportion) should be returned. Defaults to `FALSE`.

- block_size:

  number of loci in each block of the computation (user interrupts are
  checked between blocks). It is rounded down to a multiple of 4 loci
  per thread, with at least 4 loci per thread.

- n_cores:

  number of cores to be used, it defaults to
  [`tidypopgen_cores()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidypopgen_cores.md).
  `0` uses all the available cores (see
  [`tidypopgen_cores()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidypopgen_cores.md)).

- sex_chromosomes:

  boolean defining whether sex chromosomes (X, Y, Z, W) and mtDNA (MT)
  should be included using sex-specific eligibility rules (see Details).
  Defaults to `FALSE` (autosomal and PAR loci only).

- ...:

  currently unused.

## Value

a vector of missingness, one value per individual in the
[`gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md).

## Details

By default (`sex_chromosomes = FALSE`), only autosomal loci and
pseudo-autosomal regions (PAR) are used, leaving out sex chromosomes (X,
Y, Z, W) and mtDNA (MT) with a message (see
[`gt_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)).
This matches
[`qc_report_indiv()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/qc_report_indiv.md)
and ensures individuals of different sexes are compared on the same set
of diploid loci.

When `sex_chromosomes = TRUE`, sex chromosomes and mtDNA are included
using sex-specific eligibility:

- Homogametic individuals (females in XY, males in ZW) are evaluated on
  autosomes, PAR, X/Z and MT, and excluded from Y/W (so absent Y/W calls
  do not inflate their missingness).

- Heterogametic individuals (males in XY, females in ZW) are evaluated
  on all chromosome classes; heterozygous genotypes on hemizygous
  chromosomes (X/Z, Y/W and MT) are counted as missing.

- Individuals with unknown `sex` (or when `indiv_missingness()` is
  called on a bare `genotypes` column without `sex`) are excluded from
  X, Y, Z and W (with a message) and evaluated on autosomes, PAR and MT
  only.

- On MT, heterozygous genotypes are counted as missing for all
  individuals.

- Individuals with zero eligible loci receive `NaN` when
  `as_counts = FALSE` and `0` when `as_counts = TRUE`.

With `sex_chromosomes = TRUE`, results are equivalent to PLINK's
`--missing` on a fileset already cleaned with
`--set-hh-missing --set-mixed-mt-missing --make-bed`, for known-sex
individuals.

On a grouped
[`gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md),
missingness is computed for all the individuals in a single pass over
the genotypes (it does not depend on the groups), and returned in the
order of the rows. Within a grouped `mutate()` or `summarise()`, `dplyr`
calls `indiv_missingness()` on the genotypes of each group in turn: this
gives the same values, but reads the genotypes once for each group. With
many groups and large datasets, compute it on the whole grouped tibble
instead (e.g.
`grouped_gt$missingness <- indiv_missingness(grouped_gt)`), or before
grouping.

## Examples

``` r
example_gt <- load_example_gt("gen_tbl")

example_gt %>% indiv_missingness()
#> [1] 0.0000000 0.1666667 0.1666667 0.0000000 0.0000000 0.1666667 0.1666667

# For missingness as counts:
example_gt %>% indiv_missingness(as_counts = TRUE)
#> [1] 0 1 1 0 0 1 1
```
