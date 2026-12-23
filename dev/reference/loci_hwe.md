# Test Hardy-Weinberg equilibrium at each locus

Return the p-value from an exact test of Hardy-Weinberg equilibrium
(HWE).

## Usage

``` r
loci_hwe(.x, .col = "genotypes", ...)

# S3 method for class 'tbl_df'
loci_hwe(
  .x,
  .col = "genotypes",
  mid_p = TRUE,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(nrow(.x), 1),
  ...
)

# S3 method for class 'vctrs_bigSNP'
loci_hwe(
  .x,
  .col = "genotypes",
  mid_p = TRUE,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(length(.x), 1),
  ...
)

# S3 method for class 'grouped_gen_tbl'
loci_hwe(
  .x,
  .col = "genotypes",
  mid_p = TRUE,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(nrow(.x), 1),
  type = c("tidy", "list", "matrix"),
  ...
)
```

## Arguments

- .x:

  a vector of class `vctrs_bigSNP` (usually the `genotypes` column of a
  [`gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  object), or a
  [`gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md).

- .col:

  the column to be used when a tibble (or grouped tibble is passed
  directly to the function). This defaults to "genotypes" and can only
  take that value. There is no need for the user to set it, but it is
  included to resolve certain tidyselect operations.

- ...:

  not used.

- mid_p:

  boolean on whether the mid-p value should be computed. Default is
  TRUE, as in PLINK.

- n_cores:

  number of cores to be used, it defaults to
  [`tidypopgen_cores()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidypopgen_cores.md).
  `0` uses all the available cores (see
  [`tidypopgen_cores()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidypopgen_cores.md)).

- block_size:

  maximum number of loci read at once.

- type:

  type of object to return, if using grouped method. One of "tidy",
  "list", or "matrix". Default is "tidy". Data can be grouped by more
  than one variable: groups are then labelled by the values of the
  grouping variables pasted with "." (e.g. `pop1.F`), and the "tidy"
  output has one column per grouping variable rather than a single
  `group` column. The `group` column, or the columns of the grouping
  variables, keep the type of the grouping variables (e.g. a factor
  keeps its levels), so that groups stay in their order when the output
  is sorted or plotted.

## Value

a vector of probabilities from HWE exact test, one per locus. For a
grouped
[`gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md),
empty groups (e.g. from `group_by(.drop = FALSE)`) are NA.

## Details

On autosomes and pseudo-autosomal regions (PAR), this computes the
diploid exact test of Wigginton et al. (2005), with the mid-p adjustment
of Graffelman & Moreno (2013) when `mid_p = TRUE`.

On sex chromosomes (X in XY systems, Z in ZW systems; see
[`gt_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)),
this computes the exact test of Graffelman & Weir (2016), combining
diploid genotype counts from homogametic individuals (females on X,
males on Z) with haploid allele counts from heterogametic individuals
(males on X, females on Z, treating any heterozygous haploid call as
missing). Individuals with unknown `sex` are excluded on X/Z (with a
message), and groups without homogametic genotypes (which have no
heterozygotes to test) return `NA`. On haploid non-recombining
chromosomes (Y, W and MT), HWE is not defined and `NA` is returned. The
X-chromosome test is equivalent to PLINK 2's `.hardy.x` test (except
that PLINK 2 gives a p-value of 1, or a mid-p value of 0.5, to loci
without homogametic genotypes).

## References

Wigginton JE, Cutler DJ, Abecasis GR (2005) A note on exact tests of
Hardy-Weinberg equilibrium. American Journal of Human Genetics
76:887-893. [doi:10.1086/429864](https://doi.org/10.1086/429864)

Graffelman J, Moreno V (2013) The mid p-value in exact tests for
Hardy-Weinberg equilibrium. Statistical Applications in Genetics and
Molecular Biology 12:433-448.
[doi:10.1515/sagmb-2012-0039](https://doi.org/10.1515/sagmb-2012-0039)

Graffelman J, Weir BS (2016) Testing for Hardy-Weinberg equilibrium at
biallelic genetic markers on the X chromosome. Heredity 116:558-568.
[doi:10.1038/hdy.2016.20](https://doi.org/10.1038/hdy.2016.20)

## Author

the C++ algorithm was written by Christopher Chang for PLINK 1.90, based
on original code by Jan Wigginton (the code was released under GPL3).

## Examples

``` r
example_gt <- load_example_gt("gen_tbl")

# For HWE
example_gt %>% loci_hwe()
#> [1] 0.7552448 0.6969697 0.5000000 0.6363636 0.6969697 0.6363636

# For loci_hwe per locus per population, use reframe
example_gt %>%
  group_by(population) %>%
  reframe(loci_hwe = loci_hwe(genotypes))
#> # A tibble: 18 × 2
#>    population loci_hwe
#>    <chr>         <dbl>
#>  1 pop1          0.6  
#>  2 pop1          0.6  
#>  3 pop1          0.5  
#>  4 pop1          0.667
#>  5 pop1          0.7  
#>  6 pop1          0.5  
#>  7 pop2          0.5  
#>  8 pop2          0.5  
#>  9 pop2          0.5  
#> 10 pop2          0.5  
#> 11 pop2          0.5  
#> 12 pop2          0.5  
#> 13 pop3          0.5  
#> 14 pop3          0.5  
#> 15 pop3          0.5  
#> 16 pop3          0.5  
#> 17 pop3          0.5  
#> 18 pop3          0.5  
```
