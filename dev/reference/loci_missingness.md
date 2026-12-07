# Estimate missingness at each locus

Estimate the rate of missingness at each locus. This function has an
efficient method to support grouped `gen_tibble` objects, which can
return a tidied tibble, a list, or a matrix.

## Usage

``` r
loci_missingness(
  .x,
  .col = "genotypes",
  as_counts = FALSE,
  n_cores = tidypopgen_cores(),
  block_size,
  type,
  ...
)

# S3 method for class 'tbl_df'
loci_missingness(
  .x,
  .col = "genotypes",
  as_counts = FALSE,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(nrow(.x), 1),
  ...
)

# S3 method for class 'vctrs_bigSNP'
loci_missingness(
  .x,
  .col = "genotypes",
  as_counts = FALSE,
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(length(.x), 1),
  ...
)

# S3 method for class 'grouped_gen_tbl'
loci_missingness(
  .x,
  .col = "genotypes",
  as_counts = FALSE,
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

- as_counts:

  boolean defining whether the count of NAs (rather than the rate)
  should be returned. It defaults to FALSE (i.e. rates are returned by
  default).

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

- ...:

  other arguments passed to specific methods.

## Value

a vector of frequencies, one per locus

## Details

When a `gen_tibble` has loci on sex chromosomes or mtDNA (recognised
from their names or declared with
[`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)),
missingness follows sex-specific ploidy (matching PLINK's 0/2 coding of
hemizygous calls):

- **Autosomes and PAR:** all individuals are eligible; missing genotypes
  are `NA`.

- **X (or Z in ZW systems):** individuals of known sex are eligible (for
  the heterogametic sex, males on X and females on Z, heterozygous
  haploid calls are also counted as missing); individuals of unknown sex
  (or without a `sex` column) are excluded from both the missing count
  and the denominator (returning `0` counts and `NaN` rates when no
  individuals are eligible), with an informative message.

- **Y (or W in ZW systems):** only the heterogametic sex (males on Y,
  females on W) is eligible (heterozygous haploid calls are counted as
  missing); the homogametic sex and individuals of unknown sex are
  excluded from both the missing count and the denominator. When no
  individuals in a group (or dataset) are eligible, counts are `0` and
  rates are `NaN` (as for empty groups).

- **MT:** all individuals are eligible and haploid (heterozygous calls
  are counted as missing), regardless of sex.

Pass the `gen_tibble` (rather than its `genotypes` column alone) so that
the `sex` column can be used on X, Y, Z and W; see
[`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md)
to check or infer sex from sex-chromosome genotypes. To treat a sex
chromosome or mtDNA as an autosome instead, declare it with
[`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md).

## Examples

``` r
example_gt <- load_example_gt("gen_tbl")

# For missingness
example_gt %>% loci_missingness()
#> [1] 0.0000000 0.1428571 0.0000000 0.1428571 0.1428571 0.1428571

# For missingness per locus per population
example_gt %>%
  group_by(population) %>%
  loci_missingness()
#> # A tibble: 18 × 3
#>    loci  group value
#>    <chr> <chr> <dbl>
#>  1 rs1   pop1  0    
#>  2 rs1   pop2  0    
#>  3 rs1   pop3  0    
#>  4 rs2   pop1  0    
#>  5 rs2   pop2  0.5  
#>  6 rs2   pop3  0    
#>  7 rs3   pop1  0    
#>  8 rs3   pop2  0    
#>  9 rs3   pop3  0    
#> 10 rs4   pop1  0.333
#> 11 rs4   pop2  0    
#> 12 rs4   pop3  0    
#> 13 rs5   pop1  0    
#> 14 rs5   pop2  0    
#> 15 rs5   pop3  0.5  
#> 16 rs6   pop1  0    
#> 17 rs6   pop2  0    
#> 18 rs6   pop3  0.5  
# alternatively, return a list of populations with their missingness
example_gt %>%
  group_by(population) %>%
  loci_missingness(type = "list")
#> [[1]]
#> [1] 0.0000000 0.0000000 0.0000000 0.3333333 0.0000000 0.0000000
#> 
#> [[2]]
#> [1] 0.0 0.5 0.0 0.0 0.0 0.0
#> 
#> [[3]]
#> [1] 0.0 0.0 0.0 0.0 0.5 0.5
#> 
# or a matrix with populations in columns and loci in rows
example_gt %>%
  group_by(population) %>%
  loci_missingness(type = "matrix")
#> Matrix with character rownames and character colnames
#> Dimensions: 6 x 3 
#>          pop1 pop2 pop3
#> rs1 0.0000000  0.0  0.0
#> rs2 0.0000000  0.5  0.0
#> rs3 0.0000000  0.0  0.0
#> rs4 0.3333333  0.0  0.0
#> rs5 0.0000000  0.0  0.5
#> rs6 0.0000000  0.0  0.5
# or within reframe (not recommended, as it much less efficient
# than using it directly as shown above)
example_gt %>%
  group_by(population) %>%
  reframe(missing = loci_missingness(genotypes))
#> # A tibble: 18 × 2
#>    population missing
#>    <chr>        <dbl>
#>  1 pop1         0    
#>  2 pop1         0    
#>  3 pop1         0    
#>  4 pop1         0.333
#>  5 pop1         0    
#>  6 pop1         0    
#>  7 pop2         0    
#>  8 pop2         0.5  
#>  9 pop2         0    
#> 10 pop2         0    
#> 11 pop2         0    
#> 12 pop2         0    
#> 13 pop3         0    
#> 14 pop3         0    
#> 15 pop3         0    
#> 16 pop3         0    
#> 17 pop3         0.5  
#> 18 pop3         0.5  
```
