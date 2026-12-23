# Estimate nucleotide diversity (pi) at each locus

Estimate nucleotide diversity (\\\pi\\) at each locus, accounting for
missing values.

## Usage

``` r
loci_pi(.x, .col = "genotypes", n_cores, block_size, type, ...)

# S3 method for class 'tbl_df'
loci_pi(
  .x,
  .col = "genotypes",
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(nrow(.x), 1),
  ...
)

# S3 method for class 'vctrs_bigSNP'
loci_pi(
  .x,
  .col = "genotypes",
  n_cores = tidypopgen_cores(),
  block_size = bigstatsr::block_size(length(.x), 1),
  ...
)

# S3 method for class 'grouped_gen_tbl'
loci_pi(
  .x,
  .col = "genotypes",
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

  other arguments passed to specific methods, currently unused.

## Value

a vector of frequencies, one per locus

## Details

Nucleotide diversity is estimated as

\$\$ \pi = \frac{c_0 c_1}{n(n - 1)/2}, \$\$

where:

- \\c_0\\ is the number of observed copies of allele 0,

- \\c_1\\ is the number of observed copies of allele 1,

- \\n = c_0 + c_1\\ is the total number of non-missing allele copies at
  the locus.

Missing values are accommodated by computing \\n\\, \\c_0\\, and \\c_1\\
using only non-missing genotype data. For polyploid data, each
individual contributes a number of allele copies equal to its ploidy.

This corresponds to the unbiased gene diversity estimator of Nei and
Roychoudhury (1974) and is applicable to diploid, polyploid
mixed-ploidy, and pseudohaploid `gen_tibble` objects alike.

On sex chromosomes (X, Y, Z, W) and the mitochondrial genome (MT; see
[`gt_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)),
allele counts use sex-specific / haploid ploidy: homogametic individuals
contribute their full ploidy on X/Z and are excluded on Y/W,
heterogametic individuals contribute one allele on X/Z and Y/W (with
heterozygous haploid calls treated as missing), and all individuals
contribute one allele on MT. Individuals with unknown `sex` are excluded
on X, Y, Z and W (with a message).

Pi is computed from the allele counts however small the sample, so it is
defined whenever there are at least two valid allele copies at a locus
(\\n \ge 2\\), and `NA` otherwise (e.g. at a locus where the only valid
genotype is that of a single haploid or pseudohaploid individual, or
where all genotypes are missing). A single diploid individual thus has a
pi of 1 at loci where it is heterozygous and 0 where it is homozygous,
whether it is alone in an ungrouped
[`gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
or forms a group of its own in a grouped one.

## Examples

``` r
example_gt <- load_example_gt("grouped_gen_tbl")

# For pi
example_gt %>% loci_pi()
#> # A tibble: 18 × 3
#>    loci  group value
#>    <chr> <chr> <dbl>
#>  1 rs1   pop1  0.533
#>  2 rs1   pop2  0.5  
#>  3 rs1   pop3  0    
#>  4 rs2   pop1  0.533
#>  5 rs2   pop2  0    
#>  6 rs2   pop3  0.5  
#>  7 rs3   pop1  0    
#>  8 rs3   pop2  0    
#>  9 rs3   pop3  0.5  
#> 10 rs4   pop1  0.667
#> 11 rs4   pop2  0.5  
#> 12 rs4   pop3  0    
#> 13 rs5   pop1  0.6  
#> 14 rs5   pop2  0.5  
#> 15 rs5   pop3  1    
#> 16 rs6   pop1  0.333
#> 17 rs6   pop2  0.5  
#> 18 rs6   pop3  1    

# For pi per locus per population
example_gt %>%
  group_by(population) %>%
  loci_pi()
#> # A tibble: 18 × 3
#>    loci  group value
#>    <chr> <chr> <dbl>
#>  1 rs1   pop1  0.533
#>  2 rs1   pop2  0.5  
#>  3 rs1   pop3  0    
#>  4 rs2   pop1  0.533
#>  5 rs2   pop2  0    
#>  6 rs2   pop3  0.5  
#>  7 rs3   pop1  0    
#>  8 rs3   pop2  0    
#>  9 rs3   pop3  0.5  
#> 10 rs4   pop1  0.667
#> 11 rs4   pop2  0.5  
#> 12 rs4   pop3  0    
#> 13 rs5   pop1  0.6  
#> 14 rs5   pop2  0.5  
#> 15 rs5   pop3  1    
#> 16 rs6   pop1  0.333
#> 17 rs6   pop2  0.5  
#> 18 rs6   pop3  1    
# alternatively, return a list of populations with their pi
example_gt %>%
  group_by(population) %>%
  loci_pi(type = "list")
#> [[1]]
#> [1] 0.5333333 0.5333333 0.0000000 0.6666667 0.6000000 0.3333333
#> 
#> [[2]]
#> [1] 0.5 0.0 0.0 0.5 0.5 0.5
#> 
#> [[3]]
#> [1] 0.0 0.5 0.5 0.0 1.0 1.0
#> 
# or a matrix with populations in columns and loci in rows
example_gt %>%
  group_by(population) %>%
  loci_pi(type = "matrix")
#> Matrix with character rownames and character colnames
#> Dimensions: 6 x 3 
#>          pop1 pop2 pop3
#> rs1 0.5333333  0.5  0.0
#> rs2 0.5333333  0.0  0.5
#> rs3 0.0000000  0.0  0.5
#> rs4 0.6666667  0.5  0.0
#> rs5 0.6000000  0.5  1.0
#> rs6 0.3333333  0.5  1.0
# or within reframe (not recommended, as it much less efficient
# than using it directly as shown above)
example_gt %>%
  group_by(population) %>%
  reframe(pi = loci_pi(genotypes))
#> # A tibble: 18 × 2
#>    population    pi
#>    <chr>      <dbl>
#>  1 pop1       0.533
#>  2 pop1       0.533
#>  3 pop1       0    
#>  4 pop1       0.667
#>  5 pop1       0.6  
#>  6 pop1       0.333
#>  7 pop2       0.5  
#>  8 pop2       0    
#>  9 pop2       0    
#> 10 pop2       0.5  
#> 11 pop2       0.5  
#> 12 pop2       0.5  
#> 13 pop3       0    
#> 14 pop3       0.5  
#> 15 pop3       0.5  
#> 16 pop3       0    
#> 17 pop3       1    
#> 18 pop3       1    
```
