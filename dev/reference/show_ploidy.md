# Show the ploidy information of a `gen_tibble`

Extract the ploidy information from a `gen_tibble`. NOTE that this
function does not return the ploidy level for each individual (that is
obtained with
[`indiv_ploidy`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_ploidy.md));
instead, it returns an integer which is either the ploidy level of all
individuals (e.g. 2 indicates all individuals are diploid), or a 0 to
indicate mixed ploidy. The special case of -2 is used to indicate the
presence of pseudo-haploids (i.e. individuals with a ploidy of 2 but for
which we only have information for one allele; the dosages are 0 or 2
for these individuals).

## Usage

``` r
show_ploidy(.x, ...)

# S3 method for class 'tbl_df'
show_ploidy(.x, ...)

# S3 method for class 'vctrs_bigSNP'
show_ploidy(.x, ...)
```

## Arguments

- .x:

  a vector of class `vctrs_bigSNP` (usually the `genotype` column of a
  [`gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  object), or a
  [`gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md).

- ...:

  currently unused.

## Value

the ploidy (0 indicates mixed ploidy)

## Details

The ploidy is updated whenever individuals are dropped, however they are
subset (e.g. with
[`filter()`](https://dplyr.tidyverse.org/reference/filter.html),
[`slice()`](https://dplyr.tidyverse.org/reference/slice.html), `[` or in
grouped computations): a mixed ploidy (0) becomes the ploidy of the
remaining individuals if they all share one (e.g. 2 for the diploids of
a dataset with diploids and tetraploids, so that functions that need
diploid data accept them), and pseudo-haploid data (-2) become diploid
(2) once no pseudo-haploid individual remains. It is also updated when
individuals are combined (e.g. with
[`dplyr::bind_rows()`](https://dplyr.tidyverse.org/reference/bind_rows.html))
or assigned (e.g. `x$genotypes[1:2] <- y$genotypes`), so that it
describes all the individuals. Pseudo-haploid genotypes can not be put
into genotypes that are not flagged as pseudo-haploid by functions that
keep the flag of the latter (e.g.
[`dplyr::rows_update()`](https://dplyr.tidyverse.org/reference/rows.html),
or `x[i, ] <- y`), which would take them as haploids:
[`dplyr::bind_rows()`](https://dplyr.tidyverse.org/reference/bind_rows.html),
[`rbind()`](https://rdrr.io/r/base/cbind.html) and `[<-` on the
genotypes column flag the result as pseudo-haploid.

## See also

[`indiv_ploidy()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_ploidy.md)

## Examples

``` r
example_gt <- load_example_gt("gen_tbl")

example_gt %>% show_ploidy()
#> [1] 2
```
