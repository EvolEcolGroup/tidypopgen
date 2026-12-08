# Set the ploidy of a `gen_tibble` to include pseudohaploids

If a `gen_tibble` includes pseudohaploid data, its ploidy is set to -2
to indicate that some individuals are coded as pseudohaploids. The
ploidy of the individuals is updated, with pseudohaploids set to 1 and
diploids set to 2. However, the dosages are not changed, meaning that
pseudohaploids are still coded as 0 or 2. If the `gen_tibble` is already
set to pseudohaploid, running gt_pseudohaploid will update the ploidy
values again, if pseudohaploid individuals have been removed then ploidy
is reset to 2. Subsetting the individuals (e.g. with
[`filter()`](https://rdrr.io/r/stats/filter.html) or `slice()`) also
resets the ploidy to 2 once no pseudohaploid individual remains.

## Usage

``` r
gt_pseudohaploid(x, test_n_loci = NULL, n_cores = tidypopgen_cores())
```

## Arguments

- x:

  a `gen_tibble` object

- test_n_loci:

  the number of loci to test to determine if an individual is
  pseudohaploid: if `NULL` (the default), all the autosomal loci are
  tested; otherwise, the first `test_n_loci` autosomal loci only. If
  there are no heterozygotes among the tested loci, the individual is
  considered a pseudohaploid.

- n_cores:

  number of cores to be used, it defaults to
  [`tidypopgen_cores()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidypopgen_cores.md).
  `0` uses all the available cores (see
  [`tidypopgen_cores()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidypopgen_cores.md)).

## Value

a `gen_tibble` object with the ploidy set to -2 and the individual
ploidy values updated to 1 or 2.

## Details

An individual is considered pseudohaploid if it has no heterozygous
genotype on the autosomal loci tested (loci on sex chromosomes and mtDNA
are not used, see
[`gt_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)).
By default, all the autosomal loci are tested, which reads every
genotype once. Testing only the first `test_n_loci` loci is faster, but
a diploid individual with few genotypes among them (e.g. a low-coverage
ancient sample) may then have no heterozygote among them by chance, and
is called pseudohaploid; an individual with no genotype among them is
kept as diploid, with a message. ADMIXTOOLS 2 tests the first 1,000 loci
(`extract_f2(adjust_pseudohaploid = TRUE)`).

## References

Maier R, Flegontov P, Flegontova O, Isildak U, Changmai P, Reich D
(2023) On the limits of fitting complex models of population history to
f-statistics. eLife 12:e85492.

## Examples

``` r
example_gt <- load_example_gt("gen_tbl")

# Detect pseudohaploids and set ploidy for the whole gen_tibble (testing
# only the first 3 loci: on all 6, every individual of these diploid data
# has a heterozygote)
example_gt <- example_gt %>% gt_pseudohaploid(test_n_loci = 3)

# Ploidy is now set to -2
show_ploidy(example_gt)
#> [1] -2

# Individual ploidy now varies between 1 (pseudohaploid) and 2 (diploid)
indiv_ploidy(example_gt)
#> [1] 2 2 1 2 2 1 2
```
