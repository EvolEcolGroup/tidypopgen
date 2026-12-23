# Assign genetic sex to individuals from their sex chromosomes

Infer the sex of individuals from their X/Z inbreeding coefficient F and
Y/W call rate (via
[`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md)),
check coherence with any already recorded `sex` column, and create or
update the `sex` column of the
[`gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
as a factor with levels `"female"` and `"male"`.

## Usage

``` r
gt_assign_sex(
  .x,
  on_mismatch = c("error", "keep", "overwrite", "na"),
  fix_incoherent = FALSE,
  backingfile = NULL,
  max_female_xf = 0.2,
  min_male_xf = 0.8,
  max_female_y_rate = 0.05,
  min_male_y_rate = 0.5,
  max_female_y_ratio = 0.05,
  min_male_y_ratio = 0.3,
  max_incoherent_rate = 0.05,
  reimpute_method = c("mode", "mean0", "random", "none"),
  quiet = FALSE,
  ...
)
```

## Arguments

- .x:

  a
  [`gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md).

- on_mismatch:

  action when recorded sex contradicts genetic sex or when X/Z and Y/W
  signals are discordant: `"error"` (default), `"keep"`, `"overwrite"`,
  or `"na"`.

- fix_incoherent:

  boolean; if `TRUE`, calls
  [`gt_fix_sex_genotypes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_fix_sex_genotypes.md)
  after updating `sex` to set sporadic incoherent genotypes to `NA` in a
  new backing file.

- backingfile:

  optional backing file prefix passed to
  [`gt_fix_sex_genotypes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_fix_sex_genotypes.md)
  when `fix_incoherent = TRUE`.

- max_female_xf:

  the largest X/Z F of the homogametic sex (0.2 by default).

- min_male_xf:

  the smallest X/Z F of the heterogametic sex (0.8 by default).

- max_female_y_rate:

  the largest Y/W call rate of the homogametic sex (0.05 by default).

- min_male_y_rate:

  the smallest Y/W call rate of the heterogametic sex (0.5 by default).

- max_female_y_ratio:

  the largest Y/W-to-autosome call-rate ratio of a homogametic
  pseudohaploid individual (0.05 by default; Y/W-to-X/Z if there are no
  autosomal loci).

- min_male_y_ratio:

  the smallest Y/W-to-autosome call-rate ratio of a heterogametic
  pseudohaploid individual (0.3 by default; Y/W-to-X/Z if there are no
  autosomal loci).

- max_incoherent_rate:

  maximum allowed rate of incoherent genotypes on X/Z or Y/W (0.05 by
  default); also forwarded to
  [`gt_fix_sex_genotypes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_fix_sex_genotypes.md)
  when `fix_incoherent = TRUE`.

- reimpute_method:

  method forwarded to
  [`gt_fix_sex_genotypes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_fix_sex_genotypes.md)
  when `fix_incoherent = TRUE` and `.x` has imputed genotypes: `"mode"`
  (default), `"mean0"`, `"random"`, or `"none"`.

- quiet:

  boolean; if `TRUE`, suppresses summary and diagnostic messages.

- ...:

  currently unused.

## Value

`.x` with its `sex` column created or updated as a factor with levels
`c("female", "male")` (and with a new backing file if
`fix_incoherent = TRUE` and incoherent genotypes were erased).

## Details

`gt_assign_sex()` runs
[`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md)
with `ycount = "auto"` so that both X/Z and Y/W loci are used whenever
present (and Y/W-only datasets are supported). When X/Z loci are present
alongside Y/W loci, individuals with no usable X/Z F (missing X/Z
genotypes or all-monomorphic X/Z loci) are only assigned when Y/W
provides strong positive evidence (`y_call_rate >= min_male_y_rate`);
low or zero Y/W calls without usable X/Z F remain unassigned
(`"ambiguous"` or `"no_data"`). In genuinely Y/W-only datasets (no X/Z
loci), both `max_female_y_rate` and `min_male_y_rate` are used. It then
applies a coherence gate controlled by `on_mismatch` before updating
`.x$sex`:

- `"error"` (default): stops if any individual has a `"mismatch"`
  (recorded sex contradicts unambiguous genetic sex, or exceeds
  `max_incoherent_rate` on X/Z or Y/W) or X/Z-vs-Y/W discordance (e.g.
  XXY, XO, contamination or unsplit PAR), directing the user to
  [`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md).

- `"keep"`: keeps the recorded sex of mismatched or discordant
  individuals and assigns genetic sex to `"unassigned"` individuals.

- `"overwrite"`: replaces the recorded sex of mismatched individuals
  with their inferred genetic sex (`snp_sex`), sets X/Z-vs-Y/W
  discordant individuals to `NA`, and assigns `"unassigned"` individuals
  (other `"ambiguous"` and `"no_data"` individuals retain their recorded
  sex).

- `"na"`: sets mismatched and X/Z-vs-Y/W discordant individuals to `NA`,
  and assigns `"unassigned"` individuals.

When `fix_incoherent = FALSE` (the default), this is a metadata-only
operation and does not copy the backing file. When
`fix_incoherent = TRUE`,
[`gt_fix_sex_genotypes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_fix_sex_genotypes.md)
is called after updating `sex` to erase sporadic incoherent
sex-chromosome genotypes into a new backing file. Because `sex` is
assigned from pre-cleanup genotypes before erasure, a borderline
individual near `min_male_y_rate` may classify as `"ambiguous"` if
[`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md)
is re-run on the cleaned object.

When `.x` has imputed genotypes, sex inference always uses observed
genotypes (`CODE_012`) without altering
[`gt_uses_imputed()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_uses_imputed.md).

Works for both diploid and pseudohaploid (aDNA) datasets (and their
mixtures; pseudohaploid individuals are inferred from Y/W call-rate
ratios when Y/W loci are present, see
[`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md)),
for both XY (male heterogametic) and ZW (female heterogametic) systems,
and preserves `gen_tbl` and `grouped_gen_tbl` classes, groups and
attributes.

## See also

[`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md),
[`gt_fix_sex_genotypes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_fix_sex_genotypes.md),
[`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)

## Examples

``` r
# three females and two males with missing recorded sex
x_genotypes <- rbind(
  c(1, 0, 2, 1, 1),
  c(0, 1, 1, 2, 1),
  c(1, 1, 0, 1, 2),
  c(2, 0, 2, 0, 2),
  c(0, 2, 0, 2, 0)
)
x_loci <- data.frame(
  name = paste0("x", 1:5), chromosome = "X", position = 1:5 * 1000,
  genetic_dist = 0, allele_ref = "A", allele_alt = "G"
)
example_gt <- gen_tibble(x_genotypes,
  loci = x_loci,
  indiv_meta = data.frame(id = paste0("ind", 1:5)),
  backingfile = tempfile("assign_sex_"),
  quiet = TRUE
)
example_gt <- gt_assign_sex(example_gt)
#> Assigned sex to 5 individuals (3 female, 2 male); 0 recorded changed; 0 remaining NA.
example_gt$sex
#> [1] female female female male   male  
#> Levels: female male
```
