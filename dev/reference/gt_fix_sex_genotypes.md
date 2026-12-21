# Set sporadic incoherent sex-chromosome and mtDNA genotypes to missing

Create a new backing file in which genotypes that are biologically
impossible given each individual's recorded `sex` and chromosome type
are set to `NA`, without ever modifying the original backing file in
place (similar to PLINK's `--set-hh-missing`).

## Usage

``` r
gt_fix_sex_genotypes(
  .x,
  backingfile = NULL,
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

- backingfile:

  optional path (without extension) for the new backing files (`.bk`,
  `.rds` and `.gt`). When `NULL` (default), a unique name derived from
  the current backing file is used whenever genotypes are modified.

- max_incoherent_rate:

  maximum allowed per-individual incoherent genotype rate on X/Z or Y/W
  (0.05 by default); exceeding this stops with an error before writing
  any files.

- reimpute_method:

  method used to re-impute erased or incoherent haploid cells when `.x`
  has imputed genotypes
  ([`gt_has_imputed()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_has_imputed.md)
  is `TRUE`): `"mode"` (default), `"mean0"`, `"random"`, or `"none"`
  (drop imputation metadata and leave erased cells as `NA`). Ignored
  when `.x` has no imputed genotypes.

- quiet:

  boolean; if `TRUE`, suppresses summary and diagnostic messages.

- ...:

  currently unused.

## Value

a
[`gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
backed by a new file-backed matrix with incoherent sex-chromosome and
mtDNA genotypes set to `NA` (or re-imputed to homozygotes on haploid
loci when `.x` is imputed and `reimpute_method != "none"`), or `.x`
unchanged if no incoherent genotypes are found and `backingfile` is
`NULL`. The original backing file of `.x` is never modified.

## Details

Using the recorded `sex` column (see
[`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md))
and chromosome types (see
[`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)),
`gt_fix_sex_genotypes()` sets the following genotypes to `NA` in a new
file-backed matrix:

- Heterozygous genotypes (`1`) on X/Z and Y/W chromosomes of
  heterogametic individuals (males on X and Y in XY systems; females on
  Z and W in ZW systems).

- Any non-missing genotype on Y/W chromosomes of homogametic individuals
  (females on Y in XY systems; males on W in ZW systems).

- Heterozygous genotypes on mitochondrial (MT) loci for all individuals,
  regardless of `sex`.

Autosomes and pseudo-autosomal regions (PAR) are always left untouched,
as are X/Z and Y/W genotypes of individuals whose `sex` is `NA`.

Before creating any new backing file, `gt_fix_sex_genotypes()` scans
non-autosomal loci block-wise and enforces a safety guard: if any
individual's incoherent genotype rate on X/Z (heterozygote rate among
called X/Z loci in heterogametic individuals) or on Y/W (call rate among
all Y/W loci in homogametic individuals, or heterozygote rate among
called Y/W loci in heterogametic individuals) exceeds
`max_incoherent_rate`, it stops with an error naming the offending
individuals and recommending
[`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md).
This guards against silently erasing valid data caused by sex
mismatches, contamination, or unsplit pseudo-autosomal regions.

If any X/Z locus is heterozygous in more than 5% of called heterogametic
individuals (with at least 2 heterozygous calls), a message is emitted
(unless `quiet = TRUE`) noting possible unsplit PARs or paralogs.

If `.x` has been imputed (i.e.
[`gt_has_imputed()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_has_imputed.md)
is `TRUE`), incoherent counts and the `max_incoherent_rate` safety guard
are always evaluated on observed genotypes (`CODE_012`). When incoherent
observed genotypes or biologically impossible imputed
sex-chromosome/mtDNA genotypes are found, `reimpute_method` controls how
the new backing file handles imputation:

- `"mode"` (default), `"mean0"`, or `"random"`: preserves all existing
  autosomal and PAR imputations and re-imputes erased or incoherent
  haploid cells (heterogametic X/Z, heterogametic Y/W, and MT) strictly
  to homozygotes (`0` or `2`) from observed locus allele frequencies
  (following
  [`gt_impute_simple()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_simple.md)'s
  semantics, without ever imputing a heterozygote on a haploid locus).
  Homogametic Y/W cells remain `NA`, since homogametic individuals do
  not carry Y/W.

- `"none"`: erases incoherent observed genotypes to `NA`, clears the
  imputation metadata on the returned object, and resets `code256` to
  `CODE_012`.

If zero incoherent genotypes are found and `backingfile` is `NULL`, `.x`
is returned unchanged without copying the backing file. If `backingfile`
is explicitly provided, the unchanged genotypes are written to that new
backing file.

## See also

[`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md),
[`gt_assign_sex()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_assign_sex.md),
[`gt_impute_simple()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_simple.md),
[`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md),
[`gt_update_backingfile()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_update_backingfile.md)

## Examples

``` r
# two females and two males with one sporadic male X het and one MT het
geno <- rbind(
  c(1, 0, 1, 2, 0),
  c(0, 1, 0, 1, 2),
  c(1, 2, 0, 2, 0),
  c(0, 2, 1, 0, 1)
)
loci <- data.frame(
  name = c("a1", "x1", "x2", "x3", "mt1"),
  chromosome = c("1", "X", "X", "X", "MT"),
  position = c(100, 200, 300, 400, 500),
  genetic_dist = 0,
  allele_ref = "A",
  allele_alt = "G"
)
example_gt <- gen_tibble(geno,
  loci = loci,
  indiv_meta = data.frame(
    id = paste0("ind", 1:4),
    sex = c("female", "female", "male", "male")
  ),
  backingfile = tempfile("fix_sex_"),
  quiet = TRUE
)
# raise max_incoherent_rate only because this tiny example has just 3 X loci
fixed_gt <- gt_fix_sex_genotypes(example_gt, max_incoherent_rate = 0.4)
#> Set 2 incoherent genotypes to NA (1 X het, 1 MT het) in new backing file: /tmp/RtmpFFrtfm/fix_sex_1f2d64406539_v2.bk
show_genotypes(fixed_gt)
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]    1    0    1    2    0
#> [2,]    0    1    0    1    2
#> [3,]    1    2    0    2    0
#> [4,]    0    2   NA    0   NA
```
