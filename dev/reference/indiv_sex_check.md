# Check the sex of individuals from their sex chromosomes

Estimate the sex of each individual from the inbreeding coefficient F of
its X chromosome (optionally also using genotypes on the Y chromosome),
compare it with the sex recorded in the `sex` column of the `gen_tibble`
(as PLINK 1.9's `--check-sex`), and report per-individual sex-chromosome
coherence diagnostics.

## Usage

``` r
indiv_sex_check(
  .x,
  max_female_xf = 0.2,
  min_male_xf = 0.8,
  ycount = FALSE,
  max_female_ycount = 0,
  min_male_ycount = 0,
  max_female_y_rate = 0.05,
  min_male_y_rate = 0.5,
  max_female_y_ratio = 0.05,
  min_male_y_ratio = 0.3,
  max_incoherent_rate = 0.05,
  quiet = FALSE,
  ...
)
```

## Arguments

- .x:

  a
  [`gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md);
  if it has a column `sex` (e.g. as read from a PLINK .fam file), the
  sex of each individual is checked against it. The `sex` column can be
  a factor or a character vector ("female" and "male", or "F" and "M"),
  or PLINK's codes (2 for females, 1 for males, 0 for unknown).

- max_female_xf:

  the largest F of a female (homogametic sex; 0.2 by default, as in
  PLINK 1.9).

- min_male_xf:

  the smallest F of a male (heterogametic sex; 0.8 by default, as in
  PLINK 1.9).

- ycount:

  controls how Y (or W) chromosome genotypes affect `snp_sex` and
  `status`: `FALSE` (default) uses X/Z F alone (matching PLINK 1.9's
  `--check-sex`); `TRUE` uses Y/W counts with `max_female_ycount` and
  `min_male_ycount` (matching PLINK 1.9's `--check-sex ycount`, or
  `y_call_rate` in Y/W-only datasets); `"auto"` uses X/Z F together with
  `y_call_rate` whenever Y/W loci are present (and works on Y/W-only
  datasets). Note that the `coherence` column always incorporates Y/W
  when Y/W loci are present.

- max_female_ycount:

  the largest number of genotypes on Y of a female (with
  `ycount = TRUE`; 0 by default, as in PLINK 1.9).

- min_male_ycount:

  the smallest number of genotypes on Y of a male (with `ycount = TRUE`;
  0 by default, as in PLINK 1.9).

- max_female_y_rate:

  the largest Y/W call rate of the homogametic sex (0.05 by default)
  used for `coherence` and `ycount = "auto"`.

- min_male_y_rate:

  the smallest Y/W call rate of the heterogametic sex (0.5 by default)
  used for `coherence` and `ycount = "auto"`.

- max_female_y_ratio:

  the largest Y/W-to-autosome call-rate ratio of a homogametic
  pseudohaploid individual (0.05 by default; Y/W-to-X/Z if there are no
  autosomal loci).

- min_male_y_ratio:

  the smallest Y/W-to-autosome call-rate ratio of a heterogametic
  pseudohaploid individual (0.3 by default; Y/W-to-X/Z if there are no
  autosomal loci).

- max_incoherent_rate:

  maximum allowed rate of incoherent genotypes on X/Z (heterozygote rate
  in the heterogametic sex) or Y/W (call rate in the homogametic sex,
  heterozygote rate in the heterogametic sex) for an individual to be
  classified as `"fixable"` or `"unassigned"` rather than `"mismatch"`
  or `"ambiguous"` (0.05 by default).

- quiet:

  boolean; if `TRUE`, suppresses the message about suspicious X/Z loci
  with high heterozygosity in heterogametic individuals.

- ...:

  currently unused.

## Value

a tibble with one row per individual (in the order of `.x`) and the
columns of PLINK's `.sexcheck` file: `id`; `sex`, the recorded sex (a
factor with levels `"female"` and `"male"`; `NA` if unknown, or if `.x`
has no `sex` column); `snp_sex`, the sex estimated from the genotypes;
`status`, `"OK"` if the recorded and estimated sexes are known and the
same, and `"PROBLEM"` otherwise; `f`, the F of the X/Z chromosome (`NaN`
without usable genotypes on X/Z); `y_count` (only when `ycount = TRUE`),
the number of non-missing genotypes on Y/W; plus coherence diagnostics
`n_x_called`, `n_x_het`, (when Y/W loci are present) `n_y_called`,
`n_y_het`, `y_call_rate`, (when pseudohaploid individuals, autosomes and
Y/W loci are all present) `auto_call_rate` and `y_auto_ratio`, (when MT
loci are present) `n_mt_het`, and `coherence`. If any X/Z loci exceed 5%
heterozygosity (with at least 2 heterozygous calls) in heterogametic
individuals, a tibble of those loci is attached as attribute
`"suspicious_x_loci"`.

## Details

Males have a single X chromosome, so their genotypes on X are homozygous
(stored as homozygotes, as in PLINK), and their F on X is close to 1;
females have two, and an F close to 0. F is computed as in PLINK 1.9
(`--check-sex`, the same F as `--het`): for each individual, F = (O - E)
/ (N - E), where N is the number of polymorphic loci on X at which it is
genotyped, O the number of those at which it is homozygous, and E the
number expected under Hardy-Weinberg equilibrium (the sum of 1 - 2pq
over those loci, where p is the frequency of the alternate allele,
without a small-sample correction). Loci that are monomorphic (or with
no genotypes) are not used for F. Allele frequencies are computed as
PLINK 1.9 computes them on the X chromosome: from the founders
(individuals with no known parent in the columns `paternal_ID` and
`maternal_ID`, if present), counting one allele for each male (whose
heterozygous genotypes are missing) and two for each other individual.

An individual is male if F is larger than `min_male_xf`, and female if F
is smaller than `max_female_xf`; otherwise (or if it has no genotype on
X), its X-inferred sex is unknown (`NA`). With `ycount = TRUE`, the
number of its non-missing genotypes on the Y chromosome must also be at
least `min_male_ycount` for a male, and at most `max_female_ycount` for
a female, matching PLINK 1.9's `--check-sex ycount`. With
`ycount = "auto"`, both X F and the Y call rate (`max_female_y_rate` and
`min_male_y_rate`) are used whenever Y loci are present. When X loci are
present alongside Y loci and an individual has no usable X F (`f` is
`NaN`, either because its X genotypes are all missing or because all X
loci in the dataset are monomorphic), strong positive Y evidence
(`y_call_rate >= min_male_y_rate`) still infers a male, zero Y calls
gives `"no_data"`, and low or intermediate Y calls
(`0 < y_call_rate < min_male_y_rate`) give `"ambiguous"`
(`snp_sex = NA`) rather than inferring a female from Y absence alone. By
contrast, in genuinely Y-only datasets (with no X loci at all), sex is
inferred from `y_call_rate` alone (`f` is `NaN`), so
`y_call_rate <= max_female_y_rate` (including `0`) infers a female and
`y_call_rate >= min_male_y_rate` infers a male. Only loci of type `"X"`
and `"Y"` are used: loci in the pseudo-autosomal regions should be
declared as such (see
[`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)),
as with PLINK's `--split-x`.

In addition to the PLINK 1.9 columns, `indiv_sex_check()` reports
per-individual counts of called and heterozygous genotypes on sex
chromosomes and mtDNA (`n_x_called`, `n_x_het`, and when present
`n_y_called`, `n_y_het`, `y_call_rate` and `n_mt_het`) together with a
`coherence` classification:

- `"ok"`: recorded sex matches genetic sex (across X and Y if both are
  present) with zero incoherent calls (no X or Y heterozygotes in the
  heterogametic sex, no Y calls in the homogametic sex, and no MT
  heterozygotes).

- `"fixable"`: recorded sex matches genetic sex, with sporadic
  incoherent calls (\> 0) at a rate not exceeding `max_incoherent_rate`
  on X and Y (see
  [`gt_fix_sex_genotypes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_fix_sex_genotypes.md)).

- `"unassigned"`: recorded sex is `NA`, genetic sex is unambiguously
  inferred (coherent across X and Y if both are present), and incoherent
  call rates on X and Y do not exceed `max_incoherent_rate` (see
  [`gt_assign_sex()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_assign_sex.md)).

- `"mismatch"`: recorded sex is known and contradicts unambiguous
  genetic sex, or matches unambiguous genetic sex with an incoherent
  call rate above `max_incoherent_rate` on X or Y.

- `"ambiguous"`: intermediate X F (`max_female_xf <= f <= min_male_xf`),
  intermediate Y call rate
  (`max_female_y_rate < y_call_rate < min_male_y_rate`), X and Y signals
  contradicting each other (e.g. XXY, XO, contamination or unsplit PAR),
  or unassigned sex with incoherent rate above `max_incoherent_rate`.

- `"no_data"`: no usable non-missing genotypes on X/Z or Y/W.

When X/Z loci and heterogametic individuals are present,
`indiv_sex_check()` also performs a locus-level sanity check: if any X/Z
locus is heterozygous in more than 5% of called heterogametic
individuals (with at least 2 heterozygous calls), those loci are
attached as the `"suspicious_x_loci"` attribute on the returned tibble
and a message is emitted (unless `quiet = TRUE`) flagging possible
unsplit PARs or paralogs.

If `.x` has been imputed (see
[`gt_has_imputed()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_has_imputed.md)),
`indiv_sex_check()` always reads observed genotypes (`CODE_012`) without
changing
[`gt_uses_imputed()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_uses_imputed.md),
so imputed genotypes (such as imputed calls on Y/W) never contaminate
sex inference or coherence counts.

**Pseudohaploid (aDNA) individuals**: pseudohaploid genotypes are coded
as homozygotes (`0` or `2`), so X/Z heterozygosity `f` is uninformative
and is returned as `NaN` (pseudohaploid founders contribute one allele
copy to X/Z allele frequencies in mixed datasets). When Y/W loci are
present, pseudohaploid sex is inferred from the Y/W-to-autosome
call-rate ratio (`y_auto_ratio = y_call_rate / auto_call_rate`) whenever
autosomal loci are present — accounting for low sequencing coverage
where haploid Y/W call rate scales linearly with autosomal call rate
(`y_auto_ratio >= min_male_y_ratio` for the heterogametic sex, and
`y_auto_ratio <= max_female_y_ratio` with at least 3 Y/W calls expected
in the heterogametic sex, even at `min_male_y_ratio`, for the
homogametic sex: with the default ratio, the number of Y/W loci times
the autosomal call rate should be at least 10, so that with fewer than
10 Y/W loci no individual is assigned to the homogametic sex). Without
autosomal loci, the call rate of X/Z is used in the same way (it is
similar to that of Y/W in the heterogametic sex) or, with Y/W loci only,
`y_call_rate`, which can not tell low coverage from the homogametic sex.
Both pure-pseudohaploid and mixed diploid + pseudohaploid datasets are
supported; in mixed datasets, diploid individuals continue to use X/Z
`F` (and Y/W according to `ycount`) while pseudohaploid individuals use
Y/W call-rate ratios.

In ZW systems (e.g. birds), females are the heterogametic sex: Z and W
take the place of X and Y, and a high F on Z or high call rate on W
means a female (the thresholds named after males then apply to females,
and vice versa).

The chromosomes must be recognised as sex chromosomes from their names,
or declared with
[`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)
(e.g. PLINK's numeric codes, with `chr_set = "human"`).

## References

Purcell S, Neale B, Todd-Brown K, Thomas L, Ferreira MAR, Bender D,
Maller J, Sklar P, de Bakker PIW, Daly MJ, Sham PC (2007) PLINK: a tool
set for whole-genome association and population-based linkage analyses.
American Journal of Human Genetics, 81(3), 559-575.
[doi:10.1086/519795](https://doi.org/10.1086/519795)

## See also

[`gt_assign_sex()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_assign_sex.md),
[`gt_fix_sex_genotypes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_fix_sex_genotypes.md),
[`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)

## Examples

``` r
# three females and two males (hemizygous on X, so homozygous), with
# five loci on the X chromosome; the last individual is recorded as a
# female, but its genotypes are those of a male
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
  indiv_meta = data.frame(
    id = paste0("ind", 1:5),
    sex = c("female", "female", "female", "male", "female")
  ),
  backingfile = tempfile("sex_check_"),
  quiet = TRUE
)
indiv_sex_check(example_gt)
#> # A tibble: 5 × 8
#>   id    sex    snp_sex status       f n_x_called n_x_het coherence
#>   <chr> <fct>  <fct>   <chr>    <dbl>      <int>   <int> <chr>    
#> 1 ind1  female female  OK      -0.266          5       3 ok       
#> 2 ind2  female female  OK      -0.266          5       3 ok       
#> 3 ind3  female female  OK      -0.266          5       3 ok       
#> 4 ind4  male   male    OK       1              5       0 ok       
#> 5 ind5  female male    PROBLEM  1              5       0 mismatch 
```
