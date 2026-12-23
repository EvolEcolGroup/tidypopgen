# Sex chromosomes and mtDNA

Most analyses in population genetics assume diploid loci, but the ploidy
of a locus on a sex chromosome depends on the sex of the individual. In
XY systems (e.g. mammals), males have one X and one Y, and females two X
and no Y; in ZW systems (e.g. birds), females have one Z and one W. The
mitochondrial genome (mtDNA) is haploid in everyone. Only the
pseudo-autosomal regions (PAR) of the sex chromosomes behave like
autosomes. This article shows how `tidypopgen` deals with these loci:

1.  how it recognises sex chromosomes and mtDNA;
2.  how it stores the genotypes of hemizygous individuals;
3.  how to check, assign, and clean individual sex and incoherent
    genotypes;
4.  how per-locus statistics and autosomal-only analyses handle sex
    chromosomes;
5.  how sex chromosomes are written to PLINK and VCF files.

## The data

We simulate a small dataset of 10 females and 10 males, with 50 loci on
an autosome, 100 on the X chromosome, 10 on Y and 5 on mtDNA. As in
PLINK, the genotypes of males on X and Y (and of everyone on mtDNA),
which have a single allele, are stored as homozygotes (0 or 2).

``` r

library(tidypopgen)
set.seed(42)
n_females <- 10
n_males <- 10
male <- rep(c(FALSE, TRUE), c(n_females, n_males))
# diploid genotypes, and haploid ones stored as homozygotes
diploid <- function(p, n) t(replicate(n, rbinom(length(p), 2, p)))
haploid <- function(p, n) 2 * t(replicate(n, rbinom(length(p), 1, p)))
p_x <- runif(100, 0.1, 0.9)
x <- matrix(NA, length(male), 100)
x[!male, ] <- diploid(p_x, n_females)
x[male, ] <- haploid(p_x, n_males)
y <- matrix(NA, length(male), 10)
y[male, ] <- haploid(runif(10, 0.2, 0.8), n_males)
geno <- cbind(
  diploid(runif(50, 0.1, 0.9), length(male)),
  x,
  y,
  haploid(runif(5, 0.2, 0.8), length(male))
)
loci <- data.frame(
  name = paste0("snp", 1:165),
  chromosome = rep(c("1", "X", "Y", "MT"), c(50, 100, 10, 5)),
  position = c(1:50, 1:100, 1:10, 1:5) * 1000,
  genetic_dist = 0,
  allele_ref = "A",
  allele_alt = "G"
)
sex_gt <- gen_tibble(geno,
  loci = loci,
  indiv_meta = data.frame(
    id = paste0("ind", 1:20),
    population = "pop1",
    sex = ifelse(male, "male", "female")
  ),
  backingfile = tempfile("sex_chromosomes_"),
  quiet = TRUE
)
sex_gt
#> # A gen_tibble: 165 loci
#> # A tibble:     20 × 4
#>    id    population sex     genotypes
#>    <chr> <chr>      <chr>  <vctr_SNP>
#>  1 ind1  pop1       female  [1,2,...]
#>  2 ind2  pop1       female  [1,2,...]
#>  3 ind3  pop1       female  [1,1,...]
#>  4 ind4  pop1       female  [1,1,...]
#>  5 ind5  pop1       female  [2,1,...]
#>  6 ind6  pop1       female  [1,1,...]
#>  7 ind7  pop1       female  [1,0,...]
#>  8 ind8  pop1       female  [1,0,...]
#>  9 ind9  pop1       female  [0,0,...]
#> 10 ind10 pop1       female  [1,1,...]
#> 11 ind11 pop1       male    [0,1,...]
#> 12 ind12 pop1       male    [0,1,...]
#> 13 ind13 pop1       male    [2,1,...]
#> 14 ind14 pop1       male    [2,1,...]
#> 15 ind15 pop1       male    [1,1,...]
#> 16 ind16 pop1       male    [1,1,...]
#> 17 ind17 pop1       male    [2,2,...]
#> 18 ind18 pop1       male    [2,0,...]
#> 19 ind19 pop1       male    [2,1,...]
#> 20 ind20 pop1       male    [0,0,...]
```

The sex of individuals is stored in the column `sex`. It is read from
PLINK `.fam` and `.ped` files and from EIGENSOFT `.ind` files; for VCF
files, which do not record it, add it with
[`mutate()`](https://dplyr.tidyverse.org/reference/mutate.html) or a
join with the metadata.

## Recognising sex chromosomes and mtDNA

Chromosomes named “X”, “Y”, “Z”, “W”, “XY”, “PAR1”, “PAR2”, “MT” or “M”
(in any case, with or without “chr”) are recognised from their names:

``` r

gt_chromosome_types(sex_gt)
#> # A tibble: 4 × 3
#>   chromosome type     n_loci
#>   <chr>      <fct>     <int>
#> 1 1          autosome     50
#> 2 MT         MT            5
#> 3 X          X           100
#> 4 Y          Y            10
```

Numbers are never recognised, as their meaning depends on the species:
PLINK codes the human X chromosome as 23, but chromosome 23 is an
autosome in many other species. Declare them with
[`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md),
e.g. with PLINK’s human codes (`chr_set = "human"`, i.e. 23 to 26 for X,
Y, XY and MT), the codes of another number of autosomes (`chr_set = 38`
for a dog), or chromosome by chromosome (`types = c("23" = "X")`). The
pseudo-autosomal regions of the human X chromosome are declared with
`par = "b37"` (or “b36” and “b38”), with the boundaries of PLINK’s
`--split-x`.

[`loci_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)
gives the type of each locus, e.g. to keep the autosomes only:

``` r

sex_gt %>%
  select_loci_if(loci_chromosome_types(genotypes) == "autosome") %>%
  count_loci()
#> [1] 50
```

## Reading hemizygous genotypes

In a VCF, the genotype of a male on X is often haploid (e.g. `1` rather
than `1/1`).
[`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md),
[`gt_merge_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_merge_vcfs.md)
and
[`gt_concat_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_concat_vcfs.md)
store a haploid genotype of a diploid individual as a homozygote (0 or
2), as PLINK does, so that the same data give the same genotypes whether
they are read from a VCF or a PLINK file. Haploid genotypes on
chromosomes recognised as sex chromosomes or mtDNA do not set the ploidy
of individuals: a VCF that starts with the X chromosome still gives
diploid males.

## Checking, assigning, and cleaning sex genotypes

Males have a single X chromosome, so their non-PAR X genotypes are
homozygous and their X inbreeding coefficient F is close to 1, whereas
females have two X chromosomes and an F close to 0.
[`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md)
estimates genetic sex from X (or Z) F and optionally Y (or W) genotypes
(`ycount = "auto"` uses Y/W call rates whenever Y/W loci are present),
compares it with the recorded `sex` column, and reports per-individual
coherence diagnostics (`coherence`, `n_x_het`, `n_y_called`, `n_y_het`,
`n_mt_het`) plus a `"suspicious_x_loci"` attribute flagging X/Z loci
with elevated heterozygosity in heterogametic individuals (possible
unsplit PARs or paralogs). Let us record two individuals with the wrong
sex:

``` r

sex_gt$sex[c(1, 20)] <- c("male", "female")
indiv_sex_check(sex_gt, ycount = "auto")
#> # A tibble: 20 × 12
#>    id    sex    snp_sex status        f n_x_called n_x_het n_y_called n_y_het
#>    <chr> <fct>  <fct>   <chr>     <dbl>      <int>   <int>      <int>   <int>
#>  1 ind1  male   female  PROBLEM -0.0251        100      37          0       0
#>  2 ind2  female NA      PROBLEM  0.224         100      28          0       0
#>  3 ind3  female female  OK       0.113         100      32          0       0
#>  4 ind4  female female  OK       0.0580        100      34          0       0
#>  5 ind5  female female  OK      -0.0805        100      39          0       0
#>  6 ind6  female female  OK      -0.108         100      40          0       0
#>  7 ind7  female female  OK       0.0580        100      34          0       0
#>  8 ind8  female female  OK       0.0580        100      34          0       0
#>  9 ind9  female female  OK      -0.0251        100      37          0       0
#> 10 ind10 female female  OK      -0.0251        100      37          0       0
#> 11 ind11 male   male    OK       1             100       0         10       0
#> 12 ind12 male   male    OK       1             100       0         10       0
#> 13 ind13 male   male    OK       1             100       0         10       0
#> 14 ind14 male   male    OK       1             100       0         10       0
#> 15 ind15 male   male    OK       1             100       0         10       0
#> 16 ind16 male   male    OK       1             100       0         10       0
#> 17 ind17 male   male    OK       1             100       0         10       0
#> 18 ind18 male   male    OK       1             100       0         10       0
#> 19 ind19 male   male    OK       1             100       0         10       0
#> 20 ind20 female male    PROBLEM  1             100       0         10       0
#> # ℹ 3 more variables: y_call_rate <dbl>, n_mt_het <int>, coherence <chr>
```

The two swapped individuals are flagged with `coherence == "mismatch"`
(and `status == "PROBLEM"`). With `ycount = TRUE`, fixed Y-count
thresholds can be used instead (equivalent to PLINK’s
`--check-sex ycount`):

``` r

indiv_sex_check(sex_gt, ycount = TRUE, min_male_ycount = 5) |>
  dplyr::filter(status == "PROBLEM")
#> # A tibble: 3 × 13
#>   id    sex    snp_sex status        f y_count n_x_called n_x_het n_y_called
#>   <chr> <fct>  <fct>   <chr>     <dbl>   <int>      <int>   <int>      <int>
#> 1 ind1  male   female  PROBLEM -0.0251       0        100      37          0
#> 2 ind2  female NA      PROBLEM  0.224        0        100      28          0
#> 3 ind20 female male    PROBLEM  1           10        100       0         10
#> # ℹ 4 more variables: n_y_het <int>, y_call_rate <dbl>, n_mt_het <int>,
#> #   coherence <chr>
```

To infer and populate the `sex` column directly (for example after
reading a VCF that carries no sex metadata), use
[`gt_assign_sex()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_assign_sex.md).
By default it stops on mismatches (`on_mismatch = "error"`); here we
overwrite the two swapped labels and restore the clean `sex` column:

``` r

sex_gt <- gt_assign_sex(sex_gt, on_mismatch = "overwrite")
#> Assigned sex to 0 individuals (0 female, 0 male); 2 recorded changed; 0 remaining NA.
```

For pseudohaploid (aDNA) datasets — and mixtures of modern diploid and
ancient pseudohaploid samples —
[`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md)
and
[`gt_assign_sex()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_assign_sex.md)
work out of the box whenever Y (or W) loci are present: pseudohaploid
genotypes are homozygous by construction so `f` is `NaN`, and sex is
inferred from the ratio of the Y/W call rate to that of the autosomes
(`y_auto_ratio`) or, without autosomes, of X/Z. Individuals with too few
calls to tell the sexes apart are left `NA`.

When a dataset contains sporadic biologically impossible genotypes (such
as a heterozygous call on male X or mtDNA, or a stray Y call in a
female),
[`gt_fix_sex_genotypes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_fix_sex_genotypes.md)
writes a new backing file with those calls set to `NA` (without
modifying the original backing file), guarded by `max_incoherent_rate`
so genuine sex mismatches or unsplit PARs are never silently erased.

## Sex-aware per-locus statistics, imputation, and autosomal-only analyses

[`loci_alt_freq()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md),
[`loci_maf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md),
[`loci_missingness()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_missingness.md),
[`loci_pi()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_pi.md),
[`loci_hwe()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_hwe.md),
and
[`qc_report_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/qc_report_loci.md)
(both ungrouped and grouped) use sex-specific ploidy automatically:
homogametic individuals (females on X, males on Z) contribute two
alleles, heterogametic individuals (males on X/Y, females on Z/W) and
all individuals on mtDNA contribute one allele (with heterozygous
haploid calls treated as missing), and homogametic individuals are
excluded on Y/W. Individuals with unknown `sex` are excluded on X, Y, Z
and W (with a message) so unknown sex never biases allele counts,
missingness, diversity or HWE. On X/Z,
[`loci_hwe()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_hwe.md)
and
[`qc_report_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/qc_report_loci.md)
use the exact test of Graffelman & Weir (2016) combining homogametic
genotypes and heterogametic alleles (and return `NA` on haploid Y/W/MT);
[`qc_report_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/qc_report_loci.md)
also reports `n_het_haploid` per locus when non-autosomal loci are
present.

``` r

loci_alt_freq(sex_gt)[c(1, 51, 151, 161)]
#> [1] 0.55 0.80 0.50 0.65
loci_pi(sex_gt)[c(1, 51, 151, 161)]
#> [1] 0.5076923 0.3310345 0.5555556 0.4789474
loci_hwe(sex_gt)[c(1, 51, 151, 161)]
#> [1] 0.8247934 0.8726790        NA        NA
```

[`gt_impute_simple()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_simple.md)
and
[`gt_impute_xgboost()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_xgboost.md)
also respect sex-specific ploidy: hemizygous calls on X/Z, Y/W and mtDNA
are never imputed as heterozygotes, and homogametic Y/W and unknown-sex
X/Y/Z/W cells remain `NA`.

Analyses that pool loci under diploid autosomal assumptions (e.g.
[`indiv_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_het_obs.md),
[`indiv_inbreeding()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_inbreeding.md),
[`indiv_missingness()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_missingness.md)
by default,
[`qc_report_indiv()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/qc_report_indiv.md),
[`pairwise_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_king.md),
[`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md),
[`windows_indiv_roh()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_indiv_roh.md),
[`pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_fst.md),
[`pairwise_pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_pop_fst.md),
[`pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_tajimas_d.md),
SFS, ADMIXTURE, sNMF, and
[`gt_extract_f2()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_extract_f2.md))
restrict to autosomal and PAR loci by default and report how many loci
were left out. For
[`indiv_missingness()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_missingness.md),
pass `sex_chromosomes = TRUE` to include sex chromosomes and mtDNA using
sex-specific denominators (excluding homogametic Y/W and counting
heterozygous haploid calls as missing):

``` r

het <- indiv_het_obs(sex_gt)
#> Using autosomal loci only: 115 loci on X, Y, MT are left out (see ?gt_chromosome_types)
miss_auto <- indiv_missingness(sex_gt)
#> Using autosomal loci only: 115 loci on X, Y, MT are left out (see ?gt_chromosome_types)
miss_all <- indiv_missingness(sex_gt, sex_chromosomes = TRUE)
pca <- gt_pca(sex_gt, k = 2)
#> Using autosomal loci only: 115 loci on X, Y, MT are left out (see ?gt_chromosome_types)
```

The documentation of
[`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)
lists all autosomal-only functions. To include a sex chromosome or mtDNA
in them, declare it as an autosome:

``` r

sex_gt |>
  gt_set_chromosome_types(types = c(X = "autosome")) |>
  gt_pca(k = 2)
#> Using autosomal loci only: 15 loci on Y, MT are left out (see ?gt_chromosome_types)
#>  === PCA of gen_tibble object ===
#> Method: [1] "partial"
#> 
#> Genotypes: complete 
#> 
#> Call ($call):gt_pca(x = gt_set_chromosome_types(sex_gt, types = c(X = "autosome")), 
#>     k = 2)
#> 
#> Eigenvalues ($d):
#>  20.943 18.069 
#> 
#> Principal component scores ($u):
#>  matrix with 20 rows (individuals) and 2 columns (axes) 
#> 
#> Loadings (Principal axes) ($v):
#>  matrix with 150 rows (SNPs) and 2 columns (axes)
```

## Population genetics on sex chromosomes and mtDNA

Allele-count population statistics — Hudson Fst
(`pairwise_pop_fst(method = "Hudson")`), PBS
(`nwise_pop_pbs(fst_method = "Hudson")`), Tajima’s D
([`pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_tajimas_d.md)),
site frequency spectra
([`pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_sfs.md),
[`pop_sfs_preview()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_sfs_preview.md),
[`pairwise_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_pop_sfs.md),
[`nwise_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/nwise_pop_sfs.md),
and their `bootstrap_*()` versions), and the corresponding
`jackknife_*()` functions — default to autosomes and PAR when autosomes
are present so classes with different effective population sizes are
never silently pooled. Subsetting to a single non-autosomal class runs
them with sex-specific / haploid ploidy automatically:

``` r

sex_x <- sex_gt |>
  select_loci_if(loci_chromosome_types(genotypes) == "X")

sex_x |> pop_tajimas_d()
#> [1] 1.912287
sex_x |> pop_sfs_preview()
#> # A tibble: 29 × 4
#>    n_proj n_seg_sites n_loci best 
#>     <int>       <dbl>  <dbl> <lgl>
#>  1      2        37.9    100 FALSE
#>  2      3        56.8    100 FALSE
#>  3      4        68.1    100 FALSE
#>  4      5        75.7    100 FALSE
#>  5      6        81.0    100 FALSE
#>  6      7        84.9    100 FALSE
#>  7      8        87.8    100 FALSE
#>  8      9        90.1    100 FALSE
#>  9     10        91.9    100 FALSE
#> 10     11        93.4    100 FALSE
#> # ℹ 19 more rows
```

For chromosome-separated sliding-window scans
([`windows_pairwise_pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_pairwise_pop_fst.md)
with `method = "Hudson"`,
[`windows_nwise_pop_pbs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_nwise_pop_pbs.md)
with `fst_method = "Hudson"`, and
[`windows_pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_pop_tajimas_d.md)),
pass `sex_chromosomes = TRUE` to scan autosomes, sex chromosomes and
mtDNA together in a single pass:

``` r

sex_gt |>
  windows_pop_tajimas_d(
    window_size = 5, step_size = 5, size_unit = "snp",
    sex_chromosomes = TRUE
  )
#> # A tibble: 33 × 5
#>    chromosome start   end    stat n_loci
#>    <chr>      <dbl> <dbl>   <dbl>  <dbl>
#>  1 1              1     5  2.44        5
#>  2 1              6    10  1.76        5
#>  3 1             11    15  2.23        5
#>  4 1             16    20  1.68        5
#>  5 1             21    25  1.98        5
#>  6 1             26    30  1.61        5
#>  7 1             31    35 -0.0469      5
#>  8 1             36    40  2.01        5
#>  9 1             41    45  1.46        5
#> 10 1             46    50  2.36        5
#> # ℹ 23 more rows
```

## LD pruning, clumping, and runs of homozygosity

[`loci_ld_prune()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_prune.md)
and
[`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md)
(both unadjusted and `pca`-adjusted) automatically apply sex-specific /
haploid coding on non-autosomal loci: hemizygous genotypes are coded 0/2
on X/Z (as PLINK’s `--ld-xchr 2`) and 0/1 on Y/W and mtDNA, with
heterozygous calls treated as missing, individuals with unknown `sex`
are excluded on sex chromosomes, and homogametic individuals are
excluded on Y/W. Passing `loci_ld_prune(genotypes, ...)` inside
[`select_loci_if()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/select_loci_if.md)
uses the tibble’s `sex` column automatically as well.

[`windows_indiv_roh()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_indiv_roh.md)
defaults to autosomes and PAR (`sex_chromosomes = FALSE`); setting
`sex_chromosomes = TRUE` (or passing a pure X/Z subset) searches X/Z
chromosomes in homogametic individuals only while skipping heterogametic
and unknown-sex individuals on X/Z (except on its pseudo-autosomal
regions, which are searched in everyone) and dropping haploid Y/W/MT
loci.
[`gt_roh_froh()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_roh_froh.md),
[`gt_roh_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_roh_loci.md)
and
[`gt_roh_islands()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_roh_islands.md)
automatically adjust their denominators for the eligible individuals on
X/Z.

## Writing sex chromosomes

[`gt_as_vcf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_vcf.md)
writes the genotypes of males on X and Y (of females on Z and W), and of
everyone on mtDNA, as haploid genotypes. A heterozygous genotype of a
hemizygous individual (e.g. a genotyping error, or a male in the
pseudo-autosomal region if it was not declared) is written as missing,
as PLINK treats such genotypes as missing.

``` r

vcf_file <- gt_as_vcf(sex_gt, file = tempfile(fileext = ".vcf"))
vcf_lines <- readLines(vcf_file)
# genotypes of the first locus on X (females diploid, males haploid)
x_line <- strsplit(vcf_lines[grep("^X\t", vcf_lines)[1]], "\t")[[1]]
x_line[10:29]
#>  [1] "1/1" "0/1" "1/1" "1/1" "1/1" "1/1" "0/1" "0/1" "1/1" "0/1" "1"   "1"  
#> [13] "1"   "1"   "1"   "1"   "1"   "1"   "0"   "0"
```

[`gt_as_plink()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_plink.md)
writes the names of the chromosomes, or, with
`chromosomes_as_int = TRUE`, PLINK’s integer codes (23 to 26 for X, Y,
XY and MT in humans, or the codes of the number of autosomes declared
with `chr_set`).
