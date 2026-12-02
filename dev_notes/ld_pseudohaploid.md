# LD (r^2) with pseudohaploid individuals

`loci_ld_prune()` and `loci_ld_clump()` refused gen_tibbles marked
pseudohaploid (`stopifnot_diploid()`), and with pseudohaploids left coded as
homozygous diploids (as in the AADR) they computed PLINK's r^2, which
pseudohaploid sampling divides by about 4: linked loci are not found. Branch
`ld_pseudohaploid` (from `dev`), 2 Dec 2026, laptop; requested by Andrea
for the Southern Arc article of tidygenf (AADR, ~5,000 mostly pseudohaploid
individuals), where pruning on the ancients removed almost nothing
(1,141,199 of 1,150,639 loci kept).

## The estimator (decided by Andrea, 2 Dec 2026, from Claude's proposal)

A pseudohaploid genotype is one allele drawn from one of the two
chromosomes at each locus, independently of the next locus. For two loci
of an individual with haplotypes (A1, B1), (A2, B2), the alleles drawn come
from the same chromosome half of the time, so their covariance is D / 2
(none between the two chromosomes under Hardy-Weinberg), while their
variances stay p (1 - p): r is halved and r^2 divided by 4.

Coded 0 or 2, the covariance of pseudohaploid genotypes is 4 D / 2 = 2 D,
that of diploid allele counts (2 D under Hardy-Weinberg). Only the
variances differ: 4 p (1 - p) for pseudohaploid genotypes (exactly, they are
0 or 2), 2 p (1 - p) for diploid ones. So, over the individuals genotyped at
both loci,

  r^2 = cov^2 / (2 p_a (1 - p_a) 2 p_b (1 - p_b)),

with p the allele frequency over those individuals (genotype sum / 2n), and
capped at 1, estimates the r^2 of diploid genotypes for pseudohaploid,
diploid and mixed individuals. In `ld_r2_body()` (src/ld_bitpacked.cpp),
with the integer sums already counted (n, s = sum, sxy), the variance times
n^2 is s (2n - s) / 2. With pseudohaploid genotypes only, it is exactly 4
times PLINK's r^2 (capped at 1), which the test checks.

- Used when the selected individuals include pseudohaploid ones
  (`ld_pseudohaploid()`: ploidy -2 and an fbm_ploidy of 1); otherwise
  PLINK's r^2, unchanged (the parity tests with PLINK pass).
- The zero-variance check of pruning stays PLINK's (no observed
  variance), also for pseudohaploid data: a locus whose observed genotypes
  are all the same (all 0, all 2, or all heterozygous diploids) has no
  covariance with any other (CodeRabbit, PR #268).
- With population structure (excess homozygosity, F > 0), PLINK's r^2 on
  diploid data uses the inflated observed variances; this estimator uses the
  Hardy-Weinberg ones, so it is larger by about (1 + F)^2. Within a
  population they agree.

Alternatives: pruning on the diploid individuals only (the present-day
ones: different populations, and too few loci kept, 372,620 of 1.15M on the
AADR set); treating pseudohaploids as haploid (0/1) does not change r.

## Validation (`ld_pseudohaploid/ld_pseudo_sim.R`)

295 present-day diploid genomes of the AADR (chromosome 22, 12,286 loci with
MAF > 0.05), made pseudohaploid (each heterozygote a random homozygote);
20,000 pairs of loci up to 20 loci apart. Means relative to the r^2 of the
diploid data (pairs with r^2 > 0.2), and the pairs with r^2 > 0.4 in the
diploid data (2,344) that each estimator finds above 0.4:

| data | estimator | mean r^2 / true | linked pairs found |
|---|---|---|---|
| all pseudohaploid | PLINK | 0.34 | 86 (4%) |
| all pseudohaploid | this one | 1.25 | 2,259 (96%) |
| half pseudohaploid | PLINK | 0.54 | 825 (35%) |
| half pseudohaploid | this one | 1.25 | 2,304 (98%) |
| diploid | this one | 1.25 | |

Correlation with the diploid r^2: 0.95. The factor 1.25 is the same on the
diploid data: the panel spans several populations (F ~ 0.12). (Both
estimators capped at 1, as in the package; uncapped, 1.35.)

## Open questions

- A warning when a gen_tibble with many pseudohaploids is pruned without
  being marked (`gt_pseudohaploid()` not called)?
