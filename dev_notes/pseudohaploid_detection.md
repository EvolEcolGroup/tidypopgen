# Detecting pseudohaploid individuals

`gt_pseudohaploid()` (`R/gt_pseudohaploid.R`) sets the ploidy of each
individual of a diploid `gen_tibble` to 1 (pseudohaploid) or 2, and the label
of the genotypes to -2 when some individuals are pseudohaploid. An individual
is pseudohaploid when it has no heterozygous genotype on the autosomal loci
tested (`identify_pseudohaploids()`, which counts them with
`indiv_het_obs(as_counts = TRUE)`). Until December 2026 only the first 10,000
loci were tested; branch `pseudohaploid_all_loci` tests all the autosomal
loci by default.

## Design decisions

| decision | alternatives considered | why | date | decided by |
|---|---|---|---|---|
| Test all the autosomal loci by default (`test_n_loci = NULL`); a number still tests the first `test_n_loci` loci | the first 10,000 (previous default); the first 1,000 (ADMIXTOOLS 2's `extract_f2(adjust_pseudohaploid = TRUE)`) | "we are fast enough that we should be thorough": 2.2 s on the whole AADR on 8 P-cores, and the first 10,000 loci left 14 AADR pseudohaploids without any genotype, so they stayed diploid | 2026-12-07 | Andrea |
| Keep "no heterozygote at all" as the rule (no threshold on the heterozygosity) | a small threshold on the proportion of heterozygotes, against stray heterozygous calls | no AADR pseudohaploid has a single heterozygote over 1.23M loci; the lowest rate of a `.DG` with heterozygotes is 0.011 (archaic genomes) | 2026-12-07 | Claude, to confirm |
| Keep individuals with no genotype on the tested loci as diploid, with a message | call them pseudohaploid; drop them; stay silent (previous behaviour) | they cannot be told apart, and diploid was the previous result; the message names the risk of testing few loci | 2026-12-07 | Claude, to confirm |
| `n_cores`, default `tidypopgen_cores()` | none (it used `indiv_het_obs()`'s default) | the function now reads every genotype; the same argument as the other functions that do (#254) | 2026-12-07 | Claude, to confirm |

## How it works

- `gt_pseudohaploid()` resets the label and the ploidy of the individuals to
  diploid if they were pseudohaploid, then calls
  `identify_pseudohaploids(x, n_test, n_cores)`.
- `identify_pseudohaploids()` keeps the autosomal loci
  (`.gt_autosomes_only()`); it selects the first `n_test` with
  `select_loci()` only when fewer than all are tested (selecting all 1.23M
  loci of the AADR took 0.4-0.7 s for nothing), then counts the
  heterozygous and missing genotypes of each individual in one pass
  (`gt_ind_hetero()`, OpenMP over the loci).
- An individual with no genotype on the tested loci stays diploid, and a
  message gives their number (with a hint to raise `test_n_loci` when fewer
  than all the loci were tested).
- Tests: `test_gt_pseudohaploid.R`, "gt_pseudohaploid tests all the loci by
  default" (a heterozygote at locus 10,001, an individual genotyped there
  only, an individual with no genotype).

## Numbers

AADR v62 1240k (17,468 individuals x 1,233,013 loci, all counted as
autosomal: its chromosomes 23 and 24 are not declared), against the labels of
the `.anno` file (3,764 `.DG` diploid calls, 4 `.REF` reference genomes,
13,700 others, pseudohaploid):

| loci tested | `.DG` called pseudohaploid | others called diploid | others with no genotype (kept diploid) |
|---|---|---|---|
| first 1,000 | 10 | 1 | 45 |
| first 10,000 (previous default) | 1 | 1 | 14 |
| first 100,000 | 1 | 1 | 2 |
| all | 1 | 1 | 0 |

- The `.DG` called pseudohaploid is `UstIshim_snpAD.DG`: 0 heterozygotes on
  1,232,418 genotyped loci, at every setting (its calls in the AADR are all
  homozygous). The other called diploid is `Chagyrskaya8.SG`, with 13,205
  heterozygotes (1.2%: diploid calls under a `.SG` label). The 4 `.REF` are
  pseudohaploid at every setting.
- The 14 without a genotype in the first 10,000 loci include `Ash128.SG` and
  `Ash129.SG` (13,701 and 17,838 genotyped loci); the other 12 have 6-149.
  Among the pseudohaploids, 5% have at most 126 genotyped loci in the first
  10,000, and 1% at most 26.
- No pseudohaploid has between 1 and 1,000 heterozygotes on all the loci:
  testing all of them turns no pseudohaploid into a diploid.
- The aDNA article's ancient data (`AncientLazaridis2016`, 294 x 1,233,553):
  286 pseudohaploids with 100,000 or with all the loci (identical calls).

Time of `gt_pseudohaploid()` on the AADR, manica01, -O2 build of `dev`
(`6e930c64`), 7 Dec 2026, load 0.7-1.5 (Zoom running), 3 runs A B B A A B,
median (min-max):

| loci tested | 8 P-cores | 1 core |
|---|---|---|
| first 10,000 | 0.017 s (0.017-0.021) | 0.060 s (0.058-0.061) |
| all | 2.25 s (2.18-2.26) | 7.68 s (7.68-7.72) |

Of the 2.25 s, `indiv_het_obs()` took 1.5-2.1 s and `select_loci()` of all
the loci 0.4-0.7 s; the branch skips the latter. The branch (`47db7a9a`,
-O2) against `dev` with `test_n_loci = NULL`, all loci, same day, A B B A A
B, while the test suite ran on the E-cores (load 3-5):

| build | 8 P-cores | 1 core |
|---|---|---|
| `dev` (`6e930c64`) | 2.37 s (2.35-2.40) | 8.17 s (8.09-8.26) |
| `pseudohaploid_all_loci` | 1.97 s (1.96-2.00) | 7.75 s (7.65-7.87) |

To reproduce: the scripts in `pseudohaploid_detection/` (see its
`README.md`).

## Open questions

- None open; the three "to confirm" decisions above are for Andrea's review
  of the branch.
