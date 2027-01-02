# Alleles of the loci table as factors

`allele_ref` and `allele_alt` were character vectors (8 bytes per locus each,
a call per locus to save and load them, and a pointer per locus for the
garbage collector to follow). They are now factors that share the same,
canonical levels. PR #298, merged into `dev` on 30 Dec 2026 as `771eada6` (1.1.0.9038);
written on 10 Dec from `cc72855`, in a cloud session (Claude); not timed on manica01 yet.

Earlier: the speed review of November (`speed_review_2026-11.md`, item 7)
noted that factor alleles would save 8 bytes per locus; `gt_save_speed.md`
prototyped saving the alleles as codes in the *.gt* file only (not adopted,
20 Nov), and measured factor columns as the fastest to save and load.

## Design decisions

| decision | alternatives considered | why | date | decided by |
|---|---|---|---|---|
| Factors in memory (and so in the *.gt* file), on by default, with no option to keep characters | codes on disk only (`gt_save_speed.md`); an option | codes on disk only save no memory and do not spare the garbage collector; an option doubles the paths to test | 2026-12-10 | Claude, for review (the request of 10 Dec asked to explore it as the default) |
| The two columns share their levels | a factor per column, each with its own levels | the alleles of the two columns can be compared (`==` stops on factors with different level sets) and swapped (rbind) without new levels | 2026-12-10 | Claude |
| The levels are always "A", "C", "G", "T" first (even if absent), then any other allele in C-locale order (`sort(method = "radix")`) | the alleles found, sorted; in order of appearance | two SNP datasets get identical levels, so `==` and `identical()` work across loci tables, `flip()` of A/C/G/T stays in the levels, and users can assign A/C/G/T; C-locale order does not depend on the locale | 2026-12-10 | Claude |
| Keep factors in the *.gt* file, and release them with a new minor version | save characters and convert on load (memory gains only) | keeps the faster save and load; `rbind()` of older versions drops loci with a missing allele from such files (see Compatibility) | 2026-12-30 | Andrea |
| Missing alleles are NA, not a level; unused levels are kept | "0" as a level; drop unused levels when subsetting | as before for missing alleles; dropping levels would recode every subset | 2026-12-10 | Claude |
| Upgrade old objects in `gt_load()` (and `show_loci<-`, `new_vctrs_bigsnp()`); the internal code also accepts character alleles | upgrade only; accept only | the request preferred upgrading on load; accepting characters as well costs little and covers gen_tibbles saved with `saveRDS()` or in an *.RData* file, and the loci of `gt_pca` objects of older versions | 2026-12-10 | request (upgrade), Claude (both) |
| Character columns are coded in C++ by the address of their CHARSXPs (`encode_strings_cpp()`), then recoded into the canonical levels (`remap_allele_codes_cpp()`, in place for the encoder's own vectors) | `factor()` / `match()` in R | one pass, no strings compared, no extra copy; `factor()` would sort and match every element | 2026-12-10 | Claude |
| `rbind_dry_run()` compares the alleles as integer codes (`encode_dry_run_alleles()`, since January 2027; until then it kept the strings) | strings, converted on entry | the same reports in 48 merges compared with the version on strings, and less conversion | 2027-01-02 | Claude |

## How it works

- `R/loci_alleles.R` holds the representation and the helpers:
  `.alleles_as_factors()` and `loci_alleles_as_factors()` (any character or
  factor columns to canonical factors, optionally with missing alleles such
  as "0" to NA; canonical factors are returned untouched, without a copy),
  `.is_allele_factor()`, `.alleles_used()`, `.allele_apply()` (a function of
  the levels, indexed by the codes), `.allele_codes()` and
  `.alleles_identical()` (comparisons across tables, whatever the types and
  levels), `.alleles_fill_missing()` ("0" for PLINK) and
  `.alleles_shared_levels()` (two loci tables on the same levels, for
  `rbind()`).
- `validate_loci()` accepts character or factor alleles, checks the alphabet
  (on the levels in use for factors), and converts, harmonising the missing
  alleles in the same pass. Every reader, `gen_tibble()` with a matrix and
  `show_loci<-` go through it; `new_vctrs_bigsnp()` converts too (a no-op
  for validated tables), which covers `gt_update_backingfile()`.
- `gt_load()` converts the alleles of older *.gt* files (in memory only; the
  next `gt_save()` writes factors).
- Consumers changed: `gt_as_plink()` (missing alleles as a "0" level; the
  allele pairs of the ped writer from the codes rather than by matching
  strings, and without `c()` of two factors, which gives codes before R
  4.1), `rbind_dry_run()` (codes of its own, see Design decisions), `rbind()` (both tables on the
  same levels before alleles are filled in, swapped and flipped),
  `pca_match_loci()` (`predict()` and `gt_dapc()`: codes, and `as.character()`
  for the error message, as `ifelse()` gives codes), `gt_extract_f2()`
  (characters, as admixtools reads them), `loci_transversions()` and the SFS
  polarisation (on the levels). `gt_as_vcf()`, `gt_as_genlight()` and the
  `bim` writer needed nothing (`as.character()`, `paste()`, `fwrite()` with
  labels).
- Users: `?show_loci` and the overview vignette describe the factors and
  their pitfalls (`ifelse()` gives codes; assigning a value that is not a
  level gives NA with a warning: `as.character()` first). A/C/G/T can
  always be assigned. The printed outputs of the precompiled articles still
  show `<chr>` until they are precompiled again.

## Checks

- Full suite with `NOT_CRAN=true` and admixtools: 0 failures, 7013 passed,
  4 skipped (admixture, reticulate, OpenBLAS, LEA). The baseline
  (`cc72855`, installed) had 3 failures in `test_chromosome_types.R` only
  because the container's locale was not UTF-8; they pass with
  `LANG=C.UTF-8`.
- After merging `dev` (1.1.0.9037; laptopX1gen14, 30 Dec): 0 failures, 7213
  passed, 11 errors because ADMIXTURE is not installed there; the tests that
  need vcfR, admixtools or LEA were skipped (CI passed on all platforms).
- *.gt* files saved by 1.1.0.9037 (example data, a bed and a VCF): same
  alleles, genotypes, transversions, `rbind()` and PLINK bed output.
- `test_loci_alleles.R`: the invariants, all readers, other and missing
  alleles, `show_loci<-`, the upgrade in `gt_load()`, the same outputs with
  character alleles (PLINK bed/ped/raw, VCF, transversions, polarised SFS),
  `rbind()` across different levels (fill in, flip), `predict()` with an old
  `gt_pca` and with new data on other levels.
- Tests that expected character alleles now compare `as.character()` (or
  expected tables with factor alleles).
- Benchmark outputs (bim file, transversions, rbind report and merged
  alleles) have identical md5 sums before and after.

## Compatibility

- **Old objects in this version:** *.gt* files of older versions load with
  factor alleles (`gt_load()`); gen_tibbles with character alleles that did
  not go through `gt_load()` work, as every internal consumer accepts both.
- **New *.gt* files in older versions** (checked: the example gen_tibble
  saved by this branch, loaded by `cc72855`): loading works, and
  `loci_transversions()`, `gt_as_plink()` (bed, ped) and `gt_as_vcf()` give
  the right output, with "invalid factor level" warnings from the PLINK
  writers. **`rbind()` and `rbind_dry_run()` of an older version drop the
  loci with a missing allele** (their `x[is.na(x)] <- "0"` can not add a
  level; 5 loci instead of 6 on the example), with warnings but no error.
  On R < 4.1, the ped writer of older versions would write allele codes.
  This is why `gt_save_speed.md` wanted such a format change in a new minor
  version; see Open questions.

## Numbers

Cloud container (4-core Intel Xeon @ 2.10 GHz, 15 GB, R 4.6.2), 10 Dec
2026: not manica01, so treat the ratios rather than the seconds as the
result. Baseline `cc72855` and the branch commit, both installed at -O2 from
`git archive` into their own libraries (no -O0 code in either `.so`). A
synthetic PLINK fileset (`scripts/make_bed.R`): 20 individuals x 10,000,000
SNPs on 22 chromosomes, random A/C/G/T pairs. One R process per run
(`scripts/bench_alleles.R`), pinned to one core, A B B A A B order
(`scripts/run_window.sh`), for integer names (`names_as_int = TRUE`, the
setting recommended for large data, where the alleles are the only strings
left) and character names. Seconds or MB, median (range) of 3 runs; raw
results in `results/`.

`names_as_int = TRUE`:

| | before | after | before / after |
|---|---|---|---|
| `gen_tibble()` of the bed (saves the *.gt*) | 7.51 (6.99-7.62) | 5.14 (5.06-5.21) | 1.46 |
| peak memory of `gen_tibble()` (MB, R heap) | 722 | 687 | 1.05 |
| loci table (MB) | 305 | 229 | 1.33 |
| the two allele columns (MB) | 153 | 76.3 | 2.00 |
| `gc(full = TRUE)` | 0.264 (0.255-0.276) | 0.243 (0.222-0.247) | 1.09 |
| `gt_save()` | 3.72 (3.70-4.03) | 1.59 (1.50-1.64) | 2.33 |
| *.gt* file (MB) | 35.7 | 31.9 | 1.12 |
| `gt_load()` | 3.33 (3.19-3.43) | 0.85 (0.79-0.86) | 3.91 |
| `loci_transversions()` | 1.30 (1.21-1.31) | 0.57 (0.57-0.61) | 2.28 |
| `rbind_dry_run()` (by position) | 19.6 (18.4-22.4) | 18.7 (18.7-26.2) | 1.05 |
| `rbind()` | 35.5 (26.4-39.2) | 23.0 (22.6-31.7) | 1.54 |
| `gt_as_plink()`, bed | 1.50 (1.47-2.04) | 1.32 (1.30-1.45) | 1.14 |

`names_as_int = FALSE` (10M character names, 72 bytes per locus, dominate):

| | before | after | before / after |
|---|---|---|---|
| `gen_tibble()` of the bed | 17.6 (16.1-17.6) | 14.4 (14.3-14.9) | 1.23 |
| loci table (MB) | 991 | 915 | 1.08 |
| `gt_save()` | 6.21 (5.89-6.23) | 3.74 (3.62-3.78) | 1.66 |
| `gt_load()` | 5.59 (5.58-5.62) | 3.19 (2.97-3.22) | 1.75 |
| `loci_transversions()` | 1.14 (1.12-1.16) | 0.45 (0.42-0.45) | 2.54 |
| `rbind_dry_run()` (by name) | 33.0 (31.9-33.2) | 32.9 (31.6-34.0) | 1.00 |
| `rbind()` | 40.5 (38.5-44.8) | 32.7 (31.2-33.7) | 1.24 |

- The md5 sums of the bim file, the transversions, the rbind report and the
  merged alleles are identical in all 12 runs.
- `gen_tibble()` is faster because it saves the *.gt* file; `rbind()` because
  it saves the merged one. `rbind_dry_run()` converted the alleles to strings
  on entry (0.2 s for 10M loci), which was lost in the noise (it has worked on
  codes since January 2027).
- The conversion itself (both columns of 10M loci from strings, with "0" made
  missing): 0.15 s, against 0.41 s for `factor()` on the two columns; an
  already canonical table (e.g. through `show_loci<-`): 1 ms. Checking the
  alphabet of factors (`tabulate()` of the codes): 0.05 s.
- At 91M loci, `gt_save_speed.md` measured a synthetic table on manica01
  (uncompressed): factor alleles saved in 6.9 s and loaded in 3.3 s, against
  11.7 and 13.6 s with character alleles; the gzip level 1 of `gt_save()`
  adds to both.

## Open questions

- (Decided by Andrea, 30 Dec 2026: factors stay in the *.gt* file; release them
  with a new minor version and say so in NEWS.)
- Time on manica01 with the SGDP and RAD datasets (17-21M loci), and the
  readers suite: here only a synthetic dataset on a 4-core cloud container.
- The readers still create the allele strings and convert them: the cpp VCF
  reader could return codes directly (it stores single-byte alleles, and
  has `alleles_as_raw`), and `fread()` could read the bim alleles as
  factors. Small next to reading the genotypes.
