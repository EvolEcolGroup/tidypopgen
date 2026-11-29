# Ploidy stress harness for tidypopgen

Tries to break the ploidy handling of tidypopgen (branch
`cr_cpp_ploidy_label`, tested at `5830490e`; baseline `ef0e99b6`).
November 2026.

## Files

- `setup.R`: datasets, the oracle and the checks. Each individual gets a
  global integer `key` (a metadata column that travels with its row); the
  oracle keeps, in plain R, the dosages (with NA), ploidy, pseudohaploid flag
  and imputed dosages of each key. Operations that change what an individual
  is (`gt_pseudohaploid()`, imputation, `rbind()` of imputed data) give the
  rows new keys (`rekey()`). `check_gt()` compares, after every operation:
  the ploidy label (`attr(, "ploidy")`) with the one the remaining
  individuals imply (single ploidy, 0 for several, -2 while a pseudohaploid
  remains, unchanged when empty), `indiv_ploidy()`, `show_genotypes()` (NA
  positions included), the label of a single element (`[[`),
  `loci_alt_freq()` / `loci_maf()` (ungrouped and grouped by population,
  frequencies and `as_counts`), `indiv_missingness()`, `loci_missingness()`,
  `indiv_het_obs()` (refused for pseudohaploid data), `pairwise_ibs()`
  (PLINK flat-missing proportion; refused unless diploid). With `heavy =
  TRUE` (20% of steps) it also checks the guards of `pairwise_king()`,
  `windows_indiv_roh()`, `gt_pca()`, `predict.gt_pca()` and `gt_as_plink()`
  (whose bed is read back and compared with the oracle).
- `ops.R`: ~65 operations (base `[`, `[[`, `slice*`, `head`/`tail`,
  `filter` (incl. by `indiv_ploidy()`), `arrange`, `distinct`, `sample_n`,
  `split`/`unsplit`, grouped `filter`/`slice`/`mutate`/`summarise`/
  `reframe`, `group_split`/`group_map`/`group_modify`, `nest`/`unnest`, the
  six joins (incl. NA rows), `bind_rows`, `vec_c`/`vec_rbind`/`vec_slice`/
  `vec_assign`, base `rbind` of data frames, `rows_append`/`insert`/
  `update`/`upsert`, set operations, `[<-`, `[[<-`, `x[i, ] <- y`,
  `if_else`, `gt_update_backingfile()`, `gt_save()`/`gt_load()`,
  `gt_pseudohaploid()`, `select_loci()`/`select_loci_if()`, imputation,
  `rbind()` with another FBM, and combinations with another FBM that must be
  refused). Pieces to combine come from the current object or from the root
  of its lineage (same FBM, individuals it may no longer hold).
- `run_random.R <first seed> <n> <out prefix>`: random sequences (1 to 15
  operations) from one of 11 datasets (diploid, pseudohaploid, triploid,
  tetraploid, mixed 2/4, 1/2/4, 2/3/6, mixed 2/4 with all-missing loci and
  individuals, mixed 2/4 with pseudohaploid diploids, imputed diploid,
  imputed pseudohaploid). A sequence stops at its first failure. `KNOWN`
  (prefixes of problems to record and step over) and `KNOWN_STOP_OPS`
  (operations whose label errors are recorded as the known `vec_assign()`
  bug, which stops the sequence) filter what is already understood.
- `targeted.R`, `targeted2.R`, `targeted3.R`: adversarial cases (assignments
  of pseudohaploids, diploids of mixed data and every guarded function,
  `rbind()` translations, empty subsets, NA rows, the column as a vector,
  `.ptype` combinations, QC reports, declared chromosome types).
- `na_rows.R <case>`: analyses on a column with NA rows (one R process per
  case, in case of a crash).
- `high_code.R [pseudo]`: 25 functions on the diploids (or pseudohaploid
  diploids) of mixed-ploidy data, stored with the code256 of the mixed FBM,
  against the same individuals after `gt_update_backingfile()` (CODE_012).
- `repro.R`, `repro_filter.R`, `repro_rbind_imp.R`: minimal reproducible
  examples of the failures (`TPG_LIB=<library> Rscript repro.R`;
  `out/repro.log` has the branch and the baseline).
- `out/`: logs and results (`run_*.rds`: per-sequence results and the known
  problems seen).

## Running

```sh
cd stress
TMPDIR=$PWD/rtmp OMP_NUM_THREADS=1 nice -n 10 Rscript run_random.R 1 300 out/run
```

`TPG_LIB` sets the library tidypopgen is loaded from (default: the scratch
library of the November 2026 run, since deleted: install the branch with
`R CMD INSTALL --library=<lib>` first).

## Results

Second run (29 November 2026, `cr_merge_trial` at `3f60b4e0`):
`out/summary_v2.txt`; `repro2.R`, `repro_na_assign.R`, `repro_upsert.R`,
`xgb.R` (gt_impute_xgboost() on the diploids of mixed data after
gt_update_backingfile() against a plain gen_tibble), `replay.R <seed>`
(replays one random sequence). The runner now caps objects at 48 rows (binds
can double them at each step) and stops when no row is left.

First run (28 November 2026, `5830490e`):

`out/summary.txt`. In short: 1800 random sequences (14,101 operations) and
the targeted cases found one silent error (pseudohaploids assigned with
`vctrs::vec_assign()`, or combined with a diploid `.ptype`, into the diploids
of pseudohaploid data get the label 0 or 1 instead of -2, and wrong allele
frequencies), a missing guard (`predict.gt_pca()` projects polyploid and
mixed data), a refusal of valid data (`gt_pca(method = "partial")` and
`pairwise_grm(method = "plink")` on the diploids of mixed-ploidy data), and
minor issues (NA rows; `rbind()` of imputed data).

## Running it from the repository

Copied into `dev_notes/ploidy_stress/` on 29 Nov 2026. Run from the root of
the repository, with the library holding the build to test (an installed,
-O2 build) in `TPG_LIB` (default: the first library of `.libPaths()`), e.g.

    TPG_LIB=<lib> Rscript dev_notes/ploidy_stress/run_random.R 1 200 dev_notes/ploidy_stress/out/run_e

`STRESS_DIR` points to these scripts if they are run from elsewhere. The
`.rds` results of the runs were not copied (only the logs). The final rerun
on codereview_cpp found no failures besides the refusal of
`rows_upsert()` of pseudohaploids into pseudohaploid data, kept by decision
(see `dev_notes/code_review_2026-11_cpp.md`).
