# Code review of `admix_prune` (December 2026)

## Summary

- **Branch reviewed:** `admix_prune` (local branch named by Andrea, branched from `origin/dev` at `cc728553`, initial feature commit `ea8e3d55`), reviewed on 10-11 Dec 2026 on `laptopX1gen14` and benchmarked on `manica01`.
- **Fix commits:** 8 atomic commits (`a4fae963`..`3526c3d6`) on `admix_prune`: 4 code-fix commits (each with regression tests verified to fail on `<hash>~1` and pass on `<hash>`), 1 performance and memory-cap commit, 2 test-coverage commits, and 1 documentation/comment clean-up commit.
- **Findings not fixed:** 2 minor items recorded below (design/parity boundaries that match existing unadjusted `tidypopgen` and PLINK 1.9 semantics).

## Verification

| Check | Result |
|---|---|
| parent-failure / fix-pass check (`code-review-rules` recipe, run by independent verifying subagent in isolated worktree `wt_verify_fixes`) | 4 of 4 code-fix commits (`a4fae963`, `58ac8bf8`, `82b5ada8`, `a45eec11`) fail on `<hash>~1` and pass on `<hash>` |
| `PCAone v0.9.0` black-box parity at `3526c3d6` | 6/6 `--ld-r2` pruning settings exact (`Jaccard = 1.000`), 6/6 `--clump` settings exact (`Jaccard = 1.000`), 2,750 `--print-r2` pairs within `4.999e-7` (6-digit print rounding limit) |
| full test suite (`NOT_CRAN=true`, installed `-O2` build at `3526c3d6`) | 6,552 passed, 0 warnings, 12 skipped (`test_gt_admix*` requires external `admixture` binary, absent on `laptopX1gen14`; `test_loci_ld_prune.R` 126/126, `test_loci_ld_clump.R` 99/99, `test_select_loci_if.R` 9/9) |
| `lintr::lint_package()` at `3526c3d6` | 0 lints across the entire package |
| `devtools::run_examples(run_donttest = TRUE)` at `3526c3d6` | all Rd examples pass |
| `R CMD check --as-cran --run-donttest` + all 5 vignettes | 0 errors, 0 code/Rd/spelling warnings; 4 vignettes built on `laptopX1gen14` and `a03_example_clustering_and_dapc.Rmd` rendered cleanly against `lib_new` on `manica01` (where `adegenet` is installed) |
| OpenMP & `-O2` disassembly audit (`src/tidypopgen.so`, `src/ld_pca.o`, `src/ld_bitpacked.o`) | 0 `-O0` `Rcpp::Vector::operator[]` calls (`ixEm`), 0 Rcpp/R heap calls inside OpenMP outlined functions, hardware `popcnt` inlined in all `_popcnt` targets |
| `manica01` P-core `A B B A A B` baseline (`pca = NULL`, `cc728553` vs `3526c3d6`, 1-8 P-cores across HGDP650, AADR, SGDP 20.8M, RAD 17.3M) | 32/32 output digests identical; all median ratios `0.986..1.031` (no slowdown) |
| `manica01` P-core scaling (`pca = pca, n_pca = 5`, 1-8 P-cores) & 1 GB memory check | 44/44 thread-deterministic digests; 6.16-7.44x speedup on 8 P-cores (`hgdp_comp` 0.24-0.31 s, `hgdp` 0.76-1.86 s, `aadr_ph` 6.67 s prune / 38.3 s clump, `sgdp` 1.44 s prune / 21.4 s clump, `rad` 2.41 s prune / 3.20 s clump); 15.6x faster and 12x lower RSS than `PCAone v0.9.0` on complete HGDP650; `MemoryMax=1G` check passed (414 MB prune, 448 MB clump) |

Exceptions to "each test fails before the fix": `123e1728` (performance and memory-cap refactor with identical statistical outputs), `2801473d` and `7b65c762` (test-only commits expanding coverage of code that was already right), and `3526c3d6` (documentation, `NEWS.md`, and C++ comment clean-up).

## How the review was done

Two read-only `research` subagents audited commit `ea8e3d55` against `cc728553` by functional area: one audited the C++ kernels, OpenMP thread safety, memory bounds, numerical stability, and `-O2` disassembly (`src/ld_bitpacked.h`, `src/ld_bitpacked.cpp`, `src/ld_pca.cpp`); the other audited the R API, statistical edge cases, `q_matrix`/`gt_admix`/`select_loci_if()` integration, roxygen docs, `NEWS.md`, and test coverage (`R/loci_ld_prune.R`, `R/loci_ld_clump.R`, `tests/testthat/test_loci_ld_*.R`).

Fixes were committed one per issue on `admix_prune` without rewriting history. A third, independent `self` subagent then verified every code-fix commit against its parent in a separate detached worktree (`wt_verify_fixes`), audited `123e1728`..`3526c3d6` line by line, ran numerical oracle probes (word boundaries, high-ALT incomplete complement sums, forced `slots = 1` at `n = 500,000`), and re-verified `PCAone v0.9.0` parity before the orchestrator ran the full package verification suite and `manica01` P-core benchmarks.

## Changes in behaviour to check before merging

- `loci_ld_prune()` and `loci_ld_clump()` gain `pca = NULL` and `n_pca = NULL`. With `pca = NULL` (the default), behaviour, memory use, and speed are unchanged, and so are outputs, except one fix: on pseudohaploid data with at least 4 small chromosomes per core, `loci_ld_clump()` now uses the pseudohaploid r^2 on its small-chromosome path too (it used PLINK's diploid r^2 there, about a quarter of it, and kept more loci; a bug of `dev` since pseudohaploid LD, not released; test `aa4b557a`).
- Passing a `gt_admix` object directly to `pca` errors with a targeted message pointing to `get_q_matrix()`, and `q_matrix` objects validate `attr(pca, "id")` against `.x$id` (including inside `select_loci_if()`).
- Remember to bump the fourth component of `Version` in `DESCRIPTION` before merging a PR into `dev`.

## Fixes by area

### R basis construction and input validation

- [ ] `a4fae963` · `ld_pca_basis()` — pre-scale non-zero columns of `pca` by their maximum magnitude so tiny (`<= 1e-8`) or huge (`>= 1e155`) score scales are not silently dropped to an intercept-only basis; reject `n_pca = Inf` as a non-integer; stop clearly when `1 + rank(pca) >= n_ind` leaves zero residual degrees of freedom *[bug: silent unadjusted fallback or no-op pruning on degenerate inputs]*
- [ ] `58ac8bf8` · `ld_pca_ids()`, `ld_check_pca_ids()`, `ld_pca_basis()`, `select_loci_if()` — read `attr(pca, "id")` when `rownames(pca)` is `NULL` (as on `q_matrix` objects from `get_q_matrix()`), attach `.data$id` transiently to the evaluation copy of `genotypes` inside `select_loci_if()` so row-permuted pipelines also catch misaligned `pca` rows, and give a targeted error pointing to `get_q_matrix()` when a `gt_admix` object is passed *[bug: silent individual misalignment with `q_matrix` or `select_loci_if()`]*

### C++ safety, numerical accuracy, and memory bounds

- [ ] `82b5ada8` · `ld_r2_pairs_cpp()`, `ld_r2_pairs_pca_cpp()`, `ld_clump_cpp()`, `ld_clump_pca_cpp()`, `ld_prune_cpp()`, `ld_prune_pca_cpp()` — check `pairs.nrow() == 2` before indexing, enforce `min_shared >= 2` at the C++ entry points, replace `Rcpp::IntegerVector::operator[]` (`chrom_size[c]`) inside `#pragma omp parallel` with a raw pointer, guard `use_popcnt` under `PW_X86_POPCNT` for non-x86 builds, and clamp `ncores = 1` when `_OPENMP` is undefined *[bug / thread-safety / portability]*
- [ ] `a45eec11` · `ld_adj_make_basis()`, `ld_exact_centered_num()`, `ld_lsq_block_sums()`, `ld_adj_pack_locus()`, `ld_r2()` — re-orthogonalize non-intercept columns of `Cr` in 256-row blocks, sum row blocks in 256-row chunks, and compute complete-locus intercept centring via exact 128-bit integer `(n * sxy - sa * sb) / n` minus non-intercept `beta` terms *[numerical bug: spurious `r^2 ~ 1` on `F_ST = 1` markers and precision loss on REF-major singletons at large `n`]*
- [ ] `123e1728` · `LdAdjBasis`, `LdLsqSolver`, `LdResidCache`, `ld_adj_pack_locus()`, `ld_r2_pairs_pca_cpp()` — account for the scratch vector and allow `slots` down to `1` in `LdResidCache` (allocating `0` bytes when all packed loci are complete) so large-`n` multi-thread runs strictly honour the 64 MB cap; replace the $O(n q^2)$ outer-product table `W` with a $q \times q$ total Gram matrix and 64-row L1-tiled `ld_lsq_gram_rows()`; apply the complement plane-sum shortcut to incomplete loci; drop unused `slot_beta_mut()` *[memory & performance: saves up to ~1 GB of RAM at biobank `n`]*

### Tests and documentation

- [ ] `2801473d` · `test_loci_ld_prune.R`, `test_loci_ld_clump.R` — add end-to-end R-level `gt_pseudohaploid()` tests, singular subset Cholesky (`q < n_valid < n`) tests, `grouped_gen_tbl`, `gt_set_imputed()`, `use_positions = FALSE`, and `exclude` tests with `pca` *[test coverage]*
- [ ] `7b65c762` · `test_loci_ld_prune.R` — test a single trailing `NA`-chromosome locus with `pca`, matching `is_loci_table_ordered()` and unadjusted `loci_ld_prune()` *[test fix]*
- [ ] `3526c3d6` · `R/loci_ld_prune.R`, `R/loci_ld_clump.R`, `man/loci_ld_*.Rd`, `NEWS.md`, `src/ld_bitpacked.{h,cpp}`, `data-raw/validate/create_pcaone_ld_test_data.R` — tighten and clarify `pca`/`n_pca` roxygen docs and `NEWS.md` entry, restore Doxygen and `by_chrom` cost-model comments in `ld_bitpacked.{h,cpp}`, and use `devtools::load_all()` in the fixture generator *[documentation & style]*

## Findings not fixed

### Statistical & reference-tool parity boundaries

- **Single residual degree of freedom (`n_ind == ncol(c_mat) + 1`):** `ld_pca_basis()` errors when `n_ind <= ncol(c_mat)` (zero residual df, where no locus can be estimated), and allows `n_ind == ncol(c_mat) + 1` (1 residual df, where every complete polymorphic pair has $r^2_S = 1$). This matches unadjusted `loci_ld_prune()` / `loci_ld_clump()` at `n_ind = 2` with default `min_shared = 2` (also 1 residual df and $r^2 = 1$). Raising the floor to `ncol(c_mat) + 2` would be a user-visible design choice if desired later.
- **1-ULP allele-flipped MAF ties vs `PCAone` on non-dyadic sample sizes:** `tidypopgen` uses PLINK 1.9's `1 - 2^-44` tie-breaking tolerance when comparing `maf[a]` and `maf[b]` in `ld_prune_body()`, so complementary allele counts (`c` vs `2n - c` when `2n` is not a power of two, where `1 - (2n - c)/(2n)` can differ from `c/(2n)` by 1 ULP) are treated symmetrically as ties (first SNP kept), whereas `PCAone` uses an unguarded `<`. Kept as PLINK 1.9's behaviour.

## Second round: CodeRabbit and Evie (11 Dec 2026, manica01)

### Summary

- **Reviews answered:** CodeRabbit's two reviews of PR #284 (on `c42e6c6e` and `59b96c15`: 13 inline comments and 4 findings in the review bodies), and Evie's reading of the two help pages.
- **Base:** `origin/admix_prune` at `59b96c15`; 13 commits (`a5f1f544`..`a43ae67d`) and the notes commit with this section, on the same branch as the first round.
- **Fixed:** 2 bugs of the new code, 1 robustness fix (clumping could hang under an OpenMP runtime that hands out iterations out of order), 3 tests made stronger or locale-proof, 4 documentation commits (incl. Evie's points and a follow-up from the verification), the fixture script (2 commits), and the notes.
- **Not changed (answered on the PR):** 7 findings, listed below.

### Verification

| Check | Result |
|---|---|
| each bug test fails on `<hash>~1` and passes on `<hash>` (independent subagent, own worktree, `-O2`) | `a5f1f544` (`test_loci_ld_prune.R:838`, `test_loci_ld_clump.R:873`) and `6fb597f3` (`test_loci_ld_prune.R:669`) |
| `f8e744ee` outputs (subagent) | 120 clumping results identical between `59b96c15` and `f8e744ee`, and 40 settings identical across 1, 2 and 4 cores (`ld.bed`, example data, pseudohaploid families, HGDP chr 21-22, HGDP chr 22 half pseudohaploid with 2% missing; `pca` NULL and k = 3) |
| `f8e744ee` timing (manica01 P-cores, A B B A A B) | no slowdown: new / old medians 0.98-1.01, same loci kept in all 36 runs (table below) |
| full test suite, lint, examples, vignettes | on an installed release build of `a43ae67d`: full test suite (`NOT_CRAN=true`) 7,462 expectations, 0 failures, 0 warnings, 0 skipped; `lintr::lint_package()` 0 lints; `R CMD build` rendered all vignettes; `R CMD check --as-cran --run-donttest` (examples incl. donttest) 2 NOTEs, the development version number and a local compiler flag |

Timing of `f8e744ee` (`loci_ld_clump()`, manica01, 11 Dec, 13:18-13:28, start load 0.9-1.5; release builds of `59b96c15` (A) and `f8e744ee` (B) in their own libraries; one R process per run, warm cache; 1 core pinned to P-core 2, 8 cores on P-cores 0-7; `pca` = `gt_pca(k = 5)` scores, `n_pca = 5`; medians of 3 with min-max):

| data | `pca` | cores | A (s) | B (s) | B / A |
|---|---|---|---|---|---|
| HGDP650 (1,043 x 643,733) | NULL | 1 | 1.545 (1.535-1.549) | 1.512 (1.506-1.529) | 0.979 |
| HGDP650 | NULL | 8 | 0.267 (0.266-0.267) | 0.264 (0.263-0.264) | 0.989 |
| HGDP650 | 5 PCs | 1 | 13.815 (13.814-13.817) | 13.731 (13.717-13.746) | 0.994 |
| HGDP650 | 5 PCs | 8 | 1.888 (1.887-1.893) | 1.870 (1.869-1.894) | 0.990 |
| SGDP (50 x 20,761,293) | NULL | 8 | 20.973 (20.955-21.037) | 20.979 (20.943-21.059) | 1.000 |
| SGDP | 5 PCs | 8 | 21.700 (21.556-21.821) | 21.817 (21.697-21.866) | 1.005 |

Exceptions to "each test fails before the fix": `f8e744ee` (the hang needs a runtime that hands out iterations out of order; none of ours does), the test-only commits `4183d6e8`, `87d912fd` and `04e43487`, and the documentation, spelling, script and notes commits.

### How the review was done

Each CodeRabbit finding was checked against the code at `59b96c15` (and reproduced where it claimed a wrong result: the renamed-id error with `load_example_gt()`, the r^2 of 1 against NaN with CodeRabbit's 9-individual example); those that were right were fixed one per commit, the others answered on the PR. An independent subagent then verified every commit in its own worktree (the recipe of "each test fails before the fix", the claims of the help pages against the code, outputs across versions and cores); its two wording points gave `50144516` and `a43ae67d`.

### Changes in behaviour to check before merging

- With `pca`, a gen_tibble whose ids were changed with `mutate()` no longer errors (`a5f1f544`).
- With all individuals pseudohaploid and `pca`, a complete locus whose weighted residual variance is under the cutoff (1e-11 per individual) now has no r^2 (NaN, not linked), as an incomplete one had (`6fb597f3`).
- Clumping with and without `pca` takes its loci from a shared counter (`f8e744ee`): same loci kept.

### Fixes by area

#### Adjusted LD (R and C++)

- [ ] `a5f1f544` · `loci_ld_prune.tbl_df()`, `loci_ld_clump.tbl_df()`, `ld_genotypes_with_ids()` — the genotype method checked `pca` against the names of the genotypes, which keep the ids given when the gen_tibble was made, so ids changed with `mutate()` gave a false "do not correspond" error *[bug: an error on valid input]*
- [ ] `6fb597f3` · `ld_adj_pack_locus()` — complete all-pseudohaploid loci applied the no-variance cutoff before weighting by 1/2 (incomplete loci after), so near-zero residual variances gave r^2 1 when complete and NaN when not *[bug: inconsistent r^2 at the cutoff]*
- [ ] `f8e744ee` · `ld_clump_next()`, `ld_clump_cpp()`, `ld_clump_pca_cpp()` — the clumping loops relied on `schedule(dynamic, 1)` handing out ranks in order, which OpenMP 5 does not promise (a rank waits for more important ones); ranks now come from a shared counter *[robustness: possible hang; outputs unchanged]*

#### Tests

- [ ] `4183d6e8` · `test_loci_ld_clump.R` — PCAone comparison sorted in the C locale *[test: failed under numeric collation]*
- [ ] `87d912fd` · `test_loci_ld_clump.R` — `exclude` with `pca`: the other loci kept are those of clumping without the excluded loci *[test: weak assertion]*
- [ ] `04e43487` · `test_loci_ld_prune.R` — `gt_set_imputed()` with `pca`: the loci kept are those of the imputed genotypes, not the raw ones *[test: weak assertion]*

#### Documentation and scripts

- [ ] `aaf6d0d9` · `loci_ld_prune()` help — the coefficients that decide whether a locus can be estimated are counted on the global basis, before per-locus drops *[docs]*
- [ ] `6bad9b3a`, `50144516` · `loci_ld_clump()`, `loci_ld_prune()` help — Evie's points: `pca` need not use the same loci (clumping), the two-locus Wahlund effect and a pointer to the Details of pruning (clumping), and a Memory paragraph in both pages instead of the bit-packing note of clumping only *[docs]*
- [ ] `85b3660e` · `inst/WORDLIST` — Aschard, Ziyatdinov *[spelling]*
- [ ] `529da7a0`, `a43ae67d` · `data-raw/validate/create_pcaone_ld_test_data.R` — checks PCAone v0.9.0 first, writes into a temporary folder and replaces the fixture only when every step succeeded, sorts in the C locale *[script]*
- [ ] `d9d7738b` · `dev_notes/ld_pca.md`, this report — table with bars in its maths; `pca = NULL` outputs changed once (pseudohaploid small-chromosome clumping, unreleased) *[notes]*

### Findings not fixed

#### Decided or deliberate

- **Argument order** (`pca`, `n_pca` before `n_cores`, `return_id`): kept, Andrea's decision of 11 Dec.
- **Residual cache above 64 MB at very large n** (at least 8 n bytes per thread): the documented floor (`f47f6f0c`); 70 MB at n = 1.1 million on 8 threads, small beside the packed genotypes at that n.
- **Residual caches allocated up front on paths that pack loci on the fly, even with complete data:** documented (`f47f6f0c`); at most 64 MB (or 8 n bytes per thread), and keeps allocation out of the OpenMP regions.

#### Low value

- **No interrupt check after the last window scan of a chromosome** (full path of pruning): R handles the interrupt as soon as the call returns; only a window covering a whole chromosome makes that scan long, as with `pca = NULL`.
- **Signed overflow of the exact complete-pair numerator above about 1.5 billion individuals:** far beyond any cohort; the bound is stated in the code.
- **"A locus alone on its chromosome is always kept" when `pca` fails validation:** the call then stops with an error before any locus is considered.
- **NEWS item for the pseudohaploid small-chromosome clumping fix:** not needed, pseudohaploid LD in `loci_ld_clump()` is not released.
