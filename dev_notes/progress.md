# tidypopgen: progress

Log of major activity, newest first. Earlier work (reviews, speed, sidecar
files, SFS, CRAN checks) is described in the topic documents listed in
`README.md`.

## 2026-12-30 (laptopX1gen14): PR #298 merged (alleles of the loci table as factors)

- **Done (Andrea agreed):** #298 squash-merged into `dev` as `771eada6` (1.1.0.9038) with all CI passing; branch and worktree deleted.
- **Fixed first (found by CodeRabbit, both reproduced; `dev` was right):** a real base given in `missing_alleles` stayed an allele (`eb07de4c`); ped files got the alleles of another locus when factors have tens of thousands of levels (`e1102070`). Each new test fails without its fix.
- **Checks:** full suite 7,213 expectations pass, 0 fail (11 errors: no ADMIXTURE). *.gt* files really saved by 1.1.0.9037 (character alleles) load with the same alleles and genotypes, and give the same `rbind()` and PLINK bed output.
- **Not done:** no human review; timings not repeated on manica01 or real data.
- **Notes changed:** `alleles_as_factors.md`, `handover.md`, `summary.md`.

## 2026-12-30 (laptopX1gen14): PR #298 opened (alleles of the loci table as factors)

- **Done (Andrea: check that it is not implemented yet, then open a PR):** `dev` had no factor alleles; merged `dev` (1.1.0.9037) into `ccr-41a73d03-u76yrv` (conflicts only in `DESCRIPTION`, `NEWS.md` and this file; now 1.1.0.9038), shortened its NEWS items, and opened #298.
- **Checks:** full suite on the merged code (`-O2` install, 4 GB cap): 7,180 expectations pass, 0 fail, 11 errors for lack of ADMIXTURE; the test of the readers needed vcfR, fixed (`5605ac88`). Tests that need vcfR, admixtools or LEA were skipped here (CI runs them). `tidygenf` reads the alleles through `toupper()`, fine with factors (code read, not run).
- **Decision (Andrea):** factors stay in the *.gt* file, with a new minor version at the next release (older versions' `rbind()` drops loci with a missing allele from such files).
- **Notes changed:** `alleles_as_factors.md`, `handover.md`, `summary.md`.

## 2026-12-30 (laptopX1gen14): merged branches and worktrees deleted

- **Done (Andrea agreed to each step):** after checking that each was contained in its merged PR, deleted 12 branches on GitHub, 14 local ones and the worktrees `wt_admix_prune`, `wt_fix284` and `wt_perf_vcf_gensel`; the main checkout moved from `sex_chromosomes_phase3c` to `dev`.
- **Kept:** `ccr-41a73d03-u76yrv`, which has unmerged work (alleles as factors) and no PR: Andrea to decide.
- **Notes changed:** `handover.md`, `summary.md`.

## 2026-12-29 (laptopX1gen14): #297 merged; notes brought up to date with #290–#294

- **Done (Andrea: "merge if ok", then update the notes):** Dominik approved #297 after running their example of #296 on the branch, and agreed with its two open points (`converged` dropped when only some objects have it, the log of `gt_snmf()` dropped); squash-merged as `796c23f2` (`1.1.0.9037`), all CI passed on `dev`; branch and worktree deleted. After the entry below, one commit followed CodeRabbit's comment: `log` is combined only when it is a list of logs.
- **Also recorded (from GitHub, not done in this session):** #290 merged on 21 Dec and #291–#294 on 23 Dec, after fixes for crazynorthwest's review of 22 Dec (`sex_chromosomes_plan.md`); PR #295 (the expanded sex chromosome article) is open with CI passed.
- **Notes changed:** `handover.md`, `summary.md`, `sex_chromosomes_plan.md`.

## 2026-12-29 (laptopX1gen14): `c()` on `gt_admix` objects keeps `converged` (#296)

- **Done (Andrea: propose a fix for #296, then open a PR):** branch `fix_combine_admix` (`1.1.0.9037`). `c.gt_admix()` now combines `Q`, `P`, `G`, `log`, `cv`, `loglik` and `converged` in one loop, each only if every object has one value per run, and keeps `ref_pops` if identical. Before, `converged`, `G` and `ref_pops` were lost, and the elements of `gt_snmf()` without one value per run were corrupted (log cut to its first lines, `loglik` all `NA`, `P` a list of `NULL`s).
- **Checks:** the new tests come before the ADMIXTURE skip of `test_gt_admix_methods.R`, and fail without the fix; the whole file passes (304) with `tidygenclust::gt_radmix()` standing in for `gt_admixture()` (ADMIXTURE and LEA are not installed here); 0 lints.
- **Open:** the log of `gt_snmf()` is dropped on combining; keeping it needs one log per run in `gt_snmf()`.
- **Notes changed:** `handover.md`.

## 2026-12-21 (laptopX1gen14): Sex chromosomes cleanup, Phase 2b and Phases 3a–3c (PRs #290–#294)

- **Done (Andrea asked for a cleanup PR first, then Phase 2b with Graffelman & Weir HWE and `indiv_missingness(sex_chromosomes = FALSE)` default, then Phases 3a, 3b, 3c as separate PRs with no major slowdowns):**
  - PR #290 (`sex_chromosomes_cleanup`, `1.1.0.9032`): fixed `gt_as_plink()` sex coding via `.gt_sex()`, `gt_as_vcf()` extended phased haploid LUTs, ZW custom `par` support in `gt_set_chromosome_types()`, and updated `sex_chromosomes.Rmd` & `a99_plink_cheatsheet.Rmd` (707 pass, 0 lints, 12/12 CI green).
  - PR #291 (`sex_chromosomes_phase2b`, `1.1.0.9033`): Graffelman & Weir exact HWE on X/Z (`SNPHWE_X()`), single-pass sex-aware `qc_report_loci()` + `n_het_haploid` + `autoplot()` NA fix, sex-aware `loci_pi()`, `indiv_missingness(sex_chromosomes = FALSE)` default with `TRUE` opt-in, sex-aware `gt_impute_simple()` & `gt_impute_xgboost()` (697 pass, 0 lints, `-O2` `perf stat` 0.9999–1.0003x).
  - PR #292 (`sex_chromosomes_phase3a`, `1.1.0.9034`): `alt_valid_counts_by_class_blocks()` + sex-aware Hudson Fst, PBS, Tajima's D, SFS and jackknife/bootstrap on single-class X/Z/Y/W/MT subsets, plus `sex_chromosomes = TRUE` on `windows_pairwise_pop_fst()`, `windows_nwise_pop_pbs()` and `windows_pop_tajimas_d()` (84 new + 1,745 existing pass, 0 lints, `-O2` `perf stat` 0.9999–1.0003x).
  - PR #293 (`sex_chromosomes_phase3b`, `1.1.0.9035`): pseudohaploid (aDNA) & mixed diploid+pseudohaploid sex determination in `indiv_sex_check()` and `gt_assign_sex()` via Y/W-to-autosome call-rate ratios (`auto_call_rate`, `y_auto_ratio`, `max_female_y_ratio`, `min_male_y_ratio`) (652 pass, 0 lints, `-O2` diploid `perf stat` 1.0002x, 100% low-cov aDNA accuracy).
  - PR #294 (`sex_chromosomes_phase3c`, `1.1.0.9036`): sex-aware `loci_ld_prune()` and `loci_ld_clump()` (unadjusted + `pca`-adjusted + `select_loci_if()` forwarding `sex`), plus homogametic X/Z ROH in `windows_indiv_roh(sex_chromosomes = TRUE)`, `gt_roh_froh()`, `gt_roh_loci()` and `gt_roh_islands()` (71 new + 957 existing pass, 0 lints, `-O2` `perf stat` 0.9974–1.0005x).
- **Decisions (Andrea, 21 Dec):** `indiv_missingness()` excludes sex chromosomes by default (`sex_chromosomes = TRUE` opt-in); Graffelman & Weir HWE on X/Z; man pages focus on tidypopgen's own implementation (PLINK mappings in cheatsheet); separate stacked PRs per phase.
- **Notes changed:** `sex_chromosomes_plan.md`, `summary.md`, `handover.md`, `progress.md`.

## 2026-12-21 (laptopX1gen14): PR #278 reviewed, fixed and merged (`sex_check_assign_fix`)

- **Done (Andrea asked to review #278, resolve conflicts, fix findings, and merge once CI was green):** merged `origin/dev` (resolving `DESCRIPTION` and `NEWS.md`, bumping to `1.1.0.9031`; `devtools::document()` confirmed `NAMESPACE`/`man/` were already current, and the new comment on `NAMESPACE:240` was drive-by spam). Added 9 verified commits addressing 6 review findings plus CodeRabbit's follow-up: targeted haploid-safe `reimpute_method = c("mode", "mean0", "random", "none")` in `gt_fix_sex_genotypes()` / `gt_assign_sex()` (fixing raw `ifelse()` for `n_fill >= 2` and updating `fbm_md5sum` on `"none"`), observed-genotype (`CODE_012`) scans in `indiv_sex_check()` / `gt_assign_sex()` on imputed data, `0|1`+`1|0` phased test coverage, deduplicated suspicious-X hint, `"Z/W discordance"` wording, Option A for all-monomorphic X/Z + Y/W with docs, and 6 terms in `inst/WORDLIST`.
- **Verification & merge:** independent subagent confirmed every code-fix test fails before its fix and passes after; full suite 6,719 pass / 0 fail (only 11 local `gt_admixture` errors without ADMIXTURE binary), 0 lints, 0 sex-Rd spelling hits; all PR CI checks (Linux/macOS/Windows, lint, pkgdown, Codecov 96.00% patch / +0.01% project) passed. Squash-merged into `dev` as `ac7c07b9` (all `dev` CI green); `sex_check_assign_fix` branch and `wt_sex_check_assign_fix` deleted.
- **Decisions (Andrea, 21 Dec):** targeted haploid-safe `reimpute_method` on imputed datasets; Option A for all-monomorphic X/Z + Y/W (documented).
- **Notes changed:** `sex_chromosomes_plan.md`, `handover.md`, `summary.md`.

## 2026-12-15 (laptopX1gen14): `autoplot.gt_admix(type = "cv")` fix merged (#289)

- **Done (Andrea: "yes do that", then merge if green):** Andrea's local commit `e18c32d9` (9 Dec) rebased onto `dev`; its test moved into `test_gt_admix_methods.R` next to the existing `cv` tests (it fails 3 expectations without the fix); NEWS item shortened. With several runs per `k`, the line now joins the mean of each `k` (it zig-zagged through individual runs). Squash-merged as `36777bb7` (1.1.0.9030) after all CI passed.
- **Notes changed:** `handover.md`, `summary.md`.

## 2026-12-15 (laptopX1gen14): r-universe macOS and WebAssembly failures fixed (#287)

- **Done (Andrea reported failures on r-universe, run 48817891449, `dev` at `b8a594ea`):** PR #287 squash-merged into `dev` as `ea914456` (1.1.0.9029) after all CI passed. macOS (4 builds): `test_gt_impute_xgboost.R` OpenMP test failed because `RhpcBLASctl::omp_get_max_threads()` is `NA` without OpenMP and `skip_if(NA)` does not skip; guard now `skip_if(!identical(..., 2L))`. WebAssembly: installation failed since #281 (the cross-compile linked the host's x86_64 `libdeflate.a`); `src/Makevars` gives `-lz` when `$(CXX)` is `emcc`/`em++`, and `line_reader.h` replaces the four libdeflate calls by zlib under `__EMSCRIPTEN__`.
- **Checks:** a copy built with `-D__EMSCRIPTEN__` and no libdeflate passed the gen_tibble, VCF and PLINK tests (1,451, BGZF included); r-universe rebuilt `ea914456` on 14 Dec: all 14 builds pass, Wasm included.
- **Notes changed:** `handover.md`, `summary.md`.

## 2026-12-11 (manica01): clean-up after #284 and #285

- **Done (Andrea: "clean up and check out dev, then wrap up"):** notes PR #285 merged (`25faf594`) after its CI passed; remote branches `admix_prune` and `notes_pr284_merged` deleted; local branches `grouping`, `pca_missing` and `pseudohaploid_all_loci` deleted (PRs #235, #231, #279 merged; no local commit beyond their PR heads); `~/git/tidypopgen` on `dev`, up to date (3 old stashes kept).
- **Notes changed:** `handover.md`, `summary.md` (clean-up item).

## 2026-12-11 (manica01): PR #284 merged

- **Done (Andrea: "merge #284 if green"):** after the second round of fixes (entry below), all 13 CI jobs passed on `4fd45a7e` (codecov thresholds failed, as on #283, #277 and #275); squash-merged into `dev` as `fbc4ecf1` (1.1.0.9028). The `[skip ci]` of one notes commit was reworded before pushing (Andrea), so CI ran on `dev`.
- **Notes changed:** `handover.md`, `summary.md` (P1 done; the remote branch `admix_prune` and `wt_admix_prune` on laptopX1gen14 left to delete), `ld_pca.md` (decision on the clumping counter).

## 2026-12-11 (manica01): CodeRabbit's reviews and Evie's notes on PR #284 (`admix_prune`)

- **Done (Andrea asked to answer CodeRabbit's comments and integrate Evie's notes on the help pages):** 13 commits `a5f1f544`..`a43ae67d` on `admix_prune`. Bugs: `a5f1f544` false "do not correspond to those in 'pca'" error after `mutate(id = ...)` (gen_tibble methods now attach the current ids); `6fb597f3` no-variance cutoff of complete all-pseudohaploid loci applied after weighting, as for incomplete loci. Robustness: `f8e744ee` both clumping loops take ranks from a shared counter instead of `schedule(dynamic, 1)` (OpenMP 5 may hand out nonmonotonic iterations in any order; a rank waits for lower ones). Tests `4183d6e8`, `87d912fd`, `04e43487`; help `aaf6d0d9`, `6bad9b3a` and `50144516` (Evie: `pca` need not use the same loci in clumping, pointer to pruning's Details, Memory paragraph in both pages); WORDLIST `85b3660e`; PCAone fixture script `529da7a0`, `a43ae67d`; notes `d9d7738b`.
- **Not changed, answered on the PR:** argument order (decided), residual cache floor and up-front allocation (documented in `f47f6f0c`), last-scan interrupt, overflow above 1.5e9 individuals, single-locus wording, NEWS for an unreleased fix.
- **Verification:** separate subagent: both bug tests fail before their fix; 120 clumping results identical before and after `f8e744ee` across 1-4 cores; help claims checked against the code (its two wording points gave `50144516`, `a43ae67d`). Timing of `f8e744ee` on manica01 P-cores (A B B A A B, HGDP and SGDP, `pca` NULL and 5 PCs, 1 and 8 cores): new/old 0.98-1.01, same loci. Full checks: 7,462 expectations pass (`NOT_CRAN=true`, release build), 0 lints, vignettes and examples OK.
- **Notes changed:** `code_review_2026-12_admix_prune.md` (second-round section), `ld_pca.md` (table), `handover.md`, `summary.md`.

## 2026-12-11 (laptopX1gen14 + manica01): review fixes on PR #284 (`admix_prune`)

- **Done (Andrea asked a Claude session to review #284, then to fix its findings directly on the PR):** `41aeded1` `int64_t` instead of `__int128` (CRAN `-pedantic` WARNING); `7502600c` pseudo-inverse fallback for rank-deficient subset Gram matrices (near-hard `Q` with a locus missing in a whole population was not estimable, r^2 `NaN`); `bb796311` `insufficient = "remove"` removes an unestimable locus itself (it removed its neighbours); `aa4b557a` test of the `pca = NULL` pseudohaploid small-chromosome fix; `f47f6f0c`, `3ca29c5f` memory claims corrected, help says where the PCs come from. After an independent verification: `11b2b7eb` iterative refinement of the pseudo-inverse solve (ill-conditioned subsets gave r^2 0.888 instead of 0.975), `b93e0c71` unestimable locus alone in the first window (windows in kb) also removed with "remove".
- **Verification (separate subagent):** all commits confirmed; on 400 random rank-deficient cases (26,400 pairs) the kernel matches an SVD reference with its threshold to 1e-5 (largest difference 9.8e-6, from single-precision residuals on 5 shared individuals), and `lm()` + `cor()` wherever `lm()` keeps the same directions (lm's per-column tolerance can keep directions with singular values below 1e-6 of the largest, which the kernel drops); `pca = NULL` identical to the PR head in 64 runs.
- **Checks:** each new test fails on the code before its fix; full suite on a release build 6,577 expectations, 0 failures (11 `gt_admixture` errors: ADMIXTURE absent while tidygenclust is installed, as on the PR head); 0 lints in the changed files; no `-pedantic` warnings in `ld_pca.cpp`. HGDP (1,043 x 642,794, manica01 8 P-cores): kept loci identical to the PR head for 6 pruning/clumping calls (pca = NULL and 10 PCs, keep/remove); time identical except adjusted pruning, 3% slower (0.709 vs 0.687 s, accepted as within noise).
- **Not fixed (reported to Andrea):** CodeRabbit's other points (spec-level OpenMP ordering concern, a pattern that `dev` already has; minor consistency and test points).
- **Decision (Andrea, 11 Dec):** `pca` and `n_pca` stay before `n_cores` in the signatures: arguments are not meant to be passed by position.

## 2026-12-11 (laptopX1gen14): literature references, version 1.1.0.9028, and PR #284 (`admix_prune`)

- **Done:** added full literature citations for unadjusted and ancestry-adjusted
  LD pruning and clumping (`ed5a0117`: Nei & Li 1973, Price et al. 2008, Mangin
  et al. 2012, Li et al. 2023, Bercovich et al. 2025, Purcell et al. 2007,
  Chang et al. 2015, Privé et al. 2018), bumped `Version` to `1.1.0.9028`
  (`56696794`), pushed `admix_prune`, and opened PR #284 into `dev`.
- **Decisions (Andrea, 11 Dec):** cite all foundational and `PCAone` references;
  bump version and open PR into `dev`.
- **Notes changed:** `handover.md`, `summary.md`.

## 2026-12-10/11 (laptopX1gen14 and manica01): ancestry-adjusted LD pruning and clumping (`admix_prune`)

- **Done:** added `pca = NULL` and `n_pca = NULL` to `loci_ld_prune()` and
  `loci_ld_clump()` (`src/ld_pca.cpp`, `src/ld_bitpacked.h`), clean-room from
  Bercovich et al. (2025) adapted to `gt_pca()`'s pairwise-complete GRM,
  missing genotypes without mean-imputation, and pseudohaploid/mixed-ploidy
  cohorts; audited by two review subagents with 8 atomic fix/test/doc commits
  verified by a separate subagent (`3526c3d6`; 6,552 tests pass, 0 lints).
- **Where:** local branch `admix_prune` from `origin/dev` (`cc728553`,
  1.1.0.9027), ready for review/PR (version bump to `.9028` before merging).
- **Result:** 100% SNP-set parity with `PCAone v0.9.0` across 6 pruning and 6
  clumping settings on complete data (`max |dr^2| = 5.0e-7`), and 75.6% vs
  0.8% recovery on 35% missing + 50% pseudohaploid data. On `manica01` P-cores:
  32/32 identical digests and zero regression (`0.986..1.031x`) on `pca = NULL`;
  6.2-7.4x 8-core scaling with `n_pca = 5` (complete HGDP650 `0.273 s` vs
  `PCAone` `4.252 s` = 15.6x faster and ~420 MB vs 5.31 GB RSS; AADR 3,858 x
  380k 39% missing + pseudohaploid prune `6.67 s`, clump `38.3 s`; SGDP 20.8M
  prune `1.44 s`; 1 GB memory check passed).
- **Decisions (Andrea, 10 Dec):** branch `admix_prune`, `pca`/`n_pca` on both
  functions (`gt_pca` or score/`Q` matrix), `min_shared = 2`, pooled MAF tie-breaker.
- **Notes changed:** `ld_pca.md` (new), `code_review_2026-12_admix_prune.md`
  (new), `README.md`, `handover.md`, `summary.md`.

## 2026-12-10 (cloud session): alleles of the loci table as factors

- **Done:** `allele_ref` and `allele_alt` are factors with shared, canonical
  levels (A, C, G, T, then others in C-locale order) by default; validated
  loci tables and `gt_load()` (old *.gt* files) give them, and the internal
  code also accepts character alleles (the request was to explore it as the
  default, upgrading old objects on load).
- **Where:** branch `ccr-41a73d03-u76yrv` (from `dev` at `cc72855`), version
  1.1.0.9028, no PR yet.
- **Result:** on a synthetic 10M-locus bed with integer names (-O2, A B B A A
  B, 4-core cloud container): `gt_load()` 3.9x and `gt_save()` 2.3x faster,
  loci table 25% smaller, `gen_tibble()` 1.46x and `rbind()` 1.5x faster
  (both save a *.gt*), identical outputs. Full suite: 0 failures.
- **Decisions:** for the maintainers: keep factors in the *.gt* file (older versions'
  `rbind()` then drops loci with a missing allele) or save characters; a new
  minor version if kept. Shared canonical levels, the helpers (Claude).
- **Notes changed:** `alleles_as_factors.md` (new), `README.md`,
  `gt_save_speed.md`, `speed_review_2026-11.md`.

## 2026-12-07 (manica01): `gt_pseudohaploid()` tests all the loci

- **Done:** `gt_pseudohaploid()` tests all the autosomal loci by default
  (`test_n_loci = NULL`; a number still tests the first loci), takes
  `n_cores`, and says how many individuals stay diploid for lack of
  genotypes on the tested loci (Andrea: "we are fast enough that we should be
  thorough").
- **Where:** branch `pseudohaploid_all_loci` (from `dev` at `eb35e82b`,
  `origin/dev` merged in after #277), version 1.1.0.9025, PR #279 (open).
- **Result:** on the AADR v62 (17,468 x 1.23M), the first 10,000 loci left 14
  pseudohaploids without any genotype, so they stayed diploid; all the loci
  call them, and no pseudohaploid has a stray heterozygote. 2.0 s on 8
  P-cores (0.02 s with 10,000), 7.8 s on one core.
- **Decisions:** the default (Andrea); no heterozygosity threshold, the
  message, `n_cores` (Claude, for review).
- **Notes changed:** `pseudohaploid_detection.md` (new), `handover.md`,
  `summary.md`.

## 2026-12-07 (laptopX1gen14): PRs #270–#274 merged; `-O2` benchmarks + `perf stat` for `speed_windows_tajima` and `sex_chromosomes_phase2`

- **PRs #270–#274 merged into `dev` (`1.1.0.9021`):** `bench_thread_mgmt` (#270),
  `fix_bootstrap_sfs_autosomes` (#271), `pca_pseudohaploid_diag` (#272),
  `speed_pcadapt_tail` (#273), and `speed_by_locus` (#274); 5 merged local
  worktrees removed. PR #275 (`speed_autosome_filter`) open.

- **`speed_windows_tajima`** (`ca32aef2`, pushed): balanced `-O2` A B B A A B
  runs on `laptopX1gen14` (1 & 4 threads, all `same = TRUE`): `hgdp_like`
  (400 × 500k, 22 chroms, 20 pops) `windows_pop_tajimas_d` SNP `3.0–5.4x`, bp
  `1.7–2.1x`, `jackknife_pop_tajimas_d` `1.6–1.9x`; `rad_like` (56 × 1M, 750k
  contigs, 4 pops) `windows_pop_tajimas_d` SNP `19.7–20.7x`, bp `27.4–29.4x`,
  `windows_pairwise_pop_fst` `17.7–17.9x`, `jackknife_pop_tajimas_d` `2.4–2.7x`.
- **`sex_chromosomes_phase2`** (`736a04ca`, pushed): balanced `-O2` A B B A A B
  runs + pinned P-core `perf stat -e cpu_core/instructions/u`. On `hgdp_like`
  (22 autosomes), instruction ratio is `1.0006–1.0010` and wall times are
  identical (`0.041 / 0.041 s`). On `rad_like` (750k short contig names
  `contig_1`..`contig_750000`), the benchmark caught a `+380 ms`/call regression
  because `chromosome_name_candidates_cpp()` forwarded every string `<= 15`
  bytes to R's regex; adding zero-allocation `ascii_is_recognised_chr()` cut
  that overhead ~75x (`380 ms -> ~5 ms`, `+89 M` instructions across 750k
  levels, 216 targeted tests pass, 0 lints). Temporary `bench_laptop/` deleted.

## 2026-12-07 (laptopX1gen14 and manica01): Andrea's decisions applied; sex coherence/assign/fix

- **`pca_pseudohaploid_diag`** (`79b44fbe`, pushed): per Andrea's decision,
  simplified to `pseudohaploid_diag = c("half", "none")` with `"half"` as the
  default in `gt_pca(method = "partial")`; 498 passes, 0 lints.
- **`fix_bootstrap_sfs_autosomes`** (`38a91782`, pushed): added missing
  `.gt_autosomes_only()` filter to `bootstrap_pairwise_pop_sfs()` and
  `bootstrap_nwise_pop_sfs()`; 101 passes, 0 lints.
- **`sex_chromosomes_phase2`** (`c71305d8`, pushed): per Andrea's decision
  (no assumptions on unknown sex), excluded unknown-sex individuals (`0`) on
  X/Z as well as Y/W with messaging; added incomplete-sex alerts in
  `gen_tibble()`, `gt_set_chromosome_types()`, `gt_merge_vcfs()`/`gt_concat_vcfs()`,
  and `gt_as_vcf()` (VCF serialisation kept as-is); 6,087 passes, 0 lints.
- **`sex_check_assign_fix`** (`758f89bb`, pushed): extended `indiv_sex_check()`
  with block-wise coherence diagnostics (`n_x_called`, `n_x_het`, `n_y_called`,
  `n_y_het`, `y_call_rate`, `n_mt_het`, `coherence`, `ycount = "auto"`,
  suspicious X-locus detection); added `gt_assign_sex()` (coherence-gated
  assignment) and `gt_fix_sex_genotypes()` (writes new backing file, erases
  sporadic incoherent calls guarded by `max_incoherent_rate`); 6,033 passes,
  0 lints.
- **Cleanup (manica01):** deleted approved old scratch (~10 GB freed; 41 GB
  free on `/`); `tidygensel` finished, Zoom active so P-core windows still held.

## 2026-12-07 (laptopX1gen14 and manica01): seven overnight branches for #5 issues

- **Desktop timings (`bench_thread_mgmt`, `56172f39`):** PR #254 functions
  1.21–7.24x faster on 8 P-cores; ADMIXTURE `-j8` on HGDP650 (1,043 × 100k,
  K = 3) 0.95x (139.2 vs 132.1 s, confirming `n_cores = 1` default);
  `gen_tibble()` on SGDP 3.1 GB `.vcf.gz` 3.08x (41.2 → 13.4 s) and RAD 26 GB
  `.vcf` 1.39x (17.9 → 12.9 s), identical `.bk` MD5s (`thread_management.md`).
- **Benchmarked speed branches (manica01 P-cores, A B B A A B, 100% identical
  digests):** `speed_by_locus` (`pop_global_stats(by_locus = TRUE)` 2.94x RAD,
  5.58x HGDP 8t, `speed_by_locus.md`); `speed_autosome_filter` (SGDP
  `pairwise_king` 6.1x, `indiv_het_obs` 5.6x, RAD declared MT 4.3–8.2x,
  `speed_many_loci.md`); `speed_pcadapt_tail` (`gt_pcadapt` 1.8–3.4x,
  `snp_gc` ~20x, `speed_pcadapt.md`).
- **Real-data PCA experiment (`pca_pseudohaploid_diag`, `gt_pca.md`):** proved
  GCTA's diagonal formula for 0/2 genotypes equals `G_ii / 2` (`"half"`); on
  HGDP650, AADR-DG, NearEastPublic and full AADR (16,161), `"half"` beats
  `"none"`, `"minus_one"` and `"one"` (3.7–5.5x lower PC11–20 error on HGDP).
- **Implemented & parity-checked, P-core windows queued after `tidygensel`:**
  `speed_windows_tajima` (667/667 `identical()` checks on manica01, 944 tests,
  ~23–28x local on 300k contigs, `speed_windows_tajima.md`);
  `sex_chromosomes_phase2` (sex-aware `loci_alt_freq`/`loci_maf`/
  `loci_missingness`, 6,056 tests, 0 diff vs PLINK 1.9 frequencies on chr
  1/X/Y/MT, `sex_chromosomes_phase2.md`). All 7 branches pushed to `origin`.

## 2026-12-05 (CI): parallel package compilation in workflows, PR #269

- **Branch `ci-parallel-builds`, PR #269** (merged `1998b176`, no version
  bump, CI-only): added `MAKEFLAGS=-j` across all six GitHub Actions
  workflows (`R-CMD-check`, `R-CMD-check-no-suggests`,
  `R-CMD-check-valgrind`, `lint`, `pkgdown`, `test-coverage`); CI green on
  `dev`, branch deleted.

## 2026-12-02 (laptop): LD pruning and clumping for pseudohaploids, PR #268

- **Branch `ld_pseudohaploid`, PR #268** (merged `aa24d7dc`, 1.1.0.9017):
  `loci_ld_prune()` and `loci_ld_clump()` now accept pseudohaploid
  `gen_tibble`s and compute `r^2 = cov^2 / (2 p_a (1 - p_a) 2 p_b (1 - p_b))`
  capped at 1 when selected individuals include pseudohaploids (diploid data
  keep PLINK's `r^2`; zero-variance check kept per CodeRabbit review).
- **Result:** on 295 present-day AADR genomes made pseudohaploid, recovers
  96% of diploid linked pairs (`r^2 > 0.4`) vs 4% with PLINK's `r^2`.
- **Decision** (Andrea): Hardy-Weinberg expected-variance estimator. Topic:
  `ld_pseudohaploid.md` (`ld_pseudohaploid/ld_pseudo_sim.R`); branch
  deleted.

## 2026-11-30 (manica01): articles re-timed; LD clumping window scan, PR #267

- **Articles** (Andrea's request): benchmark_hgdp, big_data, rad_seq and
  roh_hgdp knitted with dev (`e94dbd79`) against the 22 Nov build
  (`e812c8d3`), A B B A: hgdp faster (3.3 -> 2.3 s), rad and roh the same,
  big_data slower in `ld_clump` (+6%) and `indiv_report` (+0.15 s).
- **Cause:** clumping's window scan (branch on each locus's rank, placement
  sensitive on P-cores); `indiv_report`, the #250 autosome filter copying
  the 20.7M-row loci table (accepted: Andrea, sub-second on huge data).
- **Branch `speed_clump_scan`, PR #267** (1.1.0.9016): scan without a
  branch (`761bed39`; SGDP 2.2-2.6x, HGDP 1.3x, RAD/AADR the same, loci
  identical), `%in%` -> lookup in the filter (`feae15d1`), articles
  re-knitted with the branch (`8d3011b4`; big_data steps 5.2 -> 3.5 s).
  Full suite 6,849 passes. Topics: `ld_missing.md`, `benchmarking.md`.
- **Merged** into `dev` (squash `48761301`, Andrea's go-ahead); branch
  deleted.

## 2026-11-30 (laptopX1): PR #257's two changes from the plan confirmed

- **Decision** (Andrea): `"blas_single"` only with OpenBLAS (>= 0.3.10,
  threaded builds), and tiles of the GRM on the package's threads instead
  of capping the BLAS at the P-cores; `gt_pca.md`'s decisions table updated.
- **Branch `grm_single_precision`:** `dev`'s notes merged twice
  (`054c6956`, `6ba1a8af`; the overnight PRs' commits on `dev` made #257
  conflict in the living documents); PR #257 mergeable again. With
  `git merge-tree`: #257 and #262 merge in `gt_grm_plink.cpp`, and
  conflict in NEWS and `RcppExports`; #257 and #259 in NEWS only.

## 2026-11-30 (laptopX1 and manica01): #266 merged; clean-up; next leads saved

- **#266 merged** (`e943d4c7`, 1.1.0.9015) after its re-time (09:49-09:54):
  24 threads 0.67-0.89 of #259's time, 8 P-cores 0.96-1.02, outputs
  identical; codecov patch 88.6% (the core-type detection runs only on
  hybrid CPUs).
- **Clean-up (Andrea):** branches `speed_*`, `avx2_hybrid`, the worktrees,
  and on manica01 `overnight/` (18 GB) and `gcc15/` (3.1 GB) deleted.
- **Kept for later:** the ranked list of speed-up leads (handover task 4)
  and the window queue scripts (`benchmarking/run_window.sh`,
  `run_fifo.sh`).

## 2026-11-30 (laptopX1 and manica01): the overnight PRs merged; #266 on hybrid CPUs

- **Merged into `dev`** (Andrea: one by one, after #257, starting with the
  ones with no open issue): #260, #261, #264, #265, #262, #259, #258, #263
  (squash, 1.1.0.9007-.9014); before each, `dev` merged into the branch
  (NEWS, `RcppExports` regenerated, `speed_many_loci.md` add/add combined),
  CI green (#258: codecov patch 95.0% only).
- **Decisions (Andrea):** #258 refuses non-diploid data; #262 keeps the
  one-locus `var.contr` name; last-bit differences across platforms are
  fine, but not within a build across `n_cores` or block sizes.
- **#263 on CI's GCC 15:** Ubuntu 26.04 compiles for x86-64-v3 (FMA); GCC
  fused the products differently in the vector body and the scalar
  epilogue, so results depended on the block size; contraction turned off
  in the Fst kernel only (`7008334c`, reproduced with conda-forge GCC 15.2).
- **Draft #266:** scalar pairwise kernels on hybrid CPUs' E-cores (AVX2
  1.06-1.33x the cycles there), dynamic packing on mixed teams, shorter
  tiles: 24 threads on HGDP 0.68-0.89; a P-core-only cost fixed, re-time
  pending (`speed_avx2_hybrid.md`).

## 2026-11-30 (laptopX1 and manica01): overnight speed-ups, one PR per area

- **Asked by Andrea** (29 Nov, 21:20, unattended until 5am): work through
  the speed-up list, one area per PR, each timed on HGDP650, SGDP and RAD
  on manica01; the PCA/GRM left to the other session (tidypopgen-1d, #257).
- **How:** seven agents, worktrees on the laptop SSD
  (`~/claude_scratch/tidypopgen_overnight/tpg_<area>`), builds and tests on
  manica01 (`~/project_temp/claude/tidypopgen/overnight/`); timing windows
  one at a time from a queue (QUIET flag, load below 1, dev `28d374d9`
  against the branch, A B B A A B, 1 and 8 threads), shared with
  tidypopgen-1d's windows.
- **PRs into `dev`** (outputs identical, pcadapt equal up to rounding):
  #258 `gt_pcadapt()` 1.7-5x; #259 IBS/allele sharing AVX2, weighted IBS
  2-4x; #260 autosome filter 6.7x on RAD; #261 `pop_*()` 5.5-15x on RAD;
  #262 `gt_dapc()` 2.2-5x; #263 Nei87/WC84 Fst 2.4-3.5x; #264 grouped
  `loci_*()` tidy output up to 4x; #265 Tajima's D sums 2-5x.
- **Found:** x87 microcode assists on infinite values (popstats); R's GC
  thresholds make a function's time depend on the one before it (RAD
  pairwise suite); CI's binary bigsnpr rounds t-scores differently.
- **Topics:** `speed_<area>.md` on each branch (`speed_many_loci.md` for
  #260 and #261).

## 2026-11-29 (laptopX1 and manica01): gt_pca() in single precision with OpenBLAS

- **Question** (Andrea): the next big speed gain, as `gt_pca()` took
  minutes on the AADR. On 16,161 AADR individuals (manica01, 8 P-cores):
  782 s, of which the GRM's products (`dsyrk`) 685 s and the count of
  loci genotyped in both 73 s; on all 17,468, an error after the GRM (pairs
  with no shared locus).
- **Branch `grm_single_precision`** (from `dev` `da92c727`): count first and
  stop on empty pairs (`e922e07a`); `engine = "blas_single"`, OpenBLAS's
  `sgemm` found at run time, tiles on the package's threads (`0e749d77`,
  `ee57b965`, `22e00578`); `engine` in `pairwise_grm()` (`17a8d663`); option
  `tidypopgen.grm_engine` (`73278037`). Suite passes (6,941, laptop).
- **Numbers** (two A/B windows, manica01): AADR 16,161 on the default 23
  threads 836 -> 311 s (0.37), on 8 P-cores 782 -> 458 s (0.59); 4,000
  0.59, HGDP650 0.74; scores within 1.5e-6 of a PC's SD of double
  precision.
- **Decisions:** single precision by default where OpenBLAS is found,
  `"blas"` stays double, the option, `engine` in `pairwise_grm()` (Andrea);
  tiles on the package's threads instead of capping the BLAS at the P-cores,
  OpenBLAS >= 0.3.10 threaded builds only (Claude, to confirm).
- **Notes changed:** `gt_pca.md` (section "Single precision with OpenBLAS,
  and the AADR"; scripts and results in `gt_pca/`), `handover.md`,
  `summary.md`.

## 2026-11-29 (laptopX1 and manica01): PRs #255 and #256 merged

- **PR #255** merged (`3765485d`, squash, 1.1.0.9004) after two rounds of
  CodeRabbit's review: buffers allocated before the parallel regions,
  interrupts polled on R's thread throughout (also while it waits), ring
  and small-chromosome buffers bounded (64 MB), rings sized for
  max(window, step), memory-check and benchmark scripts report failures.
  Loci kept still identical to `dev` (208 comparisons).
- **PR #256** merged (`da92c727`, squash, 1.1.0.9005): `is_loci_table_ordered()`
  groups chromosome names in C++ and checks run by run (Andrea: keep both
  parts, as the second also helps integer chromosomes); RAD 4.85 -> 0.46 s.
- **Topics:** `ld_missing.md`, `benchmarking/memory_check/README.md`.

## 2026-11-29 (laptopX1 and manica01): LD pruning and clumping across chromosomes; memory check

- **Branch `ld_prune_parallel`** (from `dev` `8f51b9a2`): `loci_ld_prune()`
  prunes the chromosomes in parallel in one C++ call, each packing its loci
  into a ring buffer as the window moves (`60df9cc9`); `loci_ld_clump()`
  takes all the chromosomes in one call, many small ones in parallel
  (`c1932dbb`, `a81a36f6`). Loci kept identical to `dev` (256 + 152
  comparisons); full suite 6,693 passes.
- **Numbers** (manica01, 8 threads): pruning HGDP650 0.42 -> 0.17 s, SGDP
  4.02 -> 0.92 s, SGDP 500 kb 57.1 -> 7.75 s; clumping HGDP650 0.84x, SGDP
  1.02x; RAD (13M contigs) pruning 1,070 -> 16 s (smoke, 2 threads).
- **Memory check** (Andrea's request): `benchmarking/memory_check/`, a whole
  workflow on HGDP650 capped at 1 GB; `dev` and the branch pass.
- **Topics:** `ld_missing.md`, `benchmarking.md`, `memory_check/README.md`.

## 2026-11-29 (laptopX1): thread management, PR #254

- **Audit** (two read-only searches, then CPU/elapsed of every parallel
  function on the laptop): OpenMP, groups and bigstatsr workers stay within
  `n_cores`; the BLAS did not (`pairwise_grm("plink")` 2.98 cores at
  `n_cores = 1`, `gt_pca(engine = "blas")` 2.66, `predict()` 3.1), nor
  xgboost 3 (2.7), and ten functions had no `n_cores`.
- **Branch `thread_management`** (PR #254, 1.1.0.9003): `check_n_cores()`
  (0 = all), `tidypopgen_cores()` (session setting, every default), BLAS
  cap, `n_cores` for the ten, default-1 functions to `tidypopgen_cores()`
  (1.2-2.3x on 3 cores), xgboost fix, `gt_snmf(n_cores)`, two-levels check
  kept for user products. After: at most 1.06 cores at `n_cores = 1`.
- **Decisions (Andrea):** all of the above; `nb_cores()` stays the default.
- **Topic:** `thread_management.md` (new), scripts and CSVs in
  `thread_management/`.

## 2026-11-29 (laptopX1): rhub memory checks of #253

- rhub run 46249377471 (`ae7312f0`, the code of #253): macOS ASAN+UBSAN
  (R-devel) Status OK, 5,702 test passes, no sanitizer report; valgrind
  (R-devel) Status OK, no error and no leak in tidypopgen's code. The
  valgrind job is marked failed by LEA's invalid write in `R_sNMF`
  (already in the backlog), R's regex and printf code, fontconfig and
  pango, udunits2 and libgomp's thread pool. No fix needed.

## 2026-11-29 (laptopX1): PR #253 merged; memory checks

- **Done:** CI on the head of #253 passed on every OS; Andrea had the PR
  merged (merge commit `d72ba056`, not squashed, so the review's commit
  hashes stay in `dev`).
- **Memory checks:** ASAN + UBSAN with CRAN's gcc flags on the laptop: the
  full suite passes, no memory error or undefined behaviour, no leak in
  tidypopgen. rhub's Linux sanitizer containers failed installing
  dependencies (ape, terra); its valgrind and macOS ASAN+UBSAN runs were
  still going at the merge (Andrea: merge now, fix later if needed).
- **Decision (Andrea):** the one-thread cost of `indiv_*` on AADR-DG
  (up to 8%) is accepted for now; their memory layout is in the backlog.
- **Left:** deleting the merged branches `codereview_cpp` and `cr_cpp_*`
  (approved by Andrea).

## 2026-11-29 (laptopX1, manica01): review follow-ups, PR of `codereview_cpp`

- **Done (Andrea's requests after the wrap-up, 37 commits):** PCA and
  projection (16): `predict()` refuses non-diploid data; `engine = "auto"`
  from R's BLAS library; results identical for any `n_cores`. Ploidy (17,
  from `cr_cpp_ploidy_label`): label refreshed on every subset and
  assignment; grouped polyploid frequencies; `rbind()` translates `code256`
  and drops imputed values; pseudohaploid casts refused; `a16cddfa` fixed a
  copy that made `loci_maf()` 11-24% slower on SGDP. `indiv_het_obs()` and
  `indiv_missingness()` take `n_cores` (4, `cr_cpp_indiv_threads`).
- **Checks:** a verifier per round; a ploidy stress test against an oracle
  (`ploidy_stress/`); final windows on manica01 against `dev` (`wf_*`,
  `wt_*`): within noise, `indiv_*` 3.5-7x faster with 4 threads, but up to
  8% slower with one thread on AADR-DG (same instructions, more cycles;
  decision pending); full suite 6,621 expectations, 0 failures.
- **Decisions (Andrea):** engine from the BLAS library; label refresh
  everywhere; `rbind()` translates bytes, imputed values missing;
  pseudohaploid casts are errors; parallel `indiv_*`; PR once `loci_maf()`
  was fixed. Merged `dev` (`e6ab15a9`), version 1.1.0.9002, pushed, PR
  into `dev`.
- **Notes changed:** `code_review_2026-11_cpp.md`, `benchmarking.md` and
  `benchmarking/`, `ploidy_stress/` (new), `handover.md`, `summary.md`.

## 2026-11-28 (laptopX1, manica01): code review of the C++ code (`codereview_cpp`)

- **Done:** review of the whole of `src/` on `dev` `29603e19`: diploid,
  polyploid and pseudohaploid paths unified where it costs nothing on the
  diploid path; 81 commits on the local branch `codereview_cpp` (not
  pushed), report `code_review_2026-11_cpp.md`. Every benchmarked function
  equal to `dev` or faster on manica01 (KING 7-26%, IBS 5-13%, LD 1.4-2.3x;
  per-locus, grouped and readers within noise); R CMD check, 6,425 tests and
  lint clean.
- **Found by benchmarking:** the unified per-locus kernels looped over
  groups for ungrouped data (fixed with single-group paths); IBS was slower
  only from where its loop's closing branch fell (fixed by unrolling the
  word loop); KING swung by build from split loads (fixed by a
  64-byte-aligned planes buffer).
- **Decisions (Andrea):** behaviour changes and speed-ups approved;
  `block_size` soft-deprecated; `loci_pi()` from counts everywhere; ploidy
  searched in 10,000 variants by both parsers; `gt_merge_vcfs()` REF
  mismatches independent of file order; B2 left as is; large-n pairwise
  speed-ups deferred (claude_jobs#5).
- **Notes changed:** `code_review_2026-11_cpp.md`, `benchmarking.md` and
  `benchmarking/` (new), `README.md`, `handover.md`, `summary.md`,
  `.claude/CLAUDE.md`.

## 2026-11-28 (laptopX1): #250 merged, attribute stress test, version-bump check

- **Done:** stress test of `ancestry_labels` (#245) and `chr_types`
  (#250) under any order of 14 operations: 469 sequences, 2054
  operations, no failure (`dev_notes/attribute_stress/stress_attrs.R`).
  #250 squashed into `dev` (`2fe8fded`) with version 1.1.0.9001 (also
  covering #245, merged without a bump) and a README note that phased
  genotypes and sex chromosomes are experimental (Andrea).
- **Decision (Andrea):** every PR into `dev` that changes the package
  bumps the version: rule in `~/.claude/CLAUDE.md` and
  `r-package-development`; CI check in #251.
- **Gotcha:** the annex dropped out mid-fetch and left an empty object
  (`2fe8fded`); removed it and refetched, `git fsck` clean.
- **Notes changed:** `handover.md`, `summary.md`, `attribute_stress/`.

## 2026-11-28 (laptopX1): 1.1.0 on CRAN, tagged; `dev` 1.1.0.9000; `main` to the release

- **Done:** CRAN accepted 1.1.0 (27 Nov), submitted from `dev` at
  `e865cf14` (checked in `CRAN-SUBMISSION`, then deleted). Annotated tag
  `v1.1.0` there; `dev` bumped to 1.1.0.9000 (`cc7ebeec`). Evie's laptop
  numbers for the HGDP benchmark article (`update_benchmark`, `a6f4279c`)
  cherry-picked onto `dev` (`562d1bf5`). #249 brings `main` to the tree of
  `v1.1.0` plus the benchmark, via the merge queue (Andrea's request).
  Deleted `cran_submission`, `cran-fixes-2026-11-27`,
  `fix-tgeno-test-windows` (content all in `dev`).
- **Then:** #249 merged through the queue (`f9619a81`; `codecov/patch`
  failed on the whole release diff, not required); `release_1.1.0` and
  `update_benchmark` deleted. #245 (extended phased codes, for ancestry
  tracts): `dev` merged in (one comment conflict), NEWS to the development
  version, CI green, squashed into `dev` (`a8cb2501`). `sex_chromosomes`:
  `dev` merged in, NEWS moved, related tests pass, PR #250 opened.
  Branch audit: `ccr-2e473cc7-1prukj` and `gt_pca_pseudohaploid` are in
  `dev` (deletion waits for Andrea); `vignette_filtering` not quite.
- **Next:** Andrea reviews #250; a GitHub release for `v1.1.0`.
- **Notes changed:** `handover.md`, `summary.md`.

## 2026-11-27 (laptopX1): CRAN pre-test failure fixed (zlib 1.3.2), CI fixed

- **Done:** lint on `dev` failed on a trailing space from "mention
  tidygenclust": fixed (`36643d2f`); the tidygenclust note of
  `gt_admixture()` made its own paragraph of the Description (`b9ab348c`,
  asked by Andrea). The CRAN pre-test of 1.1.0 (submitted from
  `d0776110`) failed on Debian: a gzipped `.ped` with a wrong CRC was
  reported as truncated, because zlib >= 1.3.1.2 `gzread()` returns the
  data read before an error. Fixed in `src/line_reader.h` (`401e2a96`),
  checked with zlib 1.3 and 1.3.2 (preloaded from the `plink19` conda
  env); resubmission note in `cran-comments.md` (`238487f3`). CI on
  `238487f3`: all green.
- **Next:** Andrea resubmits 1.1.0 from `dev`.
- **Notes changed:** `cran_checks_2026-11-27.md`, `handover.md`,
  `summary.md`.

## 2026-11-27 (manica01): 1.1.0 merged into `main`, ready to submit

- **Done:** #248 squash-merged into `dev` (`fe0be84f`), #247 through
  `main`'s merge queue (`aee65ae5`), `main` merged back into `dev`
  (`c1311429`), all with Andrea's go-ahead; site rebuilt, URL check clean;
  win-builder (the fix branch): 1 NOTE, admixtools (plus transient GitHub
  504s); `cran-comments.md` final (`530d7af0`). CI on `dev`: all green (R-CMD-check on macOS, Windows and Ubuntu devel, release and oldrel; no-suggests, lint, pkgdown, coverage).
- **Next:** Andrea submits from `~/git/tidypopgen` on `dev`.
- **Notes changed:** `cran_checks_2026-11-27.md`, `handover.md`,
  `summary.md`, `.claude/CLAUDE.md` (the merge queue of `main`).

## 2026-11-27 (manica01): 1.1.0 release PRs, and a Windows test fix

- **Done:** #246 squash-merged (`8c2f1a6d`, Andrea); its CI found the TGENO
  test (`8284e14d`) failing on Windows (path separators; never checked, as
  it was pushed with a `[skip ci]` commit): fixed in #248, CI passing.
  #247 (`dev` into `main`, "v1.1.0") opened. R-hub on
  `fix-tgeno-test-windows`: Status OK on linux, windows, macos-arm64 and m1-san (R-devel), no notes. win-builder uploaded from `dev`
  (old ERROR) and from the fix branch (results by email).
- **Decisions:** merge #248 before #247 (Claude); the `[skip ci]` rule
  added to `.claude/CLAUDE.md`.
- **Notes changed:** `cran_checks_2026-11-27.md` ("Release steps"),
  `handover.md` and `summary.md` (rewritten on `dev` from the
  `sex_chromosomes` copy), `.claude/CLAUDE.md`.

## 2026-11-27 (manica01): final CRAN checks of 1.1.0

- **Done:** the pre-submission checks re-run on `dev` (`4374e70d`) with the
  version set to 1.1.0, on the branch `cran-fixes-2026-11-27` (not pushed):
  version (`127b2b57`), `fbm` in `inst/WORDLIST` (`2e015189`), Jan Wigginton
  as copyright holder (`75a88d4e`, Andrea).
- **Results:** `R CMD check --as-cran` 0/0/4 notes, all expected (admixtools,
  the two URLs that need the site rebuilt from `main`, three local ones);
  tests 2.5 min with `NOT_CRAN=false`. `cran-comments.md` updated and
  committed (approved, `a9121e06`).
- **Notes changed:** `cran_checks_2026-11-27.md` (new), `README.md`.

## 2026-11-27 (laptopX1): `sex_chromosomes` pushed after the annex dropped out

- **Done:** the annex drive dropped out overnight and came back intact
  (`git fsck` clean); the branch was bundled onto the root drive
  (`~/claude_work/tidypopgen_rescue/sex_chromosomes.bundle`) and pushed to
  origin as a backup (Andrea); no PR until his review.
- **Where:** branch `sex_chromosomes`, `61c41954`.
- **Notes changed:** `handover.md`, `summary.md`,
  `sex_chromosomes_plan.md`.

## 2026-11-26 (laptopX1): sex chromosomes and mtDNA, phase 1

- **Done:**
  - chromosome types (X, Y, Z, W, PAR, MT recognised by name; numbers
    declared, e.g. `chr_set = "human"`);
  - VCF haploid genotypes of diploids stored as homozygotes (0/2, as
    PLINK), and sex chromosomes no longer set the ploidy;
  - `indiv_sex_check()` (PLINK 1.9 `--check-sex`);
  - analyses of diploid autosomes leave out X/Y/MT with a message;
  - haploid genotypes in `gt_as_vcf()`, PLINK codes in `gt_as_plink()`;
  - an article.
- **Where:** branch `sex_chromosomes` (from `dev` at 4374e70d),
  `b1fb3203`..`f4de9505`; not pushed, no PR.
- **Result:** the sex check matches PLINK 1.9 exactly on a simulated
  fixture, and the full test suite passes. VCF parsing is unchanged in
  speed (+0.5%/+1.2% at 1/8 threads, within noise; manica01).
- **Decisions:** numbers recognised only when declared, 0/2 coding,
  autosome-only defaults with a message, phase 1 scope first; behaviour
  changes for data with X/Y/MT accepted without deprecated functions, as
  the new behaviour is correct (Andrea). Push and PR wait for Andrea's
  review.
- **Notes changed:** `sex_chromosomes_plan.md` (new), `README.md`,
  `handover.md` and `summary.md` (rewritten from their 23 Nov copies on
  `split_plan`).

## 2026-11-25 (cloud session): TGENO files of the AADR

- **Done:** `gen_tibble()` reads packedancestrymap files in the TGENO layout
  (individual-major, as the AADR is now released) as well as GENO, from the
  header, with `.geno` or `.tgeno` extensions; both on `n_cores`, checked
  before the backing file is created (on `dev`).
- **Results:** on a 1.5 GB AADR-like file (4,866 x 1.23M loci, a 4-core VM)
  the whole `gen_tibble()` takes 17.3 s on 1 core and 13.9 s on 4 for TGENO,
  and 9.9 s for GENO (10.8 s with the old reader); backing files identical
  to the old reader's.
- **Notes changed:** `tgeno_reader.md` (new), `README.md`.

## 2026-11-20 (manica01): desktop timings of the VCF merge and KING prototypes

- **Done:** the unattended job `vcf_merge_king` (19:30-20:38) timed the
  four `gt_merge_vcfs()` versions at 1 and 8 threads, bcftools and plink2
  at 8, and KING (base, p1, p3, p3s, PLINK 2) at 1 and 8 threads; outputs
  identical to the laptop's. plink2's sgdp merge ran out of memory with
  `--memory 4000`: re-run with 32000 as a new phase (`9819a0f9`).
- **Results:** VCF base -> P4 1.6x on sgdp (1 and 8 threads) and many
  (8 threads), 1.1-1.25x on pops; P4 3.4-7.1x faster than bcftools, on a
  par with plink2 on pops and 3.5-4.4x faster on single-sample files. KING
  full matrix: p3 1.76x over base on 1 thread (3.72 s), 1.53x on 8, 1.4x
  faster than PLINK 2 on 1 thread; scalar p3s 1.3x.
- **Notes changed:** `vcf_merge.md`, `pairwise_bitpacked.md` (desktop
  tables; the KING set-up moved there from the handover), `handover.md`,
  `summary.md`.

## 2026-11-20 (manica01): PR #234 merged; baboon `.bim` and `.fam` redownloaded

- **Done:** Andrea merged PR #234 (the parallel `.bed` reader) into
  `pca_missing` (`58821fab`); the last notes commit of `bed_reader` was
  cherry-picked onto `pca_missing`.
- **Checked:** the redownloaded baboon `.bim` and `.fam` match the `.bed`:
  166,099,533 loci, the old `.bim` an exact prefix of the new one, every
  locus ending where 486 individuals say, A1 the minor allele at every locus
  (so the rows match). At Andrea's request they replaced the old files in
  `phase2_plink/` (the old `.bim` kept as `plink.biallelic.bim.truncated`).
- **Clean-up (Andrea):** the local branch `bed_reader` and
  `~/claude_work/tidypopgen/bed_reader/` (14 GB) deleted; the branch is
  still on origin.
- **Notes changed:** `bed_reader.md` ("The baboon fileset"), `handover.md`,
  `summary.md`.

## 2026-11-20 (manica01): HGDP benchmark article re-rendered on grouping

- **Done:** pulled `grouping` (`88eaed6e`) and re-knitted
  `benchmark_hgdp.Rmd` with `precompile_hgdp_benchmark.R` (-O2 install of the
  branch, 20 threads, quiet machine; laptop section re-appended unchanged).
- **Where:** `grouping`, `f364012d`, `cbd25afa`.
- **Result:** printed results unchanged. The grouped `filter()` of
  individuals called `indiv_missingness()` once per population (1.66 s);
  Andrea chose to ungroup for that step (0.19 s), and to filter loci on the
  `maf` and `missingness` columns of `loci_report` (0.10 -> 0.02 s). Total
  3.52 s.
- **Notes changed:** `handover.md`, `summary.md`.

## 2026-11-20 (laptopX1): vignette fixes on grouping, PR #235 into pca_missing

- **Done:** a03: the coloured PCA scores plot and the map of DAPC clusters get
  6 x 4.5 in figures (at the `html_vignette` default of 3 x 3 in, bigstatsr's
  `coord_fixed()` and the legend squashed the panel; already so in v0.4.4);
  legend at the bottom; Andrea's tidier DAPC and ADMIXTURE code. HGDP
  benchmark: tidy filters (`select_loci_if(loci_maf() & loci_missingness())`,
  `filter(indiv_missingness(genotypes) < 0.01)`), and a count of the
  individuals kept and lost (1041 kept, 2 lost).
- **Where:** `grouping`, `7a543b59`..`afbaf023`, pushed; PR #235 into
  `pca_missing`.
- **Result:** same loci (570,257, same order) and individuals as before. The
  rendered HGDP article was patched by hand (Andrea's choice): `filter_loci`
  and `filter_indiv` are not timed (HTML comments; the summary table keeps
  the old times) until `precompile_hgdp_benchmark.R` is re-run on the desktop.
- **Notes changed:** `handover.md`, `summary.md`.

## 2026-11-20 (manica01): vignettes group by population early; grouped rbind() and gt_add_sf() fixed

- **Done:** every vignette and article with several populations groups the
  `gen_tibble` as soon as the populations are added (Andrea's request, from
  their edits of a02 and the HGDP benchmark); metadata column names are
  lower case (`plot_order_punctatus_n46.csv` header `id`; HGDP and SGDP
  metadata lower-cased on reading); `rbind()` of grouped `gen_tibble`s fixed
  (it went to dplyr's method); `gt_add_sf()` no longer messages on grouped
  data; `select_loci_if()` documents that groups are ignored.
- **Where:** branch `grouping` (from `pca_missing` at `dd7a251d`),
  `84417a3b`..`87c75ea4` (with the re-rendered precompiled articles,
  indicative timings), pushed; worktree
  `~/claude_work/tidypopgen/wt_grouping`.
- **Result:** on HGDP650, grouping changes only the HWE p-values (loci with
  p < 0.01: 405,493 ungrouped, 2,744 within populations); all articles knit
  with identical printed results; full test suite run on the branch build.
- **Decisions:** `select_loci_if()` keeps evaluating on all individuals of a
  grouped `gen_tibble` (documented, with examples of selecting on
  per-group statistics) (Andrea asked to clarify it).
- **Notes changed:** `handover.md`.

## 2026-11-20 (manica01): `.gt` alleles as codes not adopted

- **Decision (Andrea):** the faster `.gt` format (alleles as codes:
  `gt_load()` 17.2 -> 4.1 s, saving 20.9 -> 7.3 s on 91M loci) is not worth
  the extra complexity; with that many loci `names_as_int = TRUE` is needed
  anyway. PR #234 (the `.bed` reader) stays as it is.
- **Done:** the prototype is kept as a patch
  (`dev_notes/gt_save_speed/alleles_as_codes.patch`), with its notes,
  scripts and logs, on `bed_reader`; the local branch `gt_save_speed` and
  its worktree were deleted.
- **Notes changed:** `gt_save_speed.md` (moved to `bed_reader`),
  `bed_reader.md`, `README.md`, `handover.md`, `summary.md`.

## 2026-11-20 (manica01): parallel `.bed` reader (PR #234), and `.gt` alleles as codes

- **Done:** where `gen_tibble()` spends its time on large PLINK files (the
  baboon data, 486 x 166M SNPs, Andrea's target); a reader of `.bed` files
  replacing bigsnpr's `readbina()`, in parallel with `n_cores`, which checks
  the size and magic number (branch `bed_reader`, PR #234 into
  `pca_missing`); the alleles of `.gt` files saved as codes (branch
  `gt_save_speed`, local).
- **Results:** `.bed` step 43.7 -> 28.3 s on 8 cores from an SSD (91M loci),
  5% on 1 core, nothing from a hard disk (disk-bound); `gt_load()`
  17.2 -> 4.1 s, saving 20.9 -> 7.3 s. The baboon `.bim` is truncated (91M
  of 166M loci): it used to give only a warning.
- **Decisions (Andrea):** below 30 s is not worth improving; PR of the
  reader; a size mismatch is an error. The `.gt` format change waits.
- **Notes changed:** `bed_reader.md` (new), `gt_save_speed.md` (new, on
  `gt_save_speed`), `README.md`, `handover.md`, `summary.md`.

## 2026-11-20 (manica01): desktop set-up of the VCF merge and KING timings, scheduled

- **Done:** set up both desktop jobs of the queue (Andrea's request): bcftools
  1.25, the seeded VCF datasets, the four merge builds; plink2 b.1.4LM AVX2
  (as the laptop); -O2 installs of `b8255226`, `72377615`, `e2692136`, the
  PLINK input with populations as FID; KING phases added to
  `vcf_merge/run_desktop.sh`, which a systemd user timer runs from
  20 Nov 19:20 (`vcf_merge_king`).
- **Fixes to the scripts:** perf prints two `cycles:u` lines on the hybrid
  desktop (summed now); bgzip and tabix built from bcftools' htslib (not
  installed); a SIGPIPE stopped `setup_desktop.sh`; KING scripts take
  `CPUS` and `OUTDIR`.
- **Result:** the KING builds (and p3 without AVX2) give `identical()`
  outputs on HGDP650.
- **Decisions:** none.
- **Notes changed:** `handover.md`, `summary.md`.

## 2026-11-20 (laptopX1): two-path KING kernel (AVX2 and scalar)

- **Done:** the scalar fallback of the AVX2 prototype read the AVX2 layout
  and was 1.6x slower than base; the plane layout is now chosen with the
  kernel (`king_plink_ideas` `e2692136`, pushed). Outputs identical, the
  kernel's tests pass with and without AVX2.
- **Result:** full HGDP650 KING on 1 thread: base 13.8 s, AVX2 6.1 s,
  scalar 9.2 s (was 20.7 s); within groups unchanged.
- **Decisions:** two paths (Andrea); merging still to decide after the
  desktop timings.
- **Notes changed:** `pairwise_bitpacked.md`, `handover.md`, `summary.md`.

## 2026-11-20 (laptopX1): balanced laptop timings of the VCF merge and KING prototypes

- **Done:** moved the job files to the WD Elements HDD (the annex stick drops
  out under heavy I/O); balanced runs on the laptop until the 06:00 deadline:
  VCF merge at 4 threads, KING prototypes and PLINK 2 at 1 and 4 threads;
  desktop set-up and job for the rest (`vcf_merge/setup_desktop.sh`,
  `run_desktop.sh`).
- **Result:** merge base -> P4 1.66x (sgdp), 1.60x (many), 1.20x (pops),
  outputs identical; KING full matrix 12.9 -> 6.1 s with AVX2 (p2), PLINK 2
  11.7 s, but p2 without AVX2 20.7 s; within groups unchanged.
- **Decisions:** none; Andrea proposed two KING paths (AVX2 / scalar), to
  pursue once the scalar path is no slower than base.
- **Notes changed:** `vcf_merge.md`, `pairwise_bitpacked.md` (with tables in
  `vcf_merge/results/2026-11-20/`, `pairwise_bitpacked/king_2026-11-20/`),
  `handover.md`, `summary.md`.

## 2026-11-20 (laptopX1): VCF merge and PLINK 2 KING findings, after the annex failure

- **Done:** two agents of 19 Nov (Andrea's requests): where `gt_merge_vcfs()`
  spends its time, with three prototypes and timings of bcftools and plink2;
  how PLINK 2 computes KING within groups. The annex (USB drive) disconnected
  at 22:09 and stopped both before their balanced timings. On 20 Nov the
  drive was back (`git fsck` clean); both branches pushed (the AVX2 work in
  progress committed as `ef1c0b4c`), findings, scripts and result tables
  written to `dev_notes/`.
- **Where:** `merge_vcf_speed` (`d3b982d0`, `bc6856b6`, `6982994c`, from
  `5e207d78`), `king_plink_ideas` (`72377615`, `ef1c0b4c`, from
  `b8255226`), both pushed 20 Nov, no PR; notes on `pca_missing`.
- **Result:** merge up to ~1.9x faster with identical outputs (sgdp 55.5 ->
  33.0 s, many 62.5 -> 32.6 s; single runs); bcftools 2-4x slower than base;
  PLINK 2 KING agrees with ours (2.2e-16), not clearly faster within groups.
- **Decisions:** none new (bcftools built from its latest release: Andrea).
- **Notes changed:** `vcf_merge.md` (new, with `vcf_merge/`),
  `pairwise_bitpacked.md` (PLINK 2 section), `README.md`, `handover.md`,
  `summary.md`.

## 2026-11-19 (laptopX1): grouped `indiv_inbreeding()` in one pass

- **Done:** grouped `indiv_inbreeding()` uses the within-group bit-packed
  kernel (new `as_counts_within_groups()`), instead of `group_map()`; the
  `group_map()` fallback of grouped `pairwise_king()` removed (Andrea: the
  genotypes are always `vctrs_bigSNP`). A search of `R/` found no other
  `group_map()` on the main path.
- **Where:** `pca_missing` (pushed 19 Nov, with the two commits before this one).
- **Result:** HGDP650 by population 4.4 -> 0.44 s (laptop, indicative);
  outputs identical; affected test files pass.
- **Notes changed:** `pairwise_bitpacked.md`.

## 2026-11-19 (manica01): fast `pairwise_king()` within groups

- **Done:** `pairwise_king()` on a grouped `gen_tibble` computes kinship
  within each group in one pass (it ignored groups; `group_map()` re-read
  all loci per group); faster packing of the bit-packed kernel (spread
  table, prefetch into L2), which also speeds up IBS, allele sharing and
  `qc_report_indiv(kings_threshold = )`; one tibble for the tidy output.
- **Where:** `pca_missing`, `53843683`, `80d7e577`, `c7c09c67`, `e39cdf49`
  (pushed 19 Nov, with Andrea's OK); SIMD packing on branch `king_simd_packing`
  (`9853e055`, local, not merged).
- **Result:** HGDP650, KING within populations 1.85 -> 0.41 s on 1 core,
  0.44 -> 0.081 s on 8 (`group_map()` took 8.7 / 10.3 s); full matrix ~20%
  faster; outputs identical; the full test suite passes at `e39cdf49`.
- **Decisions:** grouped method returning within-group results; SIMD kept
  only above 1.5x on grouped KING (Andrea); SIMD gave 1.35-1.5x on 1 core,
  1.04x on 8, so not merged (Claude, by that rule).
- **Notes changed:** `pairwise_bitpacked.md` (new), `README.md`,
  `handover.md`, `summary.md`.

## 2026-11-19 (manica01): last review decisions, n_cores, merged into `pca_missing`

- **Done:** Andrea's decisions: chromosome "0" pruned as any other
  (documented); `gt_pcadapt()` tests locus by locus also with a complete
  PCA (`b335d314`); the randomised SVDs use at most `n_cores` cores
  (`70f7f572`: threaded products, 15.1 s against 17.2 s on HGDP650 with 4
  cores). A second verifier found the `k + 2` floor of pcadapt resting on a
  wrong rationale: now 3 (`e103fc6b`). `codereview_missing` merged into
  `pca_missing` and pushed, with roh_hgdp.
- **Result:** 22 fix commits, each code fix's test fails on its parent; at
  the tip (`20d45b9b`), 5,866 tests pass, check 0/0/2 NOTEs (machine).
- **Decisions:** as above (Andrea); HG population names, never "Pygmies"
  (Andrea).
- **Notes changed:** `code_review_2026-11_pca_missing.md`, `gt_pca.md`,
  `ld_missing.md`, `handover.md`, `summary.md`.

## 2026-11-19 (manica01): review fixes on `codereview_missing`, roh_hgdp re-timed

- **Done:** `pca_missing` pushed (CI fix and articles); roh_hgdp re-timed
  with PLINK 1.9 (`f3444917`, local); the review's findings fixed on the new
  branch `codereview_missing` (17 commits): the randomised-PCA hang with
  custom scalings, `max_missing` in `gt_dapc()` and `gt_pcadapt()`, the LD
  and #232 test gaps (by an agent), `exclude` and `min_shared` validation,
  docs; an independent agent verified every fix against its parent.
- **Where:** `codereview_missing` (worktree
  `~/claude_work/tidypopgen/codereview_missing`), from `e185047f`, local.
- **Result:** every code fix's test fails on its parent; each LD test
  commit kills its mutant; 5,856 tests pass; check 0/0/2 NOTEs (machine).
  Anolis: top DAPC loci genotyped in 42-46 of 46 (were 3-16). pcadapt +4%
  on HGDP650 (one more pass); outputs identical.
- **Decisions:** `max_missing`, a fraction, default 0.5 (Andrea; options:
  a count, or both); no minimum for the PCA itself (Claude, on Andrea's
  question); HG population names, never "Pygmies" (Andrea).
- **Notes changed:** `code_review_2026-11_pca_missing.md`, `gt_pca.md`,
  `ld_missing.md`, `handover.md`, `summary.md`.

## 2026-11-19 (manica01): CI fix, full checks, review of #232/#233, articles re-rendered

- **Done:** found why every R-CMD-check job of #231 failed (a test ran the
  parallel randomised SVD, 3 processes, under R CMD check's 2-core limit)
  and fixed the test; full tests and `devtools::check()`; review of #232 and
  #233 by two agents, main findings re-checked; the precomputed articles
  without imputation and with `gt_pca()`, re-rendered (benchmark_hgdp,
  big_data, rad_seq re-timed; interpolating, aDNA_pseudohaploids).
- **Where:** `pca_missing`, `e3b2b69c` (test), `6b6cb929`..`51782efd`
  (articles), local; roh_hgdp waits for PLINK 1.9 on the desktop.
- **Result:** 5,773 tests pass; check 0/0/1 NOTE (machine flag). HGDP
  benchmark 3.5 s against 8.4 s. Review: no bug in the LD kernel, but the
  tests miss multi-word data; a hang in the randomised PCA with custom
  scalings; DAPC and pcadapt rankings dominated by sparsely genotyped loci.
- **Decisions:** big_data re-timed on the desktop, with the text adjusted;
  the old laptop section of benchmark_hgdp kept; rad_seq and roh_hgdp
  re-timed too (Andrea).
- **Notes changed:** `code_review_2026-11_pca_missing.md` (new), `gt_pca.md`,
  `ld_missing.md`, `README.md`, `handover.md`, `summary.md`.

## 2026-11-19 (laptopX1): #233 merged, local clean-up

- **Done:** PR #233 squash-merged into `pca_missing` (`9272aab9`) by Andrea;
  the local branches `ld_missing` and `pca_missing_checks` deleted (their
  content checked against the squash commits); the next work moves to the
  desktop (`handover.md`).
- **Where:** `pca_missing`, PR #231 (open).
- **Notes changed:** `handover.md`, `summary.md`.

## 2026-11-19 (laptopX1): LD clumping and pruning with missing genotypes

- **Done:** `loci_ld_clump()` computes r^2 over the individuals genotyped at
  both loci (bit-packed kernel, `src/ld_bitpacked.cpp`; ported bigsnpr
  clumping); new `loci_ld_prune()`, a port of PLINK 1.9's `--indep-pairwise`;
  PLINK fixture and tests; vignettes a01, a02, a99 and the missing-data
  article updated; notes moved from `data-raw/dev_notes/` to `dev_notes/`,
  with this log, `handover.md` and `summary.md`.
- **Where:** branch `ld_missing`, rebased onto `pca_missing` after #232 was
  squash-merged; PR #233 (open).
- **Result:** on HGDP650 with 44% missing genotypes, clumping 1.8 s against
  61.5 s for bigsnpr on the same imputed genotypes (identical loci); pruning
  identical to PLINK (154,656 loci) in about its time; clumps of the missing
  genotypes leave 13,648 kept pairs in LD (r^2 > 0.2 on the complete data),
  against 479,966 after imputation.
- **Decisions:** `min_shared = 2` as PLINK, with `insufficient` for sparser
  pairs; imputed genotypes only when set; a step larger than the window
  refused (PLINK's buffers overflow) (Andrea, Claude).
- **Notes changed:** `ld_missing.md` (new), `gt_pca.md`, `README.md`.

## 2026-11-18/19 (laptopX1): DAPC and pcadapt on the PCA of missing genotypes

- **Done:** `gt_dapc(data = )` estimates locus loadings by regressing each
  locus on the scores over the individuals genotyped at it
  (`grm_loci_lsq_cpp()`, rewritten twice for speed); `gt_pcadapt()` tests the
  genotypes of a PCA of missing genotypes (bigsnpr drops missing genotypes per
  locus); article "Missing genotypes: impute only when you must"; HGDP650
  benchmarks.
- **Where:** branch `pca_missing_checks`, PR #232, squash-merged into
  `pca_missing` on 19 Nov (`e4b5a46a`).
- **Result:** on HGDP650 with 44% missing genotypes, the new route matches the
  complete-data analysis (99.4% of DAPC assignments, against 75.6% after
  imputation); the DAPC step (3.9 s) is as fast as imputation plus DAPC.
- **Decisions:** regression rather than the PCA's loadings; an error without
  `data`; examples and vignette a03 without imputation; pcadapt kept on
  bigsnpr's statistic; the regression on LD axes only recorded (Andrea).
- **Notes changed:** `gt_pca.md`.

## 2026-11-18 (laptopX1): missing-genotype checks (another session)

- **Done:** `gt_pca` objects record `imputed` and `missing`; checks for missing
  genotypes only in the individuals and loci in use (sampled, or exact through
  the SVD scaling); one wording for the errors; #179 (untestable loci in
  pcadapt); DAPC and pcadapt then required a complete PCA (lifted the next
  day, above).
- **Where:** branch `pca_missing_checks`, part of PR #232 (merged).
- **Notes changed:** `gt_pca.md` ("Analyses that need complete genotypes").
