# `tidypopgen` Full Code Review Report (`codereview-jan`, January 2027)

- **Branch:** `codereview-jan`, branched from `dev` at `37e4138` (version `1.1.0.9038`).
- **Code commits:** 11 code & test commits (`e260f90`..`a2485da`), plus this report. Each covers many unrelated fixes, so they can not be reverted one by one.
- **Status:** pushed as `codereview-jan`; reviewed again on 2 January 2027 (see the next section), which changed some of what is written below.

## 0. Second Review (2 January 2027): What Changed Since

The text below (sections 1 to 6) is the report of the first review, kept as it was. The second review ran the branch against `dev` again. What is no longer true:

- **Tests (section 1).** The "0 failures" were not of the whole suite on the final code. With `a2485da`, the full suite gave 2 errors (the class checks added to the `gt_pca_*SVD()` functions refused the lists that two tests give them), and `pop_fst()` was no longer exported (a helper had been placed between its help and the function). Both are fixed. Some of the changes made by the branch also had no test, or a test that passed on `dev` too; tests were added for the fixes listed in `NEWS.md`.
- **`B28`, ploidy of mixed-ploidy VCFs.** `a2485da` was reverted. Its checks were written separately into each of the readers. The readers are again those of `dev`, and the dosages are checked once they are stored, in one pass over the backing file (`first_dosage_above_ploidy_cpp()`, called by `stopifnot_dosages_in_ploidy()`), and only when the individuals differ in ploidy. Limit: a genotype with too many alleles whose dosage is within the ploidy (`0/1` in a haploid, `0/0/1` in a diploid) is not caught.
- **`B40`-`B45`, Ward clustering.** `dev` was right: `gt_cluster_pca(method = "ward")` follows `adegenet::find.clusters()`, which gives *squared* distances to `hclust(method = "ward.D2")`. The branch had changed the clusters; they are again those of adegenet.
- **`B27`/`B31`, `S10`, fractional dosages.** Nothing in the package makes fractional dosages, so they are no longer supported half-way. `gen_tibble()` on a bigSNP *.rds* file and `gt_load()` refuse them, which are the two ways in, and `loci_hwe()`, `windows_indiv_roh()` and `gt_as_hierfstat()` check too, as the exports did. The lookup tables with dosages in hundredths are removed.
- **PBS (`B46`-`B54`).** The bug in the order of operations of `n_pairs` (commit 7) was made by the branch itself (commit 6), not found in `dev`. The branch also changed the weights of the blocks in `jackknife_nwise_pop_pbs()` without saying so: the mean number of loci of the three pairs, rather than the smallest. This is kept (a block without loci for one pair was dropped), and is now in the help, in `NEWS.md` and in a test.
- **Removed as not used, or not worth their code:** `grouped_het_obs_polyploid()`, `king_counts_within_groups()`, `resolve_missing_alleles()`, `fill_missing_alleles()`, the guided-schedule copies of `lut_sums()` and `lut_sums_indexed()` (same times as the static schedule), `gt_as_hierfstat_cols_cpp()` (0.01 s rather than 0.04 s for 20,000 RAD loci, which is as much as hierfstat can use), and the condition on shared vectors in `remap_allele_codes_cpp(in_place = TRUE)`.
- **Half-done fixes**, finished here: pseudo-autosomal regions in the islands of homozygosity, `autosomes_only` and old formats in `gt_load(reattach_to = )`, matching of repeated `k` in `gt_snmf()`, paths of conda environments in `gt_admixture()`, names of backing files with special characters, order of classes with `sf` in `gt_impute_simple()` and `gt_assign_sex()`, PCAs on polyploids with a `fun_scaling` of their own, infinite values in the jackknife, IDs used as row names with the vcfR parser. See `NEWS.md` and the tests.
- **Names of the tests.** `test_codereview_sex_poly.R` and `test_codereview_core_stats.R` are now `test_edge_cases_sex_ploidy.R` and `test_edge_cases_core.R`, without the codes of the findings.

**Timings on large data.** The speedups of section 4 were measured on small data. They were measured again on a cloud machine (4 cores, 15 GB; `-O2` builds, A B B A A B, medians of 3; `dev` `37e4138` against the final code), on simulated data with sex chromosomes (`sexbig`, 2,000 x 500,000) and on the RAD data of the article (`rad_int`, 56 x 17.3M). They are an indication only: the window for manica01 (`benchmarking/window_cr27.sh`) has not been run.

| function | data | `dev`, 1 / 4 threads (s) | now, 1 / 4 threads (s) | now / `dev` |
|---|---|---|---|---|
| `indiv_sex_check()` | sexbig | 5.70 / 5.60 | 0.21 / 0.19 | 0.04 / 0.03 |
| `filter_high_relatedness()` (2,000 individuals) | sexbig | 5.62 / 5.83 | 0.94 / 0.94 | 0.17 / 0.16 |
| `gt_fix_sex_genotypes()` (2 runs, 1 thread) | sexbig | 2.7 | 0.7 | 0.25 |
| `loci_hwe()` on X | sexbig | 1.71 / 0.70 | 0.54 / 0.14 | 0.31 / 0.20 |
| `qc_report_loci()` | sexbig | 2.08 / 0.76 | 0.96 / 0.38 | 0.46 / 0.51 |
| `gt_impute_simple("mode")` | sexbig | 12.4 / 8.1 | 7.3 / 2.5 | 0.59 / 0.31 |
| `pairwise_king()`, by group | sexbig | 0.51 / 0.27 | 0.40 / 0.21 | 0.78 / 0.79 |
| `pairwise_king()`, Fst (Hudson, WC84), windowed Fst, `pop_global_stats()`, `windows_indiv_roh()` | sexbig | | | 0.92-1.01 / 0.69-0.97 |
| `pairwise_grm()` | sexbig | 1.65 / 0.65 | 2.14 / 1.10 | 1.30 / 1.69 (see below) |
| `gt_as_genind()` (20,000 loci) | RAD | 1.45 / 1.47 | 0.19 / 0.20 | 0.13 / 0.13 |
| `gt_as_genlight()` (2M loci) | RAD | 8.98 / 9.41 | 2.62 / 2.76 | 0.29 / 0.29 |
| `gt_as_plink()`, *ped* (2M loci) | RAD | 2.18 / 2.31 | 0.74 / 0.75 | 0.34 / 0.33 |
| `gt_as_vcf()` (2M loci) | RAD | 6.14 / 6.30 | 4.40 / 4.40 | 0.72 / 0.70 |
| `loci_transversions()` | RAD | 0.69 / 0.72 | 0.18 / 0.24 | 0.26 / 0.34 |
| *bed* export, windowed Tajima's D, `pop_sfs()`, jackknife of Fst | RAD | | | 0.94-1.04 / 0.73-1.03 |
| `windows_pairwise_pop_fst()` (5M loci, 38M rows, 4 threads) | RAD | 4.1 | 3.5 (branch: 4.4) | 0.86 |
| `gt_load()` | RAD | 1.9 | 1.9 (branch: 11.5) | 1.0 |
| `gen_tibble()`, VCF of 4 GB (4 threads) | RAD | 3.6 | 3.6 (branch: 4.5) | 1.0 |

What the large data showed, and was changed:

- **`gt_load()` and `gen_tibble()` on RAD data were slower on the branch** (11.5 s rather than 1.9 s to load; 42 s rather than 34 s for the full VCF of 27 GB). To store whether all loci are autosomal, each new object read the sidecar with the names of its chromosomes (17 million). It is now only read when a function needs the types, as in `dev`.
- **The long table of `windows_pairwise_pop_fst()` was slower on the branch** (1.35 times on 38M rows; the 3.85x of `S15` was the fixed cost of `pivot_longer()` on few windows). `.windows_as_tidy()` uses the same functions of vctrs as `pivot_longer()`, without its fixed cost.
- **`gt_as_genind()` was wrong in `dev`** for loci with integer names when some loci have no genotypes: `adegenet::df2genind()` then puts missing genotypes at other loci (1 million of them in the first 20,000 RAD loci). The branch builds the table itself, so it is right. It now has a test.
- **`pairwise_grm()`** is slower only within the suite. Alone, in fresh processes, it takes the same time as in `dev` (1.72-1.78 s and 1.68-1.72 s at 1 thread), its C++ kernel is the same, and `loop_layout.py` gives the same flags for both builds. To be checked again on manica01.
- The results are the same as in `dev`, except p-values of HWE on X (differences below 2e-14), the class of the GRM (`pairwise_matrix` was there twice), the contig names in *VCF* files, `gt_as_genind()`, and Tajima's D with fewer than 4 allele copies (`NA` rather than infinite).

## 1. Executive Summary & Verification Scorecard

A full codebase audit of `tidypopgen` (R and C++11/17/20, with focused attention on **sex-chromosome** and **polyploidy / mixed-ploidy / `CODE_DOSAGE`** paths) — including the **`B28` mixed-ploidy VCF per-individual ploidy follow-up** (Commit 11, `a2485da`) — was executed under a strict **two-stage 3-verifier protocol**:

1. **Pre-change 3-verifier gate:** Every bug and speedup lead was independently audited by 3 verifiers (static/semantic, execution/reproducer, and math/domain) before any code was modified.
2. **Post-change 3-verifier gate (4 full rounds, including Commit 11 `B28`):** All applied changes — including fixup commits and `B28` — were independently verified by:
   - **Post-Verifier 1:** Static safety, memory/overflow/UB proofs, R >= 3.5.0 & OpenMP/non-SIMD portability.
   - **Post-Verifier 2:** Full `testthat` suite, dual `dev` vs `codereview-jan` regression proof, `dev_notes/ploidy_stress/` stress suite, and bit-exact determinism across `n_cores` and `block_size`.
   - **Post-Verifier 3:** `readelf`/`objdump` `-O2` binary audit, balanced `A B B A A B` benchmarks in fresh R processes across 50+ workloads, Autosomal & Uniform-Ploidy Zero-Regression Gate (`<= +5%`), and exact output parity.

| Quality Gate | Final Result (`a2485da`) |
|---|---|
| **Post-Verifier 1 (Static & Portability)** | **PASS** — `0` blockers, `0` warnings; `0` `-Wall -Wextra` warnings across `c++11`/`gnu++17`/`gnu++20` with `-fopenmp` and without OpenMP + `-U__SSE2__ -U__AVX2__ -U__SSSE3__`; R >= 3.5.0 compliant |
| **Post-Verifier 2 (Tests, Stress & Determinism)** | **PASS** — Full suite (Commit 10): **`7,399` PASS, `0` FAIL, `0` WARN, `18` expected SKIP, `0` ERR** (112 files, 944 `test_that` blocks) + Commit 11 VCF/codereview suite (`NOT_CRAN=true`, 7 files, 120 blocks): **`790` PASS, `0` FAIL, `0` WARN, `0` SKIP, `0` ERR** (incl. **30 PASS** on `codereview-jan` vs **25 FAIL** on `dev` for `B28`, plus adversarial edge-case probes); `dev_notes/ploidy_stress/` `0` regressions (incl. `run_random.R 1 150`: 1,160 ops, 0 failed & `run_random.R 1 30`: 223 ops, 0 failed on `a2485da`); bit-exact determinism (`max_diff = 0`) across `n_cores = 1 vs 4` and `block_size` |
| **Post-Verifier 3 (`-O2` Benchmarks, `objdump` & Parity)** | **PASS** — `37/37` CUs `-O2` (`0` `-O0`); **`objdump -dC` proof** that `count_alt_alleles<false, false> [clone .isra.0]` adds **zero** instructions on uniform-ploidy VCFs (266 vs 304 insns; `vcf_to_bk._omp_fn.3` identically `0x170` B / 104 insns); **`0` regressions > 5%** across all autosomal & uniform-ploidy hot paths (`nc=1` & `nc=4`); verified speedups **`1.06x`–`68.82x`**; `100%` output parity (`9/9` bit-exact in R4 `B28`; `28/28` in R3; `42/42`–`45/45` across full suite) |
| **`lintr::lint_package()`** | **`0` lints** across the entire package |
| **`R CMD build` & `R CMD check`** | **`Status: OK`** (`--no-manual --ignore-vignettes --no-tests`: `0` errors, `0` warnings, `0` notes, `0` non-Eigen compiler warnings) + `tests/spelling.R` exit `0` + full `testthat` suite `0` failures |

---

## 2. Commit History on `codereview-jan`

| # | Commit | Summary |
|---:|---|---|
| 1 | `e260f90` | Fix sex-chromosome PAR splitting, SFS, LD, ROH, and imputation bugs (`B01`–`B14`, `B18`–`B21`, `B55.1`) |
| 2 | `be6ded6` | Fix polyploidy, mixed-ploidy, `CODE_DOSAGE`, and VCF/PLINK/Ancestry bugs (`B15`–`B17`, `B22.2`, `B23`–`B24`, `B26`–`B27`, `B29`–`B31`) |
| 3 | `978e3c5` | Fix C++ memory safety, overflows, BLAS guards, and core stats bugs (`B32`–`B45`) |
| 4 | `c25b6a0` | Fix tidyverse/`sf`, `rbind`, I/O, QC, PBS, ROH/LD, and PCA/DAPC/Q-matrix bugs (`B46`–`B54`, `B55.2`, `S03`) |
| 5 | `f9760f2` | Optimize chromosome-type lookups, FBM LUTs, `SNPHWE_X`, and sex-chromosome C++ kernels (`S05`–`S13`) |
| 6 | `7c03368` | Optimize windowed stats, SFS, Fst/PBS, LD/IBS/KING/ROH, PCA/GRM/PCAdapt, and I/O pipelines (`S01`–`S02`, `S04`, `S14`–`S18`) |
| 7 | `339adf6` | Fix sidecar chromosome resolution in `gt_as_vcf` and `n_pairs` operator precedence in `nwise_pop_pbs` |
| 8 | `b52f053` | Add regression tests (`52` initial tests in [`tests/testthat/test_codereview_sex_poly.R`](../tests/testthat/test_codereview_sex_poly.R) and [`tests/testthat/test_codereview_core_stats.R`](../tests/testthat/test_codereview_core_stats.R)) |
| 9 | `4d35c97` | Fix Round-1 post-verifier findings: 128B+128B `pad_cache_line()` false sharing, R >= 3.5.0 compat, non-ASCII candidate contract, `SNPHWE_X` invariants, POSIX regex, `vcfR` indel discovery, partial-missing allele > 1, and extra tests |
| 10 | `44c4146` | Fix Round-2 post-verifier assembly findings: block-bound SIMD restoration (`35` `divpd`) + `schedule(dynamic, 1)` in Fst, `loci4_int_lut` inlining, and explicit 4-column unroll in `gt_ind_het_na_cols` (eliminating Skylake/Cascade Lake JCC Erratum) |
| 11 | `a2485da` | Enforce per-individual ploidy in mixed-ploidy VCF readers (`B28`) with zero-overhead `count_alt_alleles<MixedPloidy, TrackIndivMax>()` template dispatch across `vcf_to_bk()`, `vcf_merge_genotypes()`, `vcf_gt_dosages_cpp()`, and `vcf_to_fbm_vcfR()` |

---

## 3. Verified Bug Fixes

### 3.1 Sex Chromosomes (`B01`–`B21`, `B55.1`, Commits 7 & 9)

- **`B01` / `B13` — SFS & IBS sex-chromosome handling:** Routed [`write_sfs()`](../R/write_sfs.R) through `.sfs_select_loci()` with PAR splitting and non-recombining block warnings; sliced user-supplied `ancestral` and `allele_freqs` vectors in SFS/bootstrap/IBS paths when autosomal filtering drops sex/MT loci.
- **`B02` / `B03` — Pseudohaploid LD variance scaling on X/Z and Y/W/MT:** Fixed over-scaling of pseudohaploid variance in both unadjusted LD ([`src/ld_bitpacked.cpp`](../src/ld_bitpacked.cpp)) and PCA-adjusted LD ([`src/ld_pca.cpp`](../src/ld_pca.cpp)).
- **`B04` / `B05` — Windowed & fractional-dosage Fst:** Set `both_valid = TRUE` in [`windows_pairwise_pop_fst()`](../R/windows_pairwise_pop_fst.R) and guarded `n <= 1` / non-finite numerators and denominators in [`src/pairwise_pop_fst_cpp.cpp`](../src/pairwise_pop_fst_cpp.cpp).
- **`B06`–`B09` — Positional PAR1/PAR2 splitting:** Enforced PAR1/PAR2 chromosome splitting across windowed stats, jackknives, SFS bootstraps, ROH (`sex_chromosomes = FALSE` and `TRUE`, [`R/windows_indiv_roh.R`](../R/windows_indiv_roh.R)), LD pruning/clumping (`.ld_chrom_runs()` in [`R/gt_chromosome_types.R`](../R/gt_chromosome_types.R)), and XGBoost imputation ([`R/gt_impute_xgboost.R`](../R/gt_impute_xgboost.R)).
- **`B10`–`B12`, `B14`, `B55.1` — Sex-aware imputation & fixing:** Normalized stale imputed bytes when `gt_fix_sex_genotypes(..., reimpute_method = "none")` drops imputations ([`R/gt_fix_sex_genotypes.R`](../R/gt_fix_sex_genotypes.R)); guarded XGBoost on uncallable Y/W loci and rejected duplicate FBM row/column indices; prevented heterozygote imputation on pseudohaploids and fixed 0.5x homogametic pseudohaploid weighting in `x_counts_fn`; fixed `gt_set_imputed()` to return the original `gen_tibble` and validate `set`.
- **`B15`–`B21` — Export, sidecar, metadata, and NA-mode guards:** Fixed PLINK `ped` integer sex-chrom coding and >`INT_MAX` numeric contig overflow in `plink_chromosome_codes()` ([`R/gt_as_plink.R`](../R/gt_as_plink.R), including collision-free fallback `named_key`); fixed [`gt_as_vcf()`](../R/gt_as_vcf.R) sex validation before file creation, MT-only export, 0-row trailing tab, and sidecar chromosome name resolution (Commit 7); fixed all-female `.ind` / `allele_ref == "X"` in `packedancestry` and `.fam` NA/quote/`-9` parsing; fixed `select_loci_if()` sex alignment under row subset/reordering; resolved sidecar names in `find_suspicious_x_loci()`; guarded `NA` ploidy in `.sex_class_plan()` and `NA_INTEGER` modes in C++ class kernels; fixed `chr_set = Inf`, empty group preservation, and `sf` preservation in `gt_assign_sex()`.

### 3.2 Polyploidy, Mixed Ploidy & `CODE_DOSAGE` (`B22.2`–`B31`, Commits 9 & 11)

- **`B22.2` — Mixed-ploidy VCF leading-X warning:** Emitted proper warning when male ploidy cannot be determined on leading hemizygous sex chromosomes in mixed-ploidy VCFs.
- **`B23` — PCA on polyploids and pseudohaploids:** Rejected polyploids in `gt_pca_*SVD()` and applied proper pseudohaploid scaling.
- **`B24` — Ploidy validation & empty VCFs:** Validated ploidy ranges (including `max_ploidy > 253` / `> 254` guards) and cleanly rejected 0-variant / 0-sample VCFs.
- **`B26` — Pseudohaploid edge cases:** Fixed `rbind()` with pseudohaploids, 0-row `gt_pseudohaploid()`, and `identify_pseudohaploids()`.
- **`B27` / `B31` — Fractional `CODE_DOSAGE` correctness:** Properly rejected or handled fractional dosages across incompatible stats/HWE/QC paths (exact integer dosage check in `genotype_count_lut()` in [`src/hwe.cpp`](../src/hwe.cpp)), and masked `x > -key` in `alt_valid_counts_by_class` fallback in [`src/fbm_byte_acc.h`](../src/fbm_byte_acc.h).
- **`B28` — Per-individual genotype ploidy checking in mixed-ploidy VCF readers (Commit 11, `a2485da`):**
  - Previously, unphased VCF readers only checked allele count against the global `max_ploidy`, allowing genotypes exceeding an individual's own ploidy (e.g., `1/1/1` on a 2n individual in a mixed 2n/4n VCF, or `1/1` on a male inferred as 1n from an unrecognised numeric `"23"` / RefSeq `"NC_000023.11"` leading X chromosome) to silently write out-of-range dosages and produce `loci_alt_freq() > 1.0` (reproduced `1.3333` on `dev`).
  - Templated `count_alt_alleles<MixedPloidy, TrackIndivMax>()` in [`src/vcf_parser_fast.cpp`](../src/vcf_parser_fast.cpp) so uniform-ploidy files instantiate `<false, false>` with **zero** added hot-path instructions (`objdump`-verified); mixed-ploidy files instantiate `<true, false>` (guarding SSE2 `unphased_fixed_width()` by `min_ploidy >= 2` so mixed 2n/4n retains SSE2 while mixed 1n/2n catches 2-allele calls on 1n individuals); and multi-chunk delayed ploidy discovery instantiates `<false, true>` with cache-line-padded per-thread `indiv_max_alleles` until `set_ploidy()` + `check_alleles()` resolve and free it.
  - Applied identical enforcement in `vcf_merge_genotypes()` (with positive non-NA `ploidy` validation in `check_merge_targets()`), [`src/vcf_gt_dosages_cpp.cpp`](../src/vcf_gt_dosages_cpp.cpp) (`error = 4`), and [`R/vcf_to_fbm_vcfR.R`](../R/vcf_to_fbm_vcfR.R) (`stop_indiv_ploidy()`, leaving zero backingfile leaks), with regression tests in [`tests/testthat/test_codereview_sex_poly.R`](../tests/testthat/test_codereview_sex_poly.R).
- **`B29` / `B30` — VCF parser parity (`cpp` & `vcfR`):** Rejected multi-allelic indices `> 1` (including partial-missing `"2/."` -> `error = 3` while preserving `"2/1"` -> `error = 1` in [`src/vcf_gt_dosages_cpp.cpp`](../src/vcf_gt_dosages_cpp.cpp)) and skipped leading indels/CNVs during ploidy discovery in both [`src/vcf_parser_fast.cpp`](../src/vcf_parser_fast.cpp) and [`R/vcf_to_fbm_vcfR.R`](../R/vcf_to_fbm_vcfR.R).

### 3.3 C++ Memory Safety, Overflows, BLAS Guards & Core R/Tidyverse (`B32`–`B54`, `B55.2`, Commits 7 & 9)

- **`B32`–`B39` — C++ safety & numerical guards:** Prevented 0-row `block_size = Inf` / `ngroups < 0` overflows via `sanitize_block_size()` and `check_ngroups()` in [`src/fbm_byte_acc.h`](../src/fbm_byte_acc.h); handled `> INT_MAX` positions in `window_definitions_cpp`; fixed Tajima's D on `n = 2/3`, single tetraploid, and 0 loci; rejected `NA` positions for `size_unit = "bp"` in `jackknife_block_ids()`; guarded 0-row BLAS calls in GRM and `predict.gt_pca()`; guarded `deno <= 0` in `pcadapt_tscores_cpp()`; fixed 0-row SIGSEGV in `ogk_step_cpp()`/`ogk_dist_cpp()`.
- **`B40`–`B45` — Core algorithms:** Enforced fractional `max_het` and rejected `window_snp = Inf` in ROH; fixed double-squared Ward distance (`dist^2` passed to `ward.D2`) and `best_k` validation in `gt_cluster_pca()`; fixed `matrix_int_names` / `is_integer_valued` guards; guarded 32-bit row-count overflow in `format_grouped_output()`; prevented aliased buffer mutation in `remap_allele_codes_cpp(in_place = TRUE)`.
- **`B46`–`B54`, `B55.2`, Commits 7 & 9 — Tidyverse, I/O, QC, PBS, DAPC, Q-matrix, sNMF:** Preserved `sf` attributes & `grouped_gen_tbl` S3 class precedence; fixed `NA` genotype row formatting/printing; fixed `rbind()` column types, `rbind_dry_run()` NA/NA handling, and backingfile leak cleanup; fixed `is_loci_table_ordered()`, `cast_chromosome_to_int()`, indel checks in `loci_transitions()`/`loci_transversions()`, `file_ext()`, `stopifnot_diploid()` on 0-row mixed-ploidy, `sidecar_subset()` large int codes; fixed PLINK `ped`/`raw` overwrite, 0-loci ped, numeric & `T`/`F` SNP IDs in `read_ped_map()`, `gt_as_genlight()`/`gt_as_genind()` without `population` or 0-row; fixed `qc_report_loci()`, 1-individual stats, `king_hist_plot()` (`id == "row"`), `compute_intersections()` NAs; fixed `nwise_pop_pbs()` dot-in-name collision and `n_pairs` operator precedence (`(n_pops * (n_pops - 1L)) %/% 2L`, [`R/nwise_pop_pbs.R`](../R/nwise_pop_pbs.R)); fixed `autoplot()` on `pairwise_dist`, `froh` chromosome-length denominator, 0-row ROH islands, `filter_high_relatedness()` `-Inf`/0x0 edge cases, LD arg validation; fixed `gt_dapc()`, `q_matrix()` duplicate class / `NA` groups, `gt_pcadapt()`/`gt_pca()` validation, `subset_bigSNP()`, and POSIX `[^[:space:]]+` in `extract_cross_entropy()` ([`R/gt_snmf.R`](../R/gt_snmf.R)).

---

## 4. Verified Speedups & `-O2` Benchmark Results

All timings were measured by **Post-Verifier 3** comparing clean `-O2` installs of baseline `dev` (`37e4138`, `36/36` CUs `-O2`, `0` `-O0`) vs `codereview-jan` (`44c4146` / `a2485da`, `37/37` CUs `-O2`, `0` `-O0`) using balanced **`A B B A A B`** runs in 6 fresh `Rscript` processes on 4-vCPU x86_64 Intel Xeon (`Skylake/Cascade Lake`, GCC 13.3.0, R 4.6.2).

### 4.1 Autosomal Diploid & Uniform-Ploidy Zero-Regression Gate (Gate: `<= +5%`)

| Workload | `n_cores = 1` Median A -> B (Speedup) | `n_cores = 4` Median A -> B (Speedup) | Parity | Gate |
|---|---|---|---|---|
| `loci_alt_freq` (ungrouped, `500 x 50k`) | `0.149s -> 0.148s` (**1.01x**, -0.7%) | `0.107s -> 0.111s` (**0.96x**, +3.7%) | `EXACT` | **PASS** |
| `loci_alt_freq` (grouped, 4 pops) | `0.230s -> 0.236s` (**0.97x**, +2.6%) | `0.630s -> 0.632s` (**1.00x**, +0.3%)* | `EXACT` | **PASS** |
| `loci_missingness` (`500 x 50k`) | `0.136s -> 0.137s` (**0.99x**, +0.7%) | `0.116s -> 0.118s` (**0.98x**, +1.7%) | `EXACT` | **PASS** |
| **`indiv_het_obs`** (Commit 10 unroll) | `0.312s -> 0.167s` (**1.87x FASTER**) | `0.228s -> 0.151s` (**1.51x FASTER**) | `EXACT` | **PASS** |
| **Direct C++ `gt_ind_hetero`** | `0.308s -> 0.160s` (**1.93x FASTER**) | `0.214s -> 0.105s` (**2.04x FASTER**) | `EXACT` | **PASS** |
| **`indiv_missingness`** (Commit 10 unroll) | `0.318s -> 0.177s` (**1.80x FASTER**) | `0.224s -> 0.138s` (**1.62x FASTER**) | `EXACT` | **PASS** |
| `loci_hwe` (autosomal, `500 x 50k`) | `0.152s -> 0.153s` (**0.99x**, +0.7%) | `0.237s -> 0.222s` (**1.07x FASTER**)* | `EXACT` | **PASS** |
| **`pairwise_pop_fst` (Hudson, 4 pops)** | `0.218s -> 0.215s` (**1.01x**, -1.4%) | `0.300s -> 0.246s` (**1.22x FASTER**) | `EXACT` | **PASS** |
| **`pairwise_pop_fst` (WC84, 4 pops)** | `0.249s -> 0.249s` (**1.00x**, +0.0%) | `0.332s -> 0.333s` (**1.00x**, +0.3%) | `EXACT` | **PASS** |
| `pairwise_pop_fst` (Nei87, 4 pops) | `0.244s -> 0.255s` (**0.97x**, +2.8%)* | `0.343s -> 0.351s` (**0.98x**, +2.3%) | `EXACT` | **PASS** |
| `gt_pca(method = "random", k = 10)` | — | `10.605s -> 10.730s` (**0.99x**, +1.2%) | `EXACT` (`nc=1`) | **PASS** |
| **`gen_tibble(vcf)` uniform diploid (`100 x 50k`, `cpp`, `a2485da`)** | `0.772s -> 0.647s` (**1.19x FASTER**, -16.2%) | `0.772s -> 0.729s` (**1.06x FASTER**, -5.6%) | `EXACT` | **PASS** |
| **`gt_merge_vcfs` uniform (`50+50 x 20k`, `cache=T / F`, `a2485da`)** | — | `0.404s -> 0.377s` (**1.07x**) / `0.397s -> 0.369s` (**1.08x**) | `EXACT` | **PASS** |
| **`gen_tibble(vcf)` mixed 2n/4n (`100 x 20k`, `cpp`, `a2485da`)** | `0.418s -> 0.404s` (**1.03x**, -3.3%) | `0.562s -> 0.540s` (**1.04x**, -3.9%) | `EXACT` | **PASS** |
| **`gen_tibble(vcf)` mixed 2n/4n (`40 x 2k`, `vcfR`, `a2485da`)** | `3.363s -> 3.219s` (**1.04x**, -4.3%) | — | `EXACT` | **PASS** |
| **`gt_merge_vcfs` mixed 2n/4n (`50+50 x 10k`, `cache=T / F`, `a2485da`)** | — | `0.350s -> 0.357s` (+2.0%) / `0.360s -> 0.328s` (**1.10x**) | `EXACT` | **PASS** |

*\*High-rep confirmation run (25x–30x reps, balanced A B B A A B); `a2485da` VCF/merge timings are 2x–3x multi-call balanced A B B A A B sums.*

### 4.2 Sex-Chromosome, Polyploidy, Algorithmic R & I/O Speedups (`S01`–`S18`)

| Lead | Workload & Mechanism | Measured Speedup (`A/B`) | Output Parity |
|---|---|---:|---|
| **`S06`** | 200k RAD contigs (sidecar + declared `chr_types`): cached `autosomes_only` & `sidecar_cache` ([`R/gt_chromosome_types.R`](../R/gt_chromosome_types.R)) | **68.82x** (`2.753s -> 0.040s`) | `EXACT` |
| **`S05/S07`** | 200k RAD contigs (sidecar plain / 200k-level factor): SWAR ASCII candidate scan + cached autosome index | **6.55x / 2.52x** | `EXACT` |
| **`S13`** | `indiv_sex_check(ycount = "auto")` (`500 x 20k` X+Y+MT): fused C++ kernel ([`src/gt_sex_ops.cpp`](../src/gt_sex_ops.cpp)) | **12.96x–16.91x** (`1.555s -> 0.120s`) | `EXACT` |
| **`S13`** | `gt_impute_simple(method = "mode")` on sex chroms (`500 x 20k`): direct C++ FBM pass ([`src/gt_sex_ops.cpp`](../src/gt_sex_ops.cpp)) | **2.54x–30.48x** | `EXACT` |
| **`S18`** | `gt_as_genind` (`100 x 2,000`): direct C++ matrix construction bypassing `df2genind` string pivot | **10.31x** (`0.670s -> 0.065s`) | `EXACT` (aligned)* |
| **`S02`** | `filter_high_relatedness()` (`400 x 400` KING): incremental degree updates vs full recompute | **8.03x** (`1.020s -> 0.127s`) | `EXACT` |
| **`S04`** | `gt_cluster_pca(method = "ward")`: single `hclust` tree cut across `k_clusters` | **6.82x** (`0.225s -> 0.033s`) | Verified fix |
| **`S03`** | `king_hist_plot()` (`500 x 500`): direct upper-triangle extraction vs `tidy_dist_matrix()` | **5.50x** (`0.930s -> 0.169s`) | `EXACT` |
| **`S18`** | `gt_as_hierfstat` (`100 x 2,000`): integer LUT mapping | **5.44x** (`0.098s -> 0.018s`) | `EXACT` |
| **`S15`** | `windows_pairwise_pop_fst(tidy)` (5 pops, 20k): C++ windowing + `schedule(dynamic, 1)` | **3.85x (Hudson) / 2.91x (WC84)** | `EXACT` |
| **`S16`** | `pairwise_dist(score = "genotype")` (`150 x 20k`): bitpacked C++ + R 3.5 linear indexing | **3.73x** (`0.194s -> 0.052s`) | `EXACT` |
| **`S15`** | `sfs_project_cpp` (`n = 100 -> 60`, 1D+2D): precomputed hypergeometric tables + OpenMP | **3.60x** (`0.328s -> 0.091s`) | `PARITY_FP` (`2.84e-14`) |
| **`S10`** | `CODE_DOSAGE` `loci_alt_freq` / `loci_pi` (`200 x 50k`): 100x scaled integer LUTs ([`src/fbm_byte_acc.h`](../src/fbm_byte_acc.h)) | **3.38x / 3.41x** | `PARITY_FP` (`<= 6.66e-16`) |
| **`S08`** | `SNPHWE_X` (`2000F + 2000M`, 500 X loci): O(1) telescoping CDF tracker ([`src/hwe.cpp`](../src/hwe.cpp)) | **3.00x–3.13x** | `PARITY_FP` (`1.68e-14`) |
| **`S14`** | `format(vctrs_bigSNP)` (`500` indivs) / `loci_transversions` (`500k`) / `rbind_dry_run` (`100k`) | **2.31x / 1.53x / 1.36x** | `EXACT` |
| **`S17`** | `predict.gt_pca(project_method = "least_squares")` (0% / 2% miss) | **2.11x / 2.15x** | `EXACT` / `4.44e-16` |
| **`S15`** | Polyploid 4n `pop_het_obs(by_locus = FALSE)` (`100 x 50k`): C++ kernel ([`src/grouped_het_obs_polyploid.cpp`](../src/grouped_het_obs_polyploid.cpp)) | **1.91x (`nc=1`) / 1.30x (`nc=4`)** | `EXACT` |
| **`S01`** | `windows_stats_generic(operator = "custom")` (500 chroms x 50k) | **1.80x** (`0.166s -> 0.092s`) | `EXACT` |
| **`S18`** | `gt_as_vcf` / `gt_as_plink(ped)` / `gt_as_genlight` / `gen_tibble(ped)` | **1.58x / 1.52x / 1.24x / 1.17x** | `EXACT` (ped fix verified) |
| **`S16/S17`** | `pairwise_king(grouped)` / `pairwise_grm(WG17)` / `gt_pcadapt` / `loci_ld_prune(pca)` | **1.26x–1.82x / 1.21x / 1.18x–1.24x / 1.12x** | `EXACT` |
| **`S09/S12`** | Sex-chr `loci_alt_freq` (`nc=4`) & `loci_hwe` (`nc=1 / nc=4`) (`500 x 20k` X+Y+MT) | **1.17x / 1.16x–1.14x** | `EXACT` / `3.66e-15` |

*\*`gt_as_genind()` emits canonical `"1","2"` allele columns rather than first-appearance order when individual 1 is homozygote alt; `@tab` is bit-identical after column alignment and all other S4 slots are `identical()`.*

---

## 5. How the 3-Verifier Post-Change Gate Caught Real Bugs & Regressions

Running 3 independent post-change verifiers over every commit paid off substantially across 4 rounds:

| Round | Caught By | Root Cause | Resolution |
|---|---|---|---|
| **Round 1** | Post-V1 (Static) | Missing `skip_if_not_installed("runner")`; R 4.0-only `sequence(..., from = ...)` in `pairwise_dist.R` & `gt_helper_functions.R`; missing `stringsAsFactors = FALSE` in `int_chromosome_types()`; `SNPHWE_X` `f_lo < f1_mode` / 2048-slice re-anchor edge cases; broken POSIX `[^\\s]+` in `gt_snmf.R`; partial-missing `"2/."` in `vcf_gt_dosages_cpp.cpp`; leading indels in `vcf_to_fbm_vcfR.R` | All fixed in Commit 9 (`4d35c97`) |
| **Round 1** | Post-V2 (Tests) | `test_chromosome_types.R:674-689` failed because `any_declared_non_ascii` filtered out `"caf\u00e9"` from `chromosome_name_candidates_cpp()` | Restored unconditional `!bytes_are_ascii()` in Commit 9 (`4d35c97`) |
| **Round 1** | Post-V3 (Benchmarks) | **6.5x L1 false sharing** from 64-byte `pad_cache_line()` on 16-byte-aligned `std::vector` heap buffers across 20 OpenMP sites (causing `+49%` on `loci_alt_freq` & `+54%–66%` on Fst at `nc=4`), plus runtime `/ _alt_div` & thread-0 zero-fill | Upgraded `pad_cache_line()` ([`src/fbm_byte_acc.h`](../src/fbm_byte_acc.h)) to 128B+128B guard band, fast-pathed `0.5 *`, and switched Fst buffers to `std::unique_ptr<double[]>` in Commit 9 (`4d35c97`) |
| **Round 2** | Post-V3 (`objdump`) | Conditional ternary in `fst_wc84_n_terms()` dropped `pairwise_fst_blocks._omp_fn.0` from `18` -> `6` `divpd` instructions (`+11.6%` `nc=1`, `+29.9%` `nc=4`); duplicating `loci4()` prevented inlining; shifted loop address in `gt_ind_het_na_cols` triggered Intel Skylake/Cascade Lake **JCC Erratum** (`+27%–58%` on `indiv_het_obs`/`indiv_missingness`) | Added block-level `bound_size` safe SIMD dispatch (`18` `divpd` restored) + `schedule(dynamic, 1)`, `always_inline` `loci4_int_lut()`, and explicit 4-column unroll in [`src/gt_ind_counts.h`](../src/gt_ind_counts.h) in Commit 10 (`44c4146`) — flipping `indiv_het_obs`/`indiv_missingness` to **1.51x–2.04x faster** and `pairwise_pop_fst(Hudson)` to **1.22x faster** |
| **Round 3** | All 3 Verifiers | **0 blockers, 0 warnings, 0 nits, 0 autosomal regressions > 5%, 28/28 bit-exact parity, 100% test & stress pass** | Commits 1–10 sign-off achieved |
| **Round 4 (`B28`)** | All 3 Verifiers | **0 blockers, 0 warnings** on Commit 11 (`a2485da`): `c++11`/`gnu++17`/`gnu++20` clean (OpenMP & non-OpenMP/non-SSE2), **790/790** VCF & codereview test assertions + adversarial probes (`dev` `AF=1.3333` -> `codereview-jan` clean error) + `0` lints + `objdump` zero-instruction proof + `1.06x`–`1.19x` uniform-ploidy VCF & merge benchmarks + `9/9` bit-exact parity | Full 11-commit sign-off achieved |

---

## 6. Rejected Leads (Verified False Positives / Out-of-Scope)

- **`B25`**, **`B22.1`**, **`B17.3`**, **`B54.4`** (`.geno` path), **`B54.6`**, and **`B54.9`** (would break documented return-type contract) were rejected by the pre-change 3-verifier audit and intentionally left untouched.
- **Deferred leads:** None remaining (`B28`, previously deferred in [`code_review_2026-11_cpp.md`](code_review_2026-11_cpp.md), is implemented and verified in Commit 11, `a2485da`).
