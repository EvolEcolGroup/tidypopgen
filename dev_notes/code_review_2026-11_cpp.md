# Code review of the C++ code, November 2026

A review of the whole C++ code of tidypopgen (`src/`, 28 Nov 2026), on
`dev` at `29603e19`. The aim, set by Andrea, was to simplify the code as
much as possible, in particular the separate paths for diploid and polyploid
(or pseudohaploid, and now sex chromosome) data, but only where that costs
nothing on the standard diploid path; every change that unifies paths was
benchmarked on manica01 from 1 to 8 threads, up to the AADR, big data
(SGDP) and RAD-seq examples. Edited and new C++ functions carry doxygen
blocks and inline comments.

## 1. Summary

- **Branch:** `codereview_cpp`, from `dev` `29603e19`, with `dev`
  `e6ab15a9` merged in; merged into `dev` by PR #253 on 29 Nov (merge
  commit `d72ba056`, not squashed, so the hashes below are in the history
  of `dev`).
- **Commits:** 125. 58 were made on three area branches (`cr_cpp_kernels`
  17, `cr_cpp_pairwise` 24 for the pairwise kernels and LD,
  `cr_cpp_readers` 17) and cherry-picked with `-x`, so each commit message
  names its original hash. 23 were made on `codereview_cpp` during the
  review (Andrea's decisions and their verification, speed fixes found by
  the benchmarks, an experiment and its revert, a bug fix, NEWS and
  WORDLIST fixes), 5 are notes, and 37 came after the wrap-up, at Andrea's
  request: 16 for the PCA and its projection, 17 for the ploidy label and
  mixed-ploidy data (made on `cr_cpp_ploidy_label` and cherry-picked), and
  4 for multi-threaded `indiv_het_obs()` and `indiv_missingness()` (made on
  `cr_cpp_indiv_threads`, fast-forwarded). The last two are the merge of
  `dev` (`e6ab15a9`, DESCRIPTION authors) and the version bump to
  1.1.0.9002.
- **Findings not fixed:** 23: 22 minor findings and speed opportunities,
  and B2, left as is by decision. No decision is pending (the one-thread
  cost of `indiv_*` on AADR-DG was accepted for now; section 6).
- **Experiments:** `6342dfaa` (`ld_pack()` without a branch per genotype)
  and `0e0e7537` (word loop of the pairwise row kernels unrolled twice) were
  kept on their benchmarks; `783116ec` (loops of the AVX2 KING kernel
  aligned) was reverted (section 5).
- **Benchmarks:** `dev_notes/benchmarking.md` describes how they were run,
  for future work; the scripts are in `dev_notes/benchmarking/`.

## 2. Verification

| check | where | result |
|---|---|---|
| Output identity, kernels (467 results, 1 and 2 cores; example, simulated mixed-ploidy and HGDP650 data) | laptop, area branch | 60 differ, all approved changes (NaN → NA, warning removed, f2 refusal, het rule) |
| Output identity, pairwise and LD (113 results, 1 and 2 cores; example, simulated and HGDP650 data) | laptop, area branch | all identical |
| Output identity, readers (318 results: example files, HGDP650 .bed, a 20k-locus HGDP subset as VCF plain/bgzip/gzip/phased, GENO/TGENO, merges, writers; 1 and 2 cores) | laptop, area branch | 32 differ, all approved (B1 warning, B6 gzipped files named .vcf now read) |
| Independent verification, kernels (every commit read; 1,665 edge-case results with 1, 2 and 3 cores; 28 test files) | laptop, verifier agent | no bug; 177 results differ, all approved changes; one rule slip (`39778d4b` left `test_show_ploidy.R` failing until `4aa8bc6e`) |
| Independent verification, pairwise and LD (every commit read; 2,661 edge-case results with 1, 2 and 3 cores; `ld_pack` on FBMs of random bytes with three code tables; 21 test files) | laptop, verifier agent | no bug; 184 results differ: the approved changes, and PCA at 2 cores from the automatic choice of the GRM engine (BLAS or Eigen, timed once per session, also on dev); with the engine fixed, 441/441 identical for each engine |
| Independent verification, readers (every commit read; 514 edge-case results with 1 and 2 cores; tiny .bed/GENO/TGENO with n = 1 to 201, files read in two chunks; 18 test files) | laptop, verifier agent | no bug; 28 results differ, all approved changes (B1, B4, B5, B6); one gap: the B1 warning was missing in `gt_merge_vcfs()` and `gt_concat_vcfs()` (fixed in `11c423c0`) |
| Each bug test fails before its fix | throw-away worktrees | yes, for every bug commit (exceptions below) |
| Output digests in every benchmark run | manica01 | identical to dev in every run of every window, except `g_loci_alt_freq` (grouped frequencies of loci with no valid allele in a group: NaN in dev, NA now, as intended) |
| Peak memory, dev vs new (pairwise n = 3,000; per-locus m = 5e6; readers on HGDP data) | laptop | genotypes still read from disk in chunks; pairwise lower (KING 1,156 → 330 MB, allele sharing 709 → 433 MB, IBS equal); readers equal; per-locus equal except ungrouped `loci_missingness()` and `loci_pi()`, +8 bytes per locus, fixed in `d4dfb31b` and `71563db4` (now equal to dev) |
| Independent verification of the commits made after the area verifications (`f7ed1453` to `ab582c06`): every commit read, disassembly of the aligned loops, outputs on example data and HGDP650 | laptop, verifier agent | no bug; the aligned row kernels have the same instructions (only padding); `pw_row_generic` (the fallback without POPCNT) is no longer inlined, at negligible cost |
| `R CMD check --no-manual` (`NOT_CRAN=true`, R 4.6.2) on the built tarball of `ab582c06`: examples, tests, vignettes | laptop | 1 NOTE: the spelling test, for two new words in NEWS, fixed in `69de21a0` (the other words of that diff are on `dev` too) |
| `R CMD check --no-manual` (`NOT_CRAN=true`, R 4.6.2) on the built tarball of `5270d2a9` (the later commits change docs, NEWS and WORDLIST only): examples, tests, vignettes | laptop | 1 NOTE: the spelling test, for 15 words of dev's sex-chromosome docs (the same on `29603e19`), added to the WORDLIST in `72679b23`; the spelling check then flags none |
| Full test suite (within the check of `5270d2a9`) | laptop | `[ FAIL 0 | WARN 0 | SKIP 0 | PASS 6425 ]` (6399 on `ab582c06`) |
| `lintr::lint_package()` on `72679b23`, installed first | laptop | 0 lints |
| `Rcpp::compileAttributes()`, `devtools::document()` on a fresh copy of `72679b23` | laptop | no diff |
| Independent verification of the decision commits (`29a468f0` to `103fd571`): every commit read, each new test fails on the parent and passes on its commit, 636 merges over every order of files and records, the two parsers on the edges of the ploidy window, `loci_pi()` edge cases, deprecation from the global environment in separate R processes | laptop, verifier agent | no regression; its findings fixed in `2a9ed01e` to `5270d2a9`, `7ea8e673` and `103fd571`, or listed in section 6 |
| Commits after the wrap-up (`8d8b4c2e` to `a3088bc6`): a verifier agent per round (4 rounds for the PCA side, 4 for the ploidy side), each new test failing on its parent, outputs of `gt_pca()`/`predict()` with both engines and 1-3 cores (414 results per run), every subsetting and combining path of the genotypes column on 5 kinds of data | laptop, verifier agents | no open problem; each round's findings fixed in the next commits or listed in section 6 |
| Stress test of the ploidy handling: 1,800 random sequences (14,101 operations) on 11 kinds of data against an independent oracle, plus targeted cases; rerun on the merged tip | laptop, stress agent | 5 failures found and fixed (`e934b480`, `8d8b4c2e`, `73cb060e`, `9e292ed7`, `c1797990`); rerun on `3f60b4e0` (1,200 more sequences, raw bytes checked, `gt_impute_xgboost()` and 27 functions compared across storage): the 5 earlier failures resolved; new: the NA-assignment regression (fixed in `370c0df4`), the `rows_upsert()` refusal (message improved in `cbffe703`) and three minor ones (fixed in `cbffe703`, `a3088bc6`) |
| `gt_pca()` timing after the PCA fixes (window 8: HGDP and AADR-DG, 1 and 4 threads, against `ef0e99b6`) | manica01 | 0.904-1.002, identical scores |
| Subsetting diploid data after the ploidy fixes (`[`, `filter()`, `slice()`, `vec_slice()`, `group_map()`, `group_split()`, 1,000 single-row subsets; 1,000 and 17,000 individuals; 10 runs per build, against `ef0e99b6`) | manica01, one P-core | within 1.5% (`filter()` 5% faster) |
| `R CMD check --no-manual` on the merged tip (`3f60b4e0`) | manica01 | examples and vignettes OK; tests failed only in the ADMIXTURE tests (ADMIXTURE not installed there) |
| Full test suite on `a3088bc6`, installed build | laptop | 6,609 expectations, 0 failures, 0 skips |
| Independent verification of `84f64de8`, `b3987a90`, `9bc3440a` (parallel `indiv_*`): the C++ read in full, 11,920 results per run against `a3088bc6` (diploid, chrX, tetraploid, mixed 2/4, pseudohaploid; tibble, vector, grouped, positional calls; `block_size` 1 to `Inf`; subsets; `n_cores` 1-8 with and without `OMP_NUM_THREADS`; a build without OpenMP), interrupts, each new test failing on its parent | laptop, verifier agent | identical except the intended error without loci; its notes fixed in `daeffbe3` (docs, comment) or listed in section 4 (tidypopgl) |
| Reference counts of the main functions' results (`loci_alt_freq()` and its counts, `loci_maf()`, `loci_pi()`, `loci_missingness()`, `loci_hwe()`, `indiv_*`, grouped frequencies; diploid, mixed 2/4, pseudohaploid) against `ef0e99b6`, after `a16cddfa`; memory of `loci_maf()` (`diag_maf.R`) | laptop (agent); manica01 | no result holds more references than on `ef0e99b6`; `loci_maf()` on SGDP allocates 339 MB per call, as `dev` (498 MB before `a16cddfa`) |
| Full test suite on the final code (`a16cddfa`; the later commits change only DESCRIPTION and notes), installed build | laptop | 6,621 expectations, 0 failures, 0 skips |
| Final regression window against `dev` (`window_final.sh`, `370c0df4`: per-locus on HGDP, AADR-DG and SGDP, pairwise, grouped, `predict()`, `rbind()`, `gt_pca()` on AADR-DG, readers; 1 and 4 threads) | manica01 | within noise or faster, outputs identical (grouped: the intended NaN → NA), except `loci_maf()` on SGDP (1.11 and 1.24), fixed in `a16cddfa` |
| Last window against `dev` (`window_tip.sh`, `a16cddfa`: per-locus suites on HGDP, AADR-DG and SGDP; `indiv_*` with `n_cores`; 1 and 4 threads) | manica01 | per-locus 0.97-1.03 (`loci_maf()` on SGDP 0.98 and 0.99); `indiv_*` with 4 threads 0.27-0.29 (HGDP, AADR-DG) and 0.35-0.70 (SGDP); with 1 thread 0.73-0.99, except AADR-DG (1.02 and 1.08: section 6) |
| GitHub CI on the head of PR #253 (`fc1ec812`): R CMD check on macOS, Windows and Ubuntu (R devel, release, oldrel-1), no-suggests, lint, coverage, pkgdown | GitHub | all pass; codecov's patch target not reached (informational) |
| AddressSanitizer + UBSAN (CRAN's gcc-ASAN flags: `-fsanitize=address,undefined,bounds-strict`, GCC 13.3, libasan preloaded into R): the full test suite on `fc1ec812` | laptop | 6,621 expectations, 0 failures; no ASAN error, no UBSAN runtime error; leak reports only from child processes (`sed`, `tr`, python) and fontconfig (loaded by systemfonts/ragg for plots), none from tidypopgen |
| rhub: valgrind, gcc-ASAN, clang-ASAN, clang-UBSAN, macOS ASAN+UBSAN (`ae7312f0`, same code) | GitHub | the three Linux sanitizer containers failed while installing dependencies (ape: `libRlapack.so` missing; terra: GDAL link), before tidypopgen was built. macOS ASAN+UBSAN (R-devel, clang): Status OK, 5,702 test passes, no sanitizer report. valgrind (R-devel): Status OK, 5,702 test passes, no error and no leak in tidypopgen's code; the job is marked failed by errors elsewhere: an invalid 8-byte write in LEA's `R_sNMF` (`gt_snmf()` examples and tests; known, handover backlog), R's own regex and printf code, fontconfig and pango (plots), udunits2 (units), and the thread pool of libgomp (TLS of its threads, possibly lost) |
| Compile warnings with `-Wall -pedantic` (GCC 13.3) | laptop | none from `src/` (only `-Wignored-attributes` inside the RcppEigen headers, as on `dev`) |

Commits without a failing test: refactors and speed changes (identical
outputs, checked as above), documentation, and `c3f25306` (FBMByteAcc NA
index: the old code also stopped, with a worse message).

## 3. How the review was done

- Three read-only review agents split the C++ code by area: the per-locus
  and per-individual kernels (`fbm_byte_acc.h` and its users), the pairwise
  kernels and LD, and the readers, writers and loci metadata.
- Andrea approved the behaviour changes and the scope ("also speed-ups":
  dropping the R block loops of KING, IBS and allele sharing, and one
  dispatch per call for LD r^2).
- One fix agent per area committed the fixes on its own branch, one commit
  per fix, with the identity checks above; one verifier agent per area then
  checked every commit, the failing tests and further edge cases.
- Benchmarks on manica01 (i9-13900, P-cores), dev against each area branch
  and then the combined branch, at 1, 2, 4 and 8 threads (the later
  windows at 1 and 4), balanced A B B A A B runs, with the output digests
  compared (`dev_notes/benchmarking.md`; every phase in
  `dev_notes/benchmarking/results_2026-11/`). Where a build was slower
  with the same code, instruction counts (laptop) and per-process hardware
  counters (manica01) found the cause before any code was changed: the
  single-group callbacks of the per-locus kernels, the closing branch of
  the IBS loop, and split loads in KING.
- Andrea then took the five open decisions (section 6); a fix agent
  implemented them and a verifier agent checked each commit, and its
  findings were fixed or listed in section 6. R CMD check, the full test
  suite and lint were run on the final tip.

## 4. Changes in behaviour to check before merging

- `loci_alt_freq()`, `loci_maf()`: loci without valid alleles are `NA`
  (were `NaN`), for a single individual, polyploids and grouped data.
- Heterozygotes are counted only for integer dosages strictly between 0 and
  the ploidy, for every ploidy (polyploid kernels counted non-integer codes).
- `gt_extract_f2()` and `gt_to_aftable()` refuse data other than diploid and
  pseudohaploid (they gave halved or negative frequencies).
- `loci_alt_freq()` and `loci_maf()` no longer warn on polyploid data.
- `windows_indiv_roh()` and the deprecated `gt_roh_window()` refuse
  polyploid and pseudohaploid data (`1b0acb22` extends the approved change to
  `gt_roh_window()`; it can be reverted on its own).
- `gt_copy_fbm()` (behind `rbind()` and `gt_update_backingfile()`) stops on
  a missing value in its swap flags (it copied without swapping).
- The pairwise kernels give "There are no loci (colInd is empty)" on zero
  loci, instead of an error from bigparallelr.
- `block.size` / `block_size` of `snp_king()`, `snp_ibs()`,
  `snp_allele_sharing()`, `pairwise_king()`, `pairwise_ibs()`,
  `pairwise_allele_sharing()`, `pairwise_dist()` and `pairwise_grm()` are
  no longer used, and are soft-deprecated ("1.2.0"; `29a468f0`,
  `5270d2a9`).
- `loci_pi()` of a single individual, alone or as a group of one, is
  computed from its allele counts (NA below 2 valid allele copies; a
  diploid gives 1 at heterozygous loci and 0 at homozygous ones); alone it
  was NA (`d6c4916f`).
- Both VCF parsers look for the ploidy of an individual whose first
  genotype is uninformative in the next 10,000 variants (the cpp parser
  looked in 1,000, the vcfR parser in the whole file; `8a819cc8`).
- `gt_merge_vcfs()` with `ref_mismatch = "drop"` keeps nothing at a
  position where any locus has a REF differing from a site there, whatever
  the order of the files (`b879750f`). Two consequences beyond the case
  reviewed: with `alt_mismatch = "drop"`, a file with several records at
  the position no longer keeps a site in some orders; and records of one
  file with different REF bases at a position count as a REF mismatch (an
  error with `"error"`, dropped with `"drop"`), where they were kept as
  separate sites. With the default `ref_mismatch = "error"`, such merges
  now stop where they merged silently. Loci with a missing REF allele are
  the exception, documented (`2a9ed01e`).
- `gen_tibble()`, `gt_merge_vcfs()` and `gt_concat_vcfs()` warn when they
  set the ploidy of individuals to 2 because their only genotypes were
  haploid on sex chromosomes or mtDNA.
- A gzipped VCF is read whatever its name (it was read as text unless named
  `.gz`).
- A VCF line with a trailing tab or more genotype fields than samples is an
  error (the first line gave a confusing count error, later lines were read
  ignoring the extra fields).
- The error for unreadable genotypes describes the first bad line of the VCF
  (it described the worst one of its chunk).

- After the wrap-up (section 5): `predict()` refuses new data that are
  not diploid or pseudohaploid; `gt_pca(engine = "auto")` is chosen from
  R's BLAS library, and results no longer depend on `n_cores` (internal
  engine with `n_cores = 1`: up to ~4e-6 different from before); a missing
  alternate allele no longer stops `predict()` / `gt_dapc(data = )`.
- The ploidy label follows every subset and assignment; diploid subsets of
  mixed-ploidy data are accepted by the diploid-only functions (after
  `gt_update_backingfile()` for those that need a diploid `code256`);
  pseudohaploid genotypes cannot be cast into non-pseudohaploid genotypes
  (`rows_update()`, `x[i, ] <- y`, `rows_append(diploids,
  pseudohaploids)` now error); grouped frequencies of polyploid and mixed
  data are computed; `rbind()` translates genotypes between `code256`
  tables and drops imputed values (they become missing); `indiv_ploidy()`
  is NA for NA rows.
- `indiv_het_obs()` and `indiv_missingness()` take `n_cores` (default
  `bigstatsr::nb_cores()`, as the per-locus functions; they always used one
  core) and give "There are no loci." without loci. The `block_size` of
  `indiv_missingness()` now only sets how often interrupts are checked
  (rounded down to a multiple of 4 loci per thread).
- tidypopgl: `indiv_missingness()` of a gl_tbl reaches tidypopgl's
  `indiv_missingness.vctrs_gen_like()` through tidypopgen's `tbl_df`
  method, which now passes `n_cores = bigstatsr::nb_cores()`, so it runs on
  all cores, against tidypopgl's rule of one core by default (results are
  unchanged, and on CRAN `nb_cores()` is 1). tidypopgl already has its own
  `loci_missingness.gl_tbl()` for the same reason; an
  `indiv_missingness.gl_tbl()` there would restore its default.

## 5. Fixes by area

### Per-locus and per-individual kernels

- [ ] `f19d5e72` · `loci_alt_freq()`, `loci_maf()` — NaN instead of NA for loci without valid alleles; the R branches for one individual are dropped *[bug, approved]*
- [ ] `4f0a4c38` · `is_het_dosage()`, het kernels — polyploid kernels counted non-integer dosages as heterozygous *[bug, approved]*
- [ ] `b3db832c` · `allele_weights()` — two conventions for the allele weights of each individual *[unify]*
- [ ] `07e9eb17` · `gt_extract_f2()`, `gt_to_aftable()` — halved frequencies on haploids, negative on tetraploids: now refused *[bug, approved]*
- [ ] `7518b2e4` · `class_ids()`, `same_value()` — four loops assigning individuals to lookup tables *[unify]*
- [ ] `ed21a500` · `gt_ind_hetero()` — diploid and polyploid exports merged; unreachable pseudohaploid R branches removed *[unify]*
- [ ] `88e537b7` · `gt_grouped_pi()`, `pi_from_counts()` — four pi kernels merged *[unify]*
- [ ] `f79db5f0` · `grouped_alt_freq_cpp()` — three allele frequency kernels merged *[unify]*
- [ ] `39778d4b` · `loci_alt_freq()` — hand-computed mixed-ploidy test; the "needs a unit test" warning removed *[test, user-visible]*
- [ ] `bcbbdf2b` · `grouped_missingness_cpp()` — `missingness_cpp()` merged in *[unify]*
- [ ] `2a117ce9` · population statistics and Fst kernels — duplicated block loop shared (`block_sums()`, `build_luts()`, `check_group_ids()`) *[unify, hot path: population statistics +0.2-1.7% and Fst equal or 1-4% faster than the commit before it, HGDP and AADR-DG, 1-8 threads: within noise]*
- [ ] `242323ae` · `hwe_on_matrix()`, `SNPHWE2_R()` — dead code removed *[cleanup]*
- [ ] `c3f25306` · `FBMByteAcc` — NA index converted before the bounds check *[robustness]*
- [ ] `66713916` · kernels — doxygen blocks with references *[docs]*
- [ ] `4aa8bc6e` · `test_show_ploidy.R` — still expected the removed warning *[test]*

### Pairwise kernels, LD, PCA projection and ROH

- [ ] `1b2edcd8` · `windows_indiv_roh()` — spurious runs on polyploid and pseudohaploid data: now refused *[bug, approved]*
- [ ] `1b0acb22` · `gt_roh_window()` — same *[bug, extension of the approved change]*
- [ ] `d3370622` · ROH test — window too large for the fixture *[test]*
- [ ] `e5db2690` · `pw_bitpacked_counts()` — one OpenMP team per chunk with interrupt checks; stops above 2^31-1 and at 0 loci *[robustness]*
- [ ] `abfff7b1` · `snp_king()`, `pairwise_king()` — R block loop, three n x n FBMs and a transpose: one pass, kinship in C++ *[speed: 3-32% faster than dev (HGDP 3-30%, AADR-DG 8-32%, SGDP 11-17%, RAD 5%), 1-8 threads; peak memory 1,156 → 330 MB at n = 3,000]*
- [ ] `1860452e` · `snp_ibs()`, `pairwise_ibs()` — R block loop: one pass *[speed: with `0e0e7537`, 6-13% faster than dev on HGDP and AADR-DG; before it, equal on SGDP and RAD but 2-18% slower on HGDP and AADR-DG from code placement only (windows 1 and 3)]*
- [ ] `f36bb12e` · allele sharing, WG17 inbreeding, distances — R block loop and FBMs: one pass *[speed: 1-12% faster than dev (AADR-DG 2-12%, HGDP 1-7%), 1-8 threads; peak memory 709 → 433 MB at n = 3,000]*
- [ ] `c96ff3ee` · `loci_ld_clump()`, `loci_ld_prune()` — r^2 called through a function pointer per pair: loops compiled for POPCNT, r^2 inlined *[speed: 2-3% faster on its own; with `6342dfaa`, clump 1.5-1.8x and prune 1.4-2.3x faster than dev]*
- [ ] `77cb12ed` · `pw_scatter<Stat>()`, `pw_row_end()` — duplicated triangle scatter *[unify]*
- [ ] `b3dc5fa5` · `fbm_geno_codes.h` — index checks and genotype tables repeated in five files *[unify]*
- [ ] `c325cafd` · `popcount.h` — popcount setup copied into the LD file *[unify]*
- [ ] `c9b77187` · `pw_add<Stat>()` — `PwAdd` class replaced by a function template *[cleanup]*
- [ ] `0c674f01` · `gt_write_fbm_from_dfs()` — second dosage check dropped (already checked per individual) *[speed]*
- [ ] `23eff8f8` · `pca_project_cpp()` — least squares tested per genotype: now per locus *[speed]*
- [ ] `8db8ef4b` · `write_to_FBM()` — unused and unsafe: removed *[cleanup]*
- [ ] `c2f7ab19` · `ld_clump_cpp()` — `ordInd`/`rankInd` not checked *[robustness]*
- [ ] `5998c465` · `gt_copy_fbm()` — NA in `swap` taken as FALSE *[bug]*
- [ ] `11e605d3` · GRM and LD functions — doxygen blocks *[docs]*
- [ ] `6342dfaa` · `ld_pack()` — experiment: genotypes packed through a table, no branch per genotype *[speed: kept: alone, clump 1.6-1.8x and prune 1.5-2.3x faster (HGDP 1-8 threads, AADR-DG 1 thread), same results]*

### Readers, writers and loci metadata

- [ ] `69f5b160` · `gen_tibble()` (cpp and vcfR parsers) — ploidy silently set to 2 when the only calls are haploid on X/Y/Z/W/MT: now a warning (ploidy kept at 2) *[bug, approved]*
- [ ] `363eef27` · VCF parser — an unphased chunk reported its worst error, not its first: re-scanned on the error path only *[bug]*
- [ ] `da7540aa` · `LineReader` — gzip recognised only from the `.gz` extension: now from the first bytes *[bug]*
- [ ] `35e9facc` · `gt_write_text.cpp`, `read_bed.cpp` — no checks of `n_cat`, the table size and the row/column bounds (division by zero, out-of-bounds reads); empty .bed guarded *[bug]*
- [ ] `a0245c54` · VCF parser — a trailing tab or extra genotype fields gave a confusing count error, or were ignored: now an error, with one compare per line *[bug, hot path: VCF readers within 1% of dev (SGDP 20.8M loci, RAD, phased VCF, merge of 10 VCFs; 1 and 4 threads), identical files]*
- [ ] `8e7f47da` · `gt_merge_vcfs()` — documents that duplicate positions are grouped only when adjacent *[docs]*
- [ ] `a58d1055` · `packed2bit.h` — the .bed and GENO readers duplicated their decode and chunk loops *[unify, hot path: `.bed` (HGDP) and GENO (Human Origins) readers within 1.5% of dev at 1 and 4 threads, identical files]*
- [ ] `5d689b10` · `vcf_merge_genotypes()`, `bk_merge_genotypes()` — duplicated checks of the merge targets *[unify]*
- [ ] `a745e294` · `vcf_to_bk()` — the name rule of loci without ID written three times, appending a SNP twice *[unify]*
- [ ] `cbd47886` · `first_genotype()` — the FORMAT prologue of the unphased and phased parsers duplicated *[unify, hot path: VCF readers within 1% of dev (SGDP 20.8M loci, RAD, phased VCF, merge of 10 VCFs; 1 and 4 threads), identical files]*
- [ ] `871c383c` · readers — small helpers written twice (`append_int`, `TempFileWriter`, chromosome prefixes) *[unify]*
- [ ] `739483d1` · `SidecarCursor` — repeated seek-and-scan logic of the sidecar readers *[unify]*
- [ ] `1796b9a8` · `LineReader` — `VcfLineReader` also serves the .ped reader: renamed *[cleanup]*
- [ ] `5467dad4` · `shared_helpers.h` — three copies of the hash mix and two of the allele strings *[unify]*
- [ ] `7a4c21d9` · readers — doxygen blocks, comments, indentation *[docs]*
- [ ] `11c423c0` · `gt_merge_vcfs()`, `gt_concat_vcfs()` — the hemizygous ploidy warning of `69f5b160` was missing (found by the readers verifier); concatenation warns only when no file gives the ploidy *[bug, approved change]*
- [ ] `ab582c06` · readers — doxygen blocks for `split_line`, `SnpMeta`, `ParsedLines`, `alleles_to_r` *[docs]*

### Pairwise follow-ups (after the benchmarks and the verifier)

- [ ] `fa27e88c` · `pw_row_generic()`, `pw_row_popcnt()` — `pairwise_ibs()` 9-18% slower on manica01 with byte-identical instructions (its loop moved within a cache line): loops aligned to 64 bytes with GCC *[speed: no effect on manica01, where the loop already started a line: IBS still 7-12% slower than dev at one thread (window 3); see `0e0e7537`]*
- [ ] `0e0e7537` · `pw_row_body()` — experiment: aligned at a line start, the 66-byte IBS loop's closing compare and branch straddled the next line (no macro-fusion on the i9-13900; a JCC-erratum crossing on Skylake-family cores), and IBS stayed 7-12% slower than `dev` at one thread (window 3); the word loop is unrolled twice, which puts the closing branch of every hot word loop inside a 32-byte window (checked with `dev_notes/benchmarking/loop_layout.py`) *[speed: kept: against dev, IBS 6-13% faster (HGDP 6-7%, AADR-DG 9-13%; it was 7-12% slower at one thread with the loops only aligned), allele sharing 2-10%, KING without AVX2 6-17% and PCA 2-3% faster, IBS with frequencies equal (1 and 4 threads, window 5), same results]*
- [ ] `783116ec` · `pw_row_king_avx2()` — experiment: loops of the AVX2 KING kernel aligned, on the premise that KING's swings between builds came from its loop placement *[speed]*. Reverted in `21533696`: the swings came from split loads (next entry); with the buffer aligned, the loop alignment makes no difference.
- [ ] `0f1c3a42` · `pw_bitpacked_counts()` — the planes buffer (a `std::vector`, 16-byte aligned) fell anywhere, so 11-32% of the 32-byte loads of the AVX2 KING kernel straddled two cache lines, by build and number of threads (`perf`: `mem_inst_retired.split_loads`): single-threaded KING took 83-102 s on AADR-DG and 3.46-4.21 s on HGDP for the same code. The buffer now starts on a 64-byte boundary (`pw_align64()`); no load is split *[speed: against dev (window 7), KING 7% faster at one thread and 26% faster at four, on HGDP and on AADR-DG (89.7 → 83.4 s and 28.5 → 21.0 s); IBS 5% faster; same results]*
- [ ] `dab9ee47` · `CutBySize()`, `seq2()` — dead after the single passes: removed, with their COPYRIGHTS entry *[cleanup]*
- [ ] `2cab67fd` · `pairwise_grm()` — `block_size` documented as unused *[docs]*
- [ ] `f6ffdc3b` · pairwise tests — no test crossed a 4,096-locus chunk any more *[test]*
- [ ] `55ea5180` · `NEWS.md` — `block_size` as a user-visible change, shorter entries *[docs]*

### Other

- [ ] `f7ed1453` · `NEWS.md` — two "Internal changes" subsections after the cherry-picks *[docs]*
- [ ] `d4dfb31b` · `loci_missingness()` (ungrouped) — an extra copy of the result (8 bytes per locus) since the merge into `grouped_missingness_cpp()`: integer counts filled directly *[memory]*
- [ ] `71563db4` · `loci_pi()` (ungrouped) — an extra copy of the result since the merge into `gt_grouped_pi()`: the matrix is returned directly *[memory]*
- [ ] `69de21a0` · `inst/WORDLIST` — two new words of NEWS made the spelling test differ *[docs]*
- [ ] `72679b23` · `inst/WORDLIST` — 15 words of dev's sex-chromosome docs (author names, XY/ZW, hemizygous, ...) made the spelling test give a NOTE, also on dev *[docs]*
- [ ] `34f56a85` · `NEWS.md` — the `snp_*()` functions take `block.size` *[docs]*
- [ ] `d618885d` · `gt_to_aftable()`, `gt_extract_f2()` — "'dimnames' applied to non-array" with a single group (on `dev` too; found by the kernels verifier) *[bug]*

### Single-group speed of the unified per-locus kernels (after window 2)

Window 2 showed `loci_alt_freq()` 6-11% slower than `dev` at 1-2 threads on
SGDP and RAD (many loci, few individuals). Instruction counts on 50 x 5M
loci (laptop, `perf stat -e instructions:u`) found 4-12% more instructions
per call in `loci_alt_freq()` (with and without counts), `loci_maf()`,
`loci_pi()` and `loci_missingness()`. These kernels treat ungrouped data as
one group, and their callback at each locus looped over a run-time number
of groups (and, for the frequencies, tested `as_counts`). After the three
commits below, all five are within 1% of `dev`'s instructions or up to 4%
below, with identical outputs. They are performance fixes, so they have no
new test. Desktop timings: on manica01 (window 4, 1 and 4 threads, against dev), `loci_missingness()` 1.00 on SGDP and RAD (1.3-1.5x slower before), `loci_pi()` 0.97-1.00, `loci_alt_freq()` and `loci_maf()` 1.00-1.03 on SGDP and RAD (1.05-1.11 before), every per-locus function within noise on HGDP and AADR-DG, and the grouped suite on HGDP within 3%.

- [ ] `9c936e3e` · `grouped_alt_freq_cpp()` — the layout of the output tested at every locus: one callback per layout *[speed]*
- [ ] `db6ff3c2` · `alt_valid_counts()` (`fbm_byte_acc.h`) — a loop over the groups at every locus for ungrouped data: single-group path with the constant g = 0 (alt freq, maf, pi, and the other users of the engine) *[speed]*
- [ ] `41337fe9` · `grouped_missingness_cpp()` — the loop bound reloaded after every store of the integer counts (int aliasing): single-group path *[speed]*

### Maintainer's decisions (28 Nov, see section 6)

- [ ] `29a468f0` · `pairwise_*()`, `snp_king()`, `snp_ibs()`, `snp_allele_sharing()` — unused `block_size` / `block.size` soft-deprecated *[API]*
- [ ] `d6c4916f` · `loci_pi()` — pi of a single individual depended on grouping (NA alone, a value as a group of one): from allele counts in every case *[behaviour]*
- [ ] `8a819cc8` · `gen_tibble()` VCF parsers — ploidy searched in 1,000 variants (cpp) or the whole file (vcfR): 10,000 in both *[behaviour]*
- [ ] `b879750f` · `gt_merge_vcfs()` — REF mismatches with `ref_mismatch = "drop"` depended on the order of the files: compared with every site at the position *[bug]*
- [ ] `ddfdfdb9` · `test_gt_merge_vcfs.R` — the test of `b879750f` passed on the old code with the default intersection of sites: uses their union *[test]*
- [ ] `2a9ed01e` · `gt_merge_vcfs()` docs — a locus with a missing REF allele ("." or "0", not allowed in VCF) can still make the merge depend on the order of the files (`match_locus()` fills the missing REF of a site without comparing it with the other sites at the position; old behaviour, left by decision): documented as the exception *[docs]*
- [ ] `3b05f95a` · `NEWS.md` — the other behaviour changes of `b879750f` (the default `"error"` now stops on REF mismatches between records at a position, also within one file; `alt_mismatch = "drop"` with several records of a file at a position keeps nothing) *[docs]*
- [ ] `6a62c7c6` · `gt_merge_vcfs()` — a REF mismatch within one file was reported as "differ between files ... first in file_one.vcf; G/T in file_one.vcf": now described as within that file *[message]*
- [ ] `5270d2a9` · `pairwise_dist()` on a gen_tibble — `block_size` passed through the dots gave no deprecation message in a user's session: the gen_tibble method has its own deprecated argument (no test can tell a direct call from an indirect one under testthat; checked with Rscript) *[API]*
- [ ] `7ea8e673` · `gt_merge_vcfs()` docs — `2a9ed01e` explained the missing-REF exception the wrong way round (the locus with a missing REF leaves its site's REF missing; a later locus fills it in without being compared with the other sites), and left a roxygen line of 100 characters *[docs]*
- [ ] `103fd571` · `NEWS.md` — the merge example of `3b05f95a` holds with `alt_mismatch = "drop"` (with `"split"` one or two sites were kept) *[docs]*

### After the wrap-up: PCA and projection (28-29 Nov, see section 6)

On manica01 (window 8, against `ef0e99b6`, 1 and 4 threads), `gt_pca()`
on HGDP takes 0.994 and 0.904 of the time, on AADR-DG 1.002 and 0.982, with
identical scores. Each commit was checked by a verifier agent (outputs of
`gt_pca()` and `predict()` with both engines, 1-3 cores, identical apart
from the intended changes).

- [ ] `8d8b4c2e` · `predict.gt_pca()` — new data were not checked for ploidy: polyploid, haploid and mixed data were projected with the diploid standardisation; now refused like `gt_pca()` *[bug]*
- [ ] `02bb4988` · `pca_project_cpp()` — only NA was missing (any other decoded value was used): the rule of the GRM and the pairwise kernels (only 0, 1, 2 valid), identical results for valid data *[consistency]*
- [ ] `1cc9f8ca` · `gt_pca(engine = "auto")` — timed once per session, so its choice and the last digits could change between sessions: chosen from R's BLAS library *[reproducibility]*
- [ ] `d1c4b559` · `grm_loadings_cpp()` — `ncores` ignored: tasks of 256 loci in parallel, Eigen in double, identical results whatever the cores and engine *[speed]*
- [ ] `f33d368e` · internal GRM engine, projection — with `n_cores = 1` Eigen ran threads of its own, so results differed from `n_cores >= 2` (up to ~4e-6): one thread inside our OpenMP regions *[bug]*
- [ ] `45556f0e` · `src/Makevars*` — another package's `Eigen::setNbThreads()` could undo `f33d368e` (shared symbol): `-DEIGEN_DONT_PARALLELIZE`, with `#error` guards *[robustness]*
- [ ] `e551f3bd` · `grm_loadings_cpp()` — each thread allocated its buffers even without a task (+990 MB at 128 threads): threads capped at the tasks, buffers allocated before the region *[memory]*
- [ ] `3bc0a164` · PCA kernels — `n_cores` passed to OpenMP unchecked: at least one thread *[robustness]*
- [ ] `b92d4739` · `blas_is_optimised()` — matched anywhere in the path (`/home/mklein/...` counted as MKL): file name and folder *[robustness]*
- [ ] `aa6c0d60` · `pca_match_loci()` — an NA allele made `predict()` and `gt_dapc(data = )` fail ("missing value where TRUE/FALSE needed") *[bug]*
- [ ] `b10c6f59` · `test_gt_pca.R` — the projection half of a test could not fail on the old code; the new tests that need no extra cores now run on CRAN *[test]*
- [ ] `e116c597` · NEWS, `gt_pca.md` — wording of the ploidy check and of `n_cores = 1`; the engine of `predict()` *[docs]*
- [ ] `adcd9c09` · `blas_is_optimised()` — `b92d4739` stopped recognising macOS Accelerate/vecLib: framework folders anywhere in the path *[robustness]*
- [ ] `ad47b433` · `pca_match_loci()` — `aa6c0d60` refused a missing alternate allele (a locus monomorphic in the new data or the reference): compatible when the reference alleles agree; errors name the alleles *[behaviour]*
- [ ] `35718f3c` · `grm_loadings_cpp()` — buffers for every requested thread in builds without OpenMP: one set *[memory]*
- [ ] `1c430fee` · PCA kernels — unused-variable warnings in builds without OpenMP (CRAN macOS) *[build]*

### After the wrap-up: ploidy label and mixed-ploidy data (28-29 Nov, see section 6)

Made on the side branch `cr_cpp_ploidy_label` and cherry-picked with `-x`.
Checked by a verifier agent after each round and by a stress test (1,800
random sequences of up to 15 operations, 14,101 operations, on 11 kinds of
data, against an independent oracle; then rerun on the merged tip). On
manica01, subsetting diploid data (`[`, `filter()`, `slice()`,
`vec_slice()`, `group_map()`, `group_split()`, 1,000 single-row subsets;
1,000 and 17,000 individuals) costs within 1.5% of `ef0e99b6` (`filter()`
5% faster).

- [ ] `3271df4c` · `vec_restore.vctrs_bigSNP()` — the ploidy label was refreshed only by `filter()`: on every subset of individuals; combines of columns with different labels *[behaviour]*
- [ ] `9d6cfb1a` · `loci_alt_freq()`, `loci_maf()` (grouped) — refused polyploid and mixed data: through `grouped_alt_freq_cpp()` *[feature]*
- [ ] `437fa096` · `rbind()` — copied raw bytes between different `code256` tables (missing genotypes became dosage 3): translated, an error for values that cannot be stored *[bug]*
- [ ] `98e1f724` · vctrs methods — combines (`rows_append()`, base `rbind()`, `unsplit()`) failed after `3271df4c`, and assignment left stale labels: casts allowed, label refreshed after assignment *[behaviour]*
- [ ] `558910fc` · `gt_update_backingfile()`, `gt_as_plink()`, imputation — diploid subsets of mixed data kept the polyploid `code256`: stored as `CODE_012`; clear errors elsewhere *[behaviour]*
- [ ] `9e604437` · `code256_translation_lut()` — missing genotypes kept the old missing byte (5) in the diploid code, read as heterozygotes by `gt_impute_xgboost()`: always the new missing byte *[bug]*
- [ ] `c1797990` · `rbind()` — imputed values became observed calls (or the merged data could never be imputed again): imputed values become missing, plain `CODE_012` *[behaviour]*
- [ ] `a3e0a49c` · `rbind()` — imputed dosages (`CODE_DOSAGE`) not mirrored at swapped loci: swap table built from each code *[bug]*
- [ ] `5e8a4fbe` · test of `a3e0a49c` — indentation *[lint]*
- [ ] `e934b480` · vctrs casts — pseudohaploids assigned into non-pseudohaploid genotypes got label 0 and wrong frequencies (up to 2): refused with an error naming the safe ways *[bug]*
- [ ] `73cb060e` · `grm_plink()`, `gt_as_plink()` — misleading "dosages" error for diploids of mixed data: clear error pointing to `gt_update_backingfile()`; ped/raw no longer blocked *[message]*
- [ ] `9e292ed7` · `indiv_ploidy()` and others — NA rows gave the label's ploidy (now NA); test of the `gt_pseudohaploid()` reset; FBM unmapped before removing incomplete files *[bug]*
- [ ] `3f60b4e0` · `vec_restore.vctrs_bigSNP()` — subsetting diploid data was up to 2x slower after `3271df4c`: no check for single-ploidy FBMs (`fbm_ploidy_single`), no `vec_data()` dispatch *[speed]*
- [ ] `370c0df4` · `.gt_assigned_ploidy()` — assigning NA to single-ploidy genotypes left a stale label 0 after `3f60b4e0` *[bug]*
- [ ] `cbffe703` · vctrs casts — an empty pseudohaploid table (no rows, or only NA rows) was refused although it adds no pseudohaploid; the error now also suggests another order of steps (e.g. `rows_upsert()` of pseudohaploid data into pseudohaploid data, refused when the update replaces the last pseudohaploid: `rows_insert()` before `rows_update()`) *[behaviour]*
- [ ] `a3088bc6` · `gt_impute_simple()`, `gt_impute_xgboost()`, `gt_update_backingfile()` — polyploid data refused with a message about `code256`, not ploidy; an empty gen_tibble gave a low-level mapping error *[message]*
- [ ] `a16cddfa` · `indiv_ploidy()` — `vctrs::vec_data()` inside the replacement index of `9e292ed7` kept the caller's frame alive, so `loci_alt_freq()`, `loci_maf()` and `loci_pi()` held their results with two references and copied them on the next modification (`loci_maf()` 11-24% slower on SGDP, one extra copy of 158 MB): rows read with `unclass()`; a sweep of the main functions' results on diploid, mixed and pseudohaploid data found no other reference added since `ef0e99b6` (no portable test) *[speed]*

### After the wrap-up: per-individual statistics (29 Nov)

Made on the side branch `cr_cpp_indiv_threads` (from `a3088bc6`) and
fast-forwarded; checked by a verifier agent (11,920 results per run
identical to `a3088bc6`, over 5 kinds of data, every way of calling,
`block_size` 1 to `Inf`, subsets, `n_cores` 1-8, a build without OpenMP).

- [ ] `84f64de8` · `indiv_het_obs()`, `indiv_missingness()` — always ran on one core, one R call to the kernel per block of loci: `n_cores`, one call over all loci (blocks inside the kernel, interrupts checked between them) *[speed, feature]*
- [ ] `b3987a90` · `indiv_het_obs()`, `indiv_missingness()` — without loci, a bigstatsr error ("'total_len' should have only positive values"): "There are no loci." *[message]*
- [ ] `9bc3440a` · `qc_report_indiv()` — an empty argument in its calls to `indiv_het_obs()` *[style]*
- [ ] `daeffbe3` · `indiv_missingness()` docs, `gt_ind_counts.h` comment — `block_size` is not a strict maximum; padded counter sets can share one cache line *[docs]*

## 6. Findings not fixed

### Decisions taken (Andrea, 28 Nov)

- **`block_size` arguments now unused** (pairwise functions and `snp_*()`):
  soft-deprecated with `lifecycle::deprecate_soft()` (`29a468f0`).
- **`loci_pi()` with one individual:** its R rules depended on whether the
  data were grouped (NA for one individual alone, a value for a group of
  one inside larger data). pi is now computed from the allele counts in
  every case: defined with at least 2 valid allele copies, so one diploid
  gives 1 at a heterozygous locus and 0 at a homozygous one (`d6c4916f`).
- **B2, ploidy of each genotype (readers):** a genotype is checked against
  the largest ploidy only, not its own individual's (a diploid with `1/1/1`
  in a mixed-ploidy file is stored as dosage 3; `vcf_gt_dosages_cpp()` has
  the same gap). Left as is: rare (malformed genotypes in mixed-ploidy
  files), and the fix would touch the hottest loop of the parser.
- **B3, ploidy search (readers):** the cpp parser looked for an
  individual's ploidy in the 1,000 variants after its first uninformative
  one, vcfR in the whole file. Both now look in the next 10,000 variants,
  so that e.g. the mtDNA at the start of a whole-genome VCF (whose haploid
  genotypes count as uninformative) is skipped (`8a819cc8`). The window
  costs nothing when every individual is informative at the first variant;
  otherwise the genotypes of the window are kept in memory until the
  ploidies are known (at most 10,000 x the number of individuals bytes).
  Checking the middle and end of the file for the maximum ploidy was
  considered and not done: a genotype with more alleles than the maximum
  ploidy already stops the parser with an error, gzipped files cannot be
  sampled without decompressing them twice, and two samples would not
  guarantee the maximum anyway.
- **S1, `gt_merge_vcfs(alt_mismatch = "split", ref_mismatch = "drop")`:**
  the result depended on the order of the files (A/C, G/T, A/G kept
  nothing at the position; A/C, A/G, G/T kept A/G). The REF of a locus is
  now compared with every site at its position, and a position with any
  REF mismatch keeps nothing, whatever the order (`b879750f`, test corrected in `ddfdfdb9`). The check
  only runs for loci whose alleles conflict with a site at their
  position, so the normal path is unchanged.

### Decisions taken after the wrap-up (Andrea, 28-29 Nov)

- **Missing-genotype rules of `gt_pca()`, `predict()` and the pairwise
  kernels:** the documented differences (PLINK's estimator, least squares
  projection, pairs over loci valid in both) stay; the real gap was that
  `predict()` accepted non-diploid new data and its kernel used any decoded
  value. `predict()` now refuses data other than diploid and pseudohaploid,
  and its kernel uses the rule of the GRM and the pairwise kernels.
- **`engine = "auto"`:** chosen from R's BLAS library path (an optimised
  BLAS: the BLAS engine; otherwise the internal products), not by timing,
  so that the choice and the last digits of the PCA do not change between
  sessions. Results also no longer depend on `n_cores` (Eigen never runs
  threads of its own: `EIGEN_DONT_PARALLELIZE`), and `n_cores = 1` uses
  one core.
- **Missing alternate alleles in `predict()` and `gt_dapc(data = )`:**
  compatible when the reference alleles agree (a locus monomorphic in the
  reference or in the new data); other mismatches stay errors, naming the
  alleles.
- **Ploidy label:** refreshed on every subset of individuals, not only by
  `filter()`, and after assignment; combines between labels allowed;
  pseudohaploid genotypes cannot be cast into non-pseudohaploid genotypes
  (an error naming the safe ways: `bind_rows()`, `rbind()`, `[<-` on the
  column; so `rows_append(diploids, pseudohaploids)` is refused, while the
  other order works), because the rows alone cannot tell pseudohaploids
  from haploids.
- **Grouped allele frequencies** (`loci_alt_freq()`, `loci_maf()`) for
  polyploid and mixed-ploidy data (a new feature).
- **`rbind()`:** genotypes translated between different `code256` tables
  (it copied raw bytes, turning missing genotypes into dosage 3 when the
  tables differed); imputed values of either input become missing (the
  merged data hold only observed genotypes, and can be imputed again).
- **Diploid subsets of mixed-ploidy data:** `gt_update_backingfile()` stores
  them as plain diploid data (`CODE_012`); functions that need a diploid
  `code256` (`gt_pca()`, `pairwise_grm(method = "plink")`,
  `gt_as_plink(type = "bed")`, `gt_impute_simple()`, `gt_impute_xgboost()`)
  give a clear error pointing to it.
- **Multi-threaded `indiv_het_obs()` and `indiv_missingness()`** (asked
  on 29 Nov): `n_cores` with the default of the per-locus functions.
- **Stress test:** the ploidy handling was stress-tested (random sequences
  of operations against an independent oracle, `dev_notes/ploidy_stress/`)
  and its failures fixed.

### Per-locus kernels

- Rows with NA genotypes (from right or full joins, or `x[NA, ]`) are
  refused by every analysis, but with low-level errors ("rowInd must not
  contain NA", "Subscript out of bounds"); nothing crashes and no numbers
  are wrong.
- A genotypes column read from an old `.gt` file with `readRDS()` instead
  of `gt_load()` lacks the new `fbm_ploidy_single` attribute: its labels
  are right (the flag is computed on the fly), but it cannot be combined
  with a `gt_load()`ed object of the same FBM ("Can't combine").
- A grouped gen_tibble with no rows sends `block_size = Inf` (the default
  for 0 individuals) to the pi kernel, which warns "NAs introduced by
  coercion to integer range"; the result (NA) is right.

### Pairwise kernels

- Kernels outside the PCA (pairwise, `fbm_byte_acc.h`, LD, SFS) pass
  `n_cores` to OpenMP's `num_threads()` unchecked (0 works with libgomp;
  the PCA kernels now guard with at least one thread).
- PCA results depend in the last digits (up to 1.7e-9 on a simulated set)
  on `OMP_NUM_THREADS`, through OpenBLAS's threads and the eigen solver,
  not through tidypopgen's own kernels, which are identical for any
  `n_cores`.
- `pairwise_dist(<gen_tibble>, ...)` with `block_size` given by position
  (5th argument) or by partial name (`block = 2`) still passes it through
  the dots and gives no deprecation message (the argument is after `...`
  so that positional arguments reach the genotypes method as before).
- Weighted IBS (`missing_correction = "allele_freq"`, whose weights are
  offset per chunk of loci) has no test that crosses a chunk of 4,096 loci;
  the identity checks on HGDP650 (643k loci) cover it.
- The single-group test of `gt_to_aftable()` is in `test_gt_extract_f2.R`,
  which is skipped without admixtools, although `gt_to_aftable()` does not
  need it.
- A generic AVX2 kernel for IBS and allele sharing (KING has one).
- The ROH byte table is kept apart from `fbm_geno_codes.h`: its classes
  differ (1 = het, NA = missing, everything else homozygous).
- `pw_add<Stat>()` would be simplest with `if constexpr`, which needs C++17
  (DESCRIPTION declares R >= 3.5.0).

### Code placement (audit of 28 Nov, no action needed)

- Every small loop of the build was checked for a badly placed closing
  branch (`dev_notes/benchmarking/audit_loops.py`). Outside the pairwise
  row kernels and the AVX2 KING kernel (`0e0e7537`, `783116ec`), the hot
  loops are placed by chance, and some are badly placed in one build or
  another: the per-locus engine (`LutSums`), the per-individual kernel, the
  grouped `block_sums()` and the LD r^2 loops. They are limited by memory
  loads or by the popcount port, not by decoding: between the builds of the
  review their loops moved (some from clean to straddling a line) with
  timings within 3%. They are left as they are; `benchmarking.md` says
  which loops to check after a change.
- Data alignment was checked too: the only loads wider than 16 bytes are
  those of the AVX2 KING kernel (the rest of the package is compiled for
  baseline x86-64, whose vector loads are 16 bytes, on buffers that
  `malloc` aligns to 16 bytes); their buffer is now 64-byte aligned
  (`0f1c3a42`).

### Speed opportunities seen while benchmarking

- **`indiv_het_obs()` / `indiv_missingness()` with one thread on AADR-DG**
  (3,764 x 1.23M): 1.02 and 1.08 of `dev`'s time with `n_cores = 1`,
  while HGDP is 0.99 and SGDP 0.73-0.83, and 4 threads take 0.27-0.29.
  The kernel's loop is unchanged: the counters of `indiv_missingness()`
  show the same instructions per call as `dev` (-0.4%) but 8.7% more cycles
  (both builds run the loop from the loop stream detector), so the cost is
  in the memory system or the placement of the data, not in the code.
  Candidates: 4K aliasing between the stores to the counters and the loads
  of the four columns (the counter array is now allocated once, not per
  block), or the alignment of the counters. The default `n_cores`
  (`bigstatsr::nb_cores()`) gives several threads on most machines.
  **Decision (Andrea, 29 Nov):** accepted for now; a look at the memory
  layout of the counters may come later (backlog of `handover.md`).

- `pairwise_pop_fst()` with Nei87 or WC84 spends about 17 ns per pair of
  populations and locus on the per-pair arithmetic (Hudson precomputes its
  per-population terms): with the 287 populations of the AADR `.DG`
  individuals (41,041 pairs) that is about 500 s on 2 cores. Precomputing
  per-population terms (1/n, n/(n-1)) as Hudson does could cut it severalfold.
- **Pairwise kernels for many individuals** (noted in claude_jobs#5 as a
  later job, out of the scope of this review, Andrea, 28 Nov): each
  4,096-locus chunk re-reads and re-writes the whole table of per-pair counts
  (about 1.2 GB per chunk at n = 17k), so loci could be processed in
  super-chunks that keep a tile of pairs in cache; IBS and allele sharing
  have no AVX2 kernel (KING has, about 2x); and the matrices could be
  returned directly (as KING now does) rather than through FBMs, or the FBMs
  filled in parallel.
- `indiv_het_obs()` and `indiv_missingness()` are single-threaded (`ncores = 1` in their R code, "no improvement with n_cores > 1"): 1.3 s each on AADR-DG and SGDP, the slowest of the per-locus suite at 4 threads. A per-individual kernel over blocks of loci in parallel (as the per-locus kernels do) could use the cores.

### Readers

- `rbind()` treats data stored with `CODE_DOSAGE` but not flagged as
  imputed (e.g. dosages read by `bigsnpr::snp_readBGEN()`) as observed: its
  dosages are kept (mirrored at swapped loci), and two such datasets merge
  into a `CODE_DOSAGE` FBM that `gt_impute_simple()` refuses, as any
  unflagged `CODE_DOSAGE` dataset already was. Defensible (BGEN dosages
  should be kept); flagged imputed data become missing as decided.
- Removing an incomplete backing file after an error in `rbind()` or
  `gt_update_backingfile()` now unmaps the FBM first, as Windows needs;
  not tested on Windows.
- The REF-mismatch message of `gt_merge_vcfs()` says "differ between
  files" when the listed mismatches are all between files, even if some
  unlisted ones are within a file; and a mismatch within a file is labelled
  by the order of the files (with that file second, "A/C in the earlier
  files, first in two.vcf; G/T in one.vcf": true, but it does not say the
  mismatch is inside one.vcf).
- B8: sidecar keys above `INT_MAX` (only above 2^31 SNPs): `parse_key()`
  returning 64-bit integers would change the types passed to R.
- The serial ploidy discovery of `vcf_to_bk()` (about 520 lines) could be
  split out.
- U7, one template for the phased and unphased parsers: not done (it saves
  about 60 lines but touches the innermost loop of the diploid reader).
- Item 16 (stop `gt_merge_vcfs()` early on swapped phased data): cannot
  happen, `phased = TRUE` with `ref_mismatch = "swap"` is refused upfront.
