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

- **Branch:** `codereview_cpp`, from `dev` `29603e19` (not pushed).
- **Commits:** 81. 58 were made on three area branches (`cr_cpp_kernels`
  17, `cr_cpp_pairwise` 24 for the pairwise kernels and LD,
  `cr_cpp_readers` 17) and cherry-picked with `-x`, so each commit message
  names its original hash. 23 were made on `codereview_cpp`: 11 for the
  maintainer's decisions and their verification (section 6), 5 speed
  fixes found by the benchmarks, an experiment and its revert, a bug fix,
  and 4 NEWS and WORDLIST fixes.
- **Findings not fixed:** 20: 19 minor findings and speed opportunities,
  and B2, left as is by decision. No decision is pending (section 6).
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

### Per-locus kernels

- A grouped gen_tibble with no rows sends `block_size = Inf` (the default
  for 0 individuals) to the pi kernel, which warns "NAs introduced by
  coercion to integer range"; the result (NA) is right.
- A subset of mixed-ploidy data keeps its "mixed" ploidy label (0) even when
  every remaining individual is diploid, so `stopifnot_diploid()` and
  `stopifnot_dip_pseudo()` refuse it: `gt_extract_f2()` now does too, as
  `gt_pca()`, `gt_as_plink()` and `rbind()` already did. Recomputing the
  label on subsetting would lift this everywhere.
- `grouped_alt_freq_cpp()` now handles polyploids, so the R `stop()` for
  grouped polyploid frequencies could be lifted (a new feature).

### Pairwise kernels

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
- The missing-genotype rules differ between `gt_pca()`, `predict()` and the
  pairwise kernels (reported only).
- A generic AVX2 kernel for IBS and allele sharing (KING has one).
- The ROH byte table is kept apart from `fbm_geno_codes.h`: its classes
  differ (1 = het, NA = missing, everything else homozygous).
- `grm_loadings_cpp()` ignores its `ncores` argument (on dev too), and the
  automatic choice of the GRM engine (`grm_use_blas("auto")`, timed once per
  session) makes PCA results reproducible only to about 1e-7 between
  sessions.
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
