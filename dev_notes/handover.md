# tidypopgen: handover

Updated 2026-12-11 (laptopX1gen14 / manica01): `dev` is 1.1.0.9027 (with PRs
#270-#277, #279-#283 merged); PR #284 (`admix_prune`, 1.1.0.9028,
ancestry-adjusted LD pruning and clumping) and PR #278 (`sex_check_assign_fix`)
are open. 1.1.0 is on CRAN (27 Nov, tag `v1.1.0`; `main` is
the release, #249). Note: `package_split.md`, `test_times_2026-11.md` and
`article_timings/` remain only on `split_plan`. For the next session: read
this and `summary.md` first. History is in `progress.md`; designs are in the
topic documents listed in `README.md`.

## Branches

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `admix_prune` | Ancestry-adjusted LD pruning and clumping (`pca`, `n_pca` in `loci_ld_prune()` and `loci_ld_clump()`, with missing data and pseudohaploids; `dev_notes/ld_pca.md`, `dev_notes/code_review_2026-12_admix_prune.md`); reviewed, benchmarked on `manica01` P-cores, bumped to 1.1.0.9028 | `dev` at `cc728553` (1.1.0.9027) | yes | open (#284) |
| `sex_check_assign_fix` | Extended `indiv_sex_check()` coherence diagnostics + new `gt_assign_sex()` and `gt_fix_sex_genotypes()` (6,033 tests) | `dev` | yes | open (#278) |
| `fix_admix_cv_plot` | Local work in main checkout `~/git/tidypopgen` | `dev` | check | no |
| `split_plan` | dev notes only: the plan for the package split (`package_split.md`, `package_split/`) and older living documents | `dev` at `e20145a2` | yes | no |
| `ploidy_roadmap` | Max Brown's dev notes: roadmap to arbitrary ploidy and the ploidy audit (`dev_notes/ploidy/`) | `dev` | yes | no |
| `as_fbm` | `gt_as_fbm()` (Aug); kept (Andrea, 21 Nov) | old `dev` | yes | no |

(Merged on 7 Dec: `bench_thread_mgmt` #270, `fix_bootstrap_sfs_autosomes` #271,
`pca_pseudohaploid_diag` #272, `speed_pcadapt_tail` #273, `speed_by_locus` #274,
`speed_autosome_filter` #275, `speed_windows_tajima` #276,
`sex_chromosomes_phase2` #277.
Remaining 4 worktrees live on `laptopX1gen14` under
`~/project_temp/claude/tidypopgen/wt_<branch>`; `-O2` libraries and benchmark
results live on `manica01` under
`~/project_temp/claude/tidypopgen/overnight_dec6/`, 2.2 GB.)

## Next tasks

### 1. **P1** [review] Review and merge PR #284 (`admix_prune`)

- PR #284 (`admix_prune`, version `1.1.0.9028`, worktree
  `/home/andrea-manica/project_temp/claude/tidypopgen/wt_admix_prune` on
  `laptopX1gen14`, branched from `origin/dev` at `cc728553`): adds
  `pca = NULL, n_pca = NULL` to `loci_ld_prune()` and `loci_ld_clump()`,
  reviewed (`dev_notes/code_review_2026-12_admix_prune.md`), validated against
  `PCAone v0.9.0`, and benchmarked on `manica01` P-cores (`dev_notes/ld_pca.md`).
- Review fixes pushed on 11 Dec (`41aeded1`..`b93e0c71`, see `progress.md`):
  `int64_t` centring, pseudo-inverse fallback (with iterative refinement)
  for rank-deficient subsets,
  `insufficient = "remove"` removing unestimable loci themselves, and a test
  for the pseudohaploid small-chromosome clumping fix. The local branch in
  `wt_admix_prune` is behind `origin/admix_prune`: `git pull --ff-only`
  before working in it.
- Decided (Andrea, 11 Dec): `pca` and `n_pca` stay before `n_cores` and
  `return_id` in both signatures (CodeRabbit flagged positional calls; these
  arguments are not meant to be passed by position).
- CodeRabbit's two reviews and Evie's notes on the help pages answered on
  11 Dec (manica01, worktree `~/git/tidypopgen_admix_prune`): 13 commits
  `a5f1f544`..`a43ae67d`, listed with the findings not fixed in the
  second-round section of `code_review_2026-12_admix_prune.md`; replies
  posted in CodeRabbit's threads. Left for Andrea: tick the boxes of that
  section, then merge.
- Once merged, delete `wt_admix_prune` on `laptopX1gen14`.

### 2. **P2** [review] Review and merge PR #278 (`sex_check_assign_fix`)

- PR #278: extended `indiv_sex_check()` coherence diagnostics,
  `gt_assign_sex()` and `gt_fix_sex_genotypes()`. Merge `origin/dev` in and
  bump `Version` in `DESCRIPTION` before merging.

### 3. **P3** [desktop] Optional manica01 P-core confirmation on real HGDP/SGDP/RAD

- Both `speed_windows_tajima` and `sex_chromosomes_phase2` are already benchmarked at `-O2` (+ `perf stat`) on `laptopX1gen14`. If desired once `manica01` is idle, run the optional real-data confirmation from `B=~/project_temp/claude/tidypopgen/overnight_dec6` (rebuilding `lib_sex_chromosomes_phase2` from `736a04ca`).

### 4. **P2** [claude] Sex chromosomes Phase 2 next step

- Sex-aware `qc_report_loci()` (making `loci_qc_cpp()` class-aware, adding
  het-haploid count + Graffelman & Weir exact HWE on X) and `loci_pi()`
  (reusing `alt_valid_counts_by_class()` from `sex_chromosomes_phase2`).

### 5. **P3** [claude] Remaining lower-priority speed-up leads

- Leads 1–4 from the 30 Nov list are implemented on the four `speed_*`
  branches above. Remaining leads (5–8):
  - Reading and merging VCFs (`vcf_merge.md`): matching while reading,
    matching per chromosome in parallel, libdeflate (set aside 8 Nov).
  - Pairwise kernels for very many individuals (AADR, n = 17k): super-chunks
    of loci keeping a tile of pair counts in cache.
  - AVX2/FMA single-precision internal PCA engine for Windows/macOS (`gt_pca.md`).
  - Small: time AADR shared-loci count with #257+#259; KING's E-core kernel
    (-5%, `speed_avx2_hybrid.md`); `indiv_*()` counter layout (backlog).

### 6. **P3** [cleanup] Branches and scratch files

- **Done (7 Dec on manica01):** deleted `articles_2026-11-30`, `check`,
  `parser_ab`, `merge_vcf`, `pr_timing`, `king`, `plink_king`,
  `articles_2026-11-22`, `vignette_grouping`, `lib_e3b2b69c` (~10 GB freed;
  41 GB free on `/`).
- **On laptopX1gen14:** `~/project_temp/claude/tidypopgen/wt_*` (4 remaining
  worktrees — 5 merged ones removed on 7 Dec; delete remaining after merging).
- **On manica01:** keep `~/project_temp/claude/tidypopgen/overnight_dec6/`
  (2.2 GB, needed for the 2 queued P-core windows), `grm_single/` (25 GB),
  `pca_speed/` (4.0 GB), and `vignettes/articles/data/NearEastPublic/`.
- **On laptopX1:** old local merged branches (`codereview_cpp`, `cr_cpp_*`,
  `thread_management`), worktrees `wt_cr` and `tidypopgen_notes`, and old
  annex scratch (`revdep/`, `threads/`, `parser_ab/`, `bench_*`).

## Desktop queue

### Done: the timed articles re-knitted (job `tpg_pr_timing_articles`, 22 Nov 11:43-12:04)

- `benchmark_hgdp`, `big_data`, `rad_seq`, `roh_hgdp`, two knits each with
  the -O2 build of `e812c8d3`, the other jobs paused by their sessions;
  the second knit pushed to `dev` (`eaf4d861`). To repeat:
  `dev_notes/article_timings/render_desktop.sh` (paths at its top), run as
  a systemd user unit named `tpg_pr_timing*`, so that the tidypopgl queue
  on manica01 holds its phases.

### Done: PRs #239 and #240 against `dev` (job `tpg_pr_timing`, 21 Nov 15:53-17:01)

- Results in `dev_notes/pr_timing/desktop_2026-11-21/summary.md`: KING full
  matrix 1.82x (AVX2) / 1.29x (scalar) on 1 thread, 1.52x / 1.22x on 8,
  outputs identical; `gt_merge_vcfs()` 1.21-1.61x on 1 thread, 1.13-1.58x on
  8, same outputs; `gen_tibble()` on one VCF 0.99-1.02x on 1 thread,
  1.06-1.10x on 8 (files of ~1 s).
- Left on manica01: `~/claude_work/tidypopgen/pr_timing/` (the three -O2
  libraries, the clone, logs; the PRs are merged, so it can go: ask
  Andrea).

### HGDP650 timings of `gt_pca()`, DAPC, pcadapt, clumping and pruning

- **Branch and set-up:** `dev` (with #231); the HGDP650
  files of `vignettes/articles/data/hgdp/`; the scripts are on the laptop in
  `bench_dapc/scripts/` and `bench_ld/scripts/` (paths to adapt); the masked
  data are made by `bench_dapc/scripts/mask_dev.R`; PLINK 1.9 is at
  `/usr/bin/plink1.9` (apt).
- **Run:** `gt_pca()` with and without missing genotypes, the DAPC and
  pcadapt routes, clumping and pruning against bigsnpr and PLINK.
- **Results:** numbers into `gt_pca.md` and `ld_missing.md`.

### To re-run the VCF merge and KING timings (done on 20 Nov)

The job `vcf_merge_king` ran them on 20 Nov (results in `vcf_merge.md` and
`pairwise_bitpacked.md`). To repeat them, e.g. for new prototypes:

- **Set-up (untimed, E-cores):** `bash dev_notes/vcf_merge/setup_desktop.sh`
  (bcftools 1.25, bgzip and tabix from its htslib, the seeded datasets, the
  four VCF builds), and the KING set-up described with the scripts in
  `pairwise_bitpacked.md` (-O2 installs into `plink_king/build/`, the PLINK
  input, `check_proto.R`); plink2 AVX2 at
  `~/claude_work/tidypopgen/plink_king/bin/plink2`. Everything is still in
  `~/claude_work/tidypopgen/` on manica01.
- **perf:** `kernel.perf_event_paranoid` must be 2 or less; it is not saved
  in `/etc/sysctl.d/`, so a reboot resets it to 4 (Andrea runs `sudo sysctl
  kernel.perf_event_paranoid=1`); the VCF scripts then record NA.
- **Run:** a copy of `dev_notes/vcf_merge/run_desktop.sh` under a systemd
  user timer (see its header); delete the markers in
  `merge_vcf/desktop/done/` of the phases to repeat, and move the old
  `merge_vcf/results/*.tsv` and `plink_king/out/*.tsv` away (the scripts
  append). Phases: `vcf_t1` (core 2, 15 min), `vcf_t8` (9 min), `tools_t8`
  (pops, many; 12 min), `tools_t8_sgdp` (12 min), `king_bench_t1`/`_t8`,
  `king_proto_t1`/`_t8` (25 min together); about 1 h 15 once idle. The md5s
  of `runs.tsv` must be pops `87fe0252_1cb5b27f`, sgdp
  `2e2fdeae_e4f9c90e`, many `f286411f_d33f758d`.

## Backlog

- [decide] Warn when `loci_ld_prune()` or `loci_ld_clump()` is run on a
  `gen_tibble` with many pseudohaploids that was not marked via
  `gt_pseudohaploid()` (`ld_pseudohaploid.md`, open questions)?
- [claude] The 23 findings not fixed of the C++ review
  (`code_review_2026-11_cpp.md`, section 6), e.g. B2 (a genotype checked against the largest ploidy only), left as is by
  Andrea.
- **P3** [claude] Memory layout of `indiv_het_obs()` /
  `indiv_missingness()` (Andrea, 29 Nov: maybe later, not now). With one
  thread they take 1.02-1.08 of the pre-#253 time on AADR-DG
  (3,764 x 1.23M; HGDP 0.99, SGDP 0.73-0.83), with the same instructions
  but 8.7% more cycles (`benchmarking/results_2026-11/counters_tip.txt`).
  Candidates: 4K aliasing between the stores to the per-thread counters
  and the loads of the four columns (the counters are now allocated once,
  not per block of loci), and the alignment of the counters
  (`src/gt_ind_counts.h`). Time with `benchmarking/window_tip.sh` (its
  `wt_ind_*` phases and counters) against `d72ba056`.
- [claude] tidypopgl, after PR #253 is merged: add
  `indiv_missingness.gl_tbl()` (as its `loci_missingness.gl_tbl()`), so
  that `indiv_missingness(gl_tibble)` keeps tidypopgl's one-core default;
  tidypopgen's `tbl_df` method now passes `n_cores = nb_cores()` (code
  review, section 4).
- **P3** [decide] Look into the package split when ready: tidypopgen as an
  umbrella over tidypopcore, tidypopstats and tidygenclust
  (`package_split.md`, deferred by Andrea on 21 Nov; its open questions;
  the file map in `package_split/`). Its Phase 0 starts after 1.1.0.
- [claude] Large PLINK files with locus names: 116 s for the `.bim` of 91M
  loci (fread 84 s, then the loci table 32 s: GCs over 91M strings) against
  17.5 s with `names_as_int = TRUE`; recommend `names_as_int` in the docs
  for tens of millions of loci (`bed_reader.md`).
- [claude] `read_packedancestry()` still only warns when its `.geno` file is
  longer than expected (as the `.bed` reader did).
- [claude] Saving `.gt` files with tens of millions of loci: alleles as
  codes, 4x faster loading, not adopted (Andrea); patch and numbers in
  `gt_save_speed.md`.
- [decide] Merge `king_simd_packing` (SIMD packing: 1.35-1.5x on grouped
  KING on one core, 1.04x on 8; ~170 lines of x86-only code)? Recommended
  no, unless single-core grouped KING matters (`pairwise_bitpacked.md`).
- [decide] The regression of loci on the LD axes (structure coefficients) as
  an output of `gt_dapc()`: no, or `tidy(matrix = "structure")`; recommended
  no, until a user needs it (`gt_pca.md`, "Possible extra output").
- [decide] `skip_on_cran()` for the `gt_snmf()` tests? Under valgrind, LEA's
  `R_sNMF` has an invalid write of 8 bytes (`R_sNMF.c:64`, LEA 3.24;
  seen again in rhub's valgrind run of 29 Nov, in the examples and the
  tests). It is LEA's bug; CRAN's valgrind checks would list it under
  tidypopgen.
- [claude] Redraft and post the bigsnpr issue on the temporary FBMs left in
  `tempdir()` by `snp_clumping()` and `snp_autoSVD()`.
- VCF merge, further candidates (`vcf_merge.md`): match while reading,
  matching per chromosome in parallel, a decompression thread, libdeflate,
  a 2-bit genotype cache, and copying by blocks of columns at SGDP scale.
- The cost of `grm_loci_lsq_cpp()` grows with `n_pca^2` (memory and adds).
- `loci_ld_clump()` packs a whole chromosome at once; a cache of packed
  blocks would bound the memory for very many individuals.
- [claude] The memory check covers 22 chromosomes only: add a small dataset
  with many contigs (`dev`'s pruning held 8 GB on RAD), e.g. the RAD
  article's data subset (`benchmarking/memory_check/README.md`).
- `--indep-pairphase` and `--indep` (VIF) are not implemented.
- `predict()` for `gt_dapc` objects.
- DAPC posteriors do not account for the noisier scores of individuals with
  many missing genotypes.
- An AVX2 build of the internal PCA engine, and `ssyrk` with a
  single-precision BLAS (see `gt_pca.md`, open questions).
- `gt_pcadapt()` could drop untestable loci (with `NA` statistics, as the
  pcadapt package does) instead of stopping.
- The parallel case of the custom-scaling hang is not tested (a regression
  would hang the tests rather than fail them).
