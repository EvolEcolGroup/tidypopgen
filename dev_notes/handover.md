# tidypopgen: handover

Updated 2026-11-30 (laptopX1 and manica01: eight overnight speed-up PRs,
#258-#265, opened and timed on manica01, waiting for review; the PCA in
single precision with OpenBLAS, PR #257 (29 Nov), also waiting. Earlier,
29 Nov: LD pruning and clumping across chromosomes, merged by PR #255;
`is_loci_table_ordered()`, PR #256; thread management, PR #254; the C++
review, PR #253. 27 Nov: 1.1.0 accepted by CRAN, tagged `v1.1.0`; `main`
is the release (#249)). Rewritten on
`dev` from the copy of 26-27 Nov on `sex_chromosomes` (itself from the
23 Nov copy on `split_plan`): merge the living documents by hand when those
branches reach `dev`. Some documents named below are only on those
branches: `sex_chromosomes_plan.md` on `sex_chromosomes`;
`package_split.md`, `test_times_2026-11.md` and `article_timings/` on
`split_plan`. For the next session: read this and `summary.md` first.
History is in `progress.md`; designs are in the topic documents listed in
`README.md`.

## Branches

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `grm_single_precision` | `gt_pca()` and `pairwise_grm()` in single precision with OpenBLAS (`engine = "blas_single"`), early stop on empty pairs (PR #257, 1.1.0.9006); see task 0 | `dev` at `28d374d9` | yes | no |
| `speed_pcadapt` | PR #258: `gt_pcadapt()` own t-scores and parallel robust distances (1.7-5x); `dev_notes/speed_pcadapt.md` | `dev` at `28d374d9` | yes | no |
| `speed_pairwise` | PR #259: IBS / allele sharing AVX2, threads with few individuals, weighted IBS (2-4x); `speed_pairwise.md` | `dev` at `28d374d9` | yes | no |
| `speed_autosomes` | PR #260: chromosome types of millions of contigs (autosome filter 6.7x on RAD); `speed_many_loci.md` | `dev` at `28d374d9` | yes | no |
| `speed_popstats` | PR #261: `pop_*()` without x87 assists, parallel means (5.5-15x on RAD); `speed_many_loci.md` | `dev` at `28d374d9` | yes | no |
| `speed_dapc` | PR #262: `gt_dapc()` loadings and `var.contr` (2.2-5x); `speed_dapc.md` | `dev` at `28d374d9` | yes | no |
| `speed_fst` | PR #263: Nei87/WC84 per-population terms, windows in registers (2.4-3.5x); `speed_fst.md` | `dev` at `28d374d9` | yes | no |
| `speed_gloci` | PR #264: grouped `loci_*()` tidy output without copies (up to 4x); `speed_gloci.md` | `dev` at `28d374d9` | yes | no |
| `speed_x87` | PR #265: Tajima's D sums in registers, groups in parallel (2-5x); `speed_x87.md` | `dev` at `28d374d9` | yes | no |
| `thread_management` | thread management, merged by PR #254 (`8f51b9a2`): delete (task 7) | `dev` at `d72ba056` | yes | yes |
| `codereview_cpp` | the code review of the C++ code; merged by PR #253 (`d72ba056`): delete (task 1) | `dev` at `29603e19` | yes | yes |
| `cr_cpp_kernels`, `cr_cpp_pairwise`, `cr_cpp_readers`, `cr_cpp_ploidy_label`, `cr_cpp_indiv_threads` | the side branches of the review, all their commits in `dev` (cherry-picked with `-x` or fast-forwarded): delete (task 1) | `dev` / `codereview_cpp` | no | yes |
| `split_plan` | dev notes only: the plan for the package split (`package_split.md`, `package_split/`) and older living documents; merge into `dev` (no code, `[skip ci]`) | `dev` at `e20145a2` | yes | no |
| `ploidy_roadmap` | Max Brown's dev notes: roadmap to arbitrary ploidy and the ploidy audit (`dev_notes/ploidy/`); not in `dev`, no PR | `dev` | yes | no |
| `as_fbm`, `skill` | `gt_as_fbm()` (Aug) and tooling to build a Claude skill (Oct); not in `dev`, kept (Andrea, 21 Nov) | old `dev` | yes | no |

## Next tasks

### 0. **P1** [review] PR #257 and the overnight speed-up PRs #258-#265

#### PR #257 (`grm_single_precision`, tidypopgen-1d)

- **Branch `grm_single_precision`** (PR #257, from `dev` `28d374d9`, 1.1.0.9006;
  design, decisions and numbers in `gt_pca.md`, "Single precision with
  OpenBLAS, and the AADR"; scripts and results in `dev_notes/gt_pca/`):
  - `e922e07a` counts the loci genotyped in both individuals before the
    products, and `gt_pca()` stops at once on pairs with none (the full
    AADR has 15,612: the error came after 825 s of products);
  - `0e749d77`, `ee57b965`, `22e00578`: `engine = "blas_single"`,
    OpenBLAS's `sgemm` found at run time in R's BLAS library (OpenBLAS
    0.3.10 or later, threaded builds; not on Windows), on tiles of the GRM
    shared among the package's threads, single precision over blocks of
    1,024 loci summed in double; `"auto"` chooses it; `"blas"` stays
    double;
  - `17a8d663` gives `pairwise_grm(method = "plink")` the same `engine`;
    `73278037` the option `tidypopgen.grm_engine`.
- **Checks:** full suite passes (6,941, laptop); identical outputs to
  `dev` with `"blas"` and (before `22e00578`) `"internal"`; single
  precision within 1.5e-6 of a PC's SD on HGDP650 and the AADR; A/B on
  manica01: the AADR's 16,161 individuals 836 -> 311 s on 23 threads and
  782 -> 458 s on the 8 P-cores; 4,000 of them 0.59x, HGDP650 0.74x.
  CI passes on the PR (the `blas_single` tests skip without OpenBLAS).
- **Decided (Andrea, 30 Nov):** the two changes from the approved plan
  stay: tiles on the package's threads (each calling OpenBLAS on one
  thread) instead of capping the BLAS at the P-cores of hybrid CPUs; and
  `"blas_single"` only with OpenBLAS (MKL, Accelerate, BLIS, FlexiBLAS
  and Windows left for later, see `gt_pca.md`, open questions). Left:
  Andrea's review and the merge.

#### The overnight PRs #258-#265

- **What:** eight PRs into `dev`, one area each, from the night of 29-30
  Nov (Andrea: "work through the list of possible speed ups, one area of
  speed up per PR, timed on hgdp, sgdp, radseq"); each PR description has
  the changes, the manica01 timings (P-cores, A B B A A B against `dev`
  `28d374d9`, 1 and 8 threads), the correctness checks and its questions.
- **Questions waiting for Andrea** (in the PRs): #258 bigsnpr counts a
  dosage of 3 as missing (polyploids), kept for parity; #258 equal to
  bigsnpr up to rounding with missing genotypes (bit-identical costs ~2x on
  those loci); #259 AVX2 is slower than scalar on hybrid CPUs' E-cores
  (choose per core type?); #262 one-locus `var.contr` keeps its "LD1" name
  (a fix?); #263 `-ffp-contract=off` for the Fst file (FMA on ARM or
  `-march=native`)?
- **Merging:** all bump to 1.1.0.9006: after the first merge, each needs a
  re-bump (.9007, ...) and merges of NEWS (items at the same place),
  `RcppExports` (`Rcpp::compileAttributes()`), and for #260/#261
  `dev_notes/speed_many_loci.md` (add/add: keep both sections). #262 and
  #257 both change `src/gt_grm_plink.cpp` (different functions: git
  merges them; #257 conflicts with #262 in NEWS and `RcppExports`, with
  #259 in NEWS only, as checked on 30 Nov with `git merge-tree`).
- **Review fixes after the timing** (not re-timed: they only change buffer
  sizes or skip zero work): #258 `863c60cb`-`6f10ab75` (CodeRabbit: OGK
  scratch memory bounded to max(16 m bytes, 1 GB), docs, fixture), #259
  `b9f5c64a`. The -O2 check of #258's fixes on manica01 is
  `$B/pcadapt/review_check.log` (`REVIEW_DONE`; B below).
- **CI:** #263 fails on the Ubuntu jobs (GCC 15.2): its new test of
  independence from the block size finds last-bit differences between the
  per-pair precomputed and the recompute paths (passes with GCC 13 on
  manica01 and the laptop, macOS, Windows); likely FMA contraction or
  vectorisation of the newer compiler: compute both paths through one
  expression or turn off contraction in that file, and check with GCC 15
  before merging. Codecov: #258 and #262 fail the patch target (fallback
  paths). #264 and #265 were still running at 05:15.
- **Scratch:** `B=~/project_temp/claude/tidypopgen/overnight` on manica01
  (16 GB: every library, the timing results in `$B/results/<area>_*`,
  the window scripts, cached PCAs and the masked HGDP copy); worktrees in
  `~/claude_scratch/tidypopgen_overnight/` on the laptop SSD.

### 1. **P2** [review] The boxes of PR #253

- **Merged on 29 Nov:** PR #255 (`3765485d`, squash; pruning in parallel
  over chromosomes, clumping in one call, the memory check; design,
  validation and numbers in `ld_missing.md`, the check in
  `benchmarking/memory_check/`) and PR #256 (`da92c727`, squash;
  `is_loci_table_ordered()` on millions of contigs: RAD on manica01 4.85 ->
  0.46 s with contig names, 0.33 -> 0.27 s with integer chromosomes). CI
  passed on both PRs and on `dev` after #255; `dev` is 1.1.0.9005.
- **Left from them:** on RAD, R's garbage collection with 30M strings
  (contig and locus names) remains: `chromosomes_as_int` and
  `names_as_int` avoid it. Codecov leaves uncovered the versions compiled
  without POPCNT, an internal error that should not happen, and the mix of
  a chromosome over the small-chromosome limit with many small ones.

- **State:** PR #253 merged into `dev` on 29 Nov (merge commit
  `d72ba056`; `dev` is 1.1.0.9002). The report,
  `dev_notes/code_review_2026-11_cpp.md`, keeps one box per commit
  (section 5) for Andrea to tick or revert; section 4 lists the behaviour
  changes, section 6 the 23 findings not fixed.
- **Decided (Andrea, 29 Nov):** the one-thread cost of `indiv_*` on
  AADR-DG (1.02-1.08) is accepted for now; the memory layout is in the
  backlog.
- **Memory checks (done, 29 Nov):** nothing in tidypopgen. ASAN + UBSAN
  (CRAN's gcc flags) clean on the laptop; rhub run 46249377471 on
  `ae7312f0`: macOS ASAN+UBSAN clean, valgrind with no error and no leak
  in tidypopgen's code. The rhub valgrind job is marked failed by errors
  in other code (LEA's `R_sNMF`, R, fontconfig and pango, udunits2,
  libgomp's thread pool: the report's verification table), and will be
  until they are suppressed or skipped. The Linux sanitizer containers of
  rhub failed installing dependencies (ape, terra). To rerun ASAN
  on the laptop: build with a private Makevars of CRAN's flags
  (`-g -O2 -fsanitize=address,undefined,bounds-strict
  -fno-omit-frame-pointer` for C, C++ and `LDFLAGS`), install with
  `--no-test-load`, run the tests with
  `LD_PRELOAD=$(gcc -print-file-name=libasan.so)` and
  `ASAN_OPTIONS=detect_leaks=1:log_path=<dir>/asan`, then read only the
  reports with tidypopgen frames.
- **Cleanup (for Andrea; Claude's attempt was blocked by a permission
  check):** delete the merged branches: `git push origin --delete
  codereview_cpp`, and the local `codereview_cpp`, `cr_cpp_kernels`,
  `cr_cpp_pairwise`, `cr_cpp_readers`, `cr_cpp_ploidy_label`,
  `cr_cpp_indiv_threads` (every commit is in `dev`, directly or as a
  cherry-pick naming it), and the worktree
  `/home/andrea/claude_scratch/tidypopgen_cr/wt_cr` (`git worktree
  remove`).
- **Then:** tidypopgl's `indiv_missingness.gl_tbl()` (backlog).

### 2. **P2** [andrea] A GitHub release for `v1.1.0`

- 1.1.0 is on CRAN (27 Nov), tag `v1.1.0` on `e865cf14` (the submitted
  commit on `dev`); `main` is that tree plus the laptop benchmark numbers
  (#249, `f9619a81`). Earlier versions had a GitHub release
  (`usethis::use_github_release()`); the session's attempt was blocked by
  a permission check: `gh release create v1.1.0 --verify-tag --title
  "tidypopgen 1.1.0"` with the 1.1.0 section of `NEWS.md` as notes.

### 3. **P2** [desktop] Re-time on the P-cores

- Done on 29-30 Nov: pcadapt and DAPC against `dev` on HGDP650, SGDP and
  RAD (PRs #258, #262), LD (#255), the PCA (tidypopgen-1d, #257). Left:
  `gen_tibble()` on one large VCF with the parallel parsing of #240 (not
  timed).
- Thread management (PR #254): the speed of 1 vs 8 P-cores of the
  functions that now default to `tidypopgen_cores()`, and of ADMIXTURE
  `-j` on HGDP650 (it was 0.75x with `-j3` on 800 x 20,000 loci on the
  laptop): `dev_notes/thread_management/run_speed.sh` with the -O2
  install of the PR (scripts' headers; data paths as arguments).

### 4. **P2** [claude] Next speed-ups (found overnight, 30 Nov)

- **Done overnight:** pcadapt's t-scores, the DAPC regression, the Fst
  per-pair arithmetic, AVX2 for IBS and allele sharing, the autosome
  filter, the population statistics, grouped tidy outputs, Tajima's D
  (PRs #258-#265). The GRM's count of shared loci has an AVX2 kernel in
  #259 (`PwValid`); the GRM itself is tidypopgen-1d's (#257).
- **Candidates:** `windows_pop_tajimas_d()` / `jackknife_pop_tajimas_d()`
  on RAD (more than 8 min in `dev`, probably the windows defined in R over
  13M contigs); pcadapt's remaining R tail of the distance (~5 s on SGDP)
  and `snp_gc()` (3 s); the slice of the loci table in the autosome filter
  (0.8 s per call on SGDP: pass FBM columns instead, ~40 functions);
  by-locus outputs of `pop_*()` (`Rcpp::no_init`, 5-7 s on RAD); the
  pairwise kernels for many individuals (task 6); the VCF merge candidates
  (`vcf_merge.md`); for users without OpenBLAS, an AVX2/FMA
  single-precision kernel for the internal PCA engine (`gt_pca.md`,
  open questions, on `grm_single_precision` until #257 is merged).
- **How:** the overnight set-up is reusable: `$B/scripts/` (copies of
  `dev_notes/benchmarking/` with a `BENCH_EXTRA` hook for per-area suites),
  `$B/run_window.sh` and `$B/run_fifo.sh` (queue of windows, QUIET flag,
  gaps), and each area's `bench_extra.R` and `window.sh` (also in
  `dev_notes/speed_<area>/` on some branches).
- **Done when:** faster by more than 5%, with identical outputs.

### 5. **P3** [decide] The GRM diagonal of pseudohaploids

- Since #244, `gt_pca()` takes pseudohaploids (dosages 0 or 2) as
  homozygous diploids, as PLINK and `smartpca` do. With the diploid scaling
  sqrt(2 f (1 - f)) and f counting one allele per pseudohaploid
  (`loci_alt_freq()`), the expected relationship between a pseudohaploid
  and anyone else is the same as for a diploid with the same ancestry
  (4 E[(pi_i - f)(pi_j - f)] summed over loci), so the off-diagonal
  entries of the GRM, which place individuals in the PCA, are unbiased.
- Only the diagonal differs: a pseudohaploid's self-term is about 2 instead
  of 1 (one sampled allele: extra binomial noise, not a scaling error).
- Not to do: scaling pseudohaploids by sqrt(4 f (1 - f)). It brings the
  diagonal to 1 but shrinks their relationships by 1/sqrt(2) (1/2 between
  two pseudohaploids), pulling them towards the centre of the PCA, the
  artefact to avoid with ancient DNA.
- Option (`method = "partial"`): subtract their expected extra sampling
  variance from their diagonal entries (about 1, or an estimate per
  individual over its genotyped loci), in the spirit of GCTA's diagonal
  correction. A constant shift of the whole diagonal leaves the
  eigenvectors unchanged; one that affects only some individuals changes
  them slightly (most with many pseudohaploids and weak structure).
- Test on real ancient DNA (NORNE): PCs with and without the correction,
  against projecting the ancient samples on modern PCs
  (`predict(project_method = "least_squares")`, as `lsqproject`).
- Not needed by tidygenclust, whose SVD start only uses the factors.

### 6. **P3** [claude] Pairwise kernels for many individuals (claude_jobs#5)

- **Branch:** from `dev` after `codereview_cpp` is merged (Andrea, 28 Nov:
  beyond the scope of the review).
- **Ideas** (`code_review_2026-11_cpp.md`, "Speed opportunities"): each
  4,096-locus chunk re-reads and re-writes all per-pair counts (about
  1.2 GB per chunk at n = 17k), so super-chunks of loci that keep a tile of
  pairs in cache; an AVX2 kernel for IBS and allele sharing (KING has one,
  about 2x); matrices returned directly rather than through FBMs, or the
  FBMs filled in parallel.
- **Check:** `benchmarking.md`; time against `dev` on the full AADR
  (n = 17,468) and AADR-DG, and check the loops (`loop_layout.py`) and the
  alignment of SIMD buffers.
- **Done when:** faster on the full AADR, identical outputs, no cost on
  HGDP-sized data.

### 7. **P3** [cleanup] Branches and scratch files

- PCA in single precision (29 Nov): the branch `grm_single_precision`
  and its worktree `/media/andrea/annex/tmp/claude/tidypopgen/wt_grm_single`
  after its PR is merged; on manica01, `~/project_temp/claude/tidypopgen/
  grm_single/` (25 GB: the -O2 libraries of `dev` `da92c727`, `ee57b965`
  and `22e00578`, backing files of the AADR's 16,161 and 4,000 that the
  timings did not use (they read the full AADR in place), HGDP650, the
  windows' results) and `pca_speed/` (4 GB:
  the double and single GRMs of the 16,161 AADR individuals, perf
  recordings, the stand-alone benchmarks); on the laptop's annex,
  `tidypopgen/grm_single/` (test logs). Ask Andrea before deleting
  (benchmark files).

- Overnight speed-ups (30 Nov), after their PRs are merged: the branches
  `speed_*` (8, pushed), the worktrees in
  `~/claude_scratch/tidypopgen_overnight/` (laptop SSD, 186 MB, registered
  in `/media/andrea/annex/git/tidypopgen`: `git worktree remove`), and
  `~/project_temp/claude/tidypopgen/overnight/` on manica01 (16 GB; fst
  6.7 GB and dapc 5.9 GB are mostly perf data, the masked HGDP copy and
  cached PCAs): ask Andrea first.

- Thread management (29 Nov): `thread_management` (merged by PR #254); on
  the laptop, the measurement scratch in
  `/media/andrea/annex/tmp/claude/tidypopgen/threads/` (the -O2 libraries
  of `d72ba056` and `41430ff6`, their sources, the simulated data and logs)
  and the VCFs on the SSD in `/tmp/claude/tidypopgen_vcf/` (rebuilt by
  `prepare_data.R` and `prepare_vcf.R`): ask Andrea before deleting.

- After `codereview_cpp` is merged: the area branches (task 1). The
  review's scratch (worktrees, -O2 libraries, the AADR-DG copy; about
  13 GB on the laptop and manica01) was deleted at the wrap-up (28 Nov),
  and that of the follow-ups (`cr_pca/`, `cr_sub/`, `cr_check/` on
  manica01, 6.5 GB; verifier and stress scratch on the laptop) on 29 Nov;
  `dev_notes/benchmarking/make_aadr_dg.R` rebuilds the AADR-DG copy.
  `codereview_cpp` is checked out in the worktree
  `/home/andrea/claude_scratch/tidypopgen_cr/wt_cr` of
  `/media/andrea/annex/git/tidypopgen` (delete it after the merge).

- Done on 22 Nov: the merged branches, the worktrees and the scratch of
  the CRAN checks on the laptop; on manica01, the worktree `wt_grouping`
  (its local branch `grouping` is kept) and the stopped `revdep/`.
- Done on 28 Nov: `sex_chromosomes`, `phased_ancestry`,
  `vignette_filtering`, `ccr-2e473cc7-1prukj`, `update_benchmark`,
  `release_1.1.0`, the three 1.1.0 release branches, the local
  `gt_pca_pseudohaploid`, and the worktrees `wt_sexchr`,
  `tidypopgen_phased_ancestry`, `tidypopgen_pseudo`.
- Done on 28 Nov, on manica01: the local `cran-fixes-2026-11-27` and
  `fix-tgeno-test-windows` (merged in #246, #248).
- The worktree
  `/media/andrea/annex/tmp/claude/tidypopgen_notes` (on `split_plan`).
- The parser timings of `sex_chromosomes` in
  `/media/andrea/annex/tmp/claude/tidypopgen/parser_ab/` (the two source
  archives and scripts) and `~/project_temp/claude/tidypopgen/parser_ab/`
  on manica01 (the two -O2 libraries of `4374e70d` and `815611fa`, their
  source archives and the scripts, 94 MB): ask Andrea before deleting.
- Now that 1.1.0 is released: `revdep/` and `revdep.sh` under
  `/media/andrea/annex/tmp/claude/tidypopgen/` (the scratch library with
  `dartR.data` and the `dartR.base` checks).
- Now that 1.1.0 is released: the `R CMD check` output of 27 Nov in
  `~/project_temp/claude/tidypopgen/check/` on manica01 (192 MB).
- Ask Andrea before deleting benchmark files (he may keep optimising with
  them). On the laptop's annex, under `/media/andrea/annex/tmp/claude/tidypopgen/`:
  `bench_dapc/` (~3 GB), `bench_grm/` (~3 GB), `bench_ld/` (~0.5 GB),
  `test_timing/` (207 MB: the -O2 library of `e20145a2` and its source, to
  re-time the tests), and the prototypes and references `proj_proto/`,
  `ld_src/`, `plink_probe/`, `lib_migrate/` (~47 MB together); on the
  Elements HDD, under `/media/andrea/Elements1/tmp/claude/tidypopgen/`:
  `merge_vcf/` (data, builds, bcftools, outputs, worktree) and `plink_king/`
  (PLINK 2, its source, HGDP650 `.pgen`, builds, worktree).
- On manica01: `~/claude_work/tidypopgen/` (the -O2 library of
  `e3b2b69c`, logs; `king/` holds the HGDP650 `gen_tibble` (~0.7 GB), the
  libraries and scripts of the KING timings of 19 Nov; `merge_vcf/`, ~3.8 GB:
  data, bcftools, builds and outputs of the VCF job; `plink_king/`, ~1.2 GB:
  plink2, the PLINK input, builds and outputs of the KING job; `bench_inb/`:
  symlinks; `run_desktop.sh`: the copy the job ran; keep them while the
  prototypes may be re-timed; `articles_2026-11-22/`: the -O2 build of
  `e812c8d3`, its clone, `render.sh`, logs and both knits of the timed
  articles, can go); the NearEast data in
  `vignettes/articles/data/NearEastPublic/` (git-ignored, needed to
  re-render aDNA_pseudohaploids).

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
- **P3** [decide] Sex chromosomes and mtDNA, phase 2
  (`sex_chromosomes_plan.md`): ploidy per (individual, locus class) in the
  kernels, then sex-aware frequencies and missingness on X, HWE on X
  (Graffelman & Weir, as PLINK 2), diversity and Fst on X/MT, counts and
  erasure of heterozygous haploid genotypes. Which first?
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
