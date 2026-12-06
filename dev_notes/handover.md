# tidypopgen: handover

Updated 2026-12-06 (laptopX1gen14: `dev` is 1.1.0.9017 with CI green after
PR #267 LD clumping scan & re-timed articles, PR #268 pseudohaploid LD
pruning/clumping, and PR #269 parallel CI builds; earlier on 30 Nov: PRs
#257-#266 merged and their branches/worktrees/scratch deleted; 27 Nov:
1.1.0 accepted by CRAN, tagged `v1.1.0`; `main` is the release, #249).
Note: `package_split.md`, `test_times_2026-11.md` and `article_timings/`
remain only on `split_plan`; merge its living documents by hand if that
branch is merged into `dev`. For the next session: read this and
`summary.md` first. History is in `progress.md`; designs are in the topic
documents listed in `README.md`.

## Branches

All merged remote branches (`speed_*`, `avx2_hybrid`, `speed_clump_scan`,
`thread_management`, `codereview_cpp`, `ld_pseudohaploid`,
`ci-parallel-builds`, `skill`) have been deleted from `origin`. Remaining
unmerged remote branches:

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `split_plan` | dev notes only: the plan for the package split (`package_split.md`, `package_split/`) and older living documents; merge into `dev` (no code, `[skip ci]`) | `dev` at `e20145a2` | yes | no |
| `ploidy_roadmap` | Max Brown's dev notes: roadmap to arbitrary ploidy and the ploidy audit (`dev_notes/ploidy/`); not in `dev`, no PR | `dev` | yes | no |
| `as_fbm` | `gt_as_fbm()` (Aug); not in `dev`, kept (Andrea, 21 Nov) | old `dev` | yes | no |

(Old local-only merged branches `codereview_cpp` and `cr_cpp_*` may still
exist on `laptopX1`; see task 5.)

## Next tasks

### 1. **P2** [desktop] Re-time on the P-cores

- Done on 29-30 Nov: pcadapt and DAPC against `dev` on HGDP650, SGDP and
  RAD (PRs #258, #262), LD (#255), the PCA (tidypopgen-1d, #257). Left:
  `gen_tibble()` on one large VCF with the parallel parsing of #240 (not
  timed).
- Thread management (PR #254): the speed of 1 vs 8 P-cores of the
  functions that now default to `tidypopgen_cores()`, and of ADMIXTURE
  `-j` on HGDP650 (it was 0.75x with `-j3` on 800 x 20,000 loci on the
  laptop): `dev_notes/thread_management/run_speed.sh` with the -O2
  install of the PR (scripts' headers; data paths as arguments).

### 2. **P2** [claude] Next speed-ups (ranked list, 30 Nov)

- **Where things stand (6 Dec):** the compiled kernels are close to
  saturation (per-locus statistics at memory bandwidth, about 0.25 s per
  pass on SGDP; pairwise kernels at popcount throughput, AVX2 on P-cores
  and scalar on E-cores with #266; the GRM near OpenBLAS's peak in single
  precision; LD clumping window scan branchless with #267). What is left
  on data with tens of millions of loci and millions of contigs is mostly
  R-level overhead (the loci table, garbage collections over ~30M strings,
  building big tibbles) and file input. Done on 29-30 Nov: PRs #257-#267
  (`speed_<area>.md`, `ld_missing.md`).
- **Leads, in order of value** (Andrea asked to keep this list, 30 Nov;
  the first four first, as the smaller jobs where tidypopgen is slowest):
  1. `windows_pop_tajimas_d()` / `jackknife_pop_tajimas_d()` on RAD: more
     than 8 min in `dev`, probably the windows defined in R over 13M
     contigs; seconds should be possible (`speed_x87.md`).
  2. The autosome filter copies the loci table (0.8 s per call on SGDP,
     in ~40 functions): `#267` replaced `%in%` with a lookup (0.095 ->
     0.04 s on 20.7M loci) and Andrea accepted the sub-second table copy on
     20.7M loci (30 Nov), but passing the FBM columns of autosomal loci to
     the kernels would eliminate the copy (`speed_many_loci.md`, open
     questions).
  3. `gt_pcadapt()` on SGDP: bigutilsr's R tail of the robust distance
     (~5 s) and `snp_gc()` (3 s) into C++ would about halve the 17 s left
     (`speed_pcadapt.md`).
  4. By-locus outputs: `pop_global_stats(by_locus = TRUE)` costs 5-7 s
     more than the means on RAD (big tibbles; `Rcpp::no_init`, lighter
     construction).
  5. Reading and merging VCFs, which dominates the big_data and rad_seq
     articles: libdeflate (2.2x inflate; set aside by Andrea on 8 Nov),
     matching while reading, matching per chromosome in parallel
     (`vcf_merge.md`, open questions).
  6. Pairwise kernels for very many individuals (AADR, n = 17k): super-chunks
     of loci that keep a tile of pair counts in cache (each 4,096-locus
     chunk currently re-reads/re-writes ~1.2 GB of pair counts at n = 17k);
     1.5-2x there, nothing on HGDP-sized data (AVX2 for IBS/allele sharing
     was already done in #259/#266).
  7. An AVX2/FMA single-precision kernel for the internal PCA engine, for
     users without OpenBLAS (Windows, macOS): about 2-3x for them
     (`gt_pca.md`, open questions).
  8. Small: time the AADR's shared-loci count now that #257 and #259 are
     both in `dev`; KING's E-core kernel is 5% slower than the old scalar
     one (counters spilled; `speed_avx2_hybrid.md`); the memory layout of
     the `indiv_*()` counters (2-8% on AADR-DG; backlog).
  - **Changes outputs, Andrea's call:** the tidy grouped `loci_*()` still
    build two character columns of 69M values on RAD (~0.7 s): factor
    columns would be faster but change the output type.
- **How:** -O2 builds of `dev` and the branch in their own libraries on
  manica01; `dev_notes/benchmarking/bench_run.R` (suites, and per-area
  suites through `BENCH_EXTRA`, e.g. `dev_notes/speed_pcadapt/bench_extra.R`)
  and `bench_driver.sh` (A B B A A B, P-cores); `run_window.sh` and
  `run_fifo.sh` (a queue of windows with a QUIET flag that pauses other
  jobs, and gaps between windows) were used for the night of 29-30 Nov;
  datasets HGDP650, SGDP and RAD (`benchmarking.md`). The overnight folder
  on manica01 was deleted on 30 Nov: rebuild libraries and the HGDP650
  gen_tibble (`prepare_data.R`).
- **Done when:** faster by more than 5%, outputs identical to `dev` on the
  same build (last-bit differences across platforms are fine).

### 3. **P3** [decide] The GRM diagonal of pseudohaploids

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

### 4. **P3** [decide] Sex chromosomes and mtDNA, phase 2

- Design in `dev_notes/sex_chromosomes_plan.md` (phase 1 merged in #250):
  ploidy per `(individual, locus class)` in the kernels, then sex-aware
  frequencies and missingness on X, HWE on X (Graffelman & Weir, as
  PLINK 2), diversity and Fst on X/MT, counts and erasure of heterozygous
  haploid genotypes.
- Question for Andrea: which sex-aware statistics first? Recommended:
  frequencies and missingness on X first, as most others build on them.

### 5. **P3** [cleanup] Branches and scratch files

- **Done (30 Nov–5 Dec):** merged remote branches (`speed_*`,
  `avx2_hybrid`, `speed_clump_scan`, `thread_management`, `codereview_cpp`,
  `ld_pseudohaploid`, `ci-parallel-builds`, `skill`) deleted on `origin`;
  `speed_*` and `avx2_hybrid` worktrees on laptopX1 and manica01's
  `overnight/` (18 GB) and `gcc15/` (3.1 GB) deleted (30 Nov); `grm_single_precision`
  branch, worktree and laptop scratch deleted (30 Nov).
- **Kept by Andrea on manica01:** `~/project_temp/claude/tidypopgen/grm_single/`
  (25 GB) and `pca_speed/` (4 GB).
- **Still to check/delete on laptopX1** (ask Andrea first for benchmark
  files):
  - Local merged branches `codereview_cpp`, `cr_cpp_kernels`,
    `cr_cpp_pairwise`, `cr_cpp_readers`, `cr_cpp_ploidy_label`,
    `cr_cpp_indiv_threads`, `thread_management`, and worktree
    `/home/andrea/claude_scratch/tidypopgen_cr/wt_cr` (if still present).
  - Worktree `/media/andrea/annex/tmp/claude/tidypopgen_notes` (on
    `split_plan`).
  - Under `/media/andrea/annex/tmp/claude/tidypopgen/`: `revdep/` and
    `revdep.sh` (1.1.0 released), `threads/` (PR #254 measurement scratch),
    `parser_ab/` (source archives/scripts), and older benchmark files
    (`bench_dapc/` ~3 GB, `bench_grm/` ~3 GB, `bench_ld/` ~0.5 GB,
    `test_timing/` 207 MB, `proj_proto/`, `ld_src/`, `plink_probe/`,
    `lib_migrate/` ~47 MB); `/tmp/claude/tidypopgen_vcf/` (if still
    present); on Elements HDD (`/media/andrea/Elements1/tmp/claude/tidypopgen/`):
    `merge_vcf/` and `plink_king/`.
- **Still to check/delete on manica01** (ask Andrea first):
  - Under `~/project_temp/claude/tidypopgen/`: `check/` (27 Nov `R CMD check`
    output, 192 MB) and `parser_ab/` (94 MB).
  - Under `~/claude_work/tidypopgen/`: `pr_timing/` (PRs #239/#240 merged),
    `articles_2026-11-22/` (can go), and older prototype/benchmark data
    (`king/` ~0.7 GB, `merge_vcf/` ~3.8 GB, `plink_king/` ~1.2 GB,
    `bench_inb/`, `run_desktop.sh`).
  - Keep `vignettes/articles/data/NearEastPublic/` (git-ignored, needed to
    re-render `aDNA_pseudohaploids`).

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
