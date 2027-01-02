# Benchmarking tidypopgen's compiled code

How to check that a change to the C++ in `src/` (or to the R code around
it) costs nothing on the standard diploid path: the builds, the machine,
the datasets, the scripts and how to read their output. It was set up for the
C++ review of November 2026 (branch `codereview_cpp`), which merged the
diploid and polyploid code paths only where this cost nothing, and is meant
to be reused by every session that changes a kernel or adds a feature on a
hot path. The scripts are in `dev_notes/benchmarking/`; the numbers of each
benchmark go in the topic document of the work (e.g.
`code_review_2026-11_cpp.md`), not here.

## Design decisions

| decision | alternatives considered | why | date | decided by |
|---|---|---|---|---|
| Time only on manica01, on the P-cores, with the other sessions' jobs paused (P- and E-cores) | the laptop; P-cores only paused | the laptop throttles and has 4 cores; the kernels read the FBM at memory bandwidth, so busy E-cores (shared L3, power limit) skew multi-thread runs | 2026-11-28 | Andrea / Claude |
| 1, 2, 4 and 8 threads | 1 and 8 only | a change can help at one thread and hurt at eight (memory-bound kernels, false sharing, serial scatters) | 2026-11-28 | Andrea |
| Four datasets: HGDP650, AADR (all, and a compact copy of its `.DG` high-coverage diploids), SGDP (big_data article), RAD (rad_seq article) | HGDP only | per-locus overheads only show with many loci and few individuals (SGDP, RAD: 17-21M loci); per-genotype costs with many individuals (AADR: 17,468 x 1.23M) | 2026-11-28 | Andrea |
| One R process per run, balanced order A B B A A B, medians and ranges | `bench::mark()` in one process | separate processes keep page cache, heap and loaded DLLs from leaking between versions; the order cancels drift | 2026-11-28 | Claude |
| Digest of every output compared between versions | eyeballing a few values | a refactor must give identical results; the digest catches any change, including NA vs NaN | 2026-11-28 | Claude |
| A memory check: a standard workflow on HGDP650 with R capped at 1 GB, page cache included (`memory_check/`) | a simulated dataset larger than the cap (2 GB, 1 GB cap); HGDP650 with 512 MB | real data already on both machines; R holds 340-430 MB, so the 670 MB backing file does not fit beside it; at 512 MB `gt_pca()` is killed, too tight to be a fair bar | 2026-11-29 | Andrea |

## How it works

### Builds

- Never time a `load_all()` build: it compiles at -O0 (2-3x slower).
- Each version is installed into its own library from a source archive:

  ```sh
  B=~/project_temp/claude/tidypopgen/<job>
  git archive <commit> | ssh manica01 "mkdir -p $B/src_<label> && tar -x -C $B/src_<label>"
  ssh manica01 "cd $B && TMPDIR=$B/rtmp MAKEFLAGS=-j2 taskset -c 8-23 \
    R CMD INSTALL --no-test-load --library=$B/lib_<label> src_<label>"
  ```

  The branches need not be pushed. R's default flags on manica01 are
  `-g -O2 -fno-omit-frame-pointer`, so the same build serves `perf`.
- On manica01 everything goes under `~/project_temp/claude/tidypopgen/`
  (exempt from the antivirus), never `/tmp` or other home folders.

### Datasets

| key | what | size | grouping |
|---|---|---|---|
| `hgdp` | HGDP650 from the article data (`hgdp650.qc.hg19.bed`), built by `prepare_data.R` | 1,043 x 643,733 | 51 populations |
| `aadr` | AADR v62 1240k (`~/project_temp/claude/rnorne/article_data/aadr/`, read in place), all stored as diploids | 17,468 x 1,233,013 | (4,275 populations: too many for grouped runs) |
| `aadr_dg` | the high-coverage diploid genomes of the AADR (`.DG` populations), as a compact copy (`make_aadr_dg.R`) | 3,764 x 1,233,013 | 26 arbitrary groups (their 287 populations give 41,041 pairs, so that pairwise Fst would time the per-pair arithmetic only) |
| `sgdp` | the big_data article's merged SGDP subset (`vignettes/articles/data/sgdp/all_subset.gt`) | 50 x 20,761,293 | 5 arbitrary groups |
| `rad` | the rad_seq article's `rad_default.gt` | 56 x 17,303,683 | strata file |
| `rad_int` | the same with names and chromosomes as integers (`rad_int.gt`) | 56 x 17,303,683 | strata file |
| `sexbig` | simulated, with X, Y and MT (`make_sex_data.R`, 1 GB) | 2,000 x 500,000 | 5 populations |

Paths are set in `bench_env.sh`; the article data live in
`~/git/tidypopgen/vignettes/articles/data/` on manica01 (git-ignored).

Do not time a row subset of a large dataset read in place: the FBM stores
each locus as a contiguous column of all individuals, so `x[rows, ]` of the
17,468-row AADR touches every page of its 21.5 GB on each pass, and every
kernel becomes a test of memory bandwidth. Make a compact copy with
`gt_update_backingfile()` instead (as `make_aadr_dg.R` does).

### Scripts (`dev_notes/benchmarking/`)

- `bench_env.sh`: paths (source it).
- `prepare_data.R <lib>`: builds the HGDP650 gen_tibble with populations.
- `make_aadr_dg.R <lib>`: builds the compact `aadr_dg` copy (4.6 GB).
- `make_sex_data.R <lib> <dir>`: simulates `sexbig`, with sex chromosomes.
- `window_cr27.sh <commit>`: the window of the review of January 2027, with its
  own suites (`bench_extra_cr27.R`) and the usual ones; not run yet.
- `window_pw.sh`, `window_kn.sh`, `window_pw2.sh`, `window_cr.sh`: the
  timing windows of the C++ review of November 2026, as examples of a window
  script: a list of phases (driver calls) in order of priority, each with an
  estimate of its minutes; a phase is skipped if it would end after the
  window's deadline (epoch seconds in `results/deadline_<window>`, agreed
  with the other users of the machine), and leaves a marker when done, so
  that a rerun continues where it stopped; the log has the start and end
  times and the load. A window may first build its library and its inputs
  (all cores), then waits for the load to fall below 1.
- The `readers` suite (dataset `files`) times `gen_tibble()` on the HGDP
  `.bed`, the HumanOrigins `.geno` (`NearEastPublic`), a phased VCF made
  from the SGDP subset (2 million variants, `window_cr.sh` makes it), the
  RAD `discosnp.vcf` (27 GB, 18.6M loci, integer names and chromosomes) and
  the SGDP `all_subset.vcf.gz`, and `gt_merge_vcfs()` on 10 SGDP VCFs; each
  result is reduced to the md5 of its backing file and sidecars and the
  digest of its loci, and its files are removed.
- `bench_run.R <lib> <dataset> <threads> <suite> <out.rds> <label>`: loads
  one library and one dataset, reads the backing file once (warm cache),
  then times each function of a suite once and stores its elapsed time, the
  digest of its output, any error and the load. Suites: `locus`
  (per-locus and per-individual kernels), `grouped` (grouped kernels and
  population statistics, incl. `pairwise_pop_fst()` with the three methods),
  `pairwise` (KING, IBS, allele sharing, LD clumping and pruning, ROH, PCA),
  `only` (the functions named in `BENCH_ONLY`, comma-separated). Add a
  function to the suite when you add a kernel.
- `bench_driver.sh <tag> <labelA> <libA> <labelB> <libB> <dataset> <suite> "<threads>"`:
  for each thread count, runs A B B A A B, one process per run; 1-thread runs
  pinned to P-core 2, multi-thread runs to P-cores 0-7 with
  `OMP_PROC_BIND=close OMP_PLACES=cores`, and `OMP_NUM_THREADS`,
  `OPENBLAS_NUM_THREADS` and `n_cores` all set to the thread count.
- `bench_summary.R <results dir> <labelA> <labelB>`: medians and ranges per
  dataset, function and thread count, the ratio B/A, and whether all
  digests agree; writes `summary.csv`.
- `window_unr.sh`, `window_unr2.sh`, `window_6b.sh`, `window_6c.sh`,
  `window_7.sh`: the later, shorter windows (1 and 4 threads only, as
  Andrea asked when time was short; no deadline, `after_window*.sh`-style
  launchers waited for the previous window to finish).
- Laptop checks without timing: `fn_calls.R` and `count_all.sh` count
  instructions per call (see "Counting instructions per call");
  `loop_layout.py` and `audit_loops.py` flag badly placed loop branches
  (see "Code placement").
- `king_calls.R` and `king_counters.sh`: per-process hardware counters of
  KING on manica01's P-cores, in two groups of events (instruction supply;
  stalls, misses and split loads).
- `results_2026-11/`: the summaries of every phase of the review, the
  window logs, the KING counters, and a README mapping each file to its
  two builds.
- `subset_bench_run.R` and `subset_make_data.R`: R-level timing of the
  subsetting of a diploid gen_tibble (`[`, `filter()`, `slice()`,
  `vec_slice()`, `group_map()`, `group_split()`, single-row subsets) with
  `bench::mark()`, for changes to the vctrs methods of the genotypes
  column; R-level code can be timed on the laptop only roughly (runs of
  one build fell in slow stretches there): use a quiet P-core.

### Procedure

1. Build the baseline and the candidate (above); smoke-test the suites on
   the E-cores (`taskset -c 8-23`, untimed) while the machine is busy.
2. List the other Claude sessions (`ListAgents`) and check `uptime` and
   `top`: ask the owners of any jobs on manica01 to pause them (P- and
   E-cores) for the window; wait for their confirmation and for the load to
   drop below 1. Agree on an end time, estimate each phase from the smoke
   tests (a run at 1 thread takes about as long as a smoke run on 2 loaded
   E-cores; loading a dataset with 20M loci takes 10-20 s per run, which
   adds up over 24 runs), set the deadlines, and keep to them: the other
   jobs wait for you. Build every library before the window starts:
   compiling during a window skews the timings.
3. Run the driver for each dataset and suite the change touches, e.g.

   ```sh
   cd ~/project_temp/claude/tidypopgen/<job>
   nohup scripts/bench_driver.sh kern dev $PWD/lib_dev new $PWD/lib_new hgdp locus "1 2 4 8" &
   ```

4. Summarise (`bench_summary.R results/<tag> dev new`); tell the other
   sessions the machine is free.
5. Accept a change only if every output digest agrees (unless the change is
   meant to alter outputs) and no median is slower than the baseline beyond
   the run-to-run range (about 5%). Otherwise profile it (`perf record -g`
   on the installed library; `perf_event_paranoid` is 1 on manica01 since
   28 Nov 2026) and fix or drop it.
6. Record the summary table, the machine, the commits and the load in the
   topic document of the work.

### Code placement: check the instructions before blaming a change

A tight loop can run 10-20% faster or slower only because the linker put
it at a different address, when other code of the package changed. In the
C++ review (28 Nov 2026), `pairwise_ibs()` was 9-18% slower than `dev` on
manica01 and 19% faster on the laptop with byte-identical instructions
(`perf stat -e cycles:u,instructions:u`: same instructions, different
cycles; on the laptop, `idq.mite_uops` showed half the micro-operations
coming from the legacy decoders).

What matters is where the loop's closing compare-and-branch falls:

- if the pair straddles a 64-byte line, recent Intel cores (the i9-13900)
  do not fuse it into one micro-operation;
- if it crosses or ends on a 32-byte boundary, Skylake-family cores (the
  i7-10510U, many clusters) pay the microcode fix of the JCC erratum.

The 66-byte IBS loop closed at bytes 61-65 when it started a line (bad on
both), and `dev`'s happened to start 48 bytes in (clean) on manica01 and 32
bytes in (bad) on the laptop. Aligning the loop (`PW_ALIGN_LOOPS`, GCC's
`align-loops=64`) only made the placement deterministic, and here
deterministically bad; the fix was to align and then unroll the word loop
twice, so that every hot word loop closes well inside a 32-byte window.

Which loops care: only small loops whose speed is limited by decoding
instructions, i.e. ALU- or popcount-dense bodies of a few dozen to ~200
bytes with high IPC (the pairwise row kernels, the AVX2 KING kernel).
Loops limited by memory loads (the per-locus lookup-table engine
`LutSums`, the per-individual kernel `gt_ind_het_na_counts`, the grouped
`block_sums`) or by the single popcount port (the LD r^2 loops, 4-9
popcounts per word) do not: between the builds of the review their loops
moved, some from clean to straddling a line, with timings within 3% (LD
clump and prune identical in windows 1 and 4).
The window scan of clumping is the exception with few individuals (SGDP,
50 genomes): there it was ~85% of the time and branch-bound, and placement
moved it by 9%; since PR #267 it has no branch per locus (`ld_missing.md`).

- When a kernel you did not change is slower, compare
  `perf stat -e cycles:u,instructions:u` and the disassembly of the two
  builds before looking for a cause in the code.
- `benchmarking/loop_layout.py <so> [regex]` lists the loops of the row
  kernels (or of the functions matching regex) with flags for a badly
  placed closing branch ("x64", "jcc32"); `benchmarking/audit_loops.py
  <so>` does it for every small loop of a build. After changing a
  decode-limited kernel, check its loops and keep them aligned and clean
  (with GCC 13 at -O2; other compilers lay code out differently, and clang
  ignores the alignment attribute).
- Re-run the final benchmark on the combined branch, not only on each
  piece: merging branches moves the code again.

Data placement matters as much as code placement. KING's AVX2 kernel swung
by up to 23% between builds and thread counts with identical instructions
(single-threaded AADR-DG 83-102 s), and aligning its loop only moved the
swing around. `perf stat` showed no change in instructions, front-end,
branch misses or ports, only in cycles with nothing executing, and
`mem_inst_retired.split_loads` found the cause: 11-32% of its 32-byte
loads straddled two cache lines, because its planes buffer was a
`std::vector` (16-byte aligned) whose position depended on the heap
state. Starting the buffer on a 64-byte boundary (`pw_align64()`) removed
them (`0f1c3a42`). So:

- when the cycles of a kernel change and its instructions do not, count
  `cycle_activity.stalls_total`, `cycle_activity.stalls_l1d_miss`,
  `idq.dsb_uops` / `idq.mite_uops` and `mem_inst_retired.split_loads`
  (`cpu_core/<event>/u` on manica01's P-cores; the `topdown-*` events
  cannot be counted per process) before changing code;
- buffers read with SIMD loads wider than 16 bytes should be aligned to
  64 bytes by design.

### Counting instructions per call: a quick check on the laptop

Instruction counts (`instructions:u`) do not depend on the load or the
temperature, so a busy laptop measures them as well as the desktop. This
finds a slower code path in minutes, and checks a fix before booking
desktop time; wall times on the desktop remain the final judge (cycles,
memory and code placement are not in the count).

- `benchmarking/fn_calls.R <lib> <expr> <K> [<gt>]` loads a gen_tibble
  (`g` is its genotypes) and evaluates `<expr>` K times;
  `benchmarking/count_all.sh` (an input file of `name|expr|gt` lines) runs
  it under `taskset -c 2 perf stat -e instructions:u,cycles:u` for K = 1
  and K = 11, for each library. The difference divided by 10 is the count
  per call, without the cost of loading the data (which is most of the
  run). The cycles are only indicative on the laptop.
- Then `perf record -e instructions:u` and `perf report --sort dso,sym`
  of the two builds show which function holds the extra instructions.
- Data with many loci and few individuals (e.g. 50 x 5M, simulated) shows
  the per-locus overheads, which large samples hide.

In the C++ review (28 Nov 2026), the unified per-locus kernels ran 4-12%
more instructions than `dev`'s dedicated ungrouped ones (1.3 G instead of
1.2 G per `loci_alt_freq()` call on 50 x 5M): the callback run at each
locus looped over a run-time number of groups and tested `as_counts` /
`freq_only`. A single-group branch in `alt_valid_counts()` and one callback
per output layout brought them back to `dev` or 3-4% below. Lesson: when
merging a dedicated ungrouped kernel into a grouped one, keep the
one-group case on a path where the group index is the constant 0.

### Memory check: the whole workflow in 1 GB

`memory_check/run_check.sh <lib> <out_dir>` runs `memory_check/workflow.R`
(from `gen_tibble()` on the HGDP650 `.bed` to QC, filtering, KING, Fst, LD
pruning and clumping, PCA, DAPC, a new backing file, imputation, export,
saving and loading) under a 1 GB cap of the user's systemd (no root), from
a cold page cache, and records the peak anonymous memory of each step and a
hash of its result. Run it with the build of `dev` and that of a change that
touches memory (kernels, readers, per-locus or per-individual allocations),
and compare: both must pass, with the same hashes and no step much higher.
How to run it, the reference results and what was learnt are in
`memory_check/README.md`.

## Numbers

Final results of the C++ review (manica01, 28 Nov 2026), against `dev`
(`29603e19`), medians of 3 runs each in the order A B B A A B; all outputs
identical except `g_loci_alt_freq` (NaN in dev, NA now, intended).
`results_2026-11/` has every phase; ratios are new / dev.

| functions | data | 1 thread | 4 threads | build (phase) |
|---|---|---|---|---|
| `pairwise_king()` | HGDP (1,043 x 643k) | 0.925 | 0.741 | al (w7) |
| `pairwise_king()` | AADR-DG (3,764 x 1.23M) | 0.930 | 0.739 | al (w7) |
| `pairwise_ibs()` | HGDP / AADR-DG | 0.949 / 0.914 | 0.948 / 0.866 | al (w7) / unr (w5) |
| `pairwise_allele_sharing()` | HGDP / AADR-DG | 0.980 / 0.956 | 0.965 / 0.897 | unr (w5) |
| `pairwise_king()` without AVX2 | HGDP | 0.938 | 0.831 | unr (w5) |
| `gt_pca()`, IBS with frequencies | HGDP | 0.965, 0.995 | 0.983, 0.993 | unr (w5) |
| `loci_ld_clump()` / `loci_ld_prune()` | HGDP | 0.544 / 0.428 | 0.580 / 0.569 | cr2 (w4) |
| per-locus suite (`loci_*`, `qc_report_loci`, `indiv_*`) | HGDP, AADR-DG, SGDP, RAD | 0.97-1.03 (`indiv_*`, single-threaded: 0.98-1.05) | 0.97-1.03 | cr3 (w4) |
| grouped suite (incl. Fst, `pop_*`) | HGDP | 0.99-1.03 | 0.99-1.01 | cr3 (w4) |
| readers (`.bed`, GENO, VCF plain/gz/phased, merge of 10 VCFs) | HGDP, HO, SGDP, RAD | 0.985-1.005 | 0.996-1.009 | cr2 (w4) |
| `gt_pca()` after the PCA fixes (against `ef0e99b6`) | HGDP / AADR-DG | 0.994 / 1.002 | 0.904 / 0.982 | new (w8) |
| subsetting diploid data after the ploidy fixes (against `ef0e99b6`) | 1,000 and 17,000 individuals | 0.94-1.01 | (one core) | tip (`ws_subset_diploid`) |
| final regression check: per-locus, pairwise, grouped, `predict()`, `rbind()`, readers | HGDP, AADR-DG, SGDP | 0.96-1.05 (pairwise down to 0.43) | 0.95-1.04 (`loci_maf()` on SGDP 1.24 before `a16cddfa`) | final (`wf_*`) |
| per-locus suites on the final code | HGDP, AADR-DG, SGDP | 0.97-1.02 (`loci_maf()` on SGDP 0.98) | 0.97-1.03 | last (`wt_*`) |
| `indiv_het_obs()`, `indiv_missingness()` with `n_cores` | HGDP / AADR-DG / SGDP | 0.99 / 1.02-1.08 / 0.73-0.83 | 0.28-0.29 / 0.27-0.29 / 0.35-0.70 (8 threads: 0.14-0.64) | indiv (`wi_*`), last (`wt_ind_*`) |
| memory of `loci_maf()` per call (SGDP, 20.8M loci) | SGDP | 339 MB (dev 339, final 498) | | last (`diag_maf_tip.txt`) |

The `indiv_*` rows of the per-locus suites call the functions with their
default `n_cores`; `bigstatsr::nb_cores()` returned 1 in the benchmark
processes (`OMP_NUM_THREADS` set, pinned with `taskset`), so those rows ran
on one thread at "4 threads" too. The `indiv_*_nc` rows pass `n_cores`.
For the one-thread cost on AADR-DG (same instructions, +8.7% cycles,
`counters_tip.txt`), see section 6 of `code_review_2026-11_cpp.md`.

Run times of the suites with the `dev` build (sums of the medians, 1
thread, quiet machine): HGDP locus 1.4 s, grouped 21 s (Nei87 and WC84 Fst
6 s each), pairwise 40 s (PCA 13.5 s); AADR-DG locus 7.9 s, KING 90 s, IBS
90 s, allele sharing 113 s; SGDP locus 4.6 s, RAD locus 4.2 s; readers: RAD
VCF 18 s, SGDP VCF 41 s, merge of 10 SGDP VCFs 28 s. Window 2 (per-locus
and grouped suites on four datasets, 1, 2, 4 and 8 threads) took 3 hours;
window 4 (readers, pairwise and per-locus, 1 and 4 threads) 1 hour.

## Open questions

- Pairwise kernels for many individuals (claude_jobs#5): each 4,096-locus
  chunk re-reads all per-pair counts; super-chunks and an AVX2 kernel for
  IBS and allele sharing are untried.
- The machine state can still move single-threaded kernels by a few per
  cent between windows (dev's KING on AADR-DG: 89.7-100.4 s across the
  day); compare builds within one window, never across windows.
