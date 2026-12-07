# Overheads on data with millions of loci and contigs

Per-call overheads that only show on data with tens of millions of loci
and millions of contigs (the RAD data of the rad_seq article: 56 x 17.3M
loci on 13M contigs; SGDP: 50 x 20.8M on 25 chromosomes), found in the
overnight speed-up job of 29-30 Nov 2026. Each branch of that job adds its
own section: `speed_autosomes`, the classification of chromosome names
(`R/gt_chromosome_types.R`, `chromosome_name_candidates_cpp()` in
`src/strings_in_cpp.cpp`), and `speed_popstats`, the kernel of the
population statistics of Nei (1987), `pop_stats_dip_pseudo_cpp()`
(`src/pop_stats_dip_pseudo_cpp.cpp`), used by `pop_het_obs()`,
`pop_het_exp()`, `pop_fis()` and `pop_global_stats()`.

## Chromosome types with millions of contigs (`speed_autosomes`)

About 40 functions (the population, individual and pairwise statistics, the
PCA, ...) start with `.gt_autosomes_only()`, which checks whether any locus
is on a chromosome of another type than autosomes (sex chromosomes, PAR,
MT), recognised from the names of the chromosomes (and the declared types).
With a factor of chromosomes, the names are its levels: 13,054,870 on RAD.
`chromosome_name_type_index()` classified them with
`which(!is.na(chr_names) & (nchar(chr_names) <= 15))` (the pre-filter of
the regular expression), then a dense vector of 13M types, then
`%in%` against the autosomal types: 0.45 s per call on manica01 (one
core of 4-7) after `gc()`, and more in a session, as each of the five vectors of 13M
elements (52 MB each) can trigger a full garbage collection, which with
~30M strings in memory costs 1-2.5 s (the main session's `Rprof` of
`pop_het_obs()` attributed 2.8 s to that `which()`).

### Design decisions

| decision | alternatives considered | why | date | decided by |
|---|---|---|---|---|
| Find the candidate names (at most 15 bytes, non-ASCII, or possibly declared) in one C++ pass, then apply the old tests to the candidates only | `nchar(type = "bytes")` in R; caching the level types per gen_tibble | the C++ pass allocates nothing per name; `nchar(type = "bytes")` still allocates four 13M vectors (0.07 s + GC risk); a cache needs a key for 13M levels (hashing them costs as much as classifying them) and can go stale | 2026-11-29 | Claude |
| Keep the results identical, including non-ASCII names and errors on invalid strings | a byte-length filter only | names with non-ASCII characters can have at most 15 characters but more bytes, so they stay candidates and `nchar()` counts their characters as before (and fails on invalid strings as before) | 2026-11-29 | Claude |
| A sparse result (`chromosome_name_special_types()`: indices and codes of the non-autosomal names) used by `autosomal_loci()`, `loci_type_index()` and `int_chromosome_types()` | the dense vector of types | no vector as long as the names; `loci_type_index()` skips the lookup per locus when all chromosomes are autosomes | 2026-11-29 | Claude |

### How it works

- `chromosome_name_candidates_cpp(chr_names, 15, declared)` returns the
  increasing 1-based indices of the non-missing names that have at most 15
  bytes, or a byte above 127 (non-ASCII), or are the same CHARSXP as an
  ASCII declared name. A name has at most as many characters as bytes (as
  many if it is ASCII), so every name with at most 15 characters is a
  candidate. R keeps a single CHARSXP for each ASCII string, so an ASCII
  name equals a declared ASCII name only if it is the same CHARSXP; it never
  equals a non-ASCII declared name (`match()` compares translations to
  UTF-8); and non-ASCII names are candidates anyway. So every name that the
  old code could recognise or match with a declared name is a candidate.
- `chromosome_name_special_types()` then runs the old code on the
  candidates: `nchar() <= 15`, the regular expression of the prefixes, the
  recognised names, and `match()` with the declared names (which take
  precedence). It returns the indices and the type codes of the names that
  are not plain autosomes (a name declared as an autosome is listed with
  code 1).
- `chromosome_name_type_index()` (the dense vector, still used by the VCF
  reader and the per-locus lookups) is built from it.
- `autosomal_loci()` returns `NULL` (all loci autosomal) without looking at
  the loci when no level (or integer code) has another type; with integer
  chromosomes and no special code, it no longer runs `%in%` over all loci.
  When loci are left out, it returns their types with the result, so that
  `.gt_autosomes_only()` no longer finds the types of all loci a second
  time for its message.
- `gt_chromosome_types()` (second commit) counted the loci in a table of
  all combinations of chromosome and type (7 cells per chromosome: 91M
  cells for RAD, 365 MB, then `which()` over them). With more cells than
  loci, it now counts the autosomal loci by chromosome and only the loci of
  other types by combination (same rows, in the same order); with few
  chromosomes it keeps the table of all combinations.
- Tests: `test_chromosome_types.R`, "names of all lengths and encodings are
  classified" (short, 15- and 16-character names, missing, non-ASCII and
  declared long names, a recognised name declared as an autosome), plus the
  existing tests of declared types, PARs, integer chromosomes and the
  analyses that leave out loci; "gt_chromosome_types counts the loci of
  each chromosome and type" compares it with `dplyr::count()` of the types
  of the loci, on data that take each of its two paths, with an X split by
  a pseudo-autosomal region.

### What was tried and dropped

- `nchar(chr_names, type = "bytes")`: 0.07 s instead of 0.28 s for
  `nchar()` on the RAD levels, but it keeps the 52 MB vectors, and it is
  not exact for non-ASCII names on its own.
- Counting by chromosome in `gt_chromosome_types()` for every gen_tibble:
  SGDP (25 chromosomes, 790k loci on X, Y and MT) went from 0.22 to 0.30 s
  (the subset of the chromosome index without the other loci); hence the
  table of all combinations is kept when it has fewer cells than loci.

### Correctness

- `chr_outputs.R` (in `$B/autosomes/` on manica01) loads HGDP650, SGDP and
  the four RAD variants (`rad_default`: factor of 13M contigs; `rad_names`:
  integer locus names; `rad_chromosomes` and `rad_int`: integer
  chromosomes with a sidecar), each plain, with a declared type (its first
  chromosome as MT, which leaves out loci) and with `chr_set = "human",
  par = "b37"`, and compares the digests of `.gt_autosomes_only()` (the
  `big_index` of the loci kept, and their number), `loci_chromosome_types()`
  and `gt_chromosome_types()`, and the table of types, between `dev`
  (`$B/lib_dev`) and the branch: identical in all 18 cases, for each
  commit.
- `test_chromosome_types.R` passes (44 expectations after the first
  commit, 47 after the second), and so does the whole test suite on
  manica01 (`run_suite.R`: 107 files, 5866 expectations, 0 failures; the
  10 errors, in `test_gt_admixture.R` and `test_gt_admix_methods.R`, come
  from ADMIXTURE not being installed on manica01, as on `dev`).
- `edge_cases.R` (HGDP650 with declared types for chromosomes 1 and 2, a
  pseudo-autosomal region on 2, and the same after dropping chromosome 1,
  which leaves an unused level of type MT): identical digests of the loci
  kept, `loci_chromosome_types()`, `gt_chromosome_types()` and
  `indiv_het_obs()`.
- The smoke runs of the `autosomes` suite give identical digests for every
  function on HGDP650, SGDP and RAD.

### Smoke timings (indicative)

manica01, 30 Nov 2026 01:03-01:12, cores 4-7 (P-cores, allowed for this
job while no timing window ran; the test suites ran on cores 0-3 at the
same time), `bench_run.R` with the `autosomes` suite
(`$B/autosomes/bench_extra.R`), 2 threads, one run each, seconds; `dev` is
`28d374d9`, new is `352b5249`. All digests identical.

| function | rad dev | rad new | sgdp dev | sgdp new | hgdp dev | hgdp new |
|---|---|---|---|---|---|---|
| `.gt_autosomes_only()` | 0.513 | 0.086 | 0.884 | 0.802 | 0.001 | 0.000 |
| `.gt_autosomes_only()`, a declared type | 8.235 | 4.814 | 0.690 | 0.643 | 0.055 | 0.022 |
| `loci_chromosome_types()` | 0.488 | 0.130 | 0.081 | 0.077 | 0.002 | 0.001 |
| `loci_chromosome_types()`, declared | 0.803 | 0.144 | 0.088 | 0.081 | 0.003 | 0.001 |
| `gt_chromosome_types()` | 2.133 | 0.566 | 0.253 | 0.228 | 0.008 | 0.006 |
| `pop_het_obs()` | 10.894 | 10.535 | 3.099 | 2.982 | 0.462 | 0.456 |
| `indiv_het_obs()` | 0.743 | 0.305 | 1.083 | 0.962 | 0.115 | 0.111 |
| `pairwise_king()` | 1.376 | 0.616 | 1.337 | 1.129 | 1.793 | 1.755 |

- On RAD the filter goes from 0.5 s to 0.09 s per call (and the functions
  with a fast kernel, e.g. `indiv_het_obs()` and `pairwise_king()`, from
  0.7 to 0.3 s and 1.4 to 0.6 s); `pop_het_obs()` gains only 0.4 s of its
  11 s, all in its kernel (see `speed_popstats`).
- With a declared type that leaves out one locus, the slice of the 17.3M
  rows of the loci table remains (and the garbage collections it
  triggers: 4.8 s here, 0.9 s in `chr_outputs.R`, where less memory is
  held); `dev` also found the types of all loci twice.
- SGDP leaves out its 790k loci on X, Y and MT: most of its 0.8 s is the
  slice of its 20.8M-row loci table, which this change does not touch.
- Without timing noise, `chr_outputs.R` (one call each, after `gc()`,
  cores 4-7, 23:49-23:58 and 01:04-01:08): `.gt_autosomes_only()` 0.467 to
  0.079 s on `rad_default`, 0.468 to 0.082 s on `rad_names`; with a
  declared type 4.06 to 0.86 s and 2.66 to 0.70 s; `gt_chromosome_types()`
  1.78 to 0.70 s and 1.17 to 0.53 s. The integer-chromosome variants
  (`rad_chromosomes`, `rad_int`) are unchanged (their first call reads the
  chromosome sidecar, about 2 s, which is cached).

### Timings on manica01

manica01 (i9-13900), 30 Nov 2026 01:43-02:03, the other sessions' jobs
paused (load 0.4 at the start); `dev` (`28d374d9`) against this branch
(`352b5249`), both -O2 installs; suite of `$B/autosomes/bench_extra.R`;
A B B A A B, one R process per run, 1 thread on P-core 2, 8 threads on
P-cores 0-7. Medians in seconds; every output identical in every run.
Ratio new / dev at 1 / 8 threads.

| function | HGDP650 | SGDP | RAD (`rad_default`) |
|---|---|---|---|
| `.gt_autosomes_only()` | (under 1 ms) | 0.86 → 0.79 (0.92 / 0.92) | 0.47 → 0.07 (0.15 / 0.15) |
| same, with a declared type | 0.038 → 0.022 (0.58 / 0.58) | 0.69 → 0.62 (0.90 / 0.90) | 6.02 → 3.44 (0.57 / 0.57) |
| `gt_chromosome_types()` | 0.007 → 0.007 | 0.215 → 0.215 (1.00 / 1.00) | 2.10 → 0.57 (0.27 / 0.27) |
| `loci_chromosome_types()` | 0.002 → 0.001 | 0.067 → 0.068 (1.0 / 1.0) | 0.44 → 0.09 (0.21 / 0.21) |
| same, with a declared type | 0.002 → 0.001 | 0.067 → 0.067 (1.0 / 1.0) | 0.68 → 0.15 (0.22 / 0.21) |
| `indiv_het_obs()` | 0.209 → 0.188 (0.90 / 0.97) | 1.10 → 0.99 (0.90 / 0.88) | 0.80 → 0.39 (0.49 / 0.27) |
| `pairwise_king()` | 3.418 → 3.486 (1.02 / 0.99) | 1.36 → 1.26 (0.93 / 0.92) | 1.53 → 0.73 (0.48 / 0.38) |
| `pop_het_obs()` | 0.667 → 0.668 (1.00 / 1.00) | 3.35 → 3.26 (0.97 / 0.96) | 11.23 → 10.83 (0.96 / 0.96) |

(seconds at 1 thread, dev → new.) `pairwise_king()` on HGDP at 1 thread
(1.02) does not run the changed code (all its loci are autosomal, which
both builds find from the chromosome levels); `pop_het_obs()` on RAD is
dominated by its kernel (`speed_popstats`).

### Open questions

- The slice of the loci table when loci are left out (0.8 s per call on
  SGDP, more on RAD with a declared type) could be avoided by passing only
  the FBM columns of the autosomal loci to the kernels; this is a larger
  change to about 40 functions.
- Integer chromosomes with declared types still go through
  `chromosome_index()`, which fetches the names of all codes from the
  chromosome sidecar at each call (seconds on RAD with integer
  chromosomes); this case is rare (types are rarely declared on de novo
  contigs) and was left as it is.

### Avoiding the full loci-table copy (6 Dec 2026, branch `speed_autosome_filter`)

On SGDP (20.8M loci, 790k on X/Y/MT) and RAD with a declared non-autosomal
contig, `.gt_autosomes_only()` still spent 0.6–3.4 s copying all 7 columns of
the loci table (triggering GC sweeps over RAD's ~30M strings) and re-checking
on nested method calls.

Changes (`34f3a6bd`):
- `autosomal_filter_cpp()` (`src/strings_in_cpp.cpp`): single C++ scan over
  chromosome codes (with PAR position checks only at X loci) returning
  `big_index` directly when `loci_cols = "big_index"`, or contiguous
  `(keep_start, n_keep)` / `keep_idx` otherwise.
- `slice_loci_cols_cpp()`: fast C++ column slicer using `memcpy` on contiguous
  blocks and sharing factor levels SEXP (falling back to `vctrs::vec_slice()`
  for custom S3 columns).
- `.gt_autosomes_only(.x, loci_cols = NULL)`: callers that only need
  `big_index` (or minimal columns like `chromosome`/`position`/`name`) request
  only those columns; sets internal `attr(geno, "autosomes_only") <- TRUE`
  (cleared in `gt_set_chromosome_types()` and `show_loci<-`) so nested calls
  are O(1) no-ops.

#### Timings on manica01 (7 Dec 2026)

manica01 (i9-13900), 7 Dec 2026 02:36–03:04, quiet machine; `dev` (`6e930c64`)
vs `speed_autosome_filter` (`0efb83ad`), `-O2` installs;
`dev_notes/speed_autosome_filter/bench_extra.R`, A B B A A B, 1 thread on
P-core 2, 8 threads on P-cores 0–7. Medians in seconds (`dev → new`, ratio
`new / dev`); **every output digest identical (`TRUE`)**.

| function | HGDP650 (all auto) 1t / 8t | SGDP (790k non-auto) 1t / 8t | RAD (`rad_default` / declared MT) 8t |
|---|---|---|---|
| `.gt_autosomes_only()` (all cols) | <1 ms / <1 ms | 0.720 → 0.465 (0.65) / 0.731 → 0.470 (0.64) | decl: 3.375 → 0.416 (**0.12**) |
| `.gt_autosomes_only(loci_cols = "big_index")` | 0.003 → 0.002 / 0.002 → 0.002 | 0.587 → 0.033 (**0.056**) / 0.598 → 0.034 (**0.057**) | decl: 0.706 → 0.097 (**0.14**) |
| `indiv_het_obs()` | 0.185 → 0.207 / 0.030 → 0.032 | 0.915 → 0.383 (0.42) / 0.675 → 0.120 (**0.18**) | decl: 0.788 → 0.178 (**0.23**) |
| `pairwise_king()` | 3.489 → 3.488 / 0.449 → 0.449 | 1.203 → 0.620 (0.52) / 0.707 → 0.116 (**0.16**) | plain: 0.217 → 0.154 (0.71); decl: 1.388 → 0.181 (**0.13**) |
| `pop_het_obs()` / `pop_global_stats()` | 0.574 → 0.573 / 0.084 → 0.084 | 2.423 → 1.865 (0.77) / 0.884 → 0.321 (**0.36**) | decl: 0.967 → 0.354 (**0.37**) |
| `pop_tajimas_d()` | 0.282 → 0.282 / 0.054 → 0.054 | 1.359 → 0.811 (0.60) / 0.800 → 0.240 (**0.30**) | plain: 0.252 → 0.253 (1.00) |
| `qc_report_indiv()` | 4.869 → 4.590 (0.94) / 1.682 → 1.449 (0.86) | 1.593 → 0.970 (0.61) / 0.847 → 0.208 (**0.25**) | plain: 0.435 → 0.242 (**0.56**); decl: 1.149 → 0.267 (**0.23**) |
| `gt_pca()` | 9.452 → 9.485 / 2.043 → 2.027 | 6.265 → 5.954 (0.95) / 4.078 → 3.813 (0.94) | plain: 5.104 → 5.135 (1.01) |

Note: while auditing `R/bootstrap_sfs.R`, found that `bootstrap_pop_sfs()`
calls `.gt_autosomes_only()`, whereas `bootstrap_pairwise_pop_sfs()` and
`bootstrap_nwise_pop_sfs()` do not (left unchanged here; ask Andrea whether to
fix separately).

## Population statistics (`speed_popstats`)

On RAD, `pop_het_obs()`, `pop_het_exp()`, `pop_fis()` and
`pop_global_stats()` took 11 s at any number of threads (2.5 s on SGDP),
while a pass over the genotypes takes about 0.25 s. The kernel computes the
statistics of each locus in parallel, then, after each block of 1024 loci,
added them to the genome-wide means in a serial loop, locus by locus, in
long double (x87), as R's `colMeans()` does (so that the means are
identical to those of R).

The cause: **x87 arithmetic on infinite or NaN operands takes a microcode
assist** (about 130 ns per addition instead of 3 ns: a micro-benchmark of
20M long double additions took 0.056 s with a finite sum and 2.6 s with an
infinite or NaN sum, laptopX1). At loci where only one population has data
(frequent with the missing genotypes of RAD loci), the global statistics
`Htp`, `Dstp` and `Dest` are infinite, of either sign, from the rounding of
a difference that should be 0 multiplied by `np / (np - 1) = 1 / 0`
(103,466 positive and 241,197 negative infinite values of each on RAD), as
are `Hs` and `Ht` where every population with data has a single individual
(29 and 95). Once a running sum is infinite (or NaN, after infinities of
both signs), every later addition to it takes the assist: on RAD, the five
global means that keep infinite values became NaN early, so about 86M
additions took the assist in the serial loop (86M x 130 ns = 11 s, the
whole time of the kernel). SGDP and HGDP650 have no infinite values; there
the serial loop itself (about 35 long double additions per locus, each a
load and a store of 10 bytes) was the part that did not scale.

### Design decisions

| decision | alternatives considered | why | date | decided by |
|---|---|---|---|---|
| Record whether each running sum met positive or negative infinite values, and add the infinities once, at the end | keep adding them; switch to double sums | identical to the sums in order, bit for bit (an infinite sum stays infinite, and infinities of both signs give the x87 "real indefinite" NaN either way); double sums would change the last bits of the means | 2026-11-29 | Claude |
| Update the running sums after each block in parallel, from a block buffer with the values of each statistic contiguous: a task per group (its Ho, Hs and Fis in one loop) and per global statistic (its sums with and without infinite values in one loop) | the serial loop, locus by locus; one statistic per task; a reduction of per-thread partial sums | each sum still adds its values in the order of the loci (identical results, independent of threads and block size); per-thread partial sums would change the order of the additions; with one statistic per task, each loop waited on the latency of its x87 addition, and the update was still 40% of the kernel at 1 thread on SGDP (perf); grouping the sums of a task made RAD 2.06 to 1.75 s at 1 thread and 0.91 to 0.47 s at 4 | 2026-11-30 | Claude |
| Blocks of about 2 MB of statistics, 1024 to 16384 loci (`.pop_stats_dip_pseudo()`), instead of 1024 | 1024, 4096, 16384 | two parallel regions per block: RAD at 4 threads 0.67 s (1024) and 0.47 s (16384), SGDP 0.87 and 0.65 s; HGDP (51 groups, 1608 loci per block) 0.19-0.21 s whatever the size | 2026-11-30 | Claude |

### How it works

- `RunningSum` holds the long double sum, the count and two flags of
  one statistic; `add<SKIP_INF>(v)` adds the value of the next locus:
  values that are not finite add +0 (the sum starts at +0 and can never be
  -0, so this changes nothing), infinite values set a flag, and the count
  follows the old rule (all but NaN, or only finite values for
  `mean_global_finite`). `mean()` adds +Inf and/or -Inf to the sum (once
  each) before dividing by the count, so that the means are bit-identical
  to `colMeans(na.rm = TRUE)` of the statistics by locus (including the
  sign of the NaN of infinities of both signs).
- The block buffer `b_stats` has one column of `bs` values per statistic
  (Ho, Hs and Fis of each group, then the 10 global statistics); the
  callback of each locus writes its values there, and an
  `omp parallel for` over `ngroups + 10` tasks updates the sums after each
  block, each task copying its two or three sums into local variables
  (registers) for the loop over the loci of the block.
- The statistics by locus, and their arithmetic, are unchanged.
- Tests: `test_pop_basic_stats.R`, "pop_stats_dip_pseudo_cpp means are
  colMeans with infinite values" (40 loci where a single population has
  data at 30 of them, giving infinite values of both signs or of one sign:
  the bits of every mean equal those of `colMeans()`), and the existing
  test that the results do not depend on the block size or the number of
  cores. A random check of the flag logic against the sums in order
  (40,000 vectors with infinities, NaN, -0 and denormals, 1 to 7 values per
  block) gave identical bits in every case (`flags.cpp`, not kept).

### Correctness

`probe_pop.R` (in `$B/popstats/` on manica01) saves the bits of every mean
and the digest of the bits of every statistic by locus of `dev`, and
compares the branch with them on RAD, SGDP and HGDP650, at 1 and 4 threads
and with blocks of 1024, 4096 and 16384 loci: identical in every case
(RAD has 1,034,237 infinite global statistics by locus, of both signs; SGDP
and HGDP650 none). The smoke runs of the `popstats` suite give identical
digests for every function. `edge_cases.R` (HGDP650: 300 reordered
individuals with 50,000 reordered loci, a single locus, ungrouped data, two
groups, at 1 and 3 threads, every `pop_*()` function with and without
`by_locus` and `include_global`) gives identical digests. The whole test
suite passes on manica01 (`run_suite.R`: 107 files, 5874 expectations, 0
failures; the 10 errors, in `test_gt_admixture.R` and
`test_gt_admix_methods.R`, come from ADMIXTURE not being installed on
manica01, as on `dev`).

### What was tried, and where the time goes now

- Only the flags for infinite values, with the serial loop (first
  version, not timed on its own): the micro-benchmark puts the assists at
  the whole 11 s on RAD; SGDP and HGDP650, which have no infinite values,
  would not have gained.
- One running mean per parallel task (second version): RAD 2.06 s at 1
  thread, 0.91 s at 4 (blocks of 16384); `perf record` at 1 thread on SGDP
  then showed the update of the means (`._omp_fn.0`) at 21% of the
  samples, as much as the statistics of each locus (the callback, 21%),
  and twice the sums over the genotypes (`block_sums`, 10%; the rest is
  loading the data). Grouping two or three sums per task (final version)
  gave 1.75 s and 0.47 s on RAD, 2.16 s and 0.65 s on SGDP.
- At 1 thread the kernel is now bound by the arithmetic of each locus
  (about 40 double divisions and 4 long double means for 5 groups), which
  must stay as it is for identical results: SGDP gains little at 1 thread
  (dev about 2.3-2.7 s, new 2.16 s), and gains with threads (dev does not
  scale).
- The GCC build compiles the choice of the value to add (`finite ? v :
  0.0`) to a branch in the grouped loop; an integer mask would make it
  branchless (missing genotypes come in no predictable order on RAD). Not
  tried: at most a few tenths of a second at 1 thread.
- The statistics by locus cost 5-7 s more than the means on RAD in both
  builds (3 GB of matrices for `by_locus` of all four, 1.4 GB for
  `pop_global_stats(by_locus = TRUE)`): the zero-filling and page faults of
  their allocation (Rcpp fills new matrices with zeros) and the writes.
  `Rcpp::no_init` would skip the zero-filling (every element is written).
  Not tried; a separate change.

### Smoke timings (indicative)

manica01, 30 Nov 2026, cores 4-7 (P-cores, allowed for this job while no
timing window ran; test suites ran on cores 0-3 at the same time), one
run each, seconds; `dev` is `28d374d9`, new is `05a0a4ec`. All digests
identical.

`bench_run.R`, `popstats` suite (`$B/popstats/bench_extra.R`), 2 threads
(dev 00:11-00:14, new 01:20-01:22):

| function | rad dev | rad new | sgdp dev | sgdp new | hgdp dev | hgdp new |
|---|---|---|---|---|---|---|
| kernel (`.pop_stats_dip_pseudo()`) | 10.323 | 0.815 | 2.284 | 1.017 | 0.460 | 0.302 |
| `pop_het_obs()` | 10.958 | 1.290 | 2.954 | 2.013 | 0.463 | 0.299 |
| `pop_het_exp()` | 10.935 | 1.325 | 2.992 | 1.963 | 0.465 | 0.299 |
| `pop_fis()` | 10.835 | 1.351 | 2.949 | 2.029 | 0.460 | 0.307 |
| `pop_global_stats()` | 10.615 | 1.295 | 2.954 | 1.991 | 0.459 | 0.311 |
| `pop_global_stats(by_locus = TRUE)` | 12.934 | 9.537 | 4.481 | 3.808 | 0.500 | 0.615 |
| `pop_het_obs()`, ungrouped | 3.254 | 1.002 | 2.382 | 1.401 | 0.202 | 0.081 |

The exported functions include `dev`'s autosome filter in both builds
(0.45 s per call on RAD, 0.7-1.1 s on SGDP, which leaves out its loci on
X, Y and MT; see `speed_autosomes`). The hgdp `by_locus` run of the new
build is a single run (0.35 s in an earlier run of the previous version,
whose by-locus path is the same): to be checked in the timing window.

The kernel alone (`probe_pop.R`, `pop_stats_dip_pseudo_cpp()`, means
only, blocks of 16384; the new build at 01:16-01:20, dev at 01:20-01:21
while a smoke run used the same cores, so dev's numbers are slightly high):

| dataset | dev 1 thread | new 1 thread | dev 4 threads | new 4 threads |
|---|---|---|---|---|
| rad | 10.3 (at 2 threads) | 1.75 | 10.3 (at 2 threads) | 0.47 |
| sgdp | 2.72 | 2.16 | 2.35 | 0.65 |
| hgdp | 0.72 | 0.73 | 0.49 | 0.21 |

### Timings on manica01

manica01 (i9-13900), 30 Nov 2026 02:31-03:00, the other sessions' jobs
paused (load 0.5 at the start); `dev` (`28d374d9`) against this branch
(`05a0a4ec`), both -O2 installs; suite of `$B/popstats/bench_extra.R`
(`kernel` is `pop_stats_dip_pseudo_cpp()` alone; the exported functions
include `dev`'s autosome filter in both builds); A B B A A B, one R process
per run, 1 thread on P-core 2, 8 threads on P-cores 0-7. Medians in seconds
at 1 / 8 threads, dev → new; every output identical in every run.

| function | HGDP650 (51 groups) | SGDP (5 groups) | RAD (4 groups) |
|---|---|---|---|
| kernel | 0.67 → 0.57 / 0.30 → 0.084 | 2.71 → 1.91 / 1.95 → 0.30 | 10.77 → 1.58 / 10.26 → 0.26 |
| `pop_het_obs()` | 0.67 → 0.58 / 0.29 → 0.084 | 3.46 → 2.69 / 2.77 → 1.15 | 11.24 → 2.06 / 10.89 → 0.73 |
| `pop_het_exp()` | 0.67 → 0.57 / 0.29 → 0.084 | 3.35 → 2.58 / 2.63 → 1.03 | 11.24 → 2.05 / 10.75 → 0.74 |
| `pop_fis()` | 0.67 → 0.57 / 0.29 → 0.084 | 3.35 → 2.58 / 2.61 → 1.04 | 11.24 → 2.05 / 10.77 → 0.73 |
| `pop_global_stats()` | 0.67 → 0.57 / 0.29 → 0.084 | 3.35 → 2.58 / 2.70 → 1.03 | 11.24 → 2.05 / 10.85 → 0.73 |
| `pop_global_stats(by_locus = TRUE)` | 0.88 → 0.78 / 0.50 → 0.29 | 4.73 → 4.02 / 4.08 → 2.42 | 17.30 → 8.15 / 16.95 → 6.79 |
| `pop_het_obs()` ungrouped | 0.26 → 0.14 / 0.17 → 0.028 | 2.42 → 1.65 / 2.17 → 0.87 | 3.49 → 1.39 / 3.27 → 0.64 |

The single run of `pop_global_stats(by_locus = TRUE)` on HGDP that looked
slower in the smoke runs (0.50 → 0.62 s) was noise: 0.89 / 0.58 here. What
is left on SGDP and RAD is mostly the autosome filter (`speed_autosomes`)
and, with `by_locus`, building the by-locus tibbles.

### Grouped `loci_*()` on RAD and SGDP

Not the same cause: grouped `loci_alt_freq()` on RAD at 4 threads takes
3.6 s with `type = "tidy"` (the default) and 0.27 s with `type =
"matrix"`, and its kernel 0.24 s (`rprof_grouped.R`, `dev`). `Rprof`: 48%
in `tibble::new_tibble()` and 12% in `t()` of `format_grouped_output()`,
which builds a long tibble of 17.3M x 4 = 69M rows (the locus names
repeated for each group, the group column, the values), with the garbage
collections that these vectors trigger. Left for later: a lighter tidy
output (e.g. a factor or compact representation of the repeated names)
would change the output.

### Open questions

- Whether to make the choice of the value to add branchless, and to skip
  the zero-filling of the by-locus matrices (`Rcpp::no_init`), as further
  commits (see above); neither changes the results.
- Other kernels that accumulate long double sums of values that can be
  infinite (`window_sums_cpp()`, `tajimas_d_window_sums.cpp`, `sfs_cpp.cpp`)
  may pay the same assists within windows that contain infinite values;
  not checked.
