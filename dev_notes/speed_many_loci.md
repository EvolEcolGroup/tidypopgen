# Overheads on data with millions of loci and contigs

Per-call overheads that only show on data with tens of millions of loci
and millions of contigs (the RAD data of the rad_seq article: 56 x 17.3M
loci on 13M contigs; SGDP: 50 x 20.8M on 25 chromosomes), found in the
overnight speed-up job of 29-30 Nov 2026. Each branch of that job adds its
own section: this one is `speed_autosomes`, the classification of
chromosome names (`R/gt_chromosome_types.R`,
`chromosome_name_candidates_cpp()` in `src/strings_in_cpp.cpp`).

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
