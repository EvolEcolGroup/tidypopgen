# The tidy output of grouped `loci_*()` (overnight job, 30 Nov 2026)

Branch `speed_gloci`, from `dev` at `28d374d9`.

## The problem

On RAD (56 individuals x 17.3M loci, 4 populations) at 4 threads, grouped
`loci_alt_freq(xg)` took 3.6 s with the default tidy output, against 0.27 s
with `type = "matrix"` and 0.24 s for the kernel alone: the tidy tibble has
69M rows (4 groups x 17.3M loci). Rprof put the time in
`tibble::new_tibble()` and `t()`. One function builds the tidy output of
grouped `loci_alt_freq()`, `loci_maf()`, `loci_missingness()`, `loci_hwe()`
and `loci_pi()`: `format_grouped_output()` in `R/loci_alt_freq.R`
(`format_grouped_counts()` for `loci_alt_freq(as_counts = TRUE)`).

`format_grouped_output()` already built the tibble directly (no pivot):
`t()` of the loci x groups matrix for the `value` column, then
`rep(loci_names, each = n_groups)` and `rep(group, times = n_loci)` for the
other two columns, inside the call of `new_tibble()` (so Rprof charged the
`rep()` calls, forced as promises, to `new_tibble()`). Each of these
vectors has 69M elements (552 MB for doubles and for character vectors), and
on data of this size much of the cost is not the copying itself but the
garbage collections that the allocations trigger: when a long vector does
not fit in R's heap, R collects all generations (going through every string
of the loci table and of the character columns already built) before it
grows the heap. This is clearest in the first call of a session, while the
heap is still small: dev took 5.1 s for the first `loci_alt_freq(xg)` and
about 1 s for the next grouped tidy outputs on the same data.

The counts (`as_counts = TRUE`) were worst: two column subsets of the
kernel's loci x (2 x n_groups) matrix, then two `t()`, four extra vectors
of 552 MB.

## The design

- The kernels (`grouped_alt_freq_cpp()`, `grouped_missingness_cpp()`,
  `gt_grouped_hwe()`, `gt_grouped_pi()`) take `by_locus`: they then return a
  plain vector (no dimensions) with the groups of each locus next to each
  other, i.e. already in the order of the rows of the tidy output, and
  `grouped_alt_freq_cpp(as_counts = TRUE)` returns a list of two such
  vectors, `n_alt` and `n_valid`. `format_grouped_output()` and
  `format_grouped_counts()` use them as columns as they are (no `t()`, no
  copy). The grouped methods ask for this layout when `type = "tidy"`.
- The matrix layout keeps its own call of the kernels (a separate branch,
  so the code run per locus for the matrix and the ungrouped outputs does
  not change), except in `gt_grouped_hwe()`, where the position of each
  value is computed with two strides (the exact test dominates there).
- `loci_hwe()` sets empty groups to NA in either layout (`rep_len()` of the
  logical index of the empty groups for the vector).
- The group column is built before the loci column, so that the
  collections triggered by allocating the loci column do not go through a
  character column with one distinct string per locus (only one with a few
  distinct strings). Measured with the rest of the change, not separately.

Outputs are unchanged, bit for bit (same columns, types, attributes and row
order).

## Correctness

- `identical()` (digests) of every output type of the five grouped
  functions, dev against the new build, on RAD at 4 threads: tidy
  (frequencies, counts, MAF, missingness proportions and counts, HWE, pi),
  matrix and list: all identical; the same 16 outputs on HGDP650: all
  identical. SGDP (tidy outputs): see the report of the job
  (`$B/gloci/cmp_sgdp_{dev,new}.rds` on manica01).
- Test files with the new build (manica01): `test_loci_freq.R` (183
  expectations), `test_loci_hwe.R`, `test_loci_missingness.R`,
  `test_loci_pi.R`, `test_loci_pi_polyploid.R`: all pass. The full suite was
  not run (no gap long enough).
- New test in `test_loci_freq.R`: for each of the five functions, with an
  empty group (`.drop = FALSE`), the tidy output is identical to the matrix
  output pivoted by the old path (`format_grouped_output()` of the matrix),
  and the tidy counts to the two matrices pivoted by
  `format_grouped_counts()`. The existing tests compare the tidy outputs
  with `tidyr::pivot_longer()` and cover several grouping variables.

## Smoke timings (P-cores 4-7 of manica01 between timing windows, indicative)

RAD, 4 threads, one run of each build, the functions in this order in one
R process (`gloci_cmp.R`), elapsed seconds:

| output | dev | new |
|---|---|---|
| `loci_alt_freq()` tidy (first call) | 5.11 | 3.00 |
| `loci_alt_freq(as_counts = TRUE)` tidy | 4.00 | 1.02 |
| `loci_maf()` tidy | 1.59 | 1.51 |
| `loci_missingness()` tidy | 0.97 | 0.86 |
| `loci_missingness(as_counts = TRUE)` tidy | 0.99 | 0.87 |
| `loci_hwe()` tidy | 1.17 | 1.16 |
| `loci_pi()` tidy | 0.99 | 0.94 |
| matrix and list outputs (all five) | 0.20-0.83 | the same |

HGDP650 (51 groups x 643k loci, 33M rows), the same order, 4 threads:

| output | dev | new |
|---|---|---|
| `loci_alt_freq()` tidy (first call) | 0.867 | 0.735 |
| `loci_alt_freq(as_counts = TRUE)` tidy | 0.984 | 0.493 |
| `loci_maf()` tidy | 0.626 | 0.605 |
| `loci_missingness()` tidy | 0.476 | 0.451 |
| `loci_missingness(as_counts = TRUE)` tidy | 0.476 | 0.434 |
| `loci_hwe()` tidy | 0.643 | 0.708 |
| `loci_pi()` tidy | 0.480 | 0.458 |

In that run the matrix and list outputs (run after the tidy ones, in the
same process) were 20-40% slower in the new build, although their code did
not change (except the strides of `gt_grouped_hwe()`). Four more runs of
the matrix outputs alone, alternating the builds (dev, new, dev, new), gave
the same times for both (e.g. `loci_hwe()` 0.276, 0.280, 0.278, 0.277 s;
`loci_alt_freq()` 0.210, 0.210, 0.215, 0.224 s): no slowdown. The tidy
`loci_hwe()` (0.64 against 0.71 s, one run) is for the timing window to
settle.

The gain is largest where dev made the most copies (the counts) and in the
first call of a session (the collections that grow the heap). Once the heap
has grown, a tidy output still costs about 0.7 s more than the matrix on
RAD: two character columns of 69M strings (`rep()` sets each element with
`SET_STRING_ELT()`), which the tidy format needs.

## Timings on manica01

manica01 (i9-13900), 30 Nov 2026 04:18-04:57, the other sessions' jobs
paused (load 0.56 at the start); `dev` (`28d374d9`) against this branch
(`1d24ad5d`), both -O2 installs; `$B/gloci/window.sh` (the six tidy
grouped functions; HGDP650 at 1 and 8 threads, SGDP at 8, RAD at 4 and 8);
A B B A A B, one R process per run, 1 thread on P-core 2, more on P-cores
0-7. Medians in seconds, dev → new (ratio); every output identical in
every run.

| function (tidy) | HGDP650, 1 / 8 threads | SGDP, 8 threads | RAD, 4 / 8 threads |
|---|---|---|---|
| `loci_alt_freq()` | 1.04 → 0.89 (0.85) / 0.88 → 0.72 (0.82) | 1.61 → 1.31 (0.81) | 5.02 → 2.92 (0.58) / 5.01 → 2.89 (0.58) |
| `loci_alt_freq(as_counts = TRUE)` | 1.17 → 0.64 (0.54) / 1.03 → 0.49 (0.47) | 2.75 → 1.41 (0.51) | 4.06 → 1.01 (0.25) / 4.08 → 1.01 (0.25) |
| `loci_hwe()` | 1.30 → 1.22 (0.94) / 0.56 → 0.48 (0.86) | 1.47 → 1.23 (0.84) | 1.19 → 1.03 (0.87) / 1.06 → 0.91 (0.86) |
| `loci_maf()` | 0.79 → 0.70 (0.89) / 0.64 → 0.54 (0.85) | 1.82 → 1.52 (0.83) | 1.64 → 1.48 (0.90) / 1.61 → 1.45 (0.90) |
| `loci_missingness()` | 0.63 → 0.55 (0.87) / 0.49 → 0.40 (0.83) | 1.40 → 1.16 (0.83) | 1.00 → 0.84 (0.84) / 0.99 → 0.84 (0.85) |
| `loci_pi()` | 0.65 → 0.57 (0.87) / 0.49 → 0.41 (0.83) | 1.40 → 1.16 (0.83) | 1.03 → 0.87 (0.85) / 1.00 → 0.85 (0.85) |

The single smoke run of `loci_hwe()` on HGDP that looked slower (0.64 →
0.71 s) was noise: 0.94 / 0.86 here.
