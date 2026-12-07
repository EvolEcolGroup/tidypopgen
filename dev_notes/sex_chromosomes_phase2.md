# Sex chromosomes and mtDNA — Phase 2 (step 1): frequencies and missingness

Per-(individual, locus class) ploidy in the C++ per-locus lookup-table kernels
(`src/fbm_byte_acc.h`) and sex-aware `loci_alt_freq()`, `loci_maf()`, and
`loci_missingness()` (ungrouped and grouped) on X, Y, Z, W, PAR, and MT
chromosomes. Built on branch `sex_chromosomes_phase2` (6 Dec 2026,
`laptopX1gen14`, from `dev` at `6e930c64`).

## Architecture and how it works

### Zero-overhead autosomal fast path

Every entry point (`loci_alt_freq()`, `loci_maf()`, `loci_missingness()`,
ungrouped and grouped) first calls `non_autosomal_locus_types(.x)` in
`R/gt_chromosome_types.R`. It inspects chromosome factor levels (or the cached
integer-chromosome sidecar) in O(levels) without per-locus allocations. When all
loci are autosomal or PAR, it returns `NULL` and the functions run the exact
pre-existing `grouped_alt_freq_cpp()` / `grouped_missingness_cpp()` kernels
without reading `sex`, allocating class vectors, or changing a single
instruction of the hot loop.

### Per-(individual, locus class) LUT kernels (`src/fbm_byte_acc.h`)

When non-autosomal loci are present, `.sex_class_plan()` validates the sex
system (`gt_sex_system()`, erroring if both X/Y and Z/W appear), maps the 7
chromosome type codes (`autosome`, `X`, `Y`, `Z`, `W`, `PAR`, `MT`) to 4
0-based locus classes (`0 = autosome/PAR`, `1 = X/Z`, `2 = Y/W`, `3 = MT`), and
constructs an `n_indiv x 4` integer matrix `indiv_mode`:

- `0`: excluded from allele counts and missingness numerator/denominator
  (unknown sex on X/Z/Y/W, and homogametic sex on Y/W).
- `mode > 0`: normal genotype of ploidy `mode` (weight 1, `copies = mode`;
  covers diploids `+2`, polyploids `+p`, and true 0/1 haploids `+1`).
- `-1`: pseudohaploid coded 0/2 (weight 0.5, `copies = 1`, preserving existing
  autosomal pseudohaploid semantics).
- `mode <= -2`: hemizygous coded `0 / (-mode)` (`-2` for diploid/pseudohaploid
  0/2 calls; `-p` for polyploid 0/p calls). With integer codes
  (`has_int_codes(255)`), `0` contributes `(0 alt, 1 valid)` and `-mode`
  contributes `(1 alt, 1 valid)`, while heterozygous haploid calls
  (`0 < x < -mode`, e.g. `1` in diploids) map to `0` in the allele-count LUT
  and `1` (missing) in the missingness LUT. With continuous imputed dosages
  (`!has_int_codes(255)`), `dosage_sums_indexed()` applies weight `1 / (-mode)`
  and `copies = 1`.

In C++, `partition_loci_by_class()` partitions `0 .. m - 1` into per-class
index vectors (preserving original order). For each non-empty class,
`alt_valid_counts_by_class()` and `grouped_missingness_classes_cpp()` drop
excluded (`mode == 0`) individuals before building `GroupedRows` and 256-entry
LUTs, then process that class's loci via `lut_sums_indexed<NFIELDS>()` (using
the 4-locus `LutSums::loci4(j0, j1, j2, j3, tot)` unrolling and OpenMP
`num_threads(ncores)`). Callbacks write directly to the original locus index `j`
in matrix or `by_locus` tidy layout — no intermediate buffers, no R-side
scattering, and exact order preservation even for interleaved chromosomes.
`alt_valid_counts_by_class()` lives in `src/fbm_byte_acc.h` so subsequent Phase
2 kernels (`loci_pi()`, `pop_tajimas_d()`, `pop_sfs()`, etc.) can reuse it
directly.

## Exact semantics by chromosome class and ploidy

| Locus class | Homogametic sex (F on XY, M on ZW) | Heterogametic sex (M on XY, F on ZW) | Unknown sex (`NA` / no `sex` col) |
|---|---|---|---|
| **Autosome / PAR** | Full ploidy (`+p`, or `-1` pseudo) | Full ploidy (`+p`, or `-1` pseudo) | Full ploidy (`+p`, or `-1` pseudo) |
| **X (XY) / Z (ZW)** | Full ploidy (`+p`, or `-1` pseudo) | Hemizygous (`-p` or `-2`; 1 allele; het -> missing) | Excluded (`0`: 0 alleles, not in missingness) |
| **Y (XY) / W (ZW)** | Excluded (`0`: 0 alleles, not in missingness) | Hemizygous (`-p` or `-2`; 1 allele; het -> missing) | Excluded (`0`: 0 alleles, not in missingness) |
| **MT** | Hemizygous (`-p` or `-2`; 1 allele; het -> missing) | Hemizygous (`-p` or `-2`; 1 allele; het -> missing) | Hemizygous (`-p` or `-2`; 1 allele; het -> missing) |

Notes:
- **True haploids** (`ploidy == 1` and `!is_pseudohaploid`, 0/1 coded) keep
  `+1` on X/Z, MT, and heterogametic Y/W so dosage `1` is counted as ALT rather
  than heterozygous missing; homogametic and unknown sex on Y/W are still
  excluded (`0`).
- **Zero eligible individuals** (e.g. an all-female group on Y, all-unknown sex
  on X/Z/Y/W, or an empty group): `loci_alt_freq()` returns `NA_real_` (`n_alt
  = 0, n_valid = 0`), `loci_maf()` returns `NA_real_`,
  `loci_missingness(as_counts = TRUE)` returns `0`, and `loci_missingness()`
  returns `NaN` (`0 / 0`, matching existing empty group behaviour in
  `loci_missingness()` and `test_empty_groups.R`).
- **Escape hatch:** declaring a chromosome as `"autosome"` via
  `gt_set_chromosome_types()` restores plain autosomal behaviour silently.

## Comparison with PLINK 1.9 and PLINK 2

| Behaviour | PLINK 1.9 (`--freq`, `--missing`) | PLINK 2 (`--freq`, `--missing`) | tidypopgen (this branch) |
|---|---|---|---|
| Male on non-PAR X (`--freq`) | 1 allele; het haploid -> missing | 1 allele; het haploid -> missing | Matches both |
| Male on non-PAR X (`--missing`) | 1 allele; het haploid -> missing only with `--set-hh-missing` | 1 allele; het haploid -> missing | Matches PLINK 1.9 `--set-hh-missing` and PLINK 2 |
| Female on Y | Excluded from freq & missingness | Excluded from freq & missingness | Matches both |
| MT | 1 allele for all; het -> missing | 1 allele for all; het -> missing | Matches both |
| Unknown sex on X | Treated as female (diploid) | Treated as female (diploid); errors if no sex info at all | Excluded (`0`) + informative message (Andrea, 7 Dec 2026) |
| Unknown sex on Y | Excluded from both `--freq` and `--missing` | Excluded from `--missing` by default; included as haploid in `--freq` | Excluded (`0`) from both + informative message |
| Variant missingness denominator on X | Eligible samples (`N`) | Eligible samples (`OBS_CT`) | Eligible known-sex samples |
| Variant missingness denominator on Y | Eligible males (`N_male`) | Eligible males (`N_male`, unless `--y-nosex-missing-stats`) | Eligible heterogametic samples |

## Design decisions (Andrea, 7 Dec 2026)

1. **No assumptions on unknown sex (`NA`, missing `sex` column, or bare
   `vctrs_bigSNP`) on ANY sex chromosome (`X`, `Y`, `Z`, `W`):**
   - Unknown-sex individuals are excluded (`0`) on `X`/`Z` as well as `Y`/`W`
     (neither assumed diploid/homogametic nor assumed haploid). Alternatives
     considered: PLINK 1.9's rule (assume unknown sex is female/diploid on X)
     or PLINK 2's split on Y. Rejected because guessing ploidy for unknown sex
     silently biases sex-chromosome allele counts and frequencies.
   - Autosomes, PAR, and MT remain unchanged (unknown-sex individuals stay
     included; O(levels) fast path untouched when no X/Y/Z/W/MT exist; MT-only
     stays silent).
2. **Always emit an informative one-line `message()` once per call** whenever
   X/Y/Z/W loci are present and any individuals have unknown sex (saying how
   many individuals were ignored on X/Y or Z/W and pointing to
   `indiv_sex_check()` and `gt_assign_sex()`).
3. **Incomplete-sex alert at `gen_tibble()` creation,
   `gt_set_chromosome_types()`, and `gt_as_vcf()`:**
   - O(levels) helper `.gt_message_incomplete_sex()` checks for X/Y/Z/W loci
     (not autosome/PAR/MT) and missing/incomplete `sex`.
   - Called in `gen_tibble()` constructors (respecting `quiet = TRUE`,
     including phased haplotypes and `gt_merge_vcfs()`/`gt_concat_vcfs()`) and
     in `gt_set_chromosome_types()`.
   - `gt_as_vcf()` keeps serialising stored genotypes as-is for unknown-sex
     individuals (diploid on X/Z, haploid on Y/W) and emits a concise message
     noting this when X/Y/Z/W loci are present and `sex` is incomplete.
4. **`NaN` for `loci_missingness()` when 0 individuals are eligible** (e.g.
   female-only group on Y, or all-unknown sex on X/Y), matching existing
   empty-group `loci_missingness()` behaviour. `group_map()` matches the
   grouped methods when the callback's `.x` keeps `sex` (when grouping by
   `sex`, pass `.keep = TRUE` since dplyr drops grouping columns by default).

## Open questions (`[decide]` / `[desktop]`)

1. **[decide] Next Phase 2 steps:** Recommend doing `qc_report_loci()` (making
   `loci_qc_cpp()` class-aware + het-haploid count + Graffelman & Weir HWE on
   X) next, followed by `loci_pi()` (directly reusing
   `alt_valid_counts_by_class()`) and a `gt_set_hh_missing()` utility — confirm
   priority order.
2. **Autosomal regression & sex-mix benchmarks (`laptopX1gen14`, `-O2`, 7 Dec 2026):**
   - Balanced `-O2` A B B A A B runs (3 pairs, separate `R CMD INSTALL`
     libraries, `-O0 count = 0`, separate R process per run) plus pinned
     P-core `perf stat -e cpu_core/instructions/u` user-instruction counts
     (`K = 11` minus `K = 1`, divided by 10).
   - **Caught and fixed a 750k-contig regression:** `rad_like` (56 × 1M,
     750,000 short contig names `contig_1`..`contig_750000`) initially added
     `+0.38 s`/call because `chromosome_name_candidates_cpp()` only filtered on
     byte length `<= 15`, forwarding all 750k short contig names to R's regex.
     Adding zero-allocation `ascii_is_recognised_chr()` inside
     `chromosome_name_candidates_cpp()` (`src/strings_in_cpp.cpp`) reduced the
     750k-contig scan **~75×** (`380 ms -> ~5 ms`).

### Laptop `-O2` A B B A A B wall timings and `perf stat` instruction counts (7 Dec 2026)

Indicative `laptopX1gen14` medians (ranges in parentheses); `hgdp_like` = 400 × 500k (22 autosomes, 20 pops); `rad_like` = 56 × 1M (750k contigs, 4 pops); `sex_mix` = 200 × 200k (18 auto + 15k X + 4k Y + 1k MT, 4 pops; `same = FALSE` expected because `new` computes sex-aware counts while `dev` treats all loci as diploid autosomes).

| Dataset | Function | Threads | `dev` med (s) | `new` med (s) | Ratio (`new/dev`) | Identical |
|---|---|---:|---:|---:|---:|---|
| `hgdp_like` | `loci_alt_freq` | 1 | 0.041 (0.041–0.042) | 0.041 (0.041–0.042) | 1.000 | TRUE |
| `hgdp_like` | `loci_alt_freq` | 4 | 0.013 (0.013–0.013) | 0.014 (0.013–0.014) | 1.077 | TRUE |
| `hgdp_like` | `loci_alt_freq` (counts) | 1 | 0.043 (0.043–0.043) | 0.043 (0.043–0.043) | 1.000 | TRUE |
| `hgdp_like` | `loci_alt_freq` (counts) | 4 | 0.015 (0.014–0.015) | 0.015 (0.014–0.015) | 1.000 | TRUE |
| `hgdp_like` | `loci_maf` | 1 | 0.042 (0.041–0.042) | 0.041 (0.041–0.041) | 0.976 | TRUE |
| `hgdp_like` | `loci_maf` | 4 | 0.013 (0.013–0.013) | 0.013 (0.012–0.013) | 1.000 | TRUE |
| `hgdp_like` | `loci_missingness` | 1 | 0.040 (0.040–0.040) | 0.040 (0.039–0.040) | 1.000 | TRUE |
| `hgdp_like` | `loci_missingness` | 4 | 0.011 (0.011–0.012) | 0.011 (0.011–0.012) | 1.000 | TRUE |
| `hgdp_like` | `loci_alt_freq` (20 pops) | 1 | 0.449 (0.448–0.452) | 0.447 (0.447–0.449) | 0.996 | TRUE |
| `hgdp_like` | `loci_alt_freq` (20 pops) | 4 | 0.407 (0.404–0.407) | 0.405 (0.404–0.406) | 0.995 | TRUE |
| `hgdp_like` | `loci_missingness` (20 pops) | 1 | 0.220 (0.219–0.221) | 0.220 (0.218–0.220) | 1.000 | TRUE |
| `hgdp_like` | `loci_missingness` (20 pops) | 4 | 0.177 (0.176–0.178) | 0.176 (0.175–0.177) | 0.994 | TRUE |
| `rad_like` (after fix) | `loci_alt_freq` | 1 | 0.016 (0.015–0.017) | 0.021 (0.020–0.021) | 1.31 | TRUE |
| `rad_like` (after fix) | `loci_alt_freq` | 4 | 0.006 (0.006–0.008) | 0.015 (0.011–0.016) | 2.50 | TRUE |
| `rad_like` (after fix) | `loci_alt_freq` (counts) | 1 | 0.013 (0.013–0.014) | 0.020 (0.019–0.021) | 1.54 | TRUE |
| `rad_like` (after fix) | `loci_alt_freq` (counts) | 4 | 0.005 (0.005–0.006) | 0.010 (0.010–0.010) | 2.00 | TRUE |
| `rad_like` (after fix) | `loci_maf` | 1 | 0.016 (0.015–0.016) | 0.021 (0.020–0.022) | 1.31 | TRUE |
| `rad_like` (after fix) | `loci_maf` | 4 | 0.006 (0.006–0.009) | 0.011 (0.011–0.012) | 1.83 | TRUE |
| `rad_like` (after fix) | `loci_missingness` | 1 | 0.015 (0.014–0.015) | 0.020 (0.020–0.020) | 1.33 | TRUE |
| `rad_like` (after fix) | `loci_missingness` | 4 | 0.006 (0.005–0.008) | 0.011 (0.011–0.011) | 1.83 | TRUE |
| `rad_like` (after fix) | `loci_alt_freq` (4 pops) | 1 | 0.209 (0.207–0.217) | 0.217 (0.214–0.219) | 1.04 | TRUE |
| `rad_like` (after fix) | `loci_alt_freq` (4 pops) | 4 | 0.191 (0.190–0.196) | 0.196 (0.196–0.197) | 1.03 | TRUE |
| `rad_like` (after fix) | `loci_missingness` (4 pops) | 1 | 0.085 (0.084–0.089) | 0.090 (0.089–0.091) | 1.06 | TRUE |
| `rad_like` (after fix) | `loci_missingness` (4 pops) | 4 | 0.073 (0.071–0.078) | 0.077 (0.076–0.077) | 1.05 | TRUE |
| `sex_mix` | `loci_alt_freq` | 1 | 0.009 (0.008–0.009) | 0.012 (0.011–0.012) | 1.33 | FALSE (expected) |
| `sex_mix` | `loci_alt_freq` | 4 | 0.003 (0.003–0.004) | 0.007 (0.007–0.009) | 2.33 | FALSE (expected) |
| `sex_mix` | `loci_missingness` | 1 | 0.008 (0.008–0.008) | 0.012 (0.011–0.013) | 1.50 | FALSE (expected) |
| `sex_mix` | `loci_missingness` | 4 | 0.003 (0.003–0.003) | 0.006 (0.005–0.006) | 2.00 | FALSE (expected) |
| `sex_mix` | `loci_alt_freq` (4 pops) | 1 | 0.022 (0.022–0.022) | 0.028 (0.025–0.028) | 1.27 | FALSE (expected) |
| `sex_mix` | `loci_alt_freq` (4 pops) | 4 | 0.016 (0.015–0.016) | 0.018 (0.018–0.019) | 1.13 | FALSE (expected) |
| `sex_mix` | `loci_missingness` (4 pops) | 1 | 0.020 (0.020–0.020) | 0.026 (0.024–0.027) | 1.30 | FALSE (expected) |
| `sex_mix` | `loci_missingness` (4 pops) | 4 | 0.014 (0.014–0.015) | 0.017 (0.017–0.018) | 1.21 | FALSE (expected) |

Load-independent `perf stat -e cpu_core/instructions/u` (single-threaded, pinned to P-core 2, `(K=11 - K=1) / 10` per call):

| Dataset | Function | `dev` (M ins) | `new` (M ins) | Ratio (`new/dev`) |
|---|---|---:|---:|---:|
| `hgdp_like` (22 chroms) | `loci_alt_freq` | 596.8 | 597.4 | **1.0010** |
| `hgdp_like` (22 chroms) | `loci_missingness` | 595.6 | 596.0 | **1.0007** |
| `hgdp_like` (22 chroms) | `loci_alt_freq` (20 pops) | 2,888.3 | 2,890.2 | **1.0006** |
| `rad_like` (750k contigs) | `loci_alt_freq` | 242.2 | 331.3 | 1.3676 (+89.1 M) |
| `rad_like` (750k contigs) | `loci_missingness` | 234.2 | 323.2 | 1.3802 (+89.0 M) |
| `rad_like` (750k contigs) | `loci_alt_freq` (4 pops) | 1,104.1 | 1,193.0 | 1.0805 (+88.9 M) |

(Before the `ascii_is_recognised_chr()` fix, `rad_like` ungrouped `loci_alt_freq` was `0.395 s` vs `0.015 s` — +380 ms/call — instead of `0.021 s` vs `0.016 s`.)

## Empirical PLINK 1.9 cross-check (manica01, 6 Dec 2026)

Cross-checked `lib_sex_chromosomes_phase2` (`-O2`) directly against
`/usr/bin/plink1.9 --nonfounders --freq counts --missing` on
`tests/testthat/testdata/plink_sexcheck/sexcheck.bed` (235 loci: 20 chr 1,
200 chr 23/X, 10 chr 24/Y, 5 chr 26/MT; includes a sex-mismatched male with
heterozygous X calls and 1 unknown-sex individual). Note: the 6 Dec run was
performed under the provisional PLINK 1.9 unknown-sex-as-female rule on X;
after the 7 Dec decision, tidypopgen intentionally differs from PLINK 1.9 on X
only for unknown-sex individuals (excluding them rather than treating them as
diploid females), while matching PLINK 1.9 exactly for all known-sex
individuals:

- **`loci_alt_freq()` (frequencies):** **exact `0` max difference** across all
  235 loci (autosome, X, Y, and MT).
- **`loci_alt_freq(as_counts = TRUE)` (allele counts):** **exact integer match**
  across chr 1 (autosome), chr 23 (X), and chr 24 (Y). On chr 26 (MT), PLINK 1.9
  famously double-counts MT alleles (reporting `2n = 36` instead of haploid
  `18`, fixed in PLINK 2); tidypopgen reports haploid counts (`18`), giving the
  identical allele frequencies.
- **`loci_missingness()`:** **exact match** with PLINK 1.9 `.lmiss` on chr 1,
  chr 24 (Y, females & unknown sex excluded), and chr 26 (MT). On chr 23 (X),
  tidypopgen counts male heterozygous haploid calls as missing (matching
  `plink1.9 --set-hh-missing --missing` and consistent with `loci_alt_freq()`),
  whereas PLINK 1.9 `.lmiss` without `--set-hh-missing` does not.
