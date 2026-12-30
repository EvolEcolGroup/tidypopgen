# tidypopgen: summary

Updated 2026-12-30 (laptopX1gen14: `dev` is 1.1.0.9037; PRs #295 and #298 open). One
section: the package's issue in dramanica/claude_jobs, with the single list
of its tasks. Its first paragraph, status and next steps are copied into the
issue (`scripts/sync_issue.py`).

## tidypopgen: dramanica/claude_jobs#5

Population genetics with `gen_tibble`s: faster input (VCF reading and merging), analyses with missing genotypes without imputation (PCA, DAPC, pcadapt, LD clumping and pruning, including ancestry-adjusted LD and pseudohaploids), fast kinship and inbreeding within groups, sex chromosomes and mtDNA, and a review of the C++ code.

**Status.** 1.1.0 is on CRAN (27 Nov, tag `v1.1.0`); `dev` is 1.1.0.9037, with all CI passing, after merging the sex-chromosome PRs #290–#294 (21–23 Dec) and #297 (29 Dec: `c()` on `gt_admix` objects keeps `converged`, issue #296). Two PRs are open: #295 (sex chromosome article) and #298 (alleles of the loci table as factors, for less memory and faster `gt_load()`/`gt_save()`). Handover: `dev_notes/handover.md`.

Sex chromosomes and mtDNA (21–23 Dec, PRs #290–#294, `sex_chromosomes_plan.md`):
Hardy-Weinberg tests, quality control, missingness, imputation, allele-count
population statistics, LD pruning and clumping, and runs of homozygosity now
follow the ploidy of each sex on X, Z, Y, W and MT, and sex can be determined
from pseudohaploid (ancient DNA) data. Autosomes cost the same as
before (`perf stat` 0.997-1.001x, measured before the review fixes). An
independent review by crazynorthwest on 22 Dec found problems on X with a PAR, LD on X, and the sex of low-coverage
males; they were fixed before merging.

Ancestry-adjusted LD pruning and clumping (10–11 Dec, PR #284, merged 11 Dec,
`ld_pca.md`, `code_review_2026-12_admix_prune.md`): `loci_ld_prune()` and
`loci_ld_clump()` gain `pca` and `n_pca` (accepting `gt_pca` or score/`Q`
matrices from `get_q_matrix()`), regressing each locus on an orthonormalized
`[1, U]` over its genotyped individuals and weighting pseudohaploid squared
residuals by `1/2` (capped at `1`). Matches `PCAone v0.9.0` 100% across 6
pruning and 6 clumping settings on complete data (`max |dr^2| = 5.0e-7`) and
recovers 75.6% vs 0.8% of linked pairs under 35% missingness + 50%
pseudohaploids. On `manica01` P-cores (`A B B A A B`), `pca = NULL` shows zero
regression across 32/32 runs (`0.986..1.031x`, identical digests); with
`n_pca = 5`, 8-core speedups reach 6.2–7.4x (complete HGDP650 `0.273 s` vs
`PCAone` `4.252 s` and `~420 MB` vs `5.31 GB` RSS; 3,858 x 380k 39%-missing
pseudohaploid AADR prune `6.67 s`, clump `38.3 s`; SGDP 20.8M prune `1.44 s`;
1 GB memory check passed).

Overnight work on `#5` issues (6–7 Dec, 7 pushed branches, all unit-tested,
lint-clean, built at `-O2` on manica01):
- `bench_thread_mgmt`: manica01 1 vs 8 P-core timings for PR #254 (all moved
  functions 1.21–7.24x faster), ADMIXTURE `-j8` on HGDP650 100k loci (0.95x,
  confirming `n_cores = 1` default), and `gen_tibble()` on large VCFs (SGDP
  3.1 GB `.vcf.gz` 3.08x, RAD 26 GB `.vcf` 1.39x, identical `.bk` MD5s).
- `speed_by_locus`, `speed_autosome_filter`, `speed_pcadapt_tail`: full
  manica01 P-core A B B A A B timings across HGDP650, SGDP and RAD with 100%
  matching digests.
- `pca_pseudohaploid_diag`: proved GCTA's diagonal formula on 0/2 genotypes
  equals `G_ii / 2` (`"half"`); real-data tests on HGDP650, AADR-DG,
  NearEastPublic and full AADR (16,161) confirm `"half"` beats `"none"`,
  `"minus_one"` and `"one"` (3.7–5.5x lower PC11–20 error on HGDP650).
- `speed_windows_tajima` (`ca32aef2`, 667/667 `identical()` checks on manica01,
  944 tests, laptop `-O2` A B B A A B: 17.7–29.4x faster on 750k contigs and
  1.6–5.4x on 22 chroms, all identical) and `sex_chromosomes_phase2`
  (`736a04ca`, sex-aware `loci_alt_freq()`, `loci_maf()`, `loci_missingness()`,
  6,087+ tests, laptop `-O2` + `perf stat` confirms `1.001x` instructions on
  22-chrom autosomes and caught/fixed a `+380 ms -> +5 ms` 750k-contig regex
  regression in `chromosome_name_candidates_cpp()`).

LD for pseudohaploids and clumping scan (30 Nov–5 Dec, PRs #267–#269,
merged): `loci_ld_prune()` and `loci_ld_clump()` now accept pseudohaploid
`gen_tibble`s (#268), using Hardy-Weinberg expected variances `2 p (1 - p)`
so pseudohaploid sampling no longer divides r^2 by ~4 (96% vs 4% of diploid
linked pairs found on 295 simulated pseudohaploids; diploid data keep
PLINK's r^2; `ld_pseudohaploid.md`). Earlier on 30 Nov (#267), a branchless
window scan sped up `loci_ld_clump()` 2.2-2.6x on SGDP with identical loci,
the autosome filter replaced `%in%` with a lookup, and the four timed
articles were re-knitted on manica01 (`benchmark_hgdp` total 3.3 -> 2.2 s,
`big_data` steps 5.2 -> 3.5 s; formatting polish in `f02376a0`). PR #269
enabled parallel package compilation (`MAKEFLAGS=-j`) across all six CI
workflows.

PCA in single precision (29 Nov, PR #257, merged 30 Nov): on the
AADR, `gt_pca()` spent 88% of its 13 minutes in the GRM's products
(`dsyrk`) and 9% counting the loci genotyped in both individuals. A new
engine, `"blas_single"`, takes OpenBLAS's single-precision products (found
at run time) on tiles shared among the package's threads, which also puts
the efficiency cores to use; `"auto"` chooses it when it is available
(OpenBLAS 0.3.10 or later, not on Windows; otherwise `"blas"` or
`"internal"`, as before), `"blas"` stays double,
and the option `tidypopgen.grm_engine` or `engine =` in `gt_pca()` and
`pairwise_grm()` pick another. On manica01: 16,161 AADR individuals
836 -> 311 s (23 threads) and 782 -> 458 s (8 P-cores); 4,000 0.59x and
HGDP650 0.74x (8 P-cores).
`gt_pca()` also stops before the products when some pairs share no locus
(the full AADR: after about 1.5 instead of 14 minutes).

Overnight speed-ups (29-30 Nov, PRs #258-#265, merged 30 Nov): one area per
PR, each timed on manica01's P-cores against `dev` on HGDP650, SGDP and
RAD (A B B A A B, 1 and 8 threads, output digests compared in every run).
`gt_pcadapt()` 1.7-5x (own t-scores, parallel robust distances; equal to
bigsnpr up to rounding), `gt_dapc()` 2.2-5x, Nei87/WC84 `pairwise_pop_fst()`
2.4-3.5x on HGDP's 51 populations (windows too), `pairwise_ibs()` and
`pairwise_allele_sharing()` with AVX2 (0.69-0.78 on HGDP, weighted IBS
0.23-0.51), the autosome filter of ~40 functions 6.7x on RAD's 13M contigs,
`pop_het_obs()` & co. 5.5x (1 thread) to 15x (8 threads) on RAD (x87
microcode assists on infinite values), grouped `loci_*()` tidy output up to
4x, Tajima's D sums 2-5x. Merged one by one with Andrea's answers (30
Nov): `gt_pcadapt()` refuses non-diploid data (bigsnpr reads a dosage of 3
as missing); DAPC's one-locus `var.contr` keeps its name; the Fst kernel
turns off FMA contraction, after CI's GCC 15 (Ubuntu 26.04 compiles for
x86-64-v3) made its results depend on the block size. Last-bit differences
across platforms are acceptable (Andrea); within a build, results must not
depend on `n_cores` or block size.

LD across chromosomes (29 Nov, PRs #255 and #256, merged): pruning ran
each chromosome from R with its packing in parallel and its window loop on
one core; now the chromosomes are pruned in parallel in one C++ call, each
packing its loci into a small ring buffer as the window moves (HGDP650 on
8 threads 0.42 -> 0.17 s, SGDP 4.0 -> 0.9 s, SGDP with 500 kb windows
57 -> 7.8 s). Clumping, already parallel within a chromosome, takes all the
chromosomes in one call, with many small ones in parallel: unchanged on
HGDP650 and SGDP (0.84x and 1.02x on 8 threads), and on RAD's 13M contigs
pruning goes from 18 min (8 GB of RSS) to 16 s. A memory check (Andrea)
now runs a whole workflow on HGDP650 capped at 1 GB
(`benchmarking/memory_check/`): `dev` and the branch pass.

Thread management (29 Nov, PR #254, merged): an audit found that OpenMP and the
bigstatsr workers kept to `n_cores`, but the BLAS did not (with
`n_cores = 1`, `pairwise_grm("plink")` used 3 cores of 4 and `predict()`
3.1), nor xgboost 3 (2.7), and that ten functions had no `n_cores`. Now
every function checks `n_cores` (`0` = all the available cores), caps the
BLAS and xgboost's OpenMP threads, and defaults to `tidypopgen_cores()`,
which also moves the readers, LD clumping and pruning, imputation and the
bigsnpr SVDs from one core to `nb_cores()` (1.2-2.3x faster on 3 cores of
the laptop); ADMIXTURE, f2 and sNMF stay on one.

The C++ review (28 Nov) merged the separate diploid and polyploid kernels
into shared engines (per-locus counts, a bit-packed pairwise kernel, LD),
dropped the R block loops of KING, IBS and allele sharing (peak memory of
KING 1,156 → 330 MB at n = 3,000), and fixed bugs found on the way. On
manica01, against `dev`: KING 7-26% faster, IBS 5-13%, allele sharing
2-10%, LD clumping and pruning 1.4-2.3x; the per-locus and grouped
statistics and the readers within noise. Three slowdowns that benchmarks
found came from placement, not code (single-group callbacks, a loop branch
across a cache line, split SIMD loads), and were fixed; how to benchmark,
with the scripts and every result, is in `benchmarking.md`. Andrea decided
the five open points (`block_size` deprecated, `loci_pi()` from counts,
ploidy searched in 10,000 variants, order-independent REF checks in
`gt_merge_vcfs()`, B2 left as is). After the wrap-up, at Andrea's
request, 37 more commits: `predict()` refuses non-diploid data and the PCA
gives the same results in every session and for any `n_cores` (engine
chosen from the BLAS library); the ploidy label of a gen_tibble now
follows every subset and assignment (diploid subsets of mixed-ploidy data
accepted, grouped polyploid frequencies, `rbind()` translating genotypes
between codings), stress-tested against an oracle, at no cost on the
diploid path; and `indiv_het_obs()` / `indiv_missingness()` take
`n_cores` (3.5-7x faster with 4 threads). The final windows on manica01
found a copy that slowed `loci_maf()` by up to 24% on SGDP, fixed before
the PR.

Earlier work, all in 1.1.0 on CRAN: without imputation, the PCA matches
the complete data on HGDP650 (imputation made missingness an axis), DAPC
and pcadapt use each locus's genotyped individuals, clumping is 33 times
faster than bigsnpr and pruning reproduces PLINK; within groups, KING takes
0.081 s on 8 cores (10.3 s with `group_map()`). `gt_merge_vcfs()` is
3.4-7.1x faster than `bcftools merge` on the desktop. Sex chromosomes and
mtDNA (phase 1, 26 Nov): X, Y, Z, W, PAR and MT recognised, haploid calls
stored as homozygotes (as PLINK), and about 40 diploid-autosome functions
leave out X/Y/MT with a message; sex-aware statistics are phase 2.

**Next steps**
- [ ] **P2** [review] Review and merge PR #295 (`claude/happy-goodall-guvtst`, the expanded sex chromosome article; CI passed): done when the article is on the `dev` site.
- [ ] **P2** [decide] PR #298: keep factor alleles in the *.gt* file and release a new minor version (recommended; `rbind()` in older versions drops loci with a missing allele from such files), or save characters (memory gain only)? Then review and merge #298.
- [ ] **P3** [desktop] Optional manica01 P-core confirmation on real HGDP/SGDP/RAD for `speed_windows_tajima` and `sex_chromosomes_phase2` (already verified at `-O2` + `perf stat` on `laptopX1gen14`).
- [ ] **P3** [claude] Remaining lower-priority speed-up leads (handover task 4): VCF reading/merging (matching while reading, parallel per chromosome), pairwise cache tiling for AADR n = 17k, AVX2/FMA single-precision internal PCA engine for Windows/macOS.
- [ ] **P3** [cleanup] Delete `manica01` `overnight_dec6/` (2.2 GB) after the optional P-core runs; check old scratch/branches on `laptopX1` (`codereview_cpp`, `cr_cpp_*`, `wt_cr`, `revdep/`, `threads/`).

**Done**
- Merged branches deleted (12 on GitHub, 14 on `laptopX1gen14`) with their 3 worktrees: 30 Dec.
- PR #297 (`c()` on `gt_admix` objects keeps `converged`, `G` and `ref_pops`, #296) approved by Dominik and squash-merged into `dev` as `796c23f2` (`1.1.0.9037`): 29 Dec.
- PRs #290 (`1705378f`), #291 (`c01a226b`), #292 (`f7b71801`), #293 (`1d0f7d5d`) and #294 (`e860487f`) (sex chromosomes, `1.1.0.9032`–`1.1.0.9036`) merged into `dev` after the fixes from crazynorthwest's review: 21–23 Dec.
- PR #278 (`sex_check_assign_fix`: `indiv_sex_check()` coherence diagnostics, `gt_assign_sex()`, `gt_fix_sex_genotypes()` with haploid-safe `reimpute_method` for imputed data) reviewed, fixed (9 verified commits), and squash-merged into `dev` as `ac7c07b9` (`1.1.0.9031`); branch and `wt_sex_check_assign_fix` deleted: 21 Dec.
- PR #289 (`fix_admix_cv_plot`, `36777bb7`, `1.1.0.9030`) and PR #287 (`fix_macos_wasm`, `ea914456`, `1.1.0.9029`) merged into `dev`: 14–15 Dec.
- PR #284 (`admix_prune`, ancestry-adjusted LD pruning and clumping) squash-merged into `dev` as `fbc4ecf1` (1.1.0.9028) after CodeRabbit's and Evie's points were answered (13 commits, verified, timed): 11 Dec.
- PRs #275 (`speed_autosome_filter`), #276 (`speed_windows_tajima`) and #277 (`sex_chromosomes_phase2`) merged into `dev` (1.1.0.9024): 7 Dec.
- PRs #270 (`bench_thread_mgmt`), #271 (`fix_bootstrap_sfs_autosomes`, 1.1.0.9018), #272 (`pca_pseudohaploid_diag`, 1.1.0.9019), #273 (`speed_pcadapt_tail`, 1.1.0.9020), and #274 (`speed_by_locus`, 1.1.0.9021) merged into `dev`; 5 merged local worktrees removed: 7 Dec.
- Balanced `-O2` A B B A A B benchmarks + `perf stat` instruction counts on `laptopX1gen14` for `speed_windows_tajima` (`ca32aef2`, 17.7–29.4x on 750k contigs, 1.6–5.4x on 22 chroms) and `sex_chromosomes_phase2` (`736a04ca`, 1.001x instructions on 22 chroms; caught & fixed `+380 ms -> +5 ms` short-contig filter in `chromosome_name_candidates_cpp()`): 7 Dec.
- `sex_check_assign_fix` (`758f89bb`) and updated `sex_chromosomes_phase2` (`c71305d8`, unknown sex excluded on X/Z+Y/W, incomplete-sex alerts) tested (6,033 / 6,087 passes, 0 lints) and pushed: 7 Dec.
- `pca_pseudohaploid_diag` (`79b44fbe`, `"half"` default) and `fix_bootstrap_sfs_autosomes` (`38a91782`) tested (498 / 101 passes, 0 lints) and pushed: 7 Dec.
- Approved old scratch on `manica01` deleted (~10 GB freed, 41 GB free on `/`): 7 Dec.
- Desktop P-core timings completed on manica01 for `bench_thread_mgmt`, `speed_by_locus`, `speed_autosome_filter`, `speed_pcadapt_tail`, plus NORNE/AADR/NearEast/HGDP real-data PCA experiment: 6–7 Dec.
