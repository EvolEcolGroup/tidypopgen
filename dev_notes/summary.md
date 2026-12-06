# tidypopgen: summary

Updated 2026-12-06 (laptopX1gen14: PR #267 LD clumping scan and re-timed
articles, PR #268 pseudohaploid LD pruning/clumping, and PR #269 parallel CI
builds merged into `dev`, now 1.1.0.9017). One section: the package's issue
in dramanica/claude_jobs, with the single list of its tasks. Its first
paragraph, status and next steps are copied into the issue
(`scripts/sync_issue.py`).

## tidypopgen: dramanica/claude_jobs#5

Population genetics with `gen_tibble`s: faster input (VCF reading and merging), analyses with missing genotypes without imputation (PCA, DAPC, pcadapt, LD clumping and pruning), fast kinship and inbreeding within groups, sex chromosomes and mtDNA, and a review of the C++ code.

**Status.** 1.1.0 is on CRAN (27 Nov, tag `v1.1.0`); `dev` is 1.1.0.9017 with CI green after PRs #267 (LD clumping scan and re-timed articles), #268 (pseudohaploid LD pruning and clumping) and #269 (parallel CI builds). Headline: pseudohaploid LD recovers 96% of diploid linked pairs (vs 4% under PLINK's r^2). Handover: `dev_notes/handover.md` on `dev`.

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
- [ ] **P2** [desktop] Re-time the speed of 1 vs 8 cores of PR #254's new defaults and of ADMIXTURE `-j` (`dev_notes/thread_management/run_speed.sh`), and `gen_tibble()` on one large VCF (#240): medians in `thread_management.md`.
- [ ] **P2** [claude] Next speed-ups, from the ranked list in handover task 2 (kernels are near saturation; the leads are R-level overheads and file input on RAD/SGDP-scale data): first `windows_pop_tajimas_d()` on many contigs, `gt_pcadapt()`'s R tail, by-locus outputs, and the autosome filter's loci-table copy: done when >5% faster with identical outputs.
- [ ] **P3** [decide] The GRM diagonal of pseudohaploids in `gt_pca(method = "partial")`: coded 0/2 with the diploid scaling, their relationships are unbiased but their self-term is about 2 instead of 1; subtract their expected extra sampling variance from the diagonal (as GCTA does), never rescale them? Test on NORNE against projection (handover, task 3).
- [ ] **P3** [decide] Sex chromosomes and mtDNA, phase 2: which sex-aware statistics first (frequencies and missingness on X, HWE on X, Fst on X/MT, heterozygous haploid counts)? Recommended: frequencies and missingness on X first, as most others build on them.
- [ ] **P3** [cleanup] Check and delete remaining old local branches/worktrees on laptopX1 (`codereview_cpp`, `cr_cpp_*`, `wt_cr`, `revdep/`, `threads/`) and old scratch on manica01 (27 Nov `check/`, `parser_ab/`, `pr_timing/`, `articles_2026-11-22/`, older benchmark files; ask first — Andrea keeps `grm_single/` and `pca_speed/`).

**Done**
- PR #269 merged (`1998b176`, parallel package compilation in CI workflows): 5 Dec.
- PR #268 merged (`aa24d7dc`, 1.1.0.9017, LD pruning and clumping for pseudohaploids, `ld_pseudohaploid.md`): 2 Dec.
- Ticked by Andrea in `#5` (1 Dec): `code_review_2026-11_cpp.md` review (PR #253) and `v1.1.0` GitHub release.
- PR #267 merged (`48761301`, 1.1.0.9016, `loci_ld_clump()` branchless window scan 2.2-2.6x on SGDP, timed articles re-knitted; formatting polish `f02376a0`): 30 Nov.
- Clean-up of merged remote branches (`speed_*`, `avx2_hybrid`, `speed_clump_scan`, `thread_management`, `codereview_cpp`, `ld_pseudohaploid`, `ci-parallel-builds`), their worktrees, and manica01 `overnight/` and `gcc15/`: 30 Nov–5 Dec.
