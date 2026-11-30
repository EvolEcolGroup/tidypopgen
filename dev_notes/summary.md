# tidypopgen: summary

Updated 2026-11-29 (laptopX1 and manica01: the PCA in single precision,
branch `grm_single_precision`; LD pruning and clumping across chromosomes
and the memory check, merged by PR #255; `is_loci_table_ordered()` on
millions of contigs, merged by PR #256; earlier: thread management merged by
PR #254, the C++ review by PR #253; 1.1.0 accepted by CRAN and tagged). One section: the package's issue in dramanica/claude_jobs,
with the single list of its tasks. Its first paragraph, status and next
steps are copied into the issue (`scripts/sync_issue.py`).

## tidypopgen: dramanica/claude_jobs#5

Population genetics with `gen_tibble`s: faster input (VCF reading and merging), analyses with missing genotypes without imputation (PCA, DAPC, pcadapt, LD clumping and pruning), fast kinship and inbreeding within groups, sex chromosomes and mtDNA, and a review of the C++ code.

**Status.** 1.1.0 is on CRAN (27 Nov, tag `v1.1.0`) and `dev` is 1.1.0.9005 with the C++ review (#253), thread management (#254), LD pruning in parallel over chromosomes and clumping in one call (#255: pruning 2.5-7x faster on 8 cores on HGDP650 and SGDP, 67x on RAD's 13M contigs, identical loci) and a fast `is_loci_table_ordered()` on millions of contigs (#256); CI passing. Branch `grm_single_precision` (1.1.0.9006, PR #257 to review) runs the GRM of `gt_pca()` and `pairwise_grm()` in single precision with OpenBLAS: on 16,161 AADR individuals `gt_pca()` goes from 836 to 311 s on manica01's default 23 threads (782 to 458 s on its 8 P-cores), with scores within 2e-6 of a PC's SD. Handover: `dev_notes/handover.md` and `gt_pca.md` on `grm_single_precision`.

PCA in single precision (29 Nov, branch `grm_single_precision`): on the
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
- [ ] **P2** [review] Review and merge PR #257 (`grm_single_precision`: `gt_pca()` and `pairwise_grm()` in single precision with OpenBLAS, early stop on empty pairs; confirm the tiles on the package's threads instead of the P-core cap, and OpenBLAS only); then tick or revert the boxes of `code_review_2026-11_cpp.md` (PR #253, merged), at leisure: a revert is a new commit on `dev`.
- [ ] **P2** [andrea] Make a GitHub release for `v1.1.0` (blocked for Claude by a permission check): `gh release create v1.1.0 --verify-tag` with the 1.1.0 NEWS.
- [ ] **P2** [desktop] Re-time the HGDP650 PCA/DAPC/pcadapt/LD benchmarks on the P-cores (scripts in `dev_notes/benchmarking/`), and the speed of 1 vs 8 cores of PR #254's new defaults and of ADMIXTURE `-j` (`dev_notes/thread_management/run_speed.sh`): medians in `gt_pca.md`, `ld_missing.md`, `thread_management.md`.
- [ ] **P2** [claude] Keep optimising: pcadapt's t-scores, the DAPC regression, the other KING and VCF merge ideas (another session on 29 Nov), the GRM's count of shared loci (an AVX2 popcount), an AVX2 kernel for the internal PCA engine (users without OpenBLAS): done when >5% faster with identical outputs.
- [ ] **P3** [decide] The GRM diagonal of pseudohaploids in `gt_pca(method = "partial")`: coded 0/2 with the diploid scaling, their relationships are unbiased but their self-term is about 2 instead of 1; subtract their expected extra sampling variance from the diagonal (as GCTA does), never rescale them? Test on NORNE against projection (handover, task 5).
- [ ] **P3** [decide] Sex chromosomes and mtDNA, phase 2: which sex-aware statistics first (frequencies and missingness on X, HWE on X, Fst on X/MT, heterozygous haploid counts)? Recommended: frequencies and missingness on X first, as most others build on them.
- [ ] **P3** [claude] Speed up the pairwise kernels for many individuals (IBS, allele sharing, KING; after `codereview_cpp`, beyond its scope): super-chunks of loci so that the per-pair counts stay in cache (each 4,096-locus chunk re-reads all n^2 counts, ~1.2 GB per chunk at n = 17k), an AVX2 kernel for IBS and allele sharing (as KING has), matrices returned directly rather than through FBMs: done when faster on the full AADR (n = 17,468) with identical outputs.
- [ ] **P3** [cleanup] Delete the merged branches `codereview_cpp` (remote and local) and `cr_cpp_*`, and the worktree `wt_cr` (blocked for Claude by a permission check; handover task 1), then tidypopgl's `indiv_missingness.gl_tbl()` (handover backlog); `revdep/` on the laptop's annex and the 27 Nov `R CMD check` output on manica01; ask before deleting the benchmark data and prototypes on the laptop's annex (`bench_*`, `test_timing/`, `proj_proto/`, `ld_src/`) and in `~/claude_work/tidypopgen/` on the desktop.

**Done**
- PR #255 merged into `dev` (`3765485d`, squash; 1.1.0.9004): pruning in parallel over chromosomes, clumping in one call, the memory check; two rounds of CodeRabbit's review addressed: 29 Nov.
- PR #256 merged into `dev` (`da92c727`, squash; 1.1.0.9005): `is_loci_table_ordered()` on RAD 4.85 -> 0.46 s: 29 Nov.
- PR #254 merged into `dev` (thread management, 1.1.0.9003): 29 Nov.
