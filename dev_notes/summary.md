# tidypopgen: summary

Updated 2026-11-30 (laptopX1 and manica01: eight overnight speed-up PRs,
#258-#265, timed on manica01 and waiting for review; the PCA in single
precision, PR #257 (29 Nov), also waiting; earlier: LD pruning and
clumping across chromosomes, PR #255; `is_loci_table_ordered()`, PR #256;
thread management, PR #254; the C++ review, PR #253; 1.1.0 accepted by
CRAN and tagged). One section: the package's issue in dramanica/claude_jobs,
with the single list of its tasks. Its first paragraph, status and next
steps are copied into the issue (`scripts/sync_issue.py`).

## tidypopgen: dramanica/claude_jobs#5

Population genetics with `gen_tibble`s: faster input (VCF reading and merging), analyses with missing genotypes without imputation (PCA, DAPC, pcadapt, LD clumping and pruning), fast kinship and inbreeding within groups, sex chromosomes and mtDNA, and a review of the C++ code.

**Status.** 1.1.0 is on CRAN (27 Nov, tag `v1.1.0`) and `dev` is 1.1.0.9005 (CI passing); nine speed-up PRs wait for Andrea's review: the single-precision GRM of `gt_pca()` and `pairwise_grm()` (#257: the PCA of 16,161 AADR individuals 836 -> 311 s on manica01) and eight overnight PRs (#258-#265, one area each, outputs identical to `dev`; `pop_*()` statistics 5.5-15x faster on RAD). Handover: `dev_notes/handover.md` on `dev` (on `grm_single_precision` until #257 is merged).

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

Overnight speed-ups (29-30 Nov, PRs #258-#265, not merged): one area per
PR, each timed on manica01's P-cores against `dev` on HGDP650, SGDP and
RAD (A B B A A B, 1 and 8 threads, output digests compared in every run).
`gt_pcadapt()` 1.7-5x (own t-scores, parallel robust distances; equal to
bigsnpr up to rounding), `gt_dapc()` 2.2-5x, Nei87/WC84 `pairwise_pop_fst()`
2.4-3.5x on HGDP's 51 populations (windows too), `pairwise_ibs()` and
`pairwise_allele_sharing()` with AVX2 (0.69-0.78 on HGDP, weighted IBS
0.23-0.51), the autosome filter of ~40 functions 6.7x on RAD's 13M contigs,
`pop_het_obs()` & co. 5.5x (1 thread) to 15x (8 threads) on RAD (x87
microcode assists on infinite values), grouped `loci_*()` tidy output up to
4x, Tajima's D sums 2-5x. Each PR lists its open questions; they bump to
the same 1.1.0.9006, so each merge after the first needs a re-bump (and
`compileAttributes()` / NEWS merges).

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
- [ ] **P1** [review] Review and merge PR #257 (`gt_pca()` and `pairwise_grm()` in single precision with OpenBLAS, early stop on empty pairs; Andrea confirmed on 30 Nov the tiles on the package's threads instead of the P-core cap, and OpenBLAS only) and the overnight PRs #258-#265: answer the questions in each PR (pcadapt's dosage 3 in polyploids; DAPC's one-locus `var.contr` name; AVX2 on E-cores; FMA contraction in the Fst file); re-bump the version and merge NEWS, `RcppExports` and `speed_many_loci.md` after each merge; #263 first needs a fix for CI's GCC 15 (last-bit differences between block sizes).
- [ ] **P2** [review] Tick or revert the boxes of `code_review_2026-11_cpp.md` (PR #253, merged), at leisure: a revert is a new commit on `dev`.
- [ ] **P2** [andrea] Make a GitHub release for `v1.1.0` (blocked for Claude by a permission check): `gh release create v1.1.0 --verify-tag` with the 1.1.0 NEWS.
- [ ] **P2** [desktop] Re-time the speed of 1 vs 8 cores of PR #254's new defaults and of ADMIXTURE `-j` (`dev_notes/thread_management/run_speed.sh`), and `gen_tibble()` on one large VCF (#240): medians in `thread_management.md`. (pcadapt, DAPC, LD and the PCA were timed on the P-cores on 29-30 Nov.)
- [ ] **P2** [claude] Next speed-ups found overnight (handover task 4): `windows_pop_tajimas_d()` on RAD (minutes, the window definition over 13M contigs in R), pcadapt's remaining R tail and `snp_gc()`, the loci-table slice of the autosome filter on SGDP (0.8 s per call), by-locus outputs (`Rcpp::no_init`), an AVX2 kernel for the internal PCA engine (users without OpenBLAS): done when >5% faster with identical outputs.
- [ ] **P3** [decide] The GRM diagonal of pseudohaploids in `gt_pca(method = "partial")`: coded 0/2 with the diploid scaling, their relationships are unbiased but their self-term is about 2 instead of 1; subtract their expected extra sampling variance from the diagonal (as GCTA does), never rescale them? Test on NORNE against projection (handover, task 5).
- [ ] **P3** [decide] Sex chromosomes and mtDNA, phase 2: which sex-aware statistics first (frequencies and missingness on X, HWE on X, Fst on X/MT, heterozygous haploid counts)? Recommended: frequencies and missingness on X first, as most others build on them.
- [ ] **P3** [cleanup] After the PRs are merged: for #257, the branch, the worktree `wt_grm_single` (laptop annex), and `grm_single/` (25 GB) and `pca_speed/` (4 GB) in `~/project_temp/claude/tidypopgen/` on manica01 (ask first); for the overnight PRs, their branches and the worktrees in `~/claude_scratch/tidypopgen_overnight/` (186 MB, laptop SSD), and `~/project_temp/claude/tidypopgen/overnight/` on manica01 (16 GB: libraries, masked HGDP, cached PCAs, perf data; ask first); earlier: `codereview_cpp` and `cr_cpp_*`, the worktree `wt_cr`, `revdep/`, the 27 Nov check output, and the older benchmark files (ask first).

**Done**
- Overnight speed-ups: eight PRs opened and timed (#258-#265): 30 Nov.
- PR #255 merged into `dev` (`3765485d`, squash; 1.1.0.9004): pruning in parallel over chromosomes, clumping in one call, the memory check; two rounds of CodeRabbit's review addressed: 29 Nov.
- PR #256 merged into `dev` (`da92c727`, squash; 1.1.0.9005): `is_loci_table_ordered()` on RAD 4.85 -> 0.46 s: 29 Nov.
- PR #254 merged into `dev` (thread management, 1.1.0.9003): 29 Nov.
