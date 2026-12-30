# tidypopgen: developer notes

Notes for developers and Claude sessions, mostly written with Claude Code.
They were in `data-raw/dev_notes/` until 19 Nov 2026. Start with
`summary.md` and `handover.md`.

## Living documents

| File | What it is |
|---|---|
| `summary.md` | Status and priorities, for Andrea; copied into dramanica/claude_jobs#5. |
| `handover.md` | Branches, next tasks, desktop queue and backlog, for the next session. |
| `progress.md` | Log of major activity, newest first. |

## PCA, DAPC, pcadapt and LD with missing genotypes

| File | What it is |
|---|---|
| `gt_pca.md` | `gt_pca()` and `predict()`: PCA and projection with missing genotypes as PLINK 1.9 and by least squares, the engines (BLAS in double precision, OpenBLAS and Eigen in single precision) and where the time goes on the AADR, the timings against PLINK and `gt_pca_partialSVD()` (scripts and results in `gt_pca/`); the analyses that need complete genotypes and the missing-genotype checks; DAPC and pcadapt on the PCA of missing genotypes (locus loadings by regression), with the HGDP650 benchmarks. |
| `ld_pseudohaploid.md` | r^2 for pseudohaploid individuals in `loci_ld_prune()` and `loci_ld_clump()`: the estimator (squared covariance over the expected variances), why PLINK's r^2 is divided by 4, the validation on present-day genomes made pseudohaploid (`ld_pseudohaploid/`). |
| `pseudohaploid_detection.md` | `gt_pseudohaploid()`: how pseudohaploid individuals are found (no heterozygote on the autosomal loci tested, all of them by default since 1.1.0.9025), the calls on the AADR v62 with the first 1k, 10k, 100k and all loci against its labels, and the timings (`pseudohaploid_detection/`). |
| `ld_missing.md` | `loci_ld_clump()` and `loci_ld_prune()` with missing genotypes (r^2 over the individuals genotyped at both loci, as PLINK): decisions, the bit-packed kernel, the chromosomes in parallel (one C++ call, ring buffer for pruning), validation against PLINK and bigsnpr, HGDP650, SGDP and RAD numbers. |
| `ld_pca.md` | Ancestry-adjusted LD pruning and clumping (`pca`, `n_pca` in `loci_ld_prune()` and `loci_ld_clump()`, Bercovich et al. 2025): adaptation to pairwise-complete GRMs (`gt_pca()`), missing genotypes without mean-imputation, pseudohaploid and mixed-ploidy variance weighting, bit-packed complete fast path and 64 MB residual cache, validation against `PCAone v0.9.0`, and `manica01` P-core benchmarks. |

## Reviews

| File | What it is |
|---|---|
| `code_review_2026-10.md` | The October 2026 code review: the fixes, with a checkbox for each commit once checked, and the findings not fixed. |
| `code_review_2026-10_review_strategy.md` | How the commits of that review are checked and accepted or reverted. |
| `code_review_2026-11_attribution.md` | The November 2026 review of attribution and licences of third-party code and data: the fixes, with a checkbox for each commit, and the findings not fixed. |
| `code_review_2026-11_pca_missing.md` | The review of #232 and #233 (DAPC, pcadapt, LD clumping and pruning with missing genotypes): checks, a bug, decisions and test gaps, not fixed yet. |
| `code_review_2026-11_indiv_grouping.md` | The review of the `indiv_*` and `loci_*` families on grouped `gen_tibble`s (21 Nov, branch `indiv_grouping`): the fixes, with a checkbox for each commit, and the findings not fixed. |
| `code_review_2026-11_cpp.md` | The review of the whole C++ code (28-29 Nov, branch `codereview_cpp`, PR #253): diploid, polyploid and pseudohaploid paths unified with no cost on the diploid path, speed fixes from the benchmarks, the maintainer's decisions, and the follow-ups (PCA, ploidy label, parallel `indiv_*`); a checkbox for each commit, the changes in behaviour and the findings not fixed. |
| `code_review_2026-12_admix_prune.md` | The review of `admix_prune` (10-11 Dec): 8 atomic fix, performance/memory, test-coverage, and documentation commits verified by an independent subagent, `PCAone v0.9.0` parity, and `manica01` P-core timings. |
| `ploidy_stress/` | The stress harness of the ploidy handling (29 Nov): random sequences of ~65 operations on 11 kinds of data against an independent oracle, targeted cases and reproducible examples; how to run it in its `README.md`. |
| `open_issues_2026-11.md` | What is still open after the review and the speed work, and what was resolved. |

## Speed

| File | What it is |
|---|---|
| `speed_review_2026-11.md` | The November 2026 speed work (`speed`, `speed_extra`, `roh`): each commit, its timings and the further ideas. |
| `speed_pcadapt.md` | `gt_pcadapt()` faster (overnight job, 29-30 Nov 2026, branch `speed_pcadapt`): its own t-score kernel (one pass, sums over genotypes 1, 2 and missing only) and the robust distance (OGK) in parallel with one-pass medians, identical to bigutilsr; correctness against bigsnpr on HGDP650, a masked copy, SGDP and RAD, smoke timings and next steps. |
| `speed_many_loci.md` | Overheads on data with millions of loci and contigs (overnight job of 29-30 Nov 2026): the classification of chromosome names and `gt_chromosome_types()` (`speed_autosomes`), and the population statistics kernel, whose x87 sums of infinite values took microcode assists (`speed_popstats`); design, checks, timings. |
| `speed_by_locus.md` | Faster `pop_*()` by-locus and selective statistics (6 Dec 2026, branch `speed_by_locus`): `Rcpp::no_init`, zero-copy `data.frame`, direct `include_global` column, selective `stat_mode`, branchless `RunningSum`, manica01 P-core timings. |
| `speed_<area>.md` | The overnight speed-ups of 30 Nov 2026 (PRs #258-#265, merged): `speed_pcadapt.md`, `speed_pairwise.md`, `speed_many_loci.md` (autosome filter and population statistics), `speed_dapc.md`, `speed_fst.md`, `speed_gloci.md`, `speed_x87.md`: problem, design, what was dropped, checks, smoke and manica01 timings. |
| `speed_windows_tajima.md` | Faster `windows_*()` and `jackknife_*()` on many-contig datasets (6 Dec 2026, branch `speed_windows_tajima`): C++ window/chromosome/jackknife builders, parallel Tajima's D stats, 667/667 parity checks. |
| `benchmarking.md` | How tidypopgen's compiled code is benchmarked: -O2 builds from `git archive`, the datasets (HGDP650, AADR-DG, SGDP, RAD, reader files), timing windows on manica01 (A B B A A B, pinned to the P-cores, output digests), instruction counts and hardware counters, code and data placement; the numbers of the C++ review; the memory check, a whole workflow on HGDP650 in 1 GB (`benchmarking/memory_check/`). Scripts and every result in `benchmarking/`. |
| `thread_management.md` | How many threads a call uses (OpenMP, bigstatsr workers, the BLAS, xgboost): the audit of November 2026, the decisions (`tidypopgen_cores()`, `n_cores = 0`, the BLAS cap, which functions default to one core), and CPU/elapsed per function before and after, with the speed of 1 vs 3 cores (PR #254). Scripts and CSVs in `thread_management/`. |
| `speed_accessors_guide.md` | A developer guide to the fast C++ accessors of the genotypes and how to write new kernels. |
| `pairwise_bitpacked.md` | The bit-packed pairwise kernel (KING, IBS, allele sharing, GRM counts) and `pairwise_king()` within groups: packing, prefetch, the SIMD branch not merged, HGDP650 timings; how PLINK 2 computes KING, ranked ideas and their timings (AVX2: 2x on the full matrix; branch `king_plink_ideas`). Scripts and result tables in `pairwise_bitpacked/`. |
| `speed_avx2_hybrid.md` | The pairwise kernels on hybrid Intel CPUs (Nov 2026, branch `speed_avx2_hybrid`): AVX2 against scalar per kernel on P- and E-cores, the kernel chosen per unit of work by the core type (CPUID leaf 0x1A), the scalar kernel for the AVX2 layout, dynamic packing, the 24-thread window. |
| `vcf_merge.md` | Where `gt_merge_vcfs()` spends its time, three prototypes up to 1.66x faster (branch `merge_vcf_speed`), and `bcftools merge` and plink2 compared. Scripts and result tables in `vcf_merge/`. |
| `bed_reader.md` | Where `gen_tibble()` spends its time on large PLINK filesets (the baboon file: 486 x 91M loci), and a parallel `.bed` reader with size and magic checks (branch `bed_reader`: 1.5x on the `.bed` step with 8 cores on an SSD, none from an HDD). Scripts and logs in `bed_reader/`. |
| `tgeno_reader.md` | Reading the TGENO layout of packedancestrymap files (individual-major, as in the AADR) and GENO with the same checks and `n_cores`: the format (from EIGENSOFT's `geno.c`), the transposition in 64-bit words, and timings on a 1.5 GB AADR-like file. Scripts and logs in `tgeno_reader/`. |
| `gt_save_speed.md` | Saving and loading *.gt* files with tens of millions of loci: the allele strings cost most; a prototype saving them as codes (4.2x faster loading, 2.9x saving on 91M loci) was not adopted, and is kept as a patch in `gt_save_speed/`. |
| `alleles_as_factors.md` | The alleles of the loci table as factors with shared, canonical levels (A, C, G, T first), by default (Dec 2026): design, the helpers in `R/loci_alleles.R`, the upgrade of old objects in `gt_load()`, compatibility of new *.gt* files with older versions, and timings on a synthetic 10M-locus dataset. |
| `article_timings_speed_vs_big_data_article.md` | Timings of the big data article before and after the speed work. |

## Features and releases

| File | What it is |
|---|---|
| `loci_sidecar_plan.md` | The plan for integer chromosomes and sidecar files for loci names. |
| `loci_sidecar_handover.md` | What was built for integer chromosomes and sidecar files (branch `vcf_names_tsv`), how it differs from the plan, benchmarks and open points. |
| `sfs_plan.md` | The plan for the site frequency spectra (implemented in #221). |
| `attribute_stress/` | A stress test (script) that the attributes of extended phased codes and declared chromosome types survive any order of operations (28 Nov). |
| `sex_chromosomes_plan.md` | The plan for sex chromosomes and mtDNA: chromosome types, hemizygous genotypes stored as 0/2, autosome-only defaults, the sex check (branch `sex_chromosomes`). |
| `sex_chromosomes_phase2.md` | Phase 2 (step 1) of sex chromosomes and mtDNA: per-(individual, locus class) LUT kernels and sex-aware `loci_alt_freq()`, `loci_maf()` and `loci_missingness()` on X, Y, Z, W, PAR and MT (branch `sex_chromosomes_phase2`). |
| `cran_checks_2026-11-27.md` | The final pre-submission checks for CRAN of version 1.1.0 (27 Nov, after #243, #244 and the TGENO reader): one spelling fix, the release order and the remote checks left. |
| `cran_checks_2026-11-21.md` | The pre-submission checks for CRAN of version 1.1.0 (21 Nov, re-run on the final `dev` on 22 Nov): fixes, decisions, reverse dependency, and the release order. |
| `cran_checks_2026-11-07.md` | The pre-submission checks for CRAN of version 1.0.0: what was fixed, what needs a decision, and a draft of `cran-comments.md`. |
| `lea_snmf_seed_issue.md` | A draft issue for LEA: the seed of `R_sNMF()` is read and written as a `long long` (not posted). |
