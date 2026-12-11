# Ancestry-adjusted LD pruning and clumping (`pca`, `n_pca`)

`loci_ld_prune()` and `loci_ld_clump()` gain `pca = NULL` and `n_pca = NULL` to adjust linkage disequilibrium ($r^2$) for population structure and admixture (Bercovich et al. 2025, *Genetics* 229: iyaf009; Li et al. 2023, *Genome Research* 33: 1599-1608), adapted natively to `tidypopgen`'s pairwise-complete GRM (`gt_pca()`) and extended to handle missing genotypes without mean-imputation as well as pseudohaploid and mixed diploid/pseudohaploid cohorts (`gt_pseudohaploid()`). Implemented clean-room from the published equations on branch `admix_prune` (base `cc728553`, tip `3526c3d6`), 10-11 Dec 2026.

## Key design decisions

| decision | alternatives considered | why | date | decided by |
|---|---|---|---|---|
| Add `pca = NULL, n_pca = NULL` directly to `loci_ld_prune()` and `loci_ld_clump()`, accepting a `gt_pca` object or an $n \times K$ numeric matrix (e.g. PC scores or a `Q` matrix from `get_q_matrix()`) | separate `loci_ld_prune_pca()` functions; accepting `gt_pca` only | keeps one entry point for both `select_loci_if()` and direct calls, and supports external eigenvectors or `Q` matrices (`n_pca = NULL` uses all columns) | 2026-12-10 | Andrea |
| Ignore `pca$d` and `pca$v`; QR-orthonormalize `[1, U[, 1:n_pca]]` into $C$ ($C^\top C = I_q$, $C_{:,1} = \mathbf{1}/\sqrt{n}$) and regress each locus $g_l$ on $C_{O_l}$ over its observed individuals $O_l$ | use `pca$u %*% diag(pca$d) %*% t(pca$v)` directly as in complete-data SVD | on missing-data GRMs (`gt_pca(method = "partial")`), `pca$v` is shrunk by locus missingness and $U^\top \mathbf{1} \neq 0$; per-locus OLS on $C_{O_l}$ avoids shrinkage, works when `pca` was fitted on a subset of SNPs, drops collinear columns (such as the last column of sum-to-1 `Q` matrices), and equals `PCAone`'s SVD residual identically on complete data | 2026-12-10 | Claude / Andrea |
| Keep `min_shared = 2` default when `pca` is supplied; loci with $\le q$ genotyped individuals or singular $C_{O_l}^\top C_{O_l}$ have unestimable residuals and follow `insufficient = c("keep", "remove")` | bump `min_shared` to `n_pca + 3` | each locus's regression $\beta_l$ is fitted on all $\lvert O_l \rvert$ individuals observed at locus $l$, not only the pairwise intersection $O_a \cap O_b$, so pairwise correlation only requires $\lvert O_a \cap O_b \rvert \ge 2$ once both loci's regressions are estimable | 2026-12-10 | Andrea |
| Clumping threads take the loci of a chromosome in order of importance from a shared counter (`ld_clump_next()`, an OpenMP atomic capture), in both clumping loops (`f8e744ee`) | `omp for schedule(dynamic, 1)`, as bigsnpr's `clumping_chr()`; `monotonic:dynamic` | a locus waits for the more important loci of its window; OpenMP 5 lets nonmonotonic dynamic schedules hand out iterations in any order (all threads could wait for a rank none has taken; `monotonic` only orders each thread's own chunks), and LLVM's libomp maps them to static stealing; the counter is what libgomp does, so the timing is unchanged (0.98-1.01 on HGDP and SGDP, manica01, 11 Dec) | 2026-12-11 | Claude (from CodeRabbit) |
| Keep pooled `loci_maf()` as the pruning tie-breaker (and default clumping `S`) | residual variance as tie-breaker | matches PLINK 1.9 and `PCAone --ld-r2`, and avoids prioritizing noisy or population-private variants over common markers | 2026-12-10 | Andrea |
| Keep raw genotype variance (`2 * n_valid * ssq > sum^2` / `!all_het`) for `loci_ld_prune()`'s zero-variance monomorphic removal | prune loci with zero residual variance | a population-diagnostic SNP ($F_{ST} = 1$) has non-zero raw variance and zero residual variance ($r^2_S = \text{NaN}$, never $> \text{thr}$); pruning zero residual variance would falsely discard diagnostic markers | 2026-12-10 | Claude |
| Pseudohaploid and mixed-ploidy variance denominator weights each pseudohaploid's squared residual by $d_i = 1/2$ and each diploid's by $d_i = 1$, with $r^2_S$ capped at $1$ | unweighted residual Pearson $r^2_S$; ancestral HWE $\hat{p}_{il}(1-\hat{p}_{il})$ denominator | pseudohaploid sampling inflates individual conditional genotype variance from $2 p_{il}(1-p_{il})$ to $4 p_{il}(1-p_{il})$ while keeping pairwise covariance at $2 D_{ab}$; weighting squared residuals by $1/2$ cancels both the 4-fold deflation and excess homozygosity without requiring bounded $\hat{p}_{il} \in (0,1)$ | 2026-12-10 | Claude |
| Dedicated C++ translation unit `src/ld_pca.cpp` sharing bit-packing/window templates via `src/ld_bitpacked.h`, leaving `LdPlanesT` in `src/ld_bitpacked.cpp` untouched | add `pca` branches inside `ld_r2_body()` in `src/ld_bitpacked.cpp` | guarantees zero extra fields, branches, or code-layout shifts on the unadjusted (`pca = NULL`) path | 2026-12-10 | Claude |

## How it works

1. **Orthonormal basis construction (`ld_pca_basis()` in `R/loci_ld_prune.R`):**
   - Validates individual IDs across `gt_pca` (`rownames(pca$u)`), plain matrices (`rownames(pca)`), and `q_matrix` objects from `get_q_matrix()` (`attr(pca, "id")`), including inside `select_loci_if()` pipelines (`R/select_loci_if.R` attaches `attr(eval_data$genotypes, "indiv_id")` transiently on the evaluation copy without mutating `.data`). Rejects `gt_admix` objects with a message pointing to `get_q_matrix()`.
   - Pre-scales each non-zero column by its maximum magnitude (scale-invariant across $10^{-300}..10^{300}$), drops constant columns, runs two-pass rank-revealing QR (`tol = 1e-8`) projecting out $c_0 = \mathbf{1}/\sqrt{n}$, and stops if $n \le q$ (zero residual degrees of freedom).
   - In C++ (`ld_adj_make_basis()` in `src/ld_pca.cpp`), non-intercept columns of row-major `Cr` ($n \times q_2$) are re-orthogonalized in 256-row blocks to remove $O(n \varepsilon_{\text{mach}})$ LAPACK `dorgqr` drift, and the $q \times q$ total Gram matrix `gram_tot` and column sums `ctot` are accumulated in 256-row blocks ($O(q^2)$ extra memory instead of an $O(n q^2)$ outer-product table).

2. **Complete-locus packing and complete-pair $r^2_S$ (`ld_adj_pack_locus()`, `ld_r2()`):**
   - When locus $l$ is complete ($n_{\text{valid}} = n$), $C^\top C = I_q$, so $\beta_l = C^\top g_l = C^\top \mathbf{1}_{\{g_l \ge 1\}} + C^\top \mathbf{1}_{\{g_l = 2\}}$, using the complement shortcut `ctot - sum(~plane)` whenever more than half of the bits are set.
   - Intercept centring uses exact 64-bit integer numerators (exact up to $n \approx 1.5 \times 10^9$; ISO C++ has no `__int128`) `(n * ssq - sum^2) / n` and `(n * sxy - sum_a * sum_b) / n` minus the non-intercept $\beta$ products $\sum_{a=1}^{q-1} \beta_{la}\beta_{mb}$, preventing $O(n^2 \varepsilon_{\text{mach}})$ catastrophic cancellation on $F_{ST} = 1$ markers and REF-major rare SNPs at biobank $n$.
   - Pairwise $g_a^\top g_b$ uses 4 hardware `popcnt` instructions per 64-individual word plus $q - 1$ FMAs — no $N \times M$ residual matrix is materialized in memory or on disk.

3. **Incomplete-locus Cholesky cache and bounded residual cache (`LdLsqSolver`, `LdResidCache`):**
   - When $q < n_{\text{valid}} < n$, each thread looks up the missingness bitmask in a direct-mapped cache of `Eigen::LLT<Eigen::MatrixXd>` decompositions. On a cache miss, $A = C_{O_l}^\top C_{O_l}$ is formed via 64-row L1-tiled `ld_lsq_gram_rows()` over $\min(n_{\text{miss}}, n_{\text{valid}})$ rows (`gram_tot - gram_miss` or `gram_valid`), checked for reciprocal condition $\ge 10^{-10}$, and solved for $\beta_l$. Below that (a rank-deficient subset, e.g. a locus not genotyped in a whole population with near-hard `Q` covariates), the slot holds the pseudo-inverse of $A$ (eigenvalues below $10^{-12}$ of the largest dropped, `ld_lsq_pinv()`), giving the minimum-norm solution and `lm()`'s fitted values (review fix, 11 Dec 2026). Only loci with $n_{\text{valid}} \le q$ are not estimable; with `insufficient = "remove"` they are removed themselves (`ld_not_estimable()`), not through their pairs.
   - When comparing a pair where at least one locus is incomplete, `popcnt(va & vb) < min_shared` is checked before touching residuals. Single-precision residuals $e_{il} = g_{il} - c_i^\top \beta_l$ (`0.0f` where missing) are materialized lazily into a 64-byte-aligned per-thread direct-mapped `LdResidCache` (plus one dedicated scratch slot so the two loci of a pair never alias, tagged by global index `l0 + k`). The slots of all threads share a budget of 64 MB, but each thread keeps at least one slot and the scratch vector ($2 \times 4 n$ bytes, rounded up to 64 bytes), so the total exceeds 64 MB when $8 n \times$ threads does (e.g. 128 MB at $n = 10^6$ on 16 threads). The caches are allocated only when a packed locus is incomplete where whole chromosomes are packed first (clumping of large chromosomes, pruning without `by_chrom`); the paths that pack loci on the fly (pruning in windows with ring buffers, `by_chrom`; clumping of many small chromosomes in parallel) allocate them up front (corrected 11 Dec 2026: the PR said "strictly capped" and "0 bytes when all loci are complete").
   - Single-locus chromosomes/contigs (`mc == 1`, common in RAD-seq) skip packing and regression altogether.

## Validation against `PCAone v0.9.0`

Golden fixture in `tests/testthat/testdata/pcaone_ld/` (generated by `data-raw/validate/create_pcaone_ld_test_data.R`) plus extended structured/missing/pseudohaploid validation:

- **Complete diploid parity ($n = 160$, 4 populations, $F_{ST} = 0.08..0.30$, `k = 3` PCs):**
  - `--print-r2` across 2,750 pairs: $\max |\Delta r^2| = 4.999 \times 10^{-7}$ (exact 6-decimal print rounding bound of `PCAone`).
  - `--ld-r2` pruning (`r2 = 0.1, 0.2, 0.5` $\times$ `10 kb, 50 kb`, compared with `window_in_kb = TRUE, step_size = 1`): 6/6 exact SNP sets (`Jaccard = 1.000`).
  - `--clump` clumping (`r2 = 0.1, 0.2, 0.5` $\times$ `10 kb, 50 kb`, `S = -log10(P)`): 6/6 exact SNP sets (`Jaccard = 1.000`).
- **Missing genotypes and pseudohaploids (35% missing + 50% pseudohaploid, 238 pairs with true diploid $r^2_S > 0.4$):**
  - `PCAone (--emu + --print-r2)` mean-imputes missing calls and uses diploid residual variances, diluting `mean(est / true)` to `0.183` and finding `2 / 238 (0.8%)` of linked pairs above `0.4`.
  - `tidypopgen` (`gt_pca()` + `loci_ld_prune(..., pca = pca)`) gives `mean(est / true) = 0.981` and finds `180 / 238 (75.6%)` of linked pairs above `0.4`.

## Numbers (`manica01` P-cores, 10-11 Dec 2026)

Machine: `manica01` (Intel i9-13900, SMT off, P-cores 0-7, 125 GB RAM; start load `< 0.5`). `-O2` builds from `git archive` installed into isolated libraries: `dev` = `cc728553`, `new` = `3526c3d6`. 1-thread runs pinned to P-core 2 (`taskset -c 2`), multi-thread runs to P-cores 0-7 (`taskset -c 0-7`, `OMP_PROC_BIND=close OMP_PLACES=cores`), one R process per run, warm FBM page cache.

### 1. Zero-regression baseline check (`pca = NULL`, balanced `A B B A A B`, 3 repeats each)

All **32 / 32** `(dataset, function, threads)` combinations produced **identical output digests** (`digest_equal = TRUE`), with every `new / dev` median ratio in `0.986..1.031` (within run-to-run noise):

| dataset | size | function | 1t dev / new (s) | 1t ratio | 4t dev / new (s) | 4t ratio | 8t dev / new (s) | 8t ratio |
|---|---|---|---|---|---|---|---|---|
| `hgdp` | 1,043 x 643,733 | `loci_ld_prune(50, 5)` | 1.196 / 1.201 | 1.004 | 0.322 / 0.325 | 1.009 | 0.191 / 0.190 | 0.995 |
| `hgdp` | 1,043 x 643,733 | `loci_ld_prune(250kb, 1)` | 1.415 / 1.429 | 1.010 | 0.378 / 0.384 | 1.016 | 0.223 / 0.225 | 1.009 |
| `hgdp` | 1,043 x 643,733 | `loci_ld_clump()` | 1.488 / 1.518 | 1.020 | 0.439 / 0.444 | 1.011 | 0.259 / 0.265 | 1.023 |
| `aadr_ph` | 3,858 x 379,851 (39% miss, PH) | `loci_ld_prune(50, 5)` | 3.416 / 3.444 | 1.008 | 0.880 / 0.874 | 0.993 | 0.481 / 0.484 | 1.006 |
| `aadr_ph` | 3,858 x 379,851 (39% miss, PH) | `loci_ld_clump()` | 4.261 / 4.239 | 0.995 | 1.160 / 1.150 | 0.991 | 0.647 / 0.646 | 0.998 |
| `sgdp` | 50 x 20,761,293 | `loci_ld_prune(50, 5)` | 5.154 / 5.205 | 1.010 | 1.838 / 1.849 | 1.006 | 1.321 / 1.327 | 1.005 |
| `sgdp` | 50 x 20,761,293 | `loci_ld_clump()` | 148.93 / 149.02 | 1.001 | 39.18 / 39.20 | 1.000 | 20.75 / 20.74 | 0.999 |
| `rad` | 56 x 17,303,683 (~13M contigs) | `loci_ld_prune(50, 5)` | 3.689 / 3.690 | 1.000 | 2.679 / 2.642 | 0.986 | 2.543 / 2.559 | 1.006 |
| `rad` | 56 x 17,303,683 (~13M contigs) | `loci_ld_clump()` | 4.197 / 4.182 | 0.996 | 3.191 / 3.179 | 0.996 | 3.056 / 3.059 | 1.001 |

### 2. Ancestry-adjusted multi-core scaling (`pca = pca, n_pca = 5`, 3 repeats each)

All **44 / 44** configurations produced **identical output digests across 1, 2, 4 and 8 threads**:

| dataset | function (`n_pca = 5`) | 1t med (range) s | 2t med s | 4t med s | 8t med (range) s | 8t speedup | loci kept (vs `pca = NULL`) |
|---|---|---|---|---|---|---|---|
| `hgdp_comp` (0% miss) | `loci_ld_prune(50, 5)` | 1.586 (1.583-1.586) | 0.813 | 0.436 | 0.244 (0.244-0.245) | **6.50x** | 177,366 |
| `hgdp_comp` (0% miss) | `loci_ld_prune(250kb, 1)` | 1.811 (1.807-1.814) | 0.917 | 0.494 | 0.273 (0.272-0.274) | **6.63x** | 179,224 |
| `hgdp_comp` (0% miss) | `loci_ld_clump()` | 1.917 (1.913-1.921) | 1.018 | 0.543 | 0.311 (0.311-0.312) | **6.16x** | 208,474 |
| `hgdp` (~0.1% miss) | `loci_ld_prune(50, 5)` | 5.612 (5.610-5.616) | 2.860 | 1.477 | 0.755 (0.754-0.755) | **7.43x** | 176,854 (vs 160,098) |
| `hgdp` (~0.1% miss) | `loci_ld_prune(250kb, 1)` | 7.228 (7.227-7.233) | 3.670 | 1.874 | 0.981 (0.981-0.982) | **7.37x** | 178,733 (vs 161,985) |
| `hgdp` (~0.1% miss) | `loci_ld_clump()` | 13.600 (13.575-13.602) | 6.957 | 3.547 | 1.858 (1.858-1.902) | **7.32x** | 207,992 (vs 195,711) |
| `aadr_ph` (39% miss, PH) | `loci_ld_prune(50, 5)` | 49.402 (49.392-49.484) | 24.935 | 12.448 | 6.666 (6.651-6.751) | **7.41x** | 287,538 (vs 251,782) |
| `aadr_ph` (39% miss, PH) | `loci_ld_clump()` | 285.12 (284.99-285.18) | 143.08 | 71.84 | 38.31 (37.77-38.94) | **7.44x** | 288,699 (vs 256,988) |
| `sgdp` (20.8M, 0% miss) | `loci_ld_prune(50, 5)` | 6.161 (6.151-6.180) | — | 2.097 | 1.443 (1.440-1.462) | **4.27x** | 4,974,379 (vs 5,439,837) |
| `sgdp` (20.8M, 0% miss) | `loci_ld_clump()` | 152.23 (152.22-152.33) | — | 40.24 | 21.35 (21.34-21.47) | **7.13x** | 704,700 (vs 789,651) |
| `rad` (17.3M, 13M contigs) | `loci_ld_prune(50, 5)` | 6.595 (6.560-6.605) | — | 2.994 | 2.410 (2.386-2.425) | **2.74x** | 16,281,086 (vs 16,165,610) |
| `rad` (17.3M, 13M contigs) | `loci_ld_clump()` | 7.560 (7.550-7.589) | — | 3.832 | 3.199 (3.194-3.268) | **2.36x** | 16,596,946 (vs 16,480,849) |

### 3. Comparison with `PCAone v0.9.0` and 1 GB memory check (`hgdp_comp`, 1,043 x 643,733, `k = 5`, `r^2 = 0.2`, `250 kb` window)

| tool | step | 1t med s | 4t med s | 8t med s | peak RSS | scratch disk |
|---|---|---|---|---|---|---|
| `PCAone v0.9.0` | `-b ... -P ... -k 5 --ld-r2 0.2 --ld-bp 250000` (pruning step) | 6.849 (6.818-7.010) | 4.649 (4.599-4.707) | 4.252 (4.249-4.257) | **5,314 MB** | **77 MB** |
| `PCAone v0.9.0` | winSVD (`--ld-stats 0 -k 5`) + pruning end-to-end | 11.862 (11.823-12.073) | 6.092 (6.080-6.155) | 5.071 (5.066-5.087) | **5,314 MB** | **77 MB** |
| `tidypopgen` (`3526c3d6`) | `loci_ld_prune(..., window_size = 250, step_size = 1, window_in_kb = TRUE, pca = pca, n_pca = 5)` | **1.811** (1.807-1.814) | **0.494** (0.490-0.495) | **0.273** (0.272-0.274) | **~420 MB** | **0 MB** |

- On the pruning step itself, `tidypopgen` is **3.8x faster at 1 thread**, **9.4x faster at 4 threads**, and **15.6x faster at 8 threads**, using **12x less RAM** (`~420 MB` vs `5.31 GB`, because `PCAone` materializes an in-memory float matrix of residuals whereas `tidypopgen` uses bit-packed popcounts + $q$-term inner products).
- **1 GB cgroup memory check (`dev_notes/benchmarking/memory_check/run_check.sh`, `MemoryMax=1G`, `MemorySwapMax=0`, 4 threads):** both `dev` (`cc728553`) and `new` (`3526c3d6`) passed with identical peak anonymous RSS (`414 MB` on `loci_ld_prune`, `448 MB` on `loci_ld_clump`) and 100% matching step hashes across all 15 steps; an ancestry-adjusted HGDP650 prune + clump run (`pca = pca, n_pca = 5`) also passed under the strict `1 GB` cap.

## Open questions and future speed leads

- **SIMD inner loop for incomplete pairs at high missingness:** on `aadr_ph` (`3,858 x 379,851`, 39% missingness), `loci_ld_prune(..., pca = pca, n_pca = 5)` takes `6.7 s` and `loci_ld_clump(..., pca = pca, n_pca = 5)` (500 kb window) takes `38.3 s` on 8 P-cores (`7.4x` scaling). Most of the incomplete-pair time is the scalar `while (sh)` `__builtin_ctzll` loop in `ld_r2()` (`src/ld_pca.cpp`). Since missing residuals are already stored as `0.0f`, `sxy` is an unmasked contiguous float dot-product and `sx`/`sxx` can use branchless AVX2 mask expansion (`_mm256_blendv_ps`), which could speed up dense-window clumping on high-missingness cohorts (`n > 10,000`) by another ~2-3x if ever needed.

## References

- Nei M. and Li W.-H. (1973) Linkage disequilibrium in subdivided populations. *Genetics* 75: 213-219 (`10.1093/genetics/75.1.213`).
- Price A.L., Weale M.E., Patterson N. et al. (2008) Long-range LD can confound genome scans in admixed populations. *American Journal of Human Genetics* 83: 132-135 (`10.1016/j.ajhg.2008.06.005`).
- Mangin B., Siberchicot A., Nicolas S., Doligez A., This P. and Cierco-Ayrolles C. (2012) Novel measures of linkage disequilibrium that correct the bias due to population structure and relatedness. *Heredity* 108: 285-291 (`10.1038/hdy.2011.73`).
- Li Z., Meisner J. and Albrechtsen A. (2023) Fast and accurate out-of-core PCA framework for large scale biobank data. *Genome Research* 33: 1599-1608 (`10.1101/gr.277525.122`).
- Bercovich U., Rasmussen M.S., Li Z., Wiuf C. and Albrechtsen A. (2025) Measuring linkage disequilibrium and improvement of pruning and clumping in structured populations. *Genetics* 229: iyaf009 (`10.1093/genetics/iyaf009`).
