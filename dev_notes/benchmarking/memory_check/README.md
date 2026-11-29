# The memory check

A standard analysis of HGDP650 run with the memory of R capped at 1 GB, page
cache included, to check that a change does not make tidypopgen need more
memory than a modest machine has (Andrea, 29 Nov 2026, as the capped runs
of tidygenclust's `gt_radmix()` benchmark). Run it on changes to the kernels,
the readers or anything that allocates per locus or per individual, with
the build of `dev` and the build of the change, and compare the two
`summary.csv`.

- **Data:** HGDP650 from the PLINK files of the articles
  (`vignettes/articles/data/hgdp/hgdp650.qc.hg19.{bed,bim,fam}`, git-ignored;
  1,043 x 643,733, a backing file of 670 MB) and its populations
  (`hgdp650_id_pop.txt`).
- **Cap:** 1 GB (`systemd-run --user --scope -p MemoryMax=1G -p
  MemorySwapMax=0`; no root). R with tidypopgen and HGDP650 loaded holds
  340-430 MB of anonymous memory, so the page cache gets less than the
  backing file: part of every pass reads the disk.
- **Workflow** (`workflow.R`, 4 cores by default): `gen_tibble()` from the
  `.bed`, grouping by population, `qc_report_indiv()`, `qc_report_loci()`,
  `select_loci_if()` (MAF > 0.05, missingness < 0.05), `indiv_het_obs()`,
  `pairwise_king()`, `pairwise_pop_fst()` (Hudson), `loci_ld_prune()`,
  `loci_ld_clump()` (kept), `gt_pca()`, `gt_dapc()`,
  `gt_update_backingfile()`, `gt_impute_simple()`, `gt_as_plink()`,
  `gt_save()`, `gt_load()`.
- **Results:** `result.txt` says "passed", or the step that was killed;
  `summary.csv` has the peak anonymous memory (RssAnon, sampled every 0.2 s)
  and the time of each step, and a hash of its result, which must be the
  same for both builds unless the change is meant to alter results. Times
  are not for comparing builds (out of core, they depend on the disk and the
  page cache); use `benchmarking.md` for timings.

## How to run

```sh
# a library with each build (R CMD INSTALL, as in benchmarking.md)
dev_notes/benchmarking/memory_check/run_check.sh <lib> <out_dir> [cap] [n_cores]
```

On the laptop put `<out_dir>` on the annex
(`/media/andrea/annex/tmp/claude/tidypopgen/memory_check/`), on manica01 in
`~/project_temp/claude/tidypopgen/memory_check/`: it holds the backing
files written by the workflow (about 900 MB). A run takes about 3 minutes
on the laptop (backing files on the USB annex). It is not timing-sensitive,
but it reads the disk hard: do not run it during a timing window.

## Results

| date | builds | cap | result | peak (step) | notes |
|---|---|---|---|---|---|
| 2026-11-29 | `dev` `8f51b9a2`; `ld_prune_parallel` `60df9cc9` | 1 GB | both passed | 570 / 553 MB (`gt_pca()`) | laptop; hashes identical; `loci_ld_prune()` 415 / 396 MB; `results_2026-11-29/` |
| 2026-11-29 | `ld_prune_parallel` `60df9cc9` | 512 MB | killed in `gt_pca()` | 507 MB when killed | every earlier step passed, slowly (little page cache); a later run was killed already in `gen_tibble()` (peak 430 MB): 512 MB is at the edge |
| 2026-11-29 | `ld_prune_parallel` `c1932dbb` (clumping in one call too) | 1 GB | passed | 557 MB (`gt_pca()`) | hashes identical to dev; `loci_ld_clump()` 438 MB sampled, but measured alone +60 MB against dev's +63 MB |

**What it does not cover:** HGDP650 has 22 chromosomes, so the check can
not see costs per chromosome. Data with millions of contigs (RAD: 13M
contigs of 1-5 loci) behave differently: `loci_ld_prune()` of `dev` held
8 GB of RSS there (a list of 13M elements and an R call per contig, 18 min
per call), against 16 s with the chromosomes pruned in one C++ call
(`ld_prune_parallel`). A second, small dataset with many contigs would
cover it.

The first runs hashed `loci_alt_freq()` of the grouped results (a tidy table
of 51 populations), which raised the peak of the last steps to 947 MB; the
hashes now use the ungrouped genotypes. `MALLOC_ARENA_MAX=1` changed
nothing, so the peaks are R's objects, not glibc's per-thread arenas.
