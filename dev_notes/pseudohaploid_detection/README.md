# Scripts of `pseudohaploid_detection.md`

Run on manica01 (7 Dec 2026) with the -O2 library of `dev` at `6e930c64`
(`~/project_temp/claude/tidypopgen/overnight_dec6/lib_dev`; the
pseudohaploid code is the same as at `eb35e82b`). Paths come from
environment variables:

- `TPG_LIB`: the library with tidypopgen installed (-O2).
- `AADR_GT`: the AADR v62 1240k `.gt` file
  (`~/project_temp/claude/rnorne/article_data/aadr/aadr_v62.0.p1_1240k.gt`).
- `AADR_ANNO`: its `.anno` file (`v62.0.p1_1240k_public.anno`, same folder).
- `OUT_DIR`: where the counts are saved and read.
- `NE_DIR`: `vignettes/articles/data/NearEastPublic`.
- `TEST_N` (`10000` or `all`) and `N_CORES`: for `time_gtph.R`.

| script | what it does |
|---|---|
| `scan_counts.R` | heterozygote and genotyped counts per AADR individual on the first 1k, 10k, 100k and all autosomal loci (`aadr_v62_counts.rds`) |
| `analyse_counts.R` | calls from each set of loci against the AADR labels (`.DG` diploid, `.REF` reference genomes, the rest pseudohaploid) |
| `list_nodata.R` | the pseudohaploids with no genotype in the first 10k loci |
| `time_gtph.R` | one timed `gt_pseudohaploid()` call (run A B B A A B, `taskset -c 0-7` or `-c 2`) |
| `near_east.R` | the aDNA article's ancient data: calls with 100k and with all loci |
