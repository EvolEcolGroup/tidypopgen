# Changelog

## tidypopgen (development version)

### Bug fixes

- [`gt_as_plink()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_plink.md):
  fix export of `sex` column encoded as `"M"`/`"F"`, mixed-case
  `"Male"`/`"Female"`, or PLINK numeric codes `1`/`2` (previously
  written as unknown `0`)
- [`gt_as_vcf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_vcf.md):
  fix haploid genotype export on sex chromosomes and mtDNA for extended
  phased codes (blocks beyond bytes 0–4 were written as missing)
- [`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md):
  fix custom `par` data frames to apply to `Z` chromosomes in ZW systems
  as well as `X`
- [`c()`](https://rdrr.io/r/base/c.html) on `gt_admix` objects: keep
  `converged`, `ref_pops` and `G`, and drop elements without one value
  per run (e.g. the log of
  [`gt_snmf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_snmf.md))
  instead of truncating them
  ([\#296](https://github.com/EvolEcolGroup/tidypopgen/issues/296))

### New features and changes

- the alleles in
  [`show_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/show_loci.md)
  are now factors with shared levels (“A”, “C”, “G”, “T”, then any
  others), which use less memory and make
  [`gt_save()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_save.md)
  and
  [`gt_load()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_load.md)
  faster; code that treats them as strings
  (e.g. [`ifelse()`](https://rdrr.io/r/base/ifelse.html)) may need
  [`as.character()`](https://rdrr.io/r/base/character.html)
- [`gt_load()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_load.md)
  converts the alleles of older *.gt* files to factors; older versions
  of tidypopgen do not fully support files saved by this version
- [`loci_ld_prune()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_prune.md)
  and
  [`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md)
  (unadjusted and `pca`-adjusted) now use sex-specific / haploid
  genotype coding on X, Z, Y, W and MT (0/2 for hemizygous calls on X/Z
  and 0/1 on Y, W and MT, with heterozygotes missing, excluding unknown
  sex on sex chromosomes and homogametic individuals on Y/W;
  [`select_loci_if()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/select_loci_if.md)
  also forwards `sex` to inner locus functions)
- [`windows_indiv_roh()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_indiv_roh.md)
  gains `sex_chromosomes = FALSE` (and supports pure X/Z subsets) to
  detect runs of homozygosity on X/Z for homogametic individuals only
  (and on its pseudo-autosomal regions for everyone);
  [`gt_roh_froh()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_roh_froh.md),
  [`gt_roh_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_roh_loci.md),
  [`gt_roh_islands()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_roh_islands.md)
  and
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  (types `coverage` and `froh`) adjust per-individual genome lengths and
  eligible individual counts on X/Z
- [`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md)
  and
  [`gt_assign_sex()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_assign_sex.md)
  now support pseudohaploid (aDNA) and mixed diploid + pseudohaploid
  datasets using Y/W-to-autosome call-rate ratios (`auto_call_rate`,
  `y_auto_ratio`, `max_female_y_ratio`, `min_male_y_ratio`), or
  Y/W-to-X/Z ratios when autosomes are absent
- allele-count population statistics —
  [`pairwise_pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_pop_fst.md)
  and
  [`nwise_pop_pbs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/nwise_pop_pbs.md)
  (with Hudson Fst),
  [`pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_tajimas_d.md),
  [`pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_sfs.md),
  [`pop_sfs_preview()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_sfs_preview.md),
  [`pairwise_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_pop_sfs.md),
  [`nwise_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/nwise_pop_sfs.md),
  and their `jackknife_*()` and `bootstrap_*()` variants — now support
  single-class X, Z, Y, W and MT subsets using sex-specific / haploid
  ploidy, and
  [`windows_pairwise_pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_pairwise_pop_fst.md),
  [`windows_nwise_pop_pbs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_nwise_pop_pbs.md)
  and
  [`windows_pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_pop_tajimas_d.md)
  gain `sex_chromosomes = TRUE` to scan all chromosomes in one call (the
  pseudo-autosomal regions declared on X or Z have windows of their own,
  on `PAR1`, `PAR2`, …); the `jackknife_*()` and `bootstrap_*()`
  functions warn on Y, W and MT, whose loci do not recombine
- [`loci_hwe()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_hwe.md)
  now uses the Graffelman & Weir (2016) exact test on X and Z
  chromosomes (excluding unknown sex, with a message) and returns `NA`
  on haploid Y, W and MT loci, and on X and Z in groups without
  homogametic genotypes
- [`qc_report_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/qc_report_loci.md)
  now runs in a single sex-aware C++ pass when sex chromosomes or mtDNA
  are present, uses Graffelman & Weir HWE on X/Z, and adds
  `n_het_haploid` per locus
- [`loci_pi()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_pi.md)
  now uses sex-specific ploidy on X, Y, Z and W and haploid ploidy on MT
- [`indiv_missingness()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_missingness.md)
  now excludes sex chromosomes and mtDNA by default (matching
  [`qc_report_indiv()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/qc_report_indiv.md)),
  with `sex_chromosomes = TRUE` to include them using sex-specific
  denominators and counting heterozygous haploid calls as missing
- [`gt_impute_simple()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_simple.md)
  and
  [`gt_impute_xgboost()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_xgboost.md)
  now respect sex-specific ploidy on X, Y, Z, W and MT (never imputing
  heterozygotes onto hemizygous cells or calls onto homogametic Y/W or
  unknown-sex sex chromosomes)
- [`gt_impute_xgboost()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_xgboost.md)
  gives loci without neighbours on the same chromosome (e.g. contigs
  with a single locus) their most common genotype, with a message,
  rather than stopping with an error
- [`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md)
  now reports per-individual sex-chromosome coherence diagnostics
  (`n_x_called`, `n_x_het`, `n_y_called`, `n_y_het`, `y_call_rate`,
  `n_mt_het`, and `coherence`), supports `ycount = "auto"` and Y/W-only
  datasets, and flags X/Z loci with \>5% heterozygosity in heterogametic
  individuals via attribute `"suspicious_x_loci"`
- new
  [`gt_assign_sex()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_assign_sex.md)
  infers and assigns the `sex` column from X/Z and Y/W genotypes with a
  configurable mismatch gate (`on_mismatch`) and optional cleanup of
  sporadic incoherent calls (`fix_incoherent = TRUE`)
- new
  [`gt_fix_sex_genotypes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_fix_sex_genotypes.md)
  sets sporadic incoherent sex-chromosome and mtDNA genotypes to `NA` in
  a new backing file (never mutating the original), guarded by
  `max_incoherent_rate`, with haploid-safe `reimpute_method` for imputed
  `gen_tibble`s
- [`loci_ld_prune()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_prune.md)
  and
  [`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md)
  gain `pca` and `n_pca` to adjust r^2 for population structure and
  admixture (with missing data and pseudohaploids)
- [`gt_pseudohaploid()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pseudohaploid.md)
  tests all the autosomal loci by default, rather than the first 10,000
  (`test_n_loci` still tests fewer), on `n_cores` cores
- [`gt_pseudohaploid()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pseudohaploid.md)
  says how many individuals it keeps as diploid because they have no
  genotype on the tested loci
- [`loci_alt_freq()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md),
  [`loci_maf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md)
  and
  [`loci_missingness()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_missingness.md)
  (ungrouped and grouped) now use sex-specific ploidy on X, Y, Z and W
  (ignoring individuals with unknown sex, with a message) and haploid
  ploidy on MT
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  (unless `quiet = TRUE`),
  [`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)
  and
  [`gt_as_vcf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_vcf.md)
  now emit a message when sex chromosomes (X, Y, Z, W) are present and
  `sex` is missing or incomplete
- [`windows_pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_pop_tajimas_d.md),
  [`jackknife_pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/jackknife_pop_tajimas_d.md),
  [`windows_pairwise_pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_pairwise_pop_fst.md),
  [`windows_nwise_pop_pbs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_nwise_pop_pbs.md)
  and
  [`windows_stats_generic()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_stats_generic.md)
  are much faster on data with many chromosomes or contigs (e.g. RAD
  loci)
- filtering to autosomal loci in functions that assume diploid autosomes
  (e.g.
  [`indiv_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_het_obs.md),
  [`pairwise_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_king.md),
  [`pop_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_het_obs.md),
  [`qc_report_indiv()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/qc_report_indiv.md))
  is much faster on datasets with millions of loci and sex chromosomes
  or declared non-autosomal contigs
- [`pop_global_stats()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_global_stats.md),
  [`pop_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_het_obs.md),
  [`pop_het_exp()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_het_exp.md)
  and
  [`pop_fis()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_fis.md)
  are faster and use less memory, especially with `by_locus = TRUE` and
  `include_global = TRUE` on datasets with millions of loci
- the cpp VCF reader
  ([`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md),
  [`gt_merge_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_merge_vcfs.md),
  [`gt_concat_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_concat_vcfs.md))
  is faster:
  [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  reads a bgzipped panel with GT only more than twice as fast, on one
  core or many, decompresses BGZF blocks with `libdeflate`, and scales
  chunks with sample count for very large cohorts
- [`gt_pcadapt()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pcadapt.md)
  speeds up the robust Mahalanobis distance reweighting, genomic
  control, and OGK scale passes on large datasets with millions of loci
- `gt_pca(method = "partial")` gains
  `pseudohaploid_diag = c("half", "none")` (default `"half"`, matching
  GCTA’s unbiased diagonal summand for 0/2 genotypes; diploid-only PCAs
  are unchanged)
- [`loci_ld_prune()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_prune.md)
  and
  [`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md)
  accept pseudohaploid individuals (marked with
  [`gt_pseudohaploid()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pseudohaploid.md)),
  with an r^2 that estimates that of diploid genotypes: PLINK’s r^2 of
  pseudohaploid genotypes is about a quarter of it, so that linked loci
  were rarely found
- new
  [`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md),
  [`gt_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)
  and
  [`loci_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)
  tell autosomes from sex chromosomes (X, Y, Z, W), pseudo-autosomal
  regions and mtDNA, recognised from their names or declared
  (e.g. PLINK’s numeric codes with `chr_set = "human"`)
- the VCF readers
  ([`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md),
  [`gt_merge_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_merge_vcfs.md),
  [`gt_concat_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_concat_vcfs.md))
  store a haploid genotype of a diploid individual (e.g. the X of a
  male) as a homozygote (0 or 2), as PLINK does, rather than as 0 or 1;
  haploid genotypes on sex chromosomes and mtDNA no longer set the
  ploidy of individuals
- `gen_tibble(phased = TRUE)` reads haploid genotypes as homozygotes
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  keeps the sex of individuals from packedancestrymap `.ind` files
- new
  [`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md)
  checks the recorded sex of individuals against their X (and Y)
  genotypes, as `plink --check-sex` (PLINK 1.9)
- functions that assume diploid autosomes
  (e.g. [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md),
  [`pairwise_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_king.md),
  [`indiv_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_het_obs.md),
  [`pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_fst.md),
  [`gt_extract_f2()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_extract_f2.md))
  use autosomal loci only and say how many loci on X, Y or MT they leave
  out, as PLINK; declare a chromosome as an autosome with
  [`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)
  to keep it
- [`gt_as_vcf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_vcf.md)
  writes haploid genotypes for males on X and Y (females on Z and W) and
  for everyone on MT
- extended phased codes, whose bytes above 4 repeat the phased genotypes
  in blocks of five so that other packages can annotate haplotypes
  (e.g. with local ancestry), are recognised by
  [`is_phased()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/is_phased.md),
  decoded by
  [`show_haplotypes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/show_haplotypes.md)
  and
  [`gt_as_vcf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_vcf.md),
  kept with their `"ancestry_labels"` by
  [`gt_update_backingfile()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_update_backingfile.md)
  and by [`rbind()`](https://rdrr.io/r/base/cbind.html) (when both
  datasets match), and refused by
  [`gt_set_imputed()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_set_imputed.md)
  (see
  [`?phased_encoding`](https://evolecolgroup.github.io/tidypopgen/dev/reference/phased_encoding.md))
- [`loci_alt_freq()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md)
  and
  [`loci_maf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md)
  no longer warn that they need a unit test on polyploid and
  mixed-ploidy data (they now have one)
- `block_size` of
  [`pairwise_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_king.md),
  [`pairwise_ibs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_ibs.md),
  [`pairwise_dist()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_dist.md),
  [`pairwise_grm()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_grm.md)
  and
  [`pairwise_allele_sharing()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_allele_sharing.md),
  and `block.size` of
  [`snp_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/snp_king.md),
  [`snp_ibs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/snp_ibs.md)
  and
  [`snp_allele_sharing()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/snp_allele_sharing.md),
  are deprecated (they are not used)
- [`loci_pi()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_pi.md)
  of a single individual (alone or as the only individual of a grouped
  `gen_tibble`) is computed from its allele counts (e.g. 1 at the
  heterozygous loci of a diploid), as for a group of one individual in
  larger grouped data, rather than `NA` at every locus
- the *VCF* readers look for the ploidy of individuals without an
  informative genotype at the first variant in the next 10,000 variants,
  with either parser of
  [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  (`cpp` looked in 1,000, `vcfR` in the whole file)
- `gt_pca(engine = "auto")` (also used by
  `pairwise_grm(method = "plink")` and
  [`predict()`](https://rspatial.github.io/terra/reference/predict.html))
  uses the BLAS when R’s BLAS is an optimised library (e.g. OpenBLAS,
  MKL, Accelerate) and the internal products otherwise, rather than
  timing both, so its choice, and the last digits of the results, no
  longer change between sessions
- the ploidy of a `gen_tibble`
  ([`show_ploidy()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/show_ploidy.md))
  is updated by any subset of its individuals (`[`,
  [`slice()`](https://dplyr.tidyverse.org/reference/slice.html), grouped
  computations, …), not only by
  [`filter()`](https://dplyr.tidyverse.org/reference/filter.html), and
  when individuals are combined or assigned: functions that need diploid
  data
  (e.g. [`gt_extract_f2()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_extract_f2.md),
  [`pairwise_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_king.md))
  accept the diploids of mixed-ploidy data (a few, such as
  `gt_pca(method = "partial")`, after
  [`gt_update_backingfile()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_update_backingfile.md))
- pseudohaploid genotypes can not be put into genotypes that are not
  pseudohaploid by
  [`dplyr::rows_update()`](https://dplyr.tidyverse.org/reference/rows.html),
  `x[i, ] <- y` and other functions that would lose the pseudohaploid
  flag; use
  [`bind_rows()`](https://dplyr.tidyverse.org/reference/bind_rows.html),
  [`rbind()`](https://rdrr.io/r/base/cbind.html) or `[<-` on the
  genotypes column
- [`loci_alt_freq()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md)
  and
  [`loci_maf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md)
  work on grouped polyploid and mixed-ploidy `gen_tibble`s (they gave an
  error)
- [`gt_update_backingfile()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_update_backingfile.md)
  and [`rbind()`](https://rdrr.io/r/base/cbind.html) store the diploids
  of mixed-ploidy data as plain diploid data;
  `gt_as_plink(type = "bed")`, `gt_pca(method = "partial")`,
  `pairwise_grm(method = "plink")`,
  [`gt_impute_simple()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_simple.md)
  and
  [`gt_impute_xgboost()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_xgboost.md)
  ask for
  [`gt_update_backingfile()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_update_backingfile.md)
  on such diploids (they gave unclear errors)
- [`indiv_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_het_obs.md)
  and
  [`indiv_missingness()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_missingness.md)
  gain `n_cores` and count all the loci in one multi-threaded pass (they
  used a single core)
- `n_cores = 0` uses all the available cores, and `n_cores` is checked
  in every function (a negative or fractional value, or more cores than
  the machine has, is an error)
- new
  [`tidypopgen_cores()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidypopgen_cores.md)
  sets the number of cores that functions use by default for the rest of
  the session (the default of `n_cores`, until set
  [`bigstatsr::nb_cores()`](https://rdrr.io/pkg/bigparallelr/man/nb_cores.html)),
  and explains what `n_cores` controls
- `n_cores` also limits the threads of the BLAS (e.g. OpenBLAS) during
  [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md),
  `pairwise_grm(method = "plink")`,
  [`predict()`](https://rspatial.github.io/terra/reference/predict.html)
  on a `gt_pca`,
  [`gt_pcadapt()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pcadapt.md)
  and
  [`gt_dapc()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_dapc.md),
  which used all its threads whatever `n_cores`
- [`predict()`](https://rspatial.github.io/terra/reference/predict.html)
  on a `gt_pca` defaults to `n_cores = tidypopgen_cores()` (was 1); its
  OADP projection runs on one core (its parallel workers made it slower)
- [`indiv_inbreeding()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_inbreeding.md),
  [`pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_fst.md),
  [`nwise_pop_pbs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/nwise_pop_pbs.md),
  [`windows_pairwise_pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_pairwise_pop_fst.md),
  [`windows_nwise_pop_pbs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_nwise_pop_pbs.md),
  [`windows_pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_pop_tajimas_d.md),
  [`jackknife_pairwise_pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/jackknife_pairwise_pop_fst.md),
  [`jackknife_nwise_pop_pbs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/jackknife_nwise_pop_pbs.md),
  [`jackknife_pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/jackknife_pop_tajimas_d.md)
  and
  [`qc_report_indiv()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/qc_report_indiv.md)
  gain `n_cores` (they always used
  [`bigstatsr::nb_cores()`](https://rdrr.io/pkg/bigparallelr/man/nb_cores.html))
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md),
  [`gt_merge_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_merge_vcfs.md),
  [`gt_concat_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_concat_vcfs.md),
  [`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md),
  [`loci_ld_prune()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_prune.md),
  [`gt_impute_simple()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_simple.md),
  [`gt_impute_xgboost()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_xgboost.md),
  [`gt_pca_autoSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_autoSVD.md),
  [`gt_pca_randomSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_randomSVD.md)
  and
  [`gt_pcadapt()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pcadapt.md)
  default to `n_cores = tidypopgen_cores()` (was 1): 1.2 to 2.3 times
  faster on 3 cores of a laptop
- [`gt_snmf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_snmf.md)
  gains `n_cores`, the threads of LEA’s sNMF (it always ran on one)
- [`loci_ld_prune()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_prune.md)
  prunes the chromosomes in parallel (about twice as fast on 4 cores),
  usually with less memory
- [`loci_ld_prune()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_prune.md)
  and
  [`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md)
  are much faster on data with many small chromosomes or contigs
  (e.g. RAD loci), which they no longer process one at a time from R
- [`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md)
  is faster with few individuals (2.2-2.6 times on 50 SGDP genomes) and
  with many loci per window (1.3 times on HGDP650)
- `gt_pca(method = "random")` and
  [`gt_pca_randomSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_randomSVD.md)
  keep bigstatsr’s check of two levels of parallelism when given
  `fun_prod` or `fun_cprod` on 3 cores or more, as their workers run
  these functions
- [`is_loci_table_ordered()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/is_loci_table_ordered.md),
  run by
  [`loci_ld_prune()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_prune.md),
  [`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md),
  [`gt_update_backingfile()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_update_backingfile.md)
  and other functions, is much faster on data with millions of
  chromosomes or contigs (e.g. RAD loci), named or integer
- the functions that use autosomal loci only
  (e.g. [`pop_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_het_obs.md),
  [`pairwise_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_king.md)),
  [`loci_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)
  and
  [`gt_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)
  find the types of chromosomes faster on data with millions of contigs
  (e.g. RAD loci)
- [`pairwise_pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_pop_fst.md)
  with `method = "Nei87"` or `"WC84"`, and the windows, PBS and
  jackknife functions built on it, are 2 to 3 times faster with many
  populations (identical results)
- [`windows_pairwise_pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_pairwise_pop_fst.md),
  [`windows_nwise_pop_pbs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_nwise_pop_pbs.md),
  [`jackknife_pairwise_pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/jackknife_pairwise_pop_fst.md)
  and
  [`jackknife_nwise_pop_pbs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/jackknife_nwise_pop_pbs.md)
  are faster with every method (e.g. Hudson’s windows 1.6 times faster)
- [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  stops before computing the relationship matrix, rather than after it,
  when some pairs of individuals have no locus genotyped in both
- new `gt_pca(engine = "blas_single")` runs the matrix products in
  single precision with OpenBLAS, about twice as fast as `"blas"`;
  `"auto"` uses it when R uses OpenBLAS (also in
  `pairwise_grm(method = "plink")`), which changes results from about
  the 7th significant digit
- [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  returns the engine of its matrix products as `engine`
- `pairwise_grm(method = "plink")` takes the `engine` of
  [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
- the option `tidypopgen.grm_engine` sets the default `engine` of
  [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  and
  [`pairwise_grm()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_grm.md)
  (e.g. `"blas"` for double precision)
- [`pop_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_het_obs.md),
  [`pop_het_exp()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_het_exp.md),
  [`pop_fis()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_fis.md)
  and
  [`pop_global_stats()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_global_stats.md)
  are much faster on data with many missing genotypes (e.g. RAD loci),
  and now scale with `n_cores`
- the tidy output (the default) of grouped
  [`loci_alt_freq()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md),
  [`loci_maf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md),
  [`loci_missingness()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_missingness.md),
  [`loci_hwe()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_hwe.md)
  and
  [`loci_pi()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_pi.md)
  makes fewer copies of the data: faster on data with millions of loci
  (e.g. [`loci_alt_freq()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md)
  1.7 times and `loci_alt_freq(as_counts = TRUE)` 4 times on 17M RAD
  loci)
- [`pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_tajimas_d.md),
  [`windows_pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_pop_tajimas_d.md)
  and
  [`jackknife_pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/jackknife_pop_tajimas_d.md)
  add the statistics of the loci faster, in parallel across groups
  (e.g. the sums of
  [`pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_tajimas_d.md)
  4 times faster on 17M RAD loci at 4 cores)
- [`gt_dapc()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_dapc.md)
  is faster with a PCA of missing genotypes, several times on data with
  millions of loci (e.g. RAD loci), and copies the loadings of the loci
  less
- `pairwise_ibs(missing_correction = "allele_freq")` is faster on data
  with many missing genotypes (e.g. RAD loci), and computes the allele
  frequencies of its weights on `n_cores` threads
- [`pairwise_ibs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_ibs.md),
  [`pairwise_allele_sharing()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_allele_sharing.md)
  and
  [`indiv_inbreeding()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_inbreeding.md)
  are faster on CPUs with AVX2, as
  [`pairwise_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_king.md)
  already was
- [`pairwise_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_king.md),
  [`pairwise_ibs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_ibs.md),
  [`pairwise_allele_sharing()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_allele_sharing.md)
  and
  [`indiv_inbreeding()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_inbreeding.md)
  use several cores better on data with few individuals and many loci
- [`pairwise_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_king.md),
  [`pairwise_ibs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_ibs.md),
  [`pairwise_allele_sharing()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_allele_sharing.md),
  [`indiv_inbreeding()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_inbreeding.md)
  and
  [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  with missing genotypes are faster on hybrid Intel CPUs (12th
  generation Core and later): their efficient cores (E-cores) now use
  the scalar kernels rather than the AVX2 ones, and the threads share
  the work better between P- and E-cores

### Bug fixes

- fix installation for WebAssembly (webR), broken since the faster VCF
  reader linked libdeflate (the bgzipped files are then read with zlib)
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md):
  fix genetic distances of `.bim`, `.map` and `.snp` files read one unit
  in the last place off (about 0.03% of an interpolated map); they now
  match those read by PLINK and selscan
- [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  of `gt_admix` (`type = "cv"`): fix the line with several runs per `k`,
  which now joins the mean of each `k`
- [`bootstrap_pairwise_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/bootstrap_sfs.md)
  and
  [`bootstrap_nwise_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/bootstrap_sfs.md):
  fix missing autosome-only filter so sex chromosomes and mtDNA are left
  out as in
  [`bootstrap_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/bootstrap_sfs.md)
- [`gt_dapc()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_dapc.md):
  fix the column names of `var.contr` with a single locus (they were
  dropped)
- [`gt_pcadapt()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pcadapt.md)
  computes its t-scores with its own kernel, in one pass over the
  genotypes that also counts the missing ones: 5 to 10 times faster than
  bigsnpr’s (equal up to rounding)
- [`gt_pcadapt()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pcadapt.md)
  computes the robust distances of the t-scores in parallel, with faster
  medians (identical to
  [`bigutilsr::dist_ogk()`](https://rdrr.io/pkg/bigutilsr/man/covrob_ogk.html)):
  about 3 times faster on 20M loci on 4 cores

### Bug fixes

- [`gt_pcadapt()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pcadapt.md):
  refuse polyploid and mixed-ploidy data (a dosage of 3 was read as
  missing, as in bigsnpr)
- [`gt_impute_xgboost()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_xgboost.md):
  fix xgboost (version 3) running parts of its work on all the cores
  whatever `n_cores` (2.7 cores busy with `n_cores = 1` on a 4-core
  laptop, for about the same speed)
- [`rbind()`](https://rdrr.io/r/base/cbind.html): fix wrong genotypes
  (e.g. missing genotypes read as dosages of 3) when the two
  `gen_tibble`s code their genotypes differently, as do the diploids of
  mixed-ploidy data and diploid data
- [`rbind()`](https://rdrr.io/r/base/cbind.html) of imputed data:
  imputed genotypes become missing, so that the merged data can be
  imputed again (they could not when the first dataset used its imputed
  values)
- [`rbind()`](https://rdrr.io/r/base/cbind.html): fix the dosages of
  data stored with
  [`bigsnpr::CODE_DOSAGE`](https://privefl.github.io/bigsnpr/reference/snp_codes.html)
  at loci whose alleles are swapped (they were not changed to 2 -
  dosage)
- [`indiv_ploidy()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_ploidy.md)
  is `NA` for rows without an individual (e.g. added by a join), rather
  than the ploidy of the other individuals
- [`gt_impute_simple()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_simple.md)
  and
  [`gt_impute_xgboost()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_xgboost.md)
  say that they need diploid or pseudohaploid data when given polyploid
  or mixed-ploidy data (the error spoke of an incompatible `code256`)
- [`gt_update_backingfile()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_update_backingfile.md)
  gives a clear error for a `gen_tibble` without individuals or loci
- [`indiv_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_het_obs.md)
  and
  [`indiv_missingness()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_missingness.md)
  stop with “There are no loci” without loci (they failed in
  `bigstatsr`)
- `gt_as_plink(chromosomes_as_int = TRUE)`: fix the codes of X, Y, XY
  and MT, which now follow PLINK (23 to 26 in humans; MT was coded
  before X)
- [`loci_alt_freq()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md)
  and
  [`loci_maf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md):
  loci without valid alleles are `NA` (they were `NaN` for a single
  individual, polyploids and grouped data)
- [`indiv_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_het_obs.md)
  and
  [`pop_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_het_obs.md)
  on polyploid data: fix non-integer dosages counted as heterozygous;
  only integer dosages strictly between 0 and the ploidy are, as for
  diploids
- [`gt_extract_f2()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_extract_f2.md):
  fix wrong allele frequencies on haploid (halved) and polyploid
  (negative) data, which now give an error, as the function only works
  on diploid and pseudohaploid data
- [`windows_indiv_roh()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_indiv_roh.md):
  fix spurious runs in polyploid and pseudohaploid data, which now give
  an error
- [`gt_roh_window()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_roh_window.md)
  (deprecated): fix runs in polyploid and pseudohaploid data, which now
  give an error too
- `gt_to_aftable()` and
  [`gt_extract_f2()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_extract_f2.md):
  fix the error “‘dimnames’ applied to non-array” with a single group
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md),
  [`gt_merge_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_merge_vcfs.md)
  and
  [`gt_concat_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_concat_vcfs.md)
  warn when they set the ploidy of individuals to 2 because their only
  genotypes were haploid on sex chromosomes or mtDNA (e.g. a *VCF* of
  mtDNA only)
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md),
  [`gt_merge_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_merge_vcfs.md),
  [`gt_concat_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_concat_vcfs.md):
  fix the error on unreadable genotypes, which now describes the first
  bad line of the *VCF*
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md),
  [`gt_merge_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_merge_vcfs.md),
  [`gt_concat_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_concat_vcfs.md):
  fix compressed *VCF* files whose name does not end in .gz, which are
  now recognised by their content
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md),
  [`gt_merge_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_merge_vcfs.md),
  [`gt_concat_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_concat_vcfs.md):
  a *VCF* line with more genotypes than samples, or a tab at its end, is
  now an error (extra genotypes were ignored, and a tab on the first
  line gave a confusing error)
- `gt_merge_vcfs(ref_mismatch = "drop", alt_mismatch = "split")`: fix
  sites kept at a position with a REF mismatch in some orders of the
  files (e.g. A/G after A/C, then G/T); no site is kept at such a
  position, whatever the order of the files, except with loci whose REF
  allele is missing
- [`gt_merge_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_merge_vcfs.md):
  the REF of each record is compared with all the records at its
  position, also of the same file, so the default
  `ref_mismatch = "error"` now stops on mismatches that were merged
  silently (e.g. A/C and G/T in one file, A/C in another), naming those
  within a file as such
- `gt_merge_vcfs(ref_mismatch = "drop")`: a position with a REF mismatch
  and several records in a file (e.g. files with A/C, with A/G and A/T,
  and with G/C) now keeps no site (with `alt_mismatch = "drop"`, A/G or
  A/T was kept, depending on their order; with `"split"`, one or two
  sites)
- [`predict()`](https://rspatial.github.io/terra/reference/predict.html)
  of a `gt_pca`: fix meaningless scores for haploid, polyploid and
  mixed-ploidy `new_data`, which now give an error, as in
  [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  (only diploid and pseudohaploid data)
- [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md),
  `pairwise_grm(method = "plink")` and
  [`predict()`](https://rspatial.github.io/terra/reference/predict.html)
  with the internal products: fix `n_cores = 1`, which used several
  cores and gave results slightly different from those of more cores (up
  to about 4e-6 in the scores and loadings, and 1.4e-6 in the GRM,
  relative to the largest value of each column); results are now the
  same whatever `n_cores`
- [`predict()`](https://rspatial.github.io/terra/reference/predict.html)
  of a `gt_pca` and `gt_dapc(data = )`: fix the error “missing value
  where TRUE/FALSE needed” with loci without an allele; a missing
  alternate allele (e.g. of a locus monomorphic in the new data or in
  the PCA) is compatible with any when the reference alleles agree, and
  the error on alleles that differ names them

### Internal changes

- one helper, `allele_weights()`, gives the allele weights of each
  individual (pseudohaploid, haploid, diploid or polyploid) to the C++
  kernels
- one helper, `class_ids()`, gives individuals that need different
  lookup tables (e.g. different ploidies) their class in the C++ kernels
- one C++ kernel, `gt_ind_hetero()`, counts heterozygous and missing
  genotypes of individuals of any ploidy (`gt_ind_hetero_polyploid()` is
  gone)
- one C++ kernel, `gt_grouped_pi()`, computes pi for any ploidy, grouped
  or not, replacing four kernels
- one C++ kernel, `grouped_alt_freq_cpp()`, computes allele frequencies
  for any ploidy, grouped or not, replacing three kernels
- `grouped_missingness_cpp()` also counts missing genotypes for
  ungrouped data (`missingness_cpp()` is gone)
- the population statistics and pairwise Fst kernels share their loop
  over blocks of loci and the lookup tables of the allele counts
- the unused C++ functions `hwe_on_matrix()` and `SNPHWE2_R()` are
  removed
- the accessor of the C++ kernels checks for missing row and column
  indices before converting them (which overflowed), and then their
  bounds
- doxygen documentation for the per-locus and per-individual C++ kernels
- the bit-packed pairwise kernels check for user interrupts between
  chunks of loci; without loci they stop with “There are no loci”
- [`pairwise_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_king.md),
  [`pairwise_ibs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_ibs.md),
  [`pairwise_allele_sharing()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_allele_sharing.md),
  [`pairwise_dist()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_dist.md)
  and
  [`indiv_inbreeding()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_inbreeding.md)
  compare all the loci in one pass
- [`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md)
  and
  [`loci_ld_prune()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_prune.md)
  inline r^2 in their loops
- shared helpers for the pairwise and LD kernels: the scatter of pair
  counts, FBM indices and genotype codes, and popcount
- the loops of the pairwise kernels are aligned to 64 bytes (GCC)
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  from a matrix checks the dosages in one pass, not two
- [`predict.gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/predict_gt_pca.md)
  tests for least squares once per locus
- the unused internal `write_to_FBM()`, `CutBySize()` and `seq2()` are
  removed
- checks of the arguments of the C++ code of
  [`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md),
  [`rbind()`](https://rdrr.io/r/base/cbind.html) and
  [`gt_update_backingfile()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_update_backingfile.md)
- experiment (benchmark before keeping): LD packs genotypes without
  branches
- the C++ text writers (of
  [`gt_as_plink()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_plink.md),
  [`gt_as_vcf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_vcf.md),
  [`gt_as_geno_lea()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_geno_lea.md))
  check their indices and lookup tables
- the readers of .bed and .geno files share their C++ code
- the two C++ functions that write the genotypes of
  [`gt_merge_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_merge_vcfs.md)
  and
  [`gt_concat_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_concat_vcfs.md)
  share their checks
- the VCF parser fills the names of loci with missing IDs, in memory and
  in the locus sidecar, with a single function
- the unphased and phased genotype parsers of the VCF reader share the
  check of the FORMAT field
- the C++ readers share small helpers (integers as text, the writer of
  new files, the prefixes of chromosome names)
- the readers of the sidecar files move through them with a shared
  cursor
- the C++ reader of the lines of VCF and .ped files is called
  `LineReader`
- the hash tables of the C++ code share their final mix, and the
  conversion of alleles to R strings is written once
- the C++ readers, writers and sidecar code have doxygen documentation
- the projection kernel of
  [`predict.gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/predict_gt_pca.md)
  counts values other than 0, 1 and 2 as missing genotypes, as the GRM
  of
  [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  and the pairwise kernels do
- [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  computes the loadings of the loci on `n_cores` threads (at most one
  per 256 loci), with the same products (in double precision, without
  the BLAS) whatever the number of cores and the engine
- the package is compiled with `EIGEN_DONT_PARALLELIZE`: Eigen’s
  products run only on the package’s own threads, so results do not
  change when another package sets Eigen’s number of threads
- the C++ kernels of the GRM, the loadings and the projection of
  [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  and of the locus regression of
  [`gt_dapc()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_dapc.md)
  run on one thread when given fewer than one core
- [`pairwise_ibs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_ibs.md)
  and
  [`pairwise_allele_sharing()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_allele_sharing.md)
  compute their matrices in C++ from the counts of each pair, rather
  than through temporary FBMs of counts (IBS) or count matrices (allele
  sharing) divided in R
- the count of the loci valid in both individuals of each pair, for the
  GRM of
  [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  and
  [`pairwise_grm()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_grm.md)
  with missing genotypes, has an AVX2 kernel

## tidypopgen 1.1.0

CRAN release: 2026-11-27

### New features and changes

- new
  [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  computes PCAs, by default with missing genotypes handled as
  `plink --pca` (PLINK 1.9), without imputation;
  [`gt_pca_partialSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_partialSVD.md)
  and
  [`gt_pca_randomSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_randomSVD.md)
  are deprecated
- [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  accepts pseudohaploid data, coded as homozygous diploids (as in PLINK)
- [`gt_pcadapt()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pcadapt.md),
  [`gt_dapc()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_dapc.md)
  and
  [`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md)
  work with missing genotypes without imputation, using the individuals
  genotyped at each locus (as `pcadapt` and PLINK)
- new
  [`loci_ld_prune()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_prune.md)
  prunes loci as `plink --indep-pairwise` (PLINK 1.9)
- [`predict()`](https://rspatial.github.io/terra/reference/predict.html)
  of a `gt_pca` uses `project_method = "least_squares"` on all
  components by default, and is 2-3 times faster; new
  `project_method = "plink"` projects as PLINK 1.9
- `pairwise_grm(method = "plink")` gives PLINK 1.9’s relationship matrix
- `pairwise_ibs(missing_correction = "allele_freq")` corrects for
  missing genotypes as PLINK 1.9’s `--distance`
- new
  [`pairwise_dist()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_dist.md)
  computes genetic distances between individuals as ngsDist, e.g. for
  neighbour-joining trees
- [`pairwise_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_king.md)
  on a grouped `gen_tibble` computes kinship within each group (it used
  to ignore the groups)
- [`pairwise_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_king.md),
  [`pairwise_ibs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_ibs.md),
  [`pairwise_allele_sharing()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_allele_sharing.md),
  [`pairwise_dist()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_dist.md),
  [`indiv_inbreeding()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_inbreeding.md)
  and
  [`windows_indiv_roh()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_indiv_roh.md)
  are S3 generics, so that other packages can add methods
- new
  [`bootstrap_blocks()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/bootstrap_blocks.md),
  for developers: the blocks of the block bootstrap, so that other
  packages can resample the same blocks
- new
  [`group_labels()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/group_labels.md)
  and
  [`group_columns()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/group_columns.md),
  for developers: the labels and tidy columns of groups, so that other
  packages name groups as tidypopgen
- new
  [`gt_merge_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_merge_vcfs.md)
  and
  [`gt_concat_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_concat_vcfs.md)
  read several VCF files into a single `gen_tibble`, as `bcftools merge`
  and `bcftools concat`
- integer chromosomes (`chromosomes_as_int`) for datasets with many
  chromosomes; the original names of integer loci and chromosomes are
  kept in sidecar files
  ([`gt_lookup_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_lookup_loci.md),
  [`gt_restore_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_lookup_loci.md)
  and
  [`gt_lookup_chromosomes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_lookup_loci.md))
- phased genotypes (experimental): `gen_tibble(phased = TRUE)` reads
  phased VCF files;
  [`is_phased()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/is_phased.md)
  and
  [`show_haplotypes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/show_haplotypes.md)
  give the phase,
  [`gt_as_vcf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_vcf.md)
  writes it, and [`rbind()`](https://rdrr.io/r/base/cbind.html) keeps it
- new
  [`gt_simulate_bn()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_simulate_bn.md)
  simulates toy datasets (Balding-Nichols model)
- `qc_report_loci(hwe = FALSE)` gives the MAF and missingness of loci in
  a single pass
- [`gt_impute_simple()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_simple.md)
  works after removing loci (but not individuals)
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  reads *packedancestry* genotype files in the TGENO layout (one record
  per individual, as in recent releases of the AADR) as well as GENO;
  the layout is detected from the header of the file, whatever its
  extension (*.geno* or *.tgeno*)
- faster input and output: VCF, *.bed* and *packedancestry* (*.geno*)
  files are read in parallel (`n_cores`), *.ped* files are read faster,
  and *.gt* files are saved twice as fast
- faster
  [`pairwise_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_king.md)
  (up to 1.8 times on CPUs with AVX2),
  [`pairwise_ibs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_ibs.md)
  and
  [`pairwise_allele_sharing()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_allele_sharing.md),
  and much faster
  [`indiv_inbreeding()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_inbreeding.md)
  and
  [`qc_report_indiv()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/qc_report_indiv.md)
  on grouped data
- faster
  [`select_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/select_loci.md),
  and faster
  [`gt_as_vcf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_vcf.md),
  [`gt_update_backingfile()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_update_backingfile.md)
  and
  [`gt_order_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_order_loci.md)
  with many chromosomes;
  [`gt_as_genlight()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_genlight.md)
  uses less memory
- [`indiv_inbreeding()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_inbreeding.md)
  on a grouped `gen_tibble` returns one value per individual, in the
  order of the rows (computed within each group); the list of one vector
  per group (`type = "list"`) is deprecated. It also works on the
  `genotypes` column, e.g. within
  [`mutate()`](https://dplyr.tidyverse.org/reference/mutate.html)
- [`indiv_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_het_obs.md),
  [`indiv_missingness()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_missingness.md)
  and
  [`indiv_ploidy()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_ploidy.md)
  have methods for grouped `gen_tibble`s (all individuals in one pass,
  in the order of the rows) and for tibbles that lost their class
- `loci_alt_freq(as_counts = TRUE)` on a grouped `gen_tibble` follows
  `type`: by default a tibble with the columns `n_alt` and `n_valid`;
  `type = "matrix"` gives the two matrices of before, now with loci and
  group names
- new article on large RAD-seq datasets; the big data article uses
  [`gt_merge_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_merge_vcfs.md)

### Bug fixes

- fix occasional “File ‘…bk’ already exists” errors from functions using
  temporary backing files (PCA, LD clumping, KING, IBS and allele
  sharing)
- [`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md),
  [`gt_pcadapt()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pcadapt.md)
  and the PCA functions: fix false “You can’t have missing values”
  errors (or hangs) after removing loci or individuals with missing
  genotypes
- `gt_pca(method = "random")` and
  [`gt_pca_autoSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_autoSVD.md):
  fix hangs or cryptic errors with a custom `fun_scaling` and missing
  genotypes, and use at most `n_cores` cores
- [`gt_pcadapt()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pcadapt.md):
  clear error for loci with the same genotype in every individual
  ([\#179](https://github.com/EvolEcolGroup/tidypopgen/issues/179))
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md):
  error on *.bed* files whose size does not match the *.bim* and *.fam*
  files, and on individual-major *.bed* files
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md):
  *packedancestry* files that are truncated, or whose header does not
  match the *.ind* and *.snp* files, give an error before the backing
  file is created, and EIGENSTRAT (text) *.geno* files a clear error
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  on *.ped* files: a third allele always flags the locus as
  multi-allelic
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  with the “cpp” parser: fix malformed VCF files read as wrong genotypes
  (now an error), missing chromosomes (now `NA`), and backing files left
  behind on errors
- [`gt_as_vcf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_vcf.md):
  fix loci with missing chromosomes (now written as “.”)
- [`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md):
  error on `exclude` values that are not indices of loci
- [`rbind()`](https://rdrr.io/r/base/cbind.html): fix grouped
  `gen_tibble`s, which now keep the grouping of the first one
- [`gt_add_sf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_add_sf.md):
  no “Adding missing grouping variables” message on grouped
  `gen_tibble`s
- [`loci_pi()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_pi.md)
  on a grouped `gen_tibble` with a single individual: fix the output,
  which was a plain vector whatever `type`

## tidypopgen 1.0.0

CRAN release: 2026-11-07

### New features and changes

- optimisations to work on whole genomes, both speed and memory
- new functions to compute site frequency spectra (SFS) for demographic
  inference:
  [`pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_sfs.md),[`pairwise_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_pop_sfs.md)
  and
  [`nwise_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/nwise_pop_sfs.md)
- native
  [`windows_indiv_roh()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_indiv_roh.md)
  matching the algorithm used by PLINK 1.9 (`--homozyg`); the old
  version, based on `detectRUNS`, is deprecated as
  [`gt_roh_window()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_roh_window.md)
- [`gt_roh_froh()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_roh_froh.md),
  [`gt_roh_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_roh_loci.md)
  and
  [`gt_roh_islands()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_roh_islands.md)
  summarise runs of homozygosity (F_ROH, loci in runs, and ROH islands)
- `jackknife_*` functions for genome-wide statistics with block
  jackknife standard errors
- [`pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_tajimas_d.md)
  and related functions handle missing genotypes as `pixy`, and work
  with polyploid and pseudohaploid data
- [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  method for the distance matrices of `pairwise_*` functions
- option to use integer loci names (`names_as_int`) for large datasets,
  when reading VCF and PLINK bed files
- polyploid support in
  [`indiv_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_het_obs.md),
  [`pop_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_het_obs.md),
  [`loci_pi()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_pi.md)
  and
  [`gt_as_genind()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_genind.md);
  clear errors where polyploids are not supported
- `pairwise_ibs(type = "adjusted_counts")` now returns PLINK’s allele
  count distance (`--distance flat-missing`)
- `pairwise_*` functions use imputed genotypes when set with
  [`gt_set_imputed()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_set_imputed.md),
  and use several cores by default
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  on ped files stores individual information in the same columns as for
  bed files (see
  [`?gen_tibble`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md))
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  copies the backing file of bigSNP objects (never modifying them), and
  works on read-only files
- `rbind(use_position = TRUE)` keeps the loci names of the reference,
  and needs much less memory; integer names are matched by position
- the `as_is` argument of [`rbind()`](https://rdrr.io/r/base/cbind.html)
  is deprecated (it was never implemented)
- [`cbind()`](https://rdrr.io/r/base/cbind.html) renames duplicated
  columns as
  [`dplyr::bind_cols()`](https://dplyr.tidyverse.org/reference/bind_cols.html);
  `id` and `genotypes` can not be added
- `distruct_colours` holds the 56 distinct distruct colours, recycled
  with a warning by
  [`scale_fill_distruct()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/scale_fill_distruct.md)
- [`gt_as_genlight()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_genlight.md)
  keeps alleles, chromosomes and positions, so that
  [`gt_from_genlight()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_from_genlight.md)
  can convert back
- classes are preserved by all dplyr verbs; grouped functions keep the
  order of factor levels, and work with several grouping variables and
  empty groups
- [`heatmap_add_dendro()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/heatmap_add_dendro.md)
  returns a `gtable`, which can be combined with patchwork
- [`augment_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/augment_loci.md)
  works on
  [`gt_pca_autoSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_autoSVD.md)
  results
- [`gt_admixture()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_admixture.md)
  uses ADMIXTURE on the PATH when conda is not installed
- faster “cpp” VCF parser, and
  [`select_loci_if()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/select_loci_if.md)
  no longer loads all the genotypes
- informative errors for invalid inputs to
  [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md),
  `show_loci<-`,
  [`gt_order_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_order_loci.md),
  [`gt_pcadapt()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pcadapt.md),
  [`gt_dapc()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_dapc.md),
  [`pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_fst.md)
  and others

### Bug fixes

- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md):
  fix backing file names (truncated at dots, or “.vcf.bk”), and backing
  files left behind on errors
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md):
  fix files with trailing blank lines, CRLF line endings or upper case
  extensions
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  on bed files keeps .fam IDs as text, and quantitative phenotypes as
  numbers
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  on VCF files: fix the ploidy of individuals missing on the first
  variant, partially missing genotypes, and genotypes above the ploidy
- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md):
  “0” and “.” are always missing alleles; fix the “vcfR” parser on
  indels and on missing genotypes on the second variant
- [`gt_load()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_load.md):
  fix the ploidies of gen_tibbles saved in the old bigSNP format
- [`gt_as_plink()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_plink.md):
  fix the .fam and .map information, missing alleles, and ped/raw files
  with numeric phenotypes, no population or pseudohaploids
- [`gt_as_vcf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_vcf.md)
  and
  [`gt_as_plink()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_plink.md):
  fix positions in scientific notation, and the date in the VCF header
- [`gt_admixture()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_admixture.md)
  and
  [`gt_snmf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_snmf.md):
  fix seeds with several runs, paths containing “geno”, and the order of
  loci in P matrices
- [`gt_snmf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_snmf.md):
  fix continued projects, and the order of cross-entropies
- [`gt_impute_xgboost()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_xgboost.md):
  fix unsorted loci;
  [`gt_impute_simple()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_simple.md):
  restore the BLAS option
- [`filter_high_relatedness()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/filter_high_relatedness.md):
  fix missing and strongly negative kinship coefficients
- [`snp_allele_sharing()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/snp_allele_sharing.md):
  fix blocks of different sizes;
  [`indiv_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_het_obs.md):
  fix the number of loci after
  [`select_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/select_loci.md)
- [`pop_global_stats()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_global_stats.md):
  fix loci where a population has no data;
  [`pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_tajimas_d.md):
  fix loci with no valid genotypes
- [`loci_alt_freq()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md)
  and
  [`loci_maf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md):
  fix polyploids and single individuals
- grouped `loci_*` functions and `qc_report_*`: fix factor, numeric,
  non-contiguous and empty groups, and p-values above 1
- [`loci_transitions()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_transitions.md)
  and
  [`loci_transversions()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_transversions.md):
  fix misclassified substitutions
- `windows_*` functions: fix the last loci of chromosomes;
  [`windows_pairwise_pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_pairwise_pop_fst.md)
  and
  [`windows_nwise_pop_pbs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_nwise_pop_pbs.md)
  ignoring `method`
- [`gt_roh_window()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_roh_window.md):
  fix homozygotes for the alternate allele with `heterozygosity = TRUE`
- [`gt_dapc()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_dapc.md)
  and
  [`gt_cluster_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_cluster_pca.md):
  fix the default number of components, the variance retained, and the
  choice of k
- [`gt_pca_autoSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_autoSVD.md):
  fix unsorted loci;
  [`augment()`](https://generics.r-lib.org/reference/augment.html) of
  `gt_pca` and `gt_dapc`: fix single components and integer ids
- [`rbind()`](https://rdrr.io/r/base/cbind.html): fix ploidies after
  filtering, and missing `allele_ref`;
  [`rbind_dry_run()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/rbind_dry_run.md):
  fix paths to .bim files
- dplyr verbs on grouped gen_tibbles: fix
  [`select()`](https://dplyr.tidyverse.org/reference/select.html),
  [`rename()`](https://dplyr.tidyverse.org/reference/rename.html),
  [`relocate()`](https://dplyr.tidyverse.org/reference/relocate.html),
  `[`,
  [`ungroup()`](https://dplyr.tidyverse.org/reference/group_by.html),
  [`group_by()`](https://dplyr.tidyverse.org/reference/group_by.html)
  and [`mutate()`](https://dplyr.tidyverse.org/reference/mutate.html)
- [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  of `q_matrix` and `gt_admix`: fix the sorting options, numeric and
  unused groups, and `type = "cv"`; ordering in other
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)s
- [`gt_admix_reorder_q()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_admix_reorder_q.md):
  fix K = 1
- [`heatmap_add_dendro()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/heatmap_add_dendro.md):
  fix ties and older ggplot2;
  [`heatmap_pairwise()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/heatmap_pairwise.md):
  fix factor ids
- fix chromosome names being renumbered in lexicographic order
- [`gt_pseudohaploid()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pseudohaploid.md):
  fix other individuals of the backing file, and error on data that are
  not diploid
- [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`augment()`](https://generics.r-lib.org/reference/augment.html) of
  `q_matrix`: fix ignoring individual ids
- [`gt_as_genind()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_genind.md):
  fix loci names with “.”;
  [`gt_from_genlight()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_from_genlight.md):
  fix objects without `pop`;
  [`gt_as_hierfstat()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_hierfstat.md):
  fix numeric labels
- [`gt_update_backingfile()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_update_backingfile.md):
  fix numbers of loci that are multiples of `chunk_size`; fix printing
  gen_tibbles with no loci
- fix documentation and error messages of several functions

## tidypopgen 0.4.4

CRAN release: 2026-05-19

- fix seed argument of
  [`gt_admixture()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_admixture.md)
- implement our own upset plot function to avoid dependency on `UpSetR`
  package, which is no longer maintained
- fix reading of VCFs when genotype separator symbol is present in the
  sample information
- fix `loci_` functions output when calculating across groups for a
  single loci
- fix
  [`gt_update_backingfile()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_update_backingfile.md)
  to preserve imputation metadata when backing files are updated
- add validation in
  [`gt_impute_simple()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_simple.md)
  to detect and report SNP dimension mismatches caused by excluded SNPs
- add `outdir` argument in
  [`gt_admixture()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_admixture.md)
  to store partial outputs for large jobs
- fix
  [`gt_admixture()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_admixture.md)
  output file names when n_runs \> 1

## tidypopgen 0.4.3

CRAN release: 2026-01-23

- fix occasional test failure when temporary file names contained
  certain patterns

## tidypopgen 0.4.2

CRAN release: 2026-01-22

- allow least squares projection of multiple components at once in
  `gt_project_pca()`

## tidypopgen 0.4.1

CRAN release: 2025-12-20

- duplicate-distance checks removed in
  [`is_loci_table_ordered()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/is_loci_table_ordered.md)
- make `qc_report_*` functions work with pseudohaploids

## tidypopgen 0.4.0

CRAN release: 2025-10-24

- store chromosomes as factors, and remove redundant column storing
  chromosome as integer

## tidypopgen 0.3.3

- only use the FBM backend (rather than a complete bigsnpr object)
- fix a few minor bugs

## tidypopgen 0.3.2

CRAN release: 2025-08-27

- tidy up for CRAN submission

## tidypopgen 0.3.0

- add
  [`gt_pseudohaploid()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pseudohaploid.md)
  and adapt appropriate functions to work with pseudohaploids

## tidypopgen 0.2.0

- Lots of optimisations to speed up processing of large datasets.
- Added an `sf` backend to `tidypopgen` for spatial data.
- Windowed statistics.

## tidypopgen 0.1.0

- Initial public version of `tidypopgen` released on r-universe.
