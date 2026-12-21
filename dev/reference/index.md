# Package index

## `gen_tibble`

Functions for creating, saving, and loading `gen_tibble` objects.

- [`gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gen_tibble.md)
  :

  Constructor for a `gen_tibble`

- [`is_phased()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/is_phased.md)
  :

  Test whether a `gen_tibble` contains phased genotypes

- [`code_phased`](https://evolecolgroup.github.io/tidypopgen/dev/reference/phased_encoding.md)
  [`phased_bytes`](https://evolecolgroup.github.io/tidypopgen/dev/reference/phased_encoding.md)
  :

  Encoding of phased genotypes in a `gen_tibble`

- [`gt_save()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_save.md)
  : Save a gen_tibble

- [`gt_load()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_load.md)
  : Load a gen_tibble

- [`gt_get_file_names()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_get_file_names.md)
  :

  Get the names of files storing the genotypes of a `gen_tibble`

- [`gt_order_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_order_loci.md)
  : Order the loci table of a gen_tibble

- [`gt_update_backingfile()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_update_backingfile.md)
  : Update the backing matrix

- [`gt_lookup_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_lookup_loci.md)
  [`gt_lookup_chromosomes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_lookup_loci.md)
  [`gt_restore_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_lookup_loci.md)
  : Look up the original names of loci and chromosomes stored as
  integers

- [`gt_add_sf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_add_sf.md)
  :

  Add an simple feature geometry to a `gen_tibble`

- [`gt_pseudohaploid()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pseudohaploid.md)
  :

  Set the ploidy of a `gen_tibble` to include pseudohaploids

- [`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)
  [`gt_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)
  [`loci_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)
  : Types of chromosomes: autosomes, sex chromosomes and mtDNA

- [`gt_assign_sex()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_assign_sex.md)
  : Assign genetic sex to individuals from their sex chromosomes

- [`gt_fix_sex_genotypes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_fix_sex_genotypes.md)
  : Set sporadic incoherent sex-chromosome and mtDNA genotypes to
  missing

## Show

Functions to view loci and genotype information stored in a
`gen_tibble`.

- [`show_genotypes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/show_genotypes.md)
  :

  Show the genotypes of a `gen_tibble`

- [`show_haplotypes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/show_haplotypes.md)
  :

  Show the haplotypes of a phased `gen_tibble`

- [`show_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/show_loci.md)
  [`` `show_loci<-`() ``](https://evolecolgroup.github.io/tidypopgen/dev/reference/show_loci.md)
  :

  Show the loci information of a `gen_tibble`

- [`show_ploidy()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/show_ploidy.md)
  :

  Show the ploidy information of a `gen_tibble`

- [`count_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/count_loci.md)
  :

  Count the number of loci in a `gen_tibble`

- [`augment_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/augment_loci.md)
  : Augment the loci table with information from a analysis object

- [`is_loci_table_ordered()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/is_loci_table_ordered.md)
  : Test if the loci table is ordered

- [`find_duplicated_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/find_duplicated_loci.md)
  : Find duplicates in the loci table

## Selecting loci

Functions to select loci from a `gen_tibble`, either based on loci
information, or genotype information.

- [`select_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/select_loci.md)
  :

  The `select` verb for `loci`

- [`select_loci_if()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/select_loci_if.md)
  :

  The `select_if` verb for `loci`

## Imputing

Functions for imputing missing data in a `gen_tibble`.

- [`gt_impute_simple()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_simple.md)
  : Simple imputation based on allele frequencies

- [`gt_impute_xgboost()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_impute_xgboost.md)
  : Imputation based XGBoost

- [`gt_has_imputed()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_has_imputed.md)
  :

  Checks if a `gen_tibble` has been imputed

- [`gt_uses_imputed()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_uses_imputed.md)
  :

  Checks if a `gen_tibble` uses imputed data

- [`gt_set_imputed()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_set_imputed.md)
  :

  Sets a `gen_tibble` to use imputed data

## Merging

Functions for merging `gen_tibble` objects.

- [`gt_merge_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_merge_vcfs.md)
  :

  Merge several VCF files into a `gen_tibble`

- [`gt_concat_vcfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_concat_vcfs.md)
  :

  Concatenate VCF files of the same samples into a `gen_tibble`

- [`rbind_dry_run()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/rbind_dry_run.md)
  : Generate a report of what would happen to each SNP in a merge

- [`rbind(`*`<gen_tbl>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/rbind.gen_tbl.md)
  : Combine two gen_tibbles

- [`summary(`*`<rbind_report>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/summary_rbind_dry_run.md)
  : Print a summary of a merge report

- [`cbind(`*`<gen_tbl>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/cbind.gen_tbl.md)
  [`cbind(`*`<grouped_gen_tbl>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/cbind.gen_tbl.md)
  : Combine a gen_tibble to a data.frame or tibble by column

## Exporting

Functions for exporting a `gen_tibble` to another format.

- [`gt_as_genind()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_genind.md)
  :

  Convert a `gen_tibble` to a `genind` object from `adegenet`

- [`gt_as_genlight()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_genlight.md)
  :

  Convert a `gen_tibble` to a `genlight` object from `adegenet`

- [`gt_as_geno_lea()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_geno_lea.md)
  :

  Convert a `gentibble` to a .geno file for sNMF from the LEA package

- [`gt_as_hierfstat()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_hierfstat.md)
  :

  Convert a `gen_tibble` to a data.frame compatible with `hierfstat`

- [`gt_as_plink()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_plink.md)
  :

  Export a `gen_tibble` object to PLINK bed format

- [`gt_as_vcf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_as_vcf.md)
  :

  Convert a `gen_tibble` to a VCF

## Importing

Functions for importing another format into a `gen_tibble`.

- [`gt_from_genlight()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_from_genlight.md)
  :

  Convert a `genlight` object from adegenet to a `gen_tibble`

## Quality control

Functions reporting summary statistics for a `gen_tibble`.

- [`qc_report_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/qc_report_loci.md)
  : Create a Quality Control report for loci

- [`qc_report_indiv()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/qc_report_indiv.md)
  : Create a Quality Control report for individuals

- [`autoplot(`*`<qc_report_loci>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/autoplot.qc_report_loci.md)
  :

  Autoplots for `qc_report_loci` objects

- [`autoplot(`*`<qc_report_indiv>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/autoplot.qc_report_indiv.md)
  :

  Autoplots for `qc_report_indiv` objects

- [`filter_high_relatedness()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/filter_high_relatedness.md)
  : Filter individuals based on a relationship threshold

- [`upset_plot()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/upset_plot.md)
  : Draw an UpSet plot from a data frame of logical columns

## Loci

Functions operating across loci.

- [`gt_set_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)
  [`gt_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)
  [`loci_chromosome_types()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_chromosome_types.md)
  : Types of chromosomes: autosomes, sex chromosomes and mtDNA

- [`loci_alt_freq()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md)
  [`loci_maf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_alt_freq.md)
  : Estimate allele frequencies at each locus

- [`loci_chromosomes()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_chromosomes.md)
  :

  Get the chromosomes of loci in a `gen_tibble`

- [`loci_hwe()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_hwe.md)
  : Test Hardy-Weinberg equilibrium at each locus

- [`loci_ld_clump()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_clump.md)
  : Clump loci based on a Linkage Disequilibrium threshold

- [`loci_ld_prune()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_ld_prune.md)
  : Prune loci based on a Linkage Disequilibrium threshold, as PLINK

- [`loci_missingness()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_missingness.md)
  : Estimate missingness at each locus

- [`loci_names()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_names.md)
  :

  Get the names of loci in a `gen_tibble`

- [`loci_pi()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_pi.md)
  : Estimate nucleotide diversity (pi) at each locus

- [`loci_transitions()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_transitions.md)
  : Find transitions

- [`loci_transversions()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/loci_transversions.md)
  : Find transversions

## Individual

Functions operating across individuals.

- [`indiv_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_het_obs.md)
  : Estimate individual observed heterozygosity
- [`indiv_inbreeding()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_inbreeding.md)
  : Individual inbreeding coefficient
- [`indiv_missingness()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_missingness.md)
  : Estimate individual missingness
- [`indiv_ploidy()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_ploidy.md)
  : Return individual ploidy
- [`indiv_sex_check()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/indiv_sex_check.md)
  : Check the sex of individuals from their sex chromosomes

## Population

Functions operating on a `gen_tibble` grouped by population.

- [`pop_fis()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_fis.md)
  : Compute population specific FIS
- [`pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_fst.md)
  : Compute population specific Fst
- [`pop_global_stats()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_global_stats.md)
  : Compute basic population global statistics
- [`pop_het_exp()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_het_exp.md)
  [`pop_gene_div()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_het_exp.md)
  : Compute the population expected heterozygosity
- [`pop_het_obs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_het_obs.md)
  : Compute the population observed heterozygosity
- [`pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_sfs.md)
  : Compute the site frequency spectrum of each population
- [`pop_sfs_preview()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_sfs_preview.md)
  : Preview the projections of the site frequency spectrum
- [`pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_tajimas_d.md)
  : Estimate Tajima's D for the whole genome

## Pairwise

Functions comparing individuals or populations.

- [`pairwise_allele_sharing()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_allele_sharing.md)
  :

  Compute the Pairwise Allele Sharing Matrix for a `gen_tibble` object

- [`pairwise_dist()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_dist.md)
  :

  Compute the Genetic Distances between individuals of a `gen_tibble`
  object

- [`pairwise_grm()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_grm.md)
  :

  Compute the Genomic Relationship Matrix for a `gen_tibble` object

- [`pairwise_ibs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_ibs.md)
  :

  Compute the Identity by State Matrix for a `gen_tibble` object

- [`pairwise_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_king.md)
  :

  Compute the KING-robust Matrix for a `gen_tibble` object

- [`pairwise_pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_pop_fst.md)
  : Compute pairwise population Fst

- [`pairwise_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_pop_sfs.md)
  : Compute the joint site frequency spectrum of each pair of
  populations

- [`nwise_pop_pbs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/nwise_pop_pbs.md)
  : Compute the Population Branch Statistics for each combination of
  populations

- [`nwise_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/nwise_pop_sfs.md)
  : Compute the joint site frequency spectrum of all populations

- [`autoplot(`*`<pairwise_matrix>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/autoplot_pairwise.md)
  [`autoplot(`*`<pairwise_tbl>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/autoplot_pairwise.md)
  : Autoplot for pairwise distance matrices

- [`heatmap_pairwise()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/heatmap_pairwise.md)
  : Pairwise distance heatmap

- [`heatmap_add_dendro()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/heatmap_add_dendro.md)
  : Add dendrograms to a heatmap of pairwise distances

## Site frequency spectrum

Functions to compute site frequency spectra, with missing data handled
as in easySFS.

- [`pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_sfs.md)
  : Compute the site frequency spectrum of each population
- [`pop_sfs_preview()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pop_sfs_preview.md)
  : Preview the projections of the site frequency spectrum
- [`pairwise_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/pairwise_pop_sfs.md)
  : Compute the joint site frequency spectrum of each pair of
  populations
- [`nwise_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/nwise_pop_sfs.md)
  : Compute the joint site frequency spectrum of all populations
- [`tidy(`*`<sfs>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidy.sfs.md)
  : Tidy a site frequency spectrum
- [`write_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/write_sfs.md)
  : Write site frequency spectra for dadi or fastsimcoal2
- [`autoplot(`*`<sfs>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/autoplot_sfs.md)
  [`autoplot(`*`<pop_sfs_tbl>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/autoplot_sfs.md)
  [`autoplot(`*`<pairwise_sfs_tbl>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/autoplot_sfs.md)
  [`autoplot(`*`<sfs_preview_tbl>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/autoplot_sfs.md)
  : Plot site frequency spectra
- [`bootstrap_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/bootstrap_sfs.md)
  [`bootstrap_pairwise_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/bootstrap_sfs.md)
  [`bootstrap_nwise_pop_sfs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/bootstrap_sfs.md)
  : Block bootstrap of site frequency spectra

## Windows

Functions to compute statistics in sliding windows across loci.

- [`windows_indiv_roh()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_indiv_roh.md)
  : Detect runs of homozygosity using a sliding-window
- [`windows_nwise_pop_pbs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_nwise_pop_pbs.md)
  : Compute the Population Branch Statistics over a sliding window
- [`windows_pairwise_pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_pairwise_pop_fst.md)
  : Compute pairwise Fst for a sliding window
- [`windows_pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_pop_tajimas_d.md)
  : Compute Tajima's D for a sliding window
- [`windows_stats_generic()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_stats_generic.md)
  : Estimate window statistics from per locus estimates

## Runs of homozygosity

Functions to find and summarise runs of homozygosity.

- [`windows_indiv_roh()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/windows_indiv_roh.md)
  : Detect runs of homozygosity using a sliding-window

- [`gt_roh_froh()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_roh_froh.md)
  : Inbreeding from runs of homozygosity (F_ROH)

- [`gt_roh_loci()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_roh_loci.md)
  : The loci in runs of homozygosity

- [`gt_roh_islands()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_roh_islands.md)
  : Islands of runs of homozygosity

- [`autoplot(`*`<indiv_roh>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/autoplot.indiv_roh.md)
  :

  Autoplots for `indiv_roh` objects

- [`as_detectRUNS()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/as_detectRUNS.md)
  :

  Convert runs of homozygosity to the format of `detectRUNS`

## Jackknife

Functions to compute genome-wide statistics with block jackknife
standard errors.

- [`jackknife_nwise_pop_pbs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/jackknife_nwise_pop_pbs.md)
  : Compute the Population Branch Statistics with block jackknife
  standard errors
- [`jackknife_pairwise_pop_fst()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/jackknife_pairwise_pop_fst.md)
  : Compute pairwise Fst with block jackknife standard errors
- [`jackknife_pop_tajimas_d()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/jackknife_pop_tajimas_d.md)
  : Compute Tajima's D with block jackknife standard errors
- [`jackknife_stats_generic()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/jackknife_stats_generic.md)
  : Estimate a block jackknife standard error from per locus estimates

## PCA

Functions for performing Principal Component Analysis.

- [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  :

  Principal Component Analysis for `gen_tibble` objects

- [`gt_pca_autoSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_autoSVD.md)
  :

  PCA controlling for LD for `gen_tibble` objects

- [`gt_pca_partialSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_partialSVD.md)
  **\[deprecated\]** :

  PCA for `gen_tibble` objects by partial SVD

- [`gt_pca_randomSVD()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca_randomSVD.md)
  **\[deprecated\]** :

  PCA for `gen_tibble` objects by randomized partial SVD

- [`predict(`*`<gt_pca>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/predict_gt_pca.md)
  : Predict scores of a PCA

- [`tidy(`*`<gt_pca>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidy_gt_pca.md)
  :

  Tidy a `gt_pca` object

- [`augment(`*`<gt_pca>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/augment_gt_pca.md)
  : Augment data with information from a gt_pca object

- [`augment_loci(`*`<gt_pca>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/augment_loci_gt_pca.md)
  : Augment the loci table with information from a gt_pca object

- [`autoplot(`*`<gt_pca>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/autoplot_gt_pca.md)
  :

  Autoplots for `gt_pca` objects

## DAPC

Functions for performing Discriminant Analysis of Principal Components.

- [`gt_dapc()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_dapc.md)
  : Discriminant Analysis of Principal Components for gen_tibble

- [`gt_cluster_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_cluster_pca.md)
  : Run K-clustering on principal components

- [`gt_cluster_pca_best_k()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_cluster_pca_best_k.md)
  : Find the best number of clusters based on principal components

- [`tidy(`*`<gt_dapc>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidy.gt_dapc.md)
  :

  Tidy a `gt_dapc` object

- [`augment(`*`<gt_dapc>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/augment.gt_dapc.md)
  : Augment data with information from a gt_dapc object

- [`autoplot(`*`<gt_dapc>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/autoplot_gt_dapc.md)
  :

  Autoplots for `gt_dapc` objects

- [`autoplot(`*`<gt_cluster_pca>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/autoplot_gt_cluster_pca.md)
  :

  Autoplots for `gt_cluster_pca` objects

## K-clustering and ADMXITURE

Functions for creating, tidying, and visualising `gt_admix` and
`q_matrix` objects.

- [`gt_admixture()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_admixture.md)
  : Run ADMIXTURE from R

- [`gt_snmf()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_snmf.md)
  : Run SNMF from R in tidypopgen

- [`autoplot(`*`<gt_admix>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/autoplot_gt_admix.md)
  :

  Autoplots for `gt_admix` objects

- [`summary(`*`<gt_admix>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/summary.gt_admix.md)
  : Summary method for gt_admix objects

- [`c(`*`<gt_admix>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/c.gt_admix.md)
  : Combine method for gt_admix objects

- [`gt_admix_reorder_q()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_admix_reorder_q.md)
  : Reorder the q matrices based on the grouping variable

- [`q_matrix()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/q_matrix.md)
  :

  Convert a standard matrix to a `q_matrix` object

- [`read_q_files()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/read_q_files.md)
  :

  Read and structure .Q files or existing matrices as `q_matrix` or
  `gt_admix` objects.

- [`get_q_matrix()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/get_q_matrix.md)
  :

  Return a single Q matrix from a `gt_admix` object

- [`get_p_matrix()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/get_p_matrix.md)
  :

  Return a single P matrix from a `gt_admix` object

- [`tidy(`*`<q_matrix>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidy.q_matrix.md)
  : Tidy a Q matrix

- [`augment(`*`<q_matrix>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/augment_q_matrix.md)
  : Augment data with information from a q_matrix object

- [`autoplot(`*`<q_matrix>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/autoplot_q_matrix.md)
  :

  Autoplots for `q_matrix` objects

- [`distruct_colours`](https://evolecolgroup.github.io/tidypopgen/dev/reference/distruct_colours.md)
  : Distruct colours

- [`scale_fill_distruct()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/scale_fill_distruct.md)
  : Scale constructor using the distruct colours

- [`theme_distruct()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/theme_distruct.md)
  : A theme to match the output of distruct

## Other analyses (e.g. ADMIXTOOLS2, pcadapt)

Functions for other analyses within `R`.

- [`gt_extract_f2()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_extract_f2.md)
  : Compute and store blocked f2 statistics for ADMIXTOOLS 2

- [`gt_pcadapt()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pcadapt.md)
  :

  pcadapt analysis on a `gen_tibble` object

- [`autoplot(`*`<gt_pcadapt>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/autoplot_gt_pcadapt.md)
  :

  Autoplots for `gt_pcadapt` objects

## Example data

Functions for loading an example `gen_tibble`, or simulating a toy one.

- [`load_example_gt()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/load_example_gt.md)
  : Load example gen_tibble
- [`gt_simulate_bn()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_simulate_bn.md)
  : Simulate a toy dataset of unlinked loci

## tidyverse methods

Methods for tidyverse verbs for `gen_tibble` objects

- [`arrange(`*`<gen_tbl>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/arrange.gen_tbl.md)
  :

  An arrange method for `gen_tibble` objects

- [`arrange(`*`<grouped_gen_tbl>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/arrange.grouped_gen_tbl.md)
  :

  An arrange method for grouped `gen_tibble` objects

- [`filter(`*`<gen_tbl>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/filter.gen_tbl.md)
  : Tidyverse methods for gt objects

- [`filter(`*`<grouped_gen_tbl>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/filter.grouped_gen_tbl.md)
  :

  A filter method for grouped `gen_tibble` objects

- [`mutate(`*`<gen_tbl>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/mutate.gen_tbl.md)
  :

  A mutate method for `gen_tibble` objects

- [`mutate(`*`<grouped_gen_tbl>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/mutate.grouped_gen_tbl.md)
  :

  A mutate method for grouped `gen_tibble` objects

- [`` `$<-`( ``*`<gen_tbl>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/cash-set-.gen_tbl.md)
  :

  A \$ method for `gen_tibble` objects

- [`vec_math(`*`<vctrs_bigSNP>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/vec_math.vctrs_bigSNP.md)
  : Mathematical predicates for vctrs_bigSNP vectors

## Cores and threads

How many cores the functions use (argument `n_cores`).

- [`tidypopgen_cores()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidypopgen_cores.md)
  : Number of cores used by tidypopgen

## `matrix_int_names`

Matrix class to store names as integers for big data, and associated
functions

- [`as.data.frame(`*`<matrix_int_names>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/as.data.frame.matrix_int_names.md)
  : Coercion method to data.frame for matrix_int_names
- [`col_names()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/col_names.md)
  [`` `col_names<-`() ``](https://evolecolgroup.github.io/tidypopgen/dev/reference/col_names.md)
  : Get or set column names for matrix_int_names
- [`matrix_int_names()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/matrix_int_names.md)
  : Matrix with integer row/column names class
- [`print(`*`<matrix_int_names>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/print.matrix_int_names.md)
  : Print method for matrix_int_names
- [`row_names()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/row_names.md)
  [`` `row_names<-`() ``](https://evolecolgroup.github.io/tidypopgen/dev/reference/row_names.md)
  : Get or set row names for matrix_int_names
- [`` `[`( ``*`<matrix_int_names>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/subset.md)
  [`` `[<-`( ``*`<matrix_int_names>`*`)`](https://evolecolgroup.github.io/tidypopgen/dev/reference/subset.md)
  : Subsetting method for matrix_int_names

## `bigSNP`

Mostly for developers: Functions for operating directly on `bigSNP`
objects.

- [`snp_allele_sharing()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/snp_allele_sharing.md)
  : Compute the Pairwise Allele Sharing Matrix for a bigSNP object
- [`snp_ibs()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/snp_ibs.md)
  : Compute the Identity by State Matrix for a bigSNP object
- [`snp_king()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/snp_king.md)
  : Compute the KING-robust Matrix for a bigSNP object
