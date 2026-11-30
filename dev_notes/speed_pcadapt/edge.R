# Edge cases of gt_pcadapt(), run with one library; the results (or error
# messages) are saved for compare_edge.R.
#   Rscript edge.R <lib> <out.rds>
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(tidypopgen, lib.loc = args[1]))
suppressPackageStartupMessages(library(dplyr))
RhpcBLASctl::blas_set_num_threads(2)
tmp <- file.path(Sys.getenv("TMPDIR"), paste0("edge_", Sys.getpid()))
dir.create(tmp)
run <- function(expr) {
  tryCatch({
    r <- suppressWarnings(suppressMessages(expr))
    list(score = r$score, lp = stats::predict(r),
         lam = environment(attr(r, "transfo"))$lamGC, class = class(r),
         attrs = sort(names(attributes(r))))
  }, error = function(e) list(error = conditionMessage(e)))
}
out <- list()
# lobsters (missing genotypes), as in the examples
bed_file <- system.file("extdata", "lobster", "lobster.bed", package = "tidypopgen")
lob <- gen_tibble(bed_file, backingfile = file.path(tmp, "lob"), quiet = TRUE)
lob <- lob %>% select_loci_if(loci_maf(genotypes) > 0)
lob_pca <- gt_pca(lob, n_cores = 1)
out$lob_k2 <- run(gt_pcadapt(lob, lob_pca, k = 2, n_cores = 1))
out$lob_k2_nc2 <- run(gt_pcadapt(lob, lob_pca, k = 2, n_cores = 2))
out$lob_k1 <- run(gt_pcadapt(lob, lob_pca, k = 1, n_cores = 1))
out$lob_k10 <- run(gt_pcadapt(lob, lob_pca, k = 10, n_cores = 2))
out$lob_mm0 <- run(gt_pcadapt(lob, lob_pca, k = 3, max_missing = 0))
out$lob_mm02 <- run(gt_pcadapt(lob, lob_pca, k = 3, max_missing = 0.02))
out$lob_mm1 <- run(gt_pcadapt(lob, lob_pca, k = 3, max_missing = 1))
# grouped
lob_g <- lob %>% group_by(population)
out$lob_grouped <- run(gt_pcadapt(lob_g, lob_pca, k = 2))
# individuals filtered and reordered, loci filtered and reordered
lob_sub <- lob[c(100:50, 1:20), ] %>% select_loci(c(60:1, 61:count_loci(lob))) %>%
  select_loci_if(loci_maf(genotypes) > 0.02)
sub_pca <- gt_pca(lob_sub, k = 4, n_cores = 1)
out$lob_sub <- run(gt_pcadapt(lob_sub, sub_pca, k = 4))
# a single locus (k = 1 and 2) and two loci
one <- lob %>% select_loci(1)
out$one_k1 <- run(gt_pcadapt(one, lob_pca, k = 1))
out$one_k2 <- run(gt_pcadapt(one, lob_pca, k = 2))
# imputed genotypes, with a PCA of the imputed genotypes (and of missing)
lob_imp <- gt_impute_simple(lob, method = "mode")
gt_set_imputed(lob_imp, set = TRUE)
imp_pca <- gt_pca(lob_imp, n_cores = 1)
gt_set_imputed(lob_imp, set = FALSE)
out$imp <- run(gt_pcadapt(lob_imp, imp_pca, k = 3))
out$imp_missing_pca <- run(gt_pcadapt(lob_imp, lob_pca, k = 3))
# example-missing (bigsnpr), imputed, and a locus heterozygous everywhere
bed2 <- system.file("extdata", "example-missing.bed", package = "bigsnpr")
mg <- gen_tibble(bed2, backingfile = file.path(tmp, "mg"), quiet = TRUE)
mg_pca <- gt_pca(mg, k = 5, n_cores = 1)
out$mg_k5 <- run(gt_pcadapt(mg, mg_pca, k = 5))
geno <- show_genotypes(mg)
geno[, 3] <- ifelse(is.na(geno[, 3]), NA, 1)
het <- gen_tibble(geno, indiv_meta = mg %>% select(id, population),
                  loci = show_loci(mg) %>% select(-big_index),
                  backingfile = file.path(tmp, "het"), quiet = TRUE)
out$het_k3 <- run(gt_pcadapt(het, mg_pca, k = 3))
out$het_k1 <- run(gt_pcadapt(het, mg_pca, k = 1))
# pseudohaploid individuals (genotypes 0 or 2, ploidy 1)
set.seed(3)
sim <- gt_simulate_bn(n_indiv = c(15, 15, 15), n_loci = 300, fst = 0.2)
sim <- select_loci_if(sim, loci_maf(genotypes) > 0.05)
gs <- show_genotypes(sim)
ph <- 1:12
gs[ph, ] <- ifelse(gs[ph, ] == 1, 2, gs[ph, ])
gs[sample(length(gs), 500)] <- NA
pseudo <- gen_tibble(gs, indiv_meta = sim %>% select(id, population),
                     loci = show_loci(sim) %>% select(-big_index),
                     backingfile = file.path(tmp, "pseudo"), quiet = TRUE)
pseudo <- gt_pseudohaploid(pseudo)
cat("ploidy:", table(indiv_ploidy(pseudo)), "\n")
ps_pca <- tryCatch(gt_pca(pseudo, k = 4, n_cores = 1), error = function(e) NULL)
out$pseudo <- if (is.null(ps_pca)) list(error = "no pca") else run(gt_pcadapt(pseudo, ps_pca, k = 3))
# tetraploid dosages (0-4)
gt4 <- matrix(sample(0:4, 45 * 200, replace = TRUE), 45, 200)
gt4[sample(length(gt4), 300)] <- NA
tet <- gen_tibble(gt4, indiv_meta = sim %>% select(id, population),
                  loci = show_loci(sim)[1:200, ] %>% select(-big_index),
                  ploidy = 4, backingfile = file.path(tmp, "tet"), quiet = TRUE)
if (is.null(ps_pca)) ps_pca <- gt_pca(pseudo, k = 4)
out$tet <- run(gt_pcadapt(tet, ps_pca, k = 3))
saveRDS(out, args[2])
unlink(tmp, recursive = TRUE)
cat("cases:", length(out), "\n")
