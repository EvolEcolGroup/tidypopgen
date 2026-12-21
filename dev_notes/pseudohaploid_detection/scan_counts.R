# Heterozygote and missing counts per individual of the AADR v62 (1240k),
# on the first 1k, 10k, 100k autosomal loci and on all of them
suppressPackageStartupMessages(library(tidypopgen, lib.loc = Sys.getenv("TPG_LIB")))
tidypopgen_cores(8)
out_dir <- Sys.getenv("OUT_DIR")
x <- gt_load(Sys.getenv("AADR_GT"))
cat("ploidy label:", show_ploidy(x), " n indiv:", nrow(x), " n loci:", count_loci(x), "\n")
auto <- tidypopgen:::.gt_autosomes_only(x)
n_auto <- count_loci(auto)
cat("autosomal loci:", n_auto, "\n")
res <- tibble::tibble(id = x$id, population = x$population)
for (k in c(1000, 10000, 100000, n_auto)) {
  lab <- if (k == n_auto) "all" else format(k, scientific = FALSE)
  sub <- if (k == n_auto) auto else
    select_loci(auto, .sel_arg = dplyr::all_of(seq_len(k)))
  t0 <- proc.time()[["elapsed"]]
  cnt <- indiv_het_obs(dplyr::ungroup(sub), as_counts = TRUE, n_cores = 8)
  cat(lab, "loci: indiv_het_obs", round(proc.time()[["elapsed"]] - t0, 2), "s\n")
  res[[paste0("het_", lab)]] <- cnt[, 1]
  res[[paste0("gen_", lab)]] <- k - cnt[, 2]
}
saveRDS(res, file.path(out_dir, "aadr_v62_counts.rds"))
cat("saved\n")
