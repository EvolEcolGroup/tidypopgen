# Compare the pseudohaploid calls from the first k loci with the AADR labels
res <- readRDS(file.path(Sys.getenv("OUT_DIR"), "aadr_v62_counts.rds"))
anno <- data.table::fread(Sys.getenv("AADR_ANNO"), select = c(1, 21), sep = "\t",
                          quote = "", col.names = c("id", "data_type"))
res <- dplyr::left_join(res, anno, by = "id")
res$suffix <- sub(".*\\.", "", res$id)
res$truth <- dplyr::case_when(res$suffix == "DG" ~ "diploid",
                              res$suffix == "REF" ~ "reference",
                              TRUE ~ "pseudohaploid")
cat("unmatched ids:", sum(is.na(res$data_type)), "\n")
print(table(res$truth))
# the current rule: ploidy 1 if no het among the genotyped loci of the
# first k; individuals with no genotype among them stay diploid (NaN)
for (lab in c("1000", "10000", "100000", "all")) {
  het <- res[[paste0("het_", lab)]]
  gen <- res[[paste0("gen_", lab)]]
  call <- ifelse(gen == 0, "diploid(no data)",
                 ifelse(het == 0, "pseudohaploid", "diploid"))
  cat("\n=== first", lab, "loci: call vs truth\n")
  print(table(truth = res$truth, call = call))
}
ph <- res[res$truth == "pseudohaploid", ]
cat("\npseudohaploid truth: genotyped loci among the first 10k\n")
print(quantile(ph$gen_10000, c(0, .01, .05, .1, .25, .5)))
cat("pseudohaploid truth, het counts over all loci:\n")
print(table(cut(ph$het_all, c(-1, 0, 1, 2, 5, 10, 100, 1000, Inf))))
cat("pseudohaploid truth with het_all > 0: het rate quantiles\n")
r <- ph$het_all / ph$gen_all
print(summary(r[ph$het_all > 0]))
print(head(ph[order(-ph$het_all), c("id", "data_type", "het_all", "gen_all")], 25),
      width = 200)
dg <- res[res$truth == "diploid", ]
cat("\ndiploid truth: het rate over all loci\n")
print(summary(dg$het_all / dg$gen_all))
print(head(dg[order(dg$het_all / dg$gen_all), c("id", "data_type", "het_all", "gen_all", "het_10000", "gen_10000")], 10), width = 200)
cat("\nreference genomes:\n")
print(res[res$truth == "reference", c("id", "het_all", "gen_all", "het_10000", "gen_10000")])
