res <- readRDS(file.path(Sys.getenv("OUT_DIR"), "aadr_v62_counts.rds"))
nd <- res[res$gen_10000 == 0 & res$gen_all > 0, c("id", "het_all", "gen_all", "gen_100000")]
print(as.data.frame(nd))
cat("individuals with no autosomal genotype at all:", sum(res$gen_all == 0), "\n")
cat("genotyped loci (all), pseudohaploid calls: min", min(res$gen_all[res$het_all == 0]), "\n")
