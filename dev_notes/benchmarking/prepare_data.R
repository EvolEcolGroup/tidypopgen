# Build the gen_tibbles used by the C++ review benchmarks, once, with the
# baseline library. Paths come from environment variables (see bench_env.sh).
#   Rscript prepare_data.R <lib>
args <- commandArgs(trailingOnly = TRUE)
library(tidypopgen, lib.loc = args[1])
data_dir <- Sys.getenv("BENCH_DATA")
art_dir <- Sys.getenv("BENCH_ARTICLE_DATA")
aadr_gt <- Sys.getenv("BENCH_AADR_GT")
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

# HGDP650 (1043 x 643k), with the population of each individual
hgdp_file <- file.path(data_dir, "hgdp650")
if (!file.exists(paste0(hgdp_file, ".gt"))) {
  hgdp <- gen_tibble(
    file.path(art_dir, "hgdp", "hgdp650.qc.hg19.bed"),
    backingfile = hgdp_file, quiet = TRUE
  )
  pops <- utils::read.delim(file.path(art_dir, "hgdp", "hgdp650_id_pop.txt"))
  hgdp$population <- pops$population[match(hgdp$id, pops$Id)]
  gt_save(hgdp, quiet = TRUE)
}

# AADR v62 1240k: modern diploids only (pseudohaploids are refused by the
# diploid-only functions), saved as a new backing file so that rows are
# contiguous; the full dataset (mixed diploids and pseudohaploids) is read in
# place by the per-locus suite
aadr <- gt_load(aadr_gt)
print(aadr)
print(table(indiv_ploidy(aadr)))
