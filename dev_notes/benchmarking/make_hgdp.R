# Build the HGDP650 gen_tibble of the benchmarks (as prepare_data.R, without
# the AADR copies), once. Paths come from bench_env.sh.
#   Rscript make_hgdp.R <lib>
args <- commandArgs(trailingOnly = TRUE)
library(tidypopgen, lib.loc = args[1])
data_dir <- Sys.getenv("BENCH_DATA")
art_dir <- Sys.getenv("BENCH_ARTICLE_DATA")
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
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
