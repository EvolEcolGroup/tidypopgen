# time subset operations on a diploid gen_tibble with one build
args <- commandArgs(TRUE)
lib <- args[1]; label <- args[2]; data_dir <- args[3]; out_csv <- args[4]
suppressPackageStartupMessages(library(tidypopgen, lib.loc = lib))
library(dplyr, warn.conflicts = FALSE)
res <- list()
for (n_ind in c(1000, 17000)) {
  x <- gt_load(file.path(data_dir, paste0("sim_", n_ind, ".gt")))
  stopifnot(show_ploidy(x) == 2)
  set.seed(1)
  idx <- sort(sample(n_ind, n_ind / 2))
  pops <- sort(unique(x$population))
  pops_half <- pops[seq(1, length(pops), by = 2)]
  xg <- group_by(x, population)
  geno <- x$genotypes
  # sanity: outputs
  stopifnot(nrow(x[idx, ]) == length(idx), show_ploidy(x[idx, ]) == 2)
  b <- bench::mark(
    subset_idx = x[idx, ],
    filter = filter(x, population %in% pops_half),
    slice = slice(x, idx),
    vec_slice_col = vctrs::vec_slice(geno, idx),
    group_map = group_map(xg, ~ nrow(.x)),
    group_split = group_split(xg),
    loop_1000_single = for (i in 1:1000) x[i, ],
    check = FALSE, min_iterations = 5, min_time = 2, memory = FALSE,
    filter_gc = FALSE
  )
  res[[length(res) + 1]] <- data.frame(
    build = label, n_ind = n_ind, expr = as.character(b$expression),
    median_s = as.numeric(b$median), min_s = as.numeric(b$min),
    n_itr = b$n_itr
  )
}
out <- do.call(rbind, res)
print(out)
write.csv(out, out_csv, row.names = FALSE)
