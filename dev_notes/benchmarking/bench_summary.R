# Summarise the runs of one tag: median and range of elapsed time per
# label / dataset / function / threads, ratio B/A, and digest agreement.
#   Rscript bench_summary.R <results dir> <labelA> <labelB>
args <- commandArgs(trailingOnly = TRUE)
files <- list.files(args[1], pattern = "\\.rds$", full.names = TRUE)
d <- do.call(rbind, lapply(files, readRDS))
la <- args[2]; lb <- args[3]
key <- unique(d[, c("dataset", "fn", "threads")])
out <- do.call(rbind, lapply(seq_len(nrow(key)), function(i) {
  s <- merge(d, key[i, ])
  a <- s$elapsed[s$label == la]; b <- s$elapsed[s$label == lb]
  data.frame(key[i, ],
    med_A = median(a), min_A = min(a), max_A = max(a),
    med_B = median(b), min_B = min(b), max_B = max(b),
    ratio_B_A = round(median(b) / median(a), 3),
    same_output = length(unique(s$digest)) == 1 && !anyNA(s$digest),
    errors = paste(unique(na.omit(s$error)), collapse = "; "))
}))
out <- out[order(out$dataset, out$fn, out$threads), ]
print(out, row.names = FALSE)
saveRDS(out, file.path(args[1], "summary.rds"))
write.csv(out, file.path(args[1], "summary.csv"), row.names = FALSE)
