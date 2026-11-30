# Summary of an A/B window of gt_pca(): times (median, min-max), identity
# of the outputs that should be identical, and the accuracy of single
# precision. Argument: the results folder.
out <- commandArgs(trailingOnly = TRUE)[1]
tt <- read.delim(file.path(out, "times.tsv"), header = FALSE,
  col.names = c("time", "label", "data", "engine", "n_cores", "elapsed",
                "used", "load"))
cat("== times (s): median (min-max), n runs\n")
agg <- aggregate(elapsed ~ data + engine + n_cores + label, tt, function(x)
  sprintf("%.2f (%.2f-%.2f) n=%d", median(x), min(x), max(x), length(x)))
print(agg[order(agg$data, agg$n_cores, agg$engine, agg$label), ], row.names = FALSE)
cat("\n== ratios new/dev of the medians (default engine)\n")
for (d in unique(tt$data)) for (nc in unique(tt$n_cores)) {
  a <- tt$elapsed[tt$data == d & tt$n_cores == nc & tt$label == "dev" & tt$engine == "default"]
  b <- tt$elapsed[tt$data == d & tt$n_cores == nc & tt$label == "new2" & tt$engine == "default"]
  if (length(a) && length(b)) cat(sprintf("%s, %d threads: %.3f (dev %.1f s, new %.1f s)\n",
    d, nc, median(b) / median(a), median(a), median(b)))
}
rd <- function(label, engine, data, nc) {
  f <- file.path(out, sprintf("pca_%s_%s_%s_nc%d.rds", label, engine, data, nc))
  if (file.exists(f)) readRDS(f) else NULL
}
same <- function(a, b) if (is.null(a) || is.null(b)) NA else identical(a, b)
cat("\n== identity\n")
for (d in unique(tt$data)) {
  cat(d, ": new 'blas' = dev default:", same(rd("new2", "blas", d, 8), rd("dev", "default", d, 8)),
      "; new 'internal' = dev 'internal':", same(rd("new2", "internal", d, 8), rd("dev", "internal", d, 8)),
      "; new default 8 = 23 threads:", same(rd("new2", "default", d, 8), rd("new2", "default", d, 23)), "\n")
}
cat("\n== the default engines of the branch against dev (the engines used,\n",
    "   as recorded by ab_run.R: single precision only if 'blas_single')\n")
for (d in unique(tt$data)) {
  a <- rd("dev", "default", d, 8); b <- rd("new2", "default", d, 8)
  if (is.null(a) || is.null(b)) next
  sa <- sweep(a$u, 2, a$d, "*"); sb <- sweep(b$u, 2, b$d, "*")
  sb <- sweep(sb, 2, sign(colSums(sa * sb)), "*")
  used <- function(label) {
    u <- unique(tt$used[tt$data == d & tt$label == label &
                          tt$engine == "default" & tt$n_cores == 8])
    paste(u, collapse = "/")
  }
  cat(d, sprintf("(%s vs %s)", used("new2"), used("dev")),
      ": d relative diff, max", signif(max(abs(b$d - a$d) / a$d), 2),
      "; scores, max |diff| / SD of the PC:",
      signif(apply(abs(sb - sa), 2, max) / apply(sa, 2, sd), 2), "\n")
}
