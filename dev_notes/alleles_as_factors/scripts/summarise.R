d <- read.delim(commandArgs(TRUE)[1])
num <- c("read","read_peak_mb","loci_mb","alleles_mb","gc_full","save","gt_mb","load","transversions","dry_run","rbind","plink_bed")
for (nai in unique(d$names_as_int)) {
  cat("\n== names_as_int =", nai, "==\n")
  s <- d[d$names_as_int == nai, ]
  f <- function(v) sprintf("%.3g (%.3g-%.3g)", median(v), min(v), max(v))
  tab <- sapply(c("base", "branch"), function(l) sapply(num, function(k) f(s[s$label == l, k])))
  ratio <- sapply(num, function(k) median(s[s$label == "base", k]) / median(s[s$label == "branch", k]))
  print(cbind(tab, base_over_branch = sprintf("%.2f", ratio)), quote = FALSE)
  for (k in c("md5_bim","md5_tv","md5_rbind","md5_report")) cat(k, "identical across runs:", length(unique(s[[k]])) == 1, "\n")
  cat("runs:", table(s$label), "\n")
}
