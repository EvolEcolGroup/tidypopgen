# Compare the edge cases of two libraries: Rscript compare_edge.R <a.rds> <b.rds>
args <- commandArgs(trailingOnly = TRUE)
# the error message of a case, or "-" (without %||%, which needs R 4.4)
err_text <- function(e) if (is.null(e)) "-" else substr(e, 1, 70)
a <- readRDS(args[1]); b <- readRDS(args[2])
stopifnot(identical(names(a), names(b)))
for (nm in names(a)) {
  x <- a[[nm]]; y <- b[[nm]]
  if (!is.null(x$error) || !is.null(y$error)) {
    cat(sprintf("%-16s errors: %s | %s\n", nm, err_text(x$error),
                if (identical(x$error, y$error)) "same" else err_text(y$error)))
    next
  }
  same_na <- identical(is.na(x$score), is.na(y$score))
  rel <- max(c(0, abs(x$score - y$score) / abs(x$score)), na.rm = TRUE)
  rel_lp <- max(c(0, abs(x$lp - y$lp) / abs(x$lp)), na.rm = TRUE)
  cat(sprintf("%-16s identical %-5s same NA %-5s max rel diff score %.2g, log10 p %.2g; class/attrs same %s\n",
    nm, identical(x$score, y$score), same_na, rel, rel_lp,
    identical(x$class, y$class) && identical(x$attrs, y$attrs)))
}
