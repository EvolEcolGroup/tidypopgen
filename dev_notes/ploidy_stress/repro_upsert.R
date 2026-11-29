# rows_upsert() into pseudohaploid data, whose update removes its last
# pseudohaploid before the insert. Usage: TPG_LIB=<library> Rscript repro_upsert.R
suppressPackageStartupMessages({
  library(tidypopgen, lib.loc = Sys.getenv("TPG_LIB", .libPaths()[1]))
  library(dplyr)
})
loci <- data.frame(name = paste0("rs", 1:6), chromosome = "1", position = (1:6) * 1000L,
  genetic_dist = 0, allele_ref = "A", allele_alt = "C")
dos <- rbind(c(1, 0, 2, 1, 2, 0), c(0, 1, 1, 2, 0, 2), c(2, 0, 2, 0, 2, 2), c(0, 2, 0, 2, 2, 0))
p <- gen_tibble(dos, indiv_meta = data.frame(id = paste0("i", 1:4), population = "a"),
  loci = loci, backingfile = tempfile(), quiet = TRUE) |> gt_pseudohaploid(test_n_loci = NULL)
x <- p[c(1, 3), ]                  # a diploid and a pseudohaploid: label -2
cat("label of x:", show_ploidy(x), "\n")
y <- p[c(2, 4), c("id", "population", "genotypes")]
y$id <- c("i3", "new")             # i3 becomes the diploid i2; "new" is the pseudohaploid i4
cat("label of y:", show_ploidy(y), "\n")
r <- tryCatch(rows_upsert(x, y, by = "id"), error = function(e) e)
if (inherits(r, "error")) cat("rows_upsert:", conditionMessage(r), "\n") else
  cat("rows_upsert: label", show_ploidy(r), "\n")
# the same rows in two steps, the insert first
r2 <- rows_upsert(rows_insert(x, y[2, ], by = "id"), y[1, ], by = "id")
cat("insert then update: label", show_ploidy(r2), "\n")
