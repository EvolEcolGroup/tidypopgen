lib <- Sys.getenv("TPG_LIB")
suppressPackageStartupMessages({library(tidypopgen, lib.loc = lib); library(dplyr)})
loci <- data.frame(name = paste0("rs", 1:6), chromosome = "1", position = (1:6) * 1000L,
  genetic_dist = 0, allele_ref = "A", allele_alt = "C")
dos <- rbind(c(1, 0, 2, 1, 2, 0), c(0, 1, 1, 2, 0, 2), c(2, 0, 2, 0, 2, 2), c(0, 2, 0, 2, 2, 0))
x <- gen_tibble(dos, indiv_meta = data.frame(id = paste0("i", 1:4), population = "a"),
  loci = loci, backingfile = tempfile(), quiet = TRUE)
x <- gt_pseudohaploid(x, test_n_loci = NULL)
d <- filter(x, id %in% c("i1", "i2"))
y <- x[3, c("id", "genotypes")]; y$id <- "i1"
u <- rows_update(d, y, by = "id")
cat("filter() then rows_update(): label", show_ploidy(u), "indiv_ploidy", indiv_ploidy(u),
  "freq", round(loci_alt_freq(u), 3), "\n")
g <- d$genotypes; g[1] <- x$genotypes[3]
cat("filter() then [<-: label", show_ploidy(g), "\n")
b <- bind_rows(d, x[3, ])
cat("filter() then bind_rows(): label", show_ploidy(b), "freq", round(loci_alt_freq(b), 3), "\n")
