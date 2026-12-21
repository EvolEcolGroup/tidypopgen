# The aDNA article's ancient data: pseudohaploid calls with 100k vs all loci
suppressPackageStartupMessages(library(tidypopgen, lib.loc = Sys.getenv("TPG_LIB")))
ancient <- gen_tibble(file.path(Sys.getenv("NE_DIR"), "AncientLazaridis2016.geno"),
                      quiet = TRUE, backingfile = tempfile("test_"))
ancient <- dplyr::group_by(ancient, population)
cat("n indiv", nrow(ancient), " n loci", count_loci(ancient), "\n")
p100k <- indiv_ploidy(gt_pseudohaploid(ancient, test_n_loci = 100000))
pall <- indiv_ploidy(gt_pseudohaploid(ancient, test_n_loci = NULL))
cat("pseudohaploids 100k:", sum(p100k == 1), " all:", sum(pall == 1),
    " identical:", identical(p100k, pall), "\n")
