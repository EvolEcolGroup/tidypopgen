# Compact copies of the AADR for the A/B windows: the individuals with at
# least 30,000 loci genotyped (16,161), and 4,000 of them drawn at random.
suppressPackageStartupMessages(library(tidypopgen, lib.loc = Sys.getenv('TPG_LIB')))
w <- path.expand('~/project_temp/claude/tidypopgen/grm_single/data')
x <- gt_load(path.expand('~/project_temp/claude/rnorne/article_data/aadr/aadr_v62.0.p1_1240k.gt'))
geno <- readRDS(file.path(w, 'aadr_genotyped_per_indiv.rds'))
# (gt_update_backingfile() returns the copy: the run of 29 Nov 2026 did not
# keep it, so its .gt files used rows of the full AADR read in place)
x30 <- x[geno >= 30000, ]
x30 <- gt_update_backingfile(x30, backingfile = file.path(w, 'aadr30k'),
  quiet = TRUE)
gt_save(x30, file_name = file.path(w, 'aadr30k'), quiet = TRUE)
set.seed(42)
x4 <- x30[sort(sample(nrow(x30), 4000)), ]
x4 <- gt_update_backingfile(x4, backingfile = file.path(w, 'aadr4k'),
  quiet = TRUE)
gt_save(x4, file_name = file.path(w, 'aadr4k'), quiet = TRUE)
cat('done', nrow(x30), nrow(x4), '\n')
