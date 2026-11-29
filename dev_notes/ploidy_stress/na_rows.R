# Analyses on a gen_tibble whose genotypes column holds NA rows (e.g. from a
# join): each case runs in its own R process (a crash is a finding).
# Usage: Rscript na_rows.R <case>
case <- commandArgs(trailingOnly = TRUE)[1]
source(file.path(Sys.getenv("STRESS_DIR", "dev_notes/ploidy_stress"), "setup.R"))
set.seed(3)
x <- make_gt("na", rep(c(2, 4, 2), 4))
d <- dplyr::filter(x, indiv_ploidy(genotypes) == 2)
# a right join adds an individual without genotypes
xn <- dplyr::right_join(d, data.frame(id = c(d$id, "ghost")), by = "id")
cat("label", attr(xn$genotypes, "ploidy"), "rows", vctrs::vec_data(xn$genotypes), "\n")
f <- switch(case,
  show = function() show_genotypes(xn),
  ploidy = function() indiv_ploidy(xn),
  freq = function() loci_alt_freq(xn),
  freq_grouped = function() loci_alt_freq(dplyr::group_by(xn, population)),
  imiss = function() indiv_missingness(xn),
  lmiss = function() loci_missingness(xn),
  het = function() indiv_het_obs(xn),
  ibs = function() pairwise_ibs(xn, as_matrix = TRUE),
  update = function() show_genotypes(gt_update_backingfile(xn, backingfile = tempfile(), quiet = TRUE)),
  pca = function() gt_pca(xn, k = 2, n_cores = 1)$u,
  save = function() {f <- tempfile(); gt_save(xn, file_name = f, quiet = TRUE); show_genotypes(gt_load(paste0(f, ".gt")))}
)
r <- tryCatch(f(), error = function(e) paste("ERROR:", conditionMessage(e)))
cat("RESULT", case, ":\n")
print(r)
want <- oracle_dos(d$key, loci_names(d), FALSE)
if (case == "freq") print(oracle_counts(want, d$key)$freq)
if (case == "lmiss") print(colSums(is.na(want)) / nrow(want))
