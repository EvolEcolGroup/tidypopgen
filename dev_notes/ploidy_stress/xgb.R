# Imputation of the diploids of mixed-ploidy data after
# gt_update_backingfile(): the imputed values must equal those of a plain
# diploid gen_tibble of the same genotypes (same seed), for
# gt_impute_xgboost() and gt_impute_simple(). Usage: Rscript xgb.R
source(file.path(Sys.getenv("STRESS_DIR", "dev_notes/ploidy_stress"), "setup.R"))
set.seed(21)
pl <- rep(c(2, 2, 4, 2), 10)
m <- make_gt("xg", pl)
d <- dplyr::filter(m, indiv_ploidy(genotypes) == 2)
u <- gt_update_backingfile(d, backingfile = tempfile("xgu_"), quiet = TRUE)
dos <- oracle_dos(d$key, loci_names(d), FALSE)
plain <- gen_tibble(dos,
  indiv_meta = data.frame(id = d$id, population = d$population),
  loci = loci_tbl, backingfile = tempfile("xgp_"), quiet = TRUE
)
cat("code256 of u is CODE_012:", identical(attr(u$genotypes, "fbm")$code256, bigsnpr::CODE_012),
  "; missing genotypes:", sum(is.na(dos)), "\n")
cat("raw bytes of u and plain identical:",
  identical(attr(u$genotypes, "fbm")$copy(code = as.numeric(0:255))[, ],
    attr(plain$genotypes, "fbm")$copy(code = as.numeric(0:255))[, ]), "\n")
imputed_values <- function(x) {
  gt_set_imputed(x, set = TRUE)
  show_genotypes(x)
}
for (method in c("xgboost", "simple_mode", "simple_mean2")) {
  f <- switch(method,
    xgboost = function(x) gt_impute_xgboost(x, seed = 1, n_cores = 1),
    simple_mode = function(x) gt_impute_simple(x, method = "mode", n_cores = 1),
    simple_mean2 = function(x) gt_impute_simple(x, method = "mean2", n_cores = 1)
  )
  a <- tryCatch(f(u), error = function(e) e)
  b <- tryCatch(f(plain), error = function(e) e)
  if (inherits(a, "error") || inherits(b, "error")) {
    cat(method, ": error", if (inherits(a, "error")) conditionMessage(a), "|",
      if (inherits(b, "error")) conditionMessage(b), "\n")
    next
  }
  ia <- imputed_values(a)
  ib <- imputed_values(b)
  obs_ok <- all(ia[!is.na(dos)] == dos[!is.na(dos)])
  cat(sprintf("%-13s imputed values identical: %s; observed kept: %s; any NA left: %s\n",
    method, isTRUE(all.equal(ia, ib)), obs_ok, anyNA(ia)))
}
# the guards: the diploids of mixed data as they are, and polyploid data
for (nm in c("d", "m")) {
  r <- tryCatch(gt_impute_xgboost(get(nm), seed = 1, n_cores = 1), error = function(e) e)
  cat("gt_impute_xgboost on", nm, ":", if (inherits(r, "error")) conditionMessage(r) else "accepted", "\n")
}
t4 <- make_gt("xt", rep(4, 10))
r <- tryCatch(gt_impute_xgboost(t4, seed = 1, n_cores = 1), error = function(e) e)
cat("gt_impute_xgboost on tetraploids:", if (inherits(r, "error")) conditionMessage(r) else "accepted", "\n")
