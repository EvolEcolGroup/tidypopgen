# Replay one random sequence, printing the label at each step.
# Usage: Rscript replay.R <seed>
seed <- as.integer(commandArgs(trailingOnly = TRUE)[1])
source(file.path(Sys.getenv("STRESS_DIR", "dev_notes/ploidy_stress"), "setup.R"))
source(file.path(Sys.getenv("STRESS_DIR", "dev_notes/ploidy_stress"), "ops.R"))
ds <- build_datasets(1)
other_pool <- build_datasets(2, tag = "o")
ref_pca <- gt_pca(ds$imputed, k = 2, n_cores = 1)
op_names <- names(ops)
set.seed(seed)
start <- sample(names(ds), 1)
len <- sample(1:15, 1)
seq_ops <- sample(op_names, len, replace = TRUE)
x <- ds[[start]]
cur_root <- x
for (op in seq_ops) {
  y <- tryCatch(ops[[op]](x), error = function(e) e)
  if (inherits(y, "refused") || inherits(y, "error")) {
    cat(op, ": ", class(y)[1], "\n")
    next
  }
  heavy <- stats::runif(1) < 0.2
  cat(sprintf("%-18s label %s oracle %s rows %s ploidies %s single %s\n", op,
    attr(y$genotypes, "ploidy"), format(oracle_label(y$key)),
    paste(vctrs::vec_data(y$genotypes), collapse = ","),
    paste(attr(y$genotypes, "fbm_ploidy")[vctrs::vec_data(y$genotypes)], collapse = ","),
    attr(y$genotypes, "fbm_ploidy_single")))
  na_rows <- is.na(vctrs::vec_data(y$genotypes))
  if (any(na_rows)) y <- y[!na_rows, ]
  x <- y
}
