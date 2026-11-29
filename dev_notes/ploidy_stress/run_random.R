# Random sequences of operations, with the oracle checks after each.
# Usage: Rscript run_random.R <first seed> <n sequences> <output prefix>
args <- commandArgs(trailingOnly = TRUE)
first_seed <- as.integer(args[1])
n_seq <- as.integer(args[2])
out_prefix <- args[3]
source(file.path(Sys.getenv("STRESS_DIR", "dev_notes/ploidy_stress"), "setup.R"))
source(file.path(Sys.getenv("STRESS_DIR", "dev_notes/ploidy_stress"), "ops.R"))

ds <- build_datasets(1)
other_pool <- build_datasets(2, tag = "o")
ref_pca <- gt_pca(ds$imputed, k = 2, n_cores = 1)
op_names <- names(ops)
# problems already understood (recorded, but the sequence goes on)
known_patterns <- strsplit(Sys.getenv("KNOWN", "NOTHING KNOWN"), "\\|")[[1]]
known_log <- character(0)
known_stop_ops <- strsplit(Sys.getenv("KNOWN_STOP_OPS", ""), ",")[[1]]

run_sequence <- function(seed) {
  set.seed(seed)
  start <- sample(names(ds), 1)
  len <- sample(1:15, 1)
  seq_ops <- sample(op_names, len, replace = TRUE)
  x <- ds[[start]]
  cur_root <<- x
  done <- character(0)
  for (op in seq_ops) {
    done <- c(done, op)
    label <- paste0("[", seed, "] ", start, ": ", paste(done, collapse = " > "))
    prev_label <- oracle_label(x$key)
    if (is.null(prev_label)) prev_label <- attr(x$genotypes, "ploidy")
    y <- tryCatch(ops[[op]](x), error = function(e) e)
    if (inherits(y, "refused")) next
    if (inherits(y, "error") && op %in% known_stop_ops &&
      grepl("Can't convert", conditionMessage(y))) {
      known_log <<- c(known_log, paste(label, "KNOWN-STOP", conditionMessage(y), sep = " :: "))
      return(list(label = NULL, problems = NULL, n_ops = length(done)))
    }
    if (inherits(y, "error")) {
      return(list(label = label, problems = paste0("OP ERROR ", op, ": ",
        conditionMessage(y)), n_ops = length(done)))
    }
    heavy <- stats::runif(1) < 0.2
    p <- tryCatch(check_gt(y, prev_label = prev_label, heavy = heavy),
      error = function(e) paste("CHECK ERROR:", conditionMessage(e)))
    # label errors of the assignments that use vctrs::vec_assign() (known:
    # recorded, and the sequence stops, as its state is then wrong)
    if (op %in% known_stop_ops && any(startsWith(p, "LABEL"))) {
      known_log <<- c(known_log, paste(label, "KNOWN-STOP", p[1], sep = " :: "))
      return(list(label = NULL, problems = NULL, n_ops = length(done)))
    }
    known <- vapply(p, function(pp) any(startsWith(pp, known_patterns)), logical(1))
    if (any(known)) known_log <<- c(known_log, paste(label, p[known], sep = " :: "))
    p <- p[!known]
    if (length(p)) {
      return(list(label = label, problems = p, n_ops = length(done)))
    }
    if (op %in% c("update_bk", "save_load", "pseudohaploid", "impute", "rbind_other")) {
      cur_root <<- y
    }
    if (nrow(y) == 0) break
    # drop rows with NA genotypes (from joins) before going on
    na_rows <- is.na(vctrs::vec_data(y$genotypes))
    if (any(na_rows)) y <- y[!na_rows, ]
    if (nrow(y) == 0) break
    # keep the objects small (binds can double the rows at each step)
    if (nrow(y) > 48) y <- y[sort(sample(nrow(y), 32)), ]
    x <- y
  }
  list(label = NULL, problems = NULL, n_ops = length(done))
}

t0 <- Sys.time()
results <- vector("list", n_seq)
for (s in seq_len(n_seq)) {
  results[[s]] <- run_sequence(first_seed + s - 1)
  if (!is.null(results[[s]]$label)) {
    cat(results[[s]]$label, "\n   ", paste(results[[s]]$problems, collapse = "\n    "),
      "\n", sep = "")
  }
  # tidy the temporary backing files now and then
  if (s %% 25 == 0) {
    cat("--", s, "sequences,", format(Sys.time() - t0), "\n")
    gc()
  }
}
saveRDS(list(results = results, known = known_log), paste0(out_prefix, ".rds"))
cat("known problems seen:", length(known_log), "\n")
cat("casts of pseudohaploids into non-pseudohaploid genotypes: refused", cast_log[["refused"]],
  ", accepted", cast_log[["accepted"]], "\n")
print(table(substr(sub(".* :: ", "", known_log), 1, 60)))
n_fail <- sum(!vapply(results, function(r) is.null(r$label), logical(1)))
cat("DONE", n_seq, "sequences,", sum(vapply(results, `[[`, numeric(1), "n_ops")),
  "operations,", n_fail, "failed;", format(Sys.time() - t0), "\n")
