# More targeted cases: pseudohaploids among the diploids of mixed-ploidy data
# (stored with the code256 of tetraploid data), base merge(), grouped
# analyses on subsets. Usage: Rscript targeted2.R
source(file.path(Sys.getenv("STRESS_DIR", "dev_notes/ploidy_stress"), "setup.R"))
source(file.path(Sys.getenv("STRESS_DIR", "dev_notes/ploidy_stress"), "ops.R"))
ds <- build_datasets(1)
ref_pca <- gt_pca(ds$imputed, k = 2, n_cores = 1)

case <- function(name, expr) {
  res <- tryCatch(expr, error = function(e) paste("UNEXPECTED ERROR:", conditionMessage(e)))
  if (length(res) == 0 || isTRUE(res)) {
    cat("PASS ", name, "\n")
  } else {
    cat("FAIL ", name, "\n   ", paste(res, collapse = "\n    "), "\n")
  }
}
label_of <- function(x) attr(x$genotypes, "ploidy")

# since e934b480, pseudohaploids cast into non-pseudohaploid genotypes are
# refused with a clear error
cast_refused <- function(expr) {
  r <- tryCatch(suppressWarnings(suppressMessages(expr)), error = function(e) e)
  if (inherits(r, "error")) {
    if (grepl("pseudohaploid genotypes can not be cast", conditionMessage(r))) return(TRUE)
    return(paste("refused with another error:", conditionMessage(r)))
  }
  c("NOT REFUSED", if (inherits(r, "gen_tbl")) check_gt(r))
}
known_ok <- function(p) p

M <- ds$mix24ps
D <- dplyr::filter(M, indiv_ploidy(genotypes) == 2)
Q <- op_pseudohaploid(D)
case("pseudohaploids among the diploids of mix24: label -2, checks", {
  c(paste("pseudohaploids:", sum(orc$pseudo[Q$key]), "label", label_of(Q),
    "max code", max(attr(Q$genotypes, "fbm")$code256, na.rm = TRUE)),
    check_gt(Q, heavy = TRUE))
})
case("... gt_pca() on them (high code): clear error", {
  r <- try_quiet(gt_pca(Q, k = 2, n_cores = 1))
  if (inherits(r, "error") && grepl("gt_update_backingfile", conditionMessage(r))) TRUE else
    if (inherits(r, "error")) conditionMessage(r) else "accepted"
})
case("... gt_update_backingfile(): CODE_012, -2, checks", {
  u <- gt_update_backingfile(Q, backingfile = tempfile("uq_"), quiet = TRUE)
  c(if (!identical(attr(u$genotypes, "fbm")$code256, bigsnpr::CODE_012)) "not CODE_012",
    if (label_of(u) != -2) paste("label", label_of(u)),
    known_ok(check_gt(u, heavy = TRUE)))
})
case("... their diploids only (label 2), then gt_update_backingfile()", {
  d2 <- Q[!orc$pseudo[Q$key], ]
  u <- gt_update_backingfile(d2, backingfile = tempfile("uq2_"), quiet = TRUE)
  c(if (label_of(d2) != 2) paste("label of subset", label_of(d2)),
    known_ok(check_gt(d2)), known_ok(check_gt(u, heavy = TRUE)))
})
case("... rbind(Q, dip) and rbind(dip, Q)", {
  a <- rbind(Q, ds$dip, quiet = TRUE, backingfile = tempfile("rq1_"))
  b <- rbind(ds$dip, Q, quiet = TRUE, backingfile = tempfile("rq2_"))
  c(known_ok(check_gt(a, heavy = TRUE)), known_ok(check_gt(b, heavy = TRUE)))
})
case("... rbind(Q, pseudo)", {
  a <- rbind(Q, ds$pseudo, quiet = TRUE, backingfile = tempfile("rq3_"))
  known_ok(check_gt(a, heavy = TRUE))
})
case("... gt_pseudohaploid() again on Q (re-run)", {
  known_ok(check_gt(op_pseudohaploid(Q)))
})
case("... bind_rows(Q with its pseudohaploids removed, Q pseudohaploids)", {
  a <- Q[!orc$pseudo[Q$key], ]
  b <- Q[orc$pseudo[Q$key], ]
  known_ok(check_gt(dplyr::bind_rows(a, b)))
})
case("... combining Q with pieces of the original mixed data is refused", {
  r <- try_quiet(dplyr::bind_rows(Q, M))
  if (inherits(r, "error")) TRUE else "accepted"
})
case("... rows_update() of Q's pseudohaploids into Q's diploids: refused", {
  a <- Q[!orc$pseudo[Q$key], ]
  b <- Q[orc$pseudo[Q$key], ][1, c("id", "key", "genotypes")]
  b$id <- a$id[1]
  cast_refused(dplyr::rows_update(a, b, by = "id"))
})

# base merge() of data frames
case("merge() of a gen_tibble with metadata", {
  x <- ds$mix236
  meta <- data.frame(id = rev(x$id[-1]), extra = 1)
  out <- merge(as.data.frame(x), meta, by = "id")
  out <- restore_genotypes_tbl(out[, names(x)])
  check_gt(out)
})

# grouped analyses on pseudohaploid data whose groups differ
case("grouped indiv_het_obs() on pseudohaploid data", {
  r <- try_quiet(indiv_het_obs(dplyr::group_by(ds$pseudo, population)))
  if (is_ploidy_error(r)) TRUE else "not refused"
})
case("group_map(loci_alt_freq) on mix236 equals the grouped oracle", {
  x <- ds$mix236
  r <- dplyr::group_map(dplyr::group_by(x, population), ~ loci_alt_freq(.x))
  want <- oracle_counts(oracle_dos(x$key, loci_names(x), FALSE), x$key, x$population)$freq
  if (same_num(do.call(cbind, r), want)) TRUE else "differs"
})
case("group_map(loci_alt_freq) on pseudohaploid data equals the oracle", {
  x <- ds$pseudo
  r <- dplyr::group_map(dplyr::group_by(x, population), ~ loci_alt_freq(.x))
  want <- oracle_counts(oracle_dos(x$key, loci_names(x), FALSE), x$key, x$population)$freq
  if (same_num(do.call(cbind, r), want)) TRUE else "differs"
})
case("reframe(loci_alt_freq(genotypes)) on mix124 equals the oracle", {
  x <- ds$mix124
  r <- dplyr::group_by(x, population) |>
    dplyr::reframe(f = loci_alt_freq(genotypes))
  want <- oracle_counts(oracle_dos(x$key, loci_names(x), FALSE), x$key, x$population)$freq
  if (same_num(r$f, as.numeric(want))) TRUE else "differs"
})
case("pop_het_obs()/pairwise_pop_fst() on mixed data refuse, on its diploids accept", {
  x <- dplyr::group_by(ds$mix24, population)
  d <- dplyr::group_by(dplyr::filter(ds$mix24, indiv_ploidy(genotypes) == 2), population)
  out <- character(0)
  r1 <- try_quiet(pairwise_pop_fst(x))
  if (!inherits(r1, "error")) out <- c(out, "pairwise_pop_fst accepted mixed data")
  r2 <- try_quiet(pairwise_pop_fst(d))
  if (inherits(r2, "error")) out <- c(out, paste("pairwise_pop_fst on diploids:", conditionMessage(r2)))
  r3 <- try_quiet(pop_fis(d))
  if (inherits(r3, "error")) out <- c(out, paste("pop_fis on diploids:", conditionMessage(r3)))
  r4 <- try_quiet(pop_fis(x))
  if (!inherits(r4, "error")) out <- c(out, "pop_fis accepted mixed data")
  out
})
