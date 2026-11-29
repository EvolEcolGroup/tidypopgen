# Targeted cases 3: combinations with an explicit prototype (.ptype), and
# the QC reports and other diploid-only functions on each kind of data.
# Usage: Rscript targeted3.R
source(file.path(Sys.getenv("STRESS_DIR", "dev_notes/ploidy_stress"), "setup.R"))
source(file.path(Sys.getenv("STRESS_DIR", "dev_notes/ploidy_stress"), "ops.R"))
ds <- build_datasets(1)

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

P <- ds$pseudo
is_ps <- orc$pseudo[P$key]
D_of_P <- P[!is_ps, ]
PS_of_P <- P[is_ps, ]

case("vec_c(pseudohaploids, .ptype = the diploids' column)", {
  cast_refused(vctrs::vec_c(PS_of_P$genotypes[1:2], .ptype = D_of_P$genotypes))
})
case("vec_rbind(diploids, pseudohaploids, .ptype = diploids)", {
  cast_refused(vctrs::vec_rbind(D_of_P[1:2, ], PS_of_P[1:2, ], .ptype = D_of_P[0, ]))
})
case("list_unchop(list(pseudohaploids), ptype = the diploids' column)", {
  cast_refused(vctrs::list_unchop(list(PS_of_P$genotypes[1:2]), ptype = D_of_P$genotypes))
})
case("if_else(..., ptype = the diploids' column)", {
  x <- D_of_P[1:3, ]
  s <- PS_of_P[1:3, ]
  cond <- c(TRUE, FALSE, FALSE)
  cast_refused(dplyr::if_else(cond, x$genotypes, s$genotypes, ptype = D_of_P$genotypes))
})
case("rows_insert()/rows_append() of pseudohaploids into the diploids", {
  y <- PS_of_P[1:2, ]
  c(cast_refused(dplyr::rows_insert(D_of_P, y, by = "id")),
    cast_refused(dplyr::rows_append(D_of_P, y)))
})
case("tidyr::fill() of NA rows in the diploids of mix24", {
  M <- ds$mix24
  x <- M
  x$genotypes[c(2, 5)] <- NA
  x$key[c(2, 5)] <- NA
  x <- tidyr::fill(x, genotypes, key)
  check_gt(x)
})

# QC reports and other functions on each kind of data
D_of_M <- dplyr::filter(ds$mix24, indiv_ploidy(genotypes) == 2)
H <- dplyr::filter(ds$mix124, indiv_ploidy(genotypes) == 1)
kinds <- list(dip = ds$dip, pseudo = P, dip_of_pseudo = D_of_P, tetra = ds$tetra,
  mix24 = ds$mix24, dip_of_mix24 = D_of_M, hap_of_mix124 = H)
for (k in names(kinds)) {
  x <- kinds[[k]]
  case(paste("qc_report_loci() on", k, "(label", label_of(x), ")"), {
    r <- try_quiet(qc_report_loci(x, n_cores = 1))
    lab <- oracle_label(x$key)
    if (!lab %in% c(2, -2)) {
      if (is_ploidy_error(r)) TRUE else paste("not refused:", if (inherits(r, "error")) conditionMessage(r) else "accepted")
    } else if (inherits(r, "error")) {
      conditionMessage(r)
    } else {
      d <- oracle_dos(x$key, loci_names(x), FALSE)
      oc <- oracle_counts(d, x$key)
      out <- character(0)
      if (!same_num(r$maf, pmin(oc$freq, 1 - oc$freq))) out <- c(out, "maf differs from the oracle")
      if (!same_num(r$missingness, colSums(is.na(d)) / nrow(d))) out <- c(out, "missingness differs")
      out
    }
  })
  case(paste("qc_report_indiv() on", k, "(label", label_of(x), ")"), {
    r <- try_quiet(qc_report_indiv(x))
    if (inherits(r, "error")) {
      paste("error:", conditionMessage(r))
    } else {
      d <- oracle_dos(x$key, loci_names(x), FALSE)
      out <- character(0)
      if (!same_num(r$missingness, rowSums(is.na(d)) / ncol(d))) out <- c(out, "missingness differs")
      lab <- oracle_label(x$key)
      if (lab != -2 && !same_num(r$het_obs, oracle_het(d, x$key))) out <- c(out, "het_obs differs")
      out
    }
  })
  case(paste("pairwise_grm(method = 'plink') on", k, "(label", label_of(x), ")"), {
    r <- try_quiet(pairwise_grm(x, method = "plink", n_cores = 1))
    lab <- oracle_label(x$key)
    if (lab != 2) {
      if (is_ploidy_error(r)) TRUE else paste("not refused:", if (inherits(r, "error")) conditionMessage(r) else "accepted")
    } else if (inherits(r, "error")) conditionMessage(r) else TRUE
  })
  case(paste("loci_hwe()/pop_het_exp() on", k, "(label", label_of(x), ")"), {
    r <- try_quiet(loci_hwe(x, n_cores = 1))
    lab <- oracle_label(x$key)
    if (lab != 2) {
      if (is_ploidy_error(r)) TRUE else paste("not refused:", if (inherits(r, "error")) conditionMessage(r) else "accepted")
    } else if (inherits(r, "error")) conditionMessage(r) else TRUE
  })
  case(paste("gt_as_genind() on", k, "(label", label_of(x), ")"), {
    r <- try_quiet(gt_as_genind(x))
    if (inherits(r, "error")) paste("error:", conditionMessage(r)) else TRUE
  })
}

# rbind() of imputed data (code256 translation) and imputation afterwards
case("rbind(imputed in use, dip): CODE_012, observed genotypes only, imputable", {
  m <- rbind(ds$imputed, ds$dip, quiet = TRUE, backingfile = tempfile("rbi_"))
  code <- attr(m$genotypes, "fbm")$code256
  m <- rekey(m, function(e, i) {
    e$has_imp <- FALSE
    e
  })
  out <- c(
    if (!identical(code, bigsnpr::CODE_012)) "merged code256 is not CODE_012",
    if (isTRUE(gt_has_imputed(m))) "merged flagged as imputed",
    check_gt(m)
  )
  r <- try_quiet(gt_impute_simple(m, n_cores = 1))
  c(out, if (inherits(r, "error")) paste("gt_impute_simple():", conditionMessage(r)))
})
case("rbind(imputed not in use, dip): hidden imputed bytes", {
  gt_set_imputed(ds$imputed, set = FALSE)
  m <- rbind(ds$imputed, ds$dip, quiet = TRUE, backingfile = tempfile("rbj_"))
  gt_set_imputed(ds$imputed, set = TRUE)
  raw <- attr(m$genotypes, "fbm")$copy(code = as.numeric(0:255))[, ]
  m <- rekey(m, function(e, i) {
    e$has_imp <- FALSE
    e
  })
  c(if (!all(raw %in% 0:3)) paste("bytes in the merged FBM:", paste(sort(unique(as.vector(raw))), collapse = ",")),
    check_gt(m))
})
