# Targeted adversarial cases, each checked against the oracle.
# Usage: Rscript targeted.R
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

P <- ds$pseudo
is_ps <- orc$pseudo[P$key]
D_of_P <- P[!is_ps, ] # diploids of pseudohaploid data
PS_of_P <- P[is_ps, ] # its pseudohaploids

# 1. assigning pseudohaploids into the diploids of pseudohaploid data -------
case("label of the diploids of pseudohaploid data is 2", {
  label_of(D_of_P) == 2
})
case("rows_update(): pseudohaploids into the diploids of pseudohaploid data: refused", {
  y <- PS_of_P[1:2, c("id", "key", "genotypes")]
  y$id <- D_of_P$id[1:2]
  cast_refused(dplyr::rows_update(D_of_P, y, by = "id"))
})
case("tibble [<-: x[i, ] <- pseudohaploid rows: refused", {
  cast_refused({
    out <- D_of_P
    out[1:2, ] <- PS_of_P[1:2, ]
    out
  })
})
case("vctrs::vec_assign() of pseudohaploids into the diploids' column: refused", {
  cast_refused(vctrs::vec_assign(D_of_P, 1:2, PS_of_P[1:2, ]))
})
case("genotypes[i] <- pseudohaploids ([<- method)", {
  out <- D_of_P
  out$genotypes[1:2] <- PS_of_P$genotypes[1:2]
  out$key[1:2] <- PS_of_P$key[1:2]
  check_gt(out)
})
case("genotypes[[i]] <- a pseudohaploid ([[<- method)", {
  out <- D_of_P
  out$genotypes[[1]] <- PS_of_P$genotypes[[1]]
  out$key[1] <- PS_of_P$key[1]
  check_gt(out)
})
case("dplyr::rows_upsert(): pseudohaploids into diploids: refused", {
  y <- PS_of_P[1:2, c("id", "population", "key", "genotypes")]
  y$id <- c(D_of_P$id[1], "newcomer")
  cast_refused(dplyr::rows_upsert(D_of_P, y, by = "id"))
})
case("rows_append(pseudohaploids first, diploids) and the reverse", {
  c(check_gt(dplyr::rows_append(PS_of_P[1:2, ], D_of_P)),
    cast_refused(dplyr::rows_append(D_of_P, PS_of_P[1:2, ])))
})
case("rows_update()/rows_append() of diploids into pseudohaploid data (accepted)", {
  y <- D_of_P[1, c("id", "key", "genotypes")]
  y$id <- PS_of_P$id[1]
  c(check_gt(dplyr::rows_update(P, y, by = "id")),
    check_gt(dplyr::rows_append(P, D_of_P[1:2, ])))
})

# 2. diploids of mixed-ploidy data and the guarded functions ------------------
M <- ds$mix24
D_of_M <- dplyr::filter(M, indiv_ploidy(genotypes) == 2)
case("diploids of mix24: label 2, checks", c(if (label_of(D_of_M) != 2) "label", check_gt(D_of_M)))
case("gt_pca(method = 'partial') on the diploids of mixed data: clear error", {
  r <- try_quiet(gt_pca(D_of_M, k = 2, n_cores = 1))
  if (inherits(r, "error") && grepl("gt_update_backingfile", conditionMessage(r))) TRUE else
    if (inherits(r, "error")) conditionMessage(r) else "accepted"
})
case("gt_pca(method = 'random') on the diploids of mixed data (after imputation)", {
  # random needs complete genotypes: use the diploids without missing loci
  d <- show_genotypes(D_of_M)
  full <- loci_names(D_of_M)[colSums(is.na(d)) == 0]
  r <- try_quiet(gt_pca(select_loci(D_of_M, dplyr::all_of(full)), k = 2,
    method = "random", n_cores = 1))
  if (inherits(r, "error")) conditionMessage(r) else TRUE
})
case("pairwise_king() on the diploids of mixed data", {
  r <- try_quiet(pairwise_king(D_of_M, as_matrix = TRUE, n_cores = 1))
  if (inherits(r, "error")) conditionMessage(r) else TRUE
})
case("pairwise_grm() on the diploids of mixed data", {
  r <- try_quiet(pairwise_grm(D_of_M))
  if (inherits(r, "error")) conditionMessage(r) else TRUE
})
case("loci_hwe() on the diploids of mixed data", {
  r <- try_quiet(loci_hwe(D_of_M))
  if (inherits(r, "error")) conditionMessage(r) else TRUE
})
case("indiv_inbreeding() on the diploids of mixed data", {
  r <- try_quiet(indiv_inbreeding(D_of_M))
  if (inherits(r, "error")) conditionMessage(r) else TRUE
})
case("loci_ld_clump() on the diploids of mixed data", {
  r <- try_quiet(loci_ld_clump(D_of_M, thr_r2 = 0.2, size = 10, n_cores = 1))
  if (inherits(r, "error")) conditionMessage(r) else TRUE
})
case("gt_extract_f2() on the diploids of mixed data (grouped)", {
  dir <- tempfile("f2_")
  r <- try_quiet(gt_extract_f2(dplyr::group_by(D_of_M, population), outdir = dir,
    blgsize = 1000, maxmiss = 1, n_cores = 1, quiet = TRUE))
  if (inherits(r, "error")) conditionMessage(r) else TRUE
})
case("gt_extract_f2() refuses mixed data", {
  dir <- tempfile("f2m_")
  r <- try_quiet(gt_extract_f2(dplyr::group_by(M, population), outdir = dir,
    blgsize = 1000, maxmiss = 1, n_cores = 1, quiet = TRUE))
  if (is_ploidy_error(r)) TRUE else paste("not refused with a ploidy error:", if (inherits(r, "error")) conditionMessage(r) else "no error")
})
case("gt_as_plink() on the diploids of mixed data: clear error", {
  r <- try_quiet(gt_as_plink(D_of_M, file = tempfile()))
  if (is_ploidy_error(r)) TRUE else if (inherits(r, "error")) conditionMessage(r) else "accepted"
})
case("gt_as_vcf() on the diploids of mixed data", {
  r <- try_quiet(gt_as_vcf(D_of_M, file = tempfile(fileext = ".vcf")))
  if (inherits(r, "error")) conditionMessage(r) else {
    back <- gen_tibble(r, quiet = TRUE, backingfile = tempfile())
    wd <- oracle_dos(D_of_M$key, loci_names(D_of_M), FALSE)
    if (same_num(show_genotypes(back), wd)) TRUE else "VCF read back differs from the oracle"
  }
})
case("gt_as_genlight() on the diploids of mixed data", {
  r <- try_quiet(gt_as_genlight(D_of_M))
  if (inherits(r, "error")) conditionMessage(r) else {
    wd <- oracle_dos(D_of_M$key, loci_names(D_of_M), FALSE)
    if (same_num(as.matrix(r), wd)) TRUE else "genlight differs from the oracle"
  }
})
case("gt_as_hierfstat()/gt_as_geno_lea() on the diploids of mixed data", {
  r <- try_quiet(gt_as_hierfstat(D_of_M))
  out <- if (inherits(r, "error")) paste("hierfstat:", conditionMessage(r))
  f <- tempfile(fileext = ".geno")
  r2 <- try_quiet(gt_as_geno_lea(D_of_M, file = f))
  if (inherits(r2, "error")) {
    out <- c(out, paste("geno_lea:", conditionMessage(r2)))
  } else {
    g <- as.matrix(utils::read.fwf(r2, widths = rep(1, nrow(D_of_M))))
    wd <- t(oracle_dos(D_of_M$key, loci_names(D_of_M), FALSE))
    wd[is.na(wd)] <- 9
    if (!same_num(g, wd)) out <- c(out, "geno_lea: file differs from the oracle")
  }
  out
})
case("gt_update_backingfile() on the diploids of mixed data, then plink/impute", {
  u <- gt_update_backingfile(D_of_M, backingfile = tempfile("u_"), quiet = TRUE)
  out <- c(
    if (!identical(attr(u$genotypes, "fbm")$code256, bigsnpr::CODE_012)) "code256 is not CODE_012",
    check_gt(u, heavy = TRUE)
  )
  r <- try_quiet(op_impute(u))
  if (inherits(r, "error")) out <- c(out, paste("impute:", conditionMessage(r))) else out <- c(out, check_gt(r, heavy = TRUE))
  out
})
case("gt_impute_simple() on the diploids of mixed data: clear error", {
  r <- try_quiet(gt_impute_simple(D_of_M, n_cores = 1))
  if (inherits(r, "error") && grepl("gt_update_backingfile", conditionMessage(r))) TRUE else
    if (inherits(r, "error")) conditionMessage(r) else "accepted"
})
case("predict() refuses tetraploid new_data", {
  r <- try_quiet(predict(ref_pca, new_data = ds$tetra))
  if (is_ploidy_error(r)) TRUE else paste("accepted: returned", paste(dim(r), collapse = "x"),
    "scores, e.g.", paste(round(r[1, ], 3), collapse = ", "))
})
case("predict() refuses mixed new_data", {
  r <- try_quiet(predict(ref_pca, new_data = ds$mix236))
  if (inherits(r, "error")) TRUE else "accepted"
})
case("predict() on the diploids of mixed data (should be accepted)", {
  r <- try_quiet(predict(ref_pca, new_data = D_of_M))
  if (inherits(r, "error")) conditionMessage(r) else TRUE
})

# 3. rbind() translations -------------------------------------------------------
case("rbind(diploids of mix24, dip)", {
  out <- rbind(D_of_M, ds$dip, quiet = TRUE, backingfile = tempfile("rb1_"))
  check_gt(out, heavy = TRUE)
})
case("rbind(dip, diploids of mix236)", {
  d6 <- dplyr::filter(ds$mix236, indiv_ploidy(genotypes) == 2)
  out <- rbind(ds$dip, d6, quiet = TRUE, backingfile = tempfile("rb2_"))
  check_gt(out, heavy = TRUE)
})
case("rbind(imputed dip in use, diploids of mix24): observed genotypes only, CODE_012", {
  x <- ds$imputed
  out <- rbind(x, D_of_M, quiet = TRUE, backingfile = tempfile("rb3_"))
  out <- rekey(out, function(e, i) {
    e$has_imp <- FALSE
    e
  })
  c(if (!identical(attr(out$genotypes, "fbm")$code256, bigsnpr::CODE_012)) "not CODE_012",
    check_gt(out, heavy = TRUE))
})
Q <- op_pseudohaploid(dplyr::filter(ds$mix124, indiv_ploidy(genotypes) == 2))
case("gt_pseudohaploid() on the diploids of mix124: label and checks", {
  c(paste("pseudohaploids found:", sum(orc$pseudo[Q$key]), "label", label_of(Q)), check_gt(Q, heavy = TRUE))
})
case("rbind(pseudohaploid diploids of mix124, dip)", {
  out <- rbind(Q, ds$dip, quiet = TRUE, backingfile = tempfile("rb4_"))
  check_gt(out, heavy = TRUE)
})
case("rbind(dip, pseudohaploid diploids of mix124)", {
  out <- rbind(ds$dip, Q, quiet = TRUE, backingfile = tempfile("rb5_"))
  check_gt(out, heavy = TRUE)
})
case("rbind() refuses the haploids of mix124", {
  H <- dplyr::filter(ds$mix124, indiv_ploidy(genotypes) == 1)
  r <- try_quiet(rbind(ds$dip, H, quiet = TRUE, backingfile = tempfile("rb6_")))
  if (is_ploidy_error(r)) TRUE else if (inherits(r, "error")) conditionMessage(r) else "accepted"
})
case("haploids of mix124: label 1 and checks", {
  H <- dplyr::filter(ds$mix124, indiv_ploidy(genotypes) == 1)
  c(if (label_of(H) != 1) paste("label", label_of(H)), check_gt(H, heavy = TRUE),
    {
      r <- try_quiet(gt_pseudohaploid(H))
      if (!is_ploidy_error(r)) "gt_pseudohaploid() accepted haploids"
    })
})

# 4. empty and NA ---------------------------------------------------------------
for (nm in names(ds)) {
  case(paste("empty subset keeps the label:", nm), {
    x <- ds[[nm]]
    e <- list(x[0, ], dplyr::filter(x, FALSE), dplyr::slice(x, 0), x[integer(0), ],
      vctrs::vec_slice(x, 0), head(x, 0))
    labs <- vapply(e, label_of, numeric(1))
    if (all(labs == label_of(x))) TRUE else paste("labels", paste(labs, collapse = ","), "vs", label_of(x))
  })
}
case("bind_rows(empty mix24, its diploids)", {
  check_gt(dplyr::bind_rows(M[0, ], D_of_M))
})
case("bind_rows(diploids of mix24, empty tetraploids of mix24)", {
  T4 <- dplyr::filter(M, indiv_ploidy(genotypes) == 4)
  check_gt(dplyr::bind_rows(D_of_M, T4[0, ]))
})
for (nm in names(ds)) {
  case(paste("genotypes[1] <- NA keeps the label of the others:", nm), {
    x <- ds[[nm]]
    x$genotypes[1] <- NA
    x$key[1] <- NA
    check_gt(x)
  })
}
case("genotypes[1] <- NA keeps the label of the others", {
  x <- M
  x$genotypes[1] <- NA
  x$key[1] <- NA
  check_gt(x)
})
case("genotypes <- NA everywhere but one diploid", {
  x <- M
  x$genotypes[-1] <- NA
  x$key[-1] <- NA
  check_gt(x)
})

# 5. vectors of the column ----------------------------------------------------
case("as.list() then vec_c() of the elements (pseudohaploid data)", {
  g <- P$genotypes
  out <- P
  out$genotypes <- vctrs::vec_c(!!!rev(as.list(g)))
  out$key <- rev(P$key)
  check_gt(out)
})
case("as.list() then vec_c() of the elements (mix236)", {
  x <- ds$mix236
  out <- x
  out$genotypes <- vctrs::vec_c(!!!rev(as.list(x$genotypes)))
  out$key <- rev(x$key)
  check_gt(out)
})
case("rep(), rev(), unique() and c() of the column", {
  x <- ds$mix124
  out <- x[c(seq_len(nrow(x)), seq_len(nrow(x))), ]
  out$genotypes <- rep(x$genotypes, 2)
  p1 <- check_gt(out)
  out2 <- x
  out2$genotypes <- c(x$genotypes[x$key %% 2 == 0], x$genotypes[x$key %% 2 == 1])
  out2$key <- c(x$key[x$key %% 2 == 0], x$key[x$key %% 2 == 1])
  c(p1, check_gt(out2))
})
case("dplyr::coalesce() of a column with NA rows", {
  x <- M
  g <- x$genotypes
  g[1:3] <- NA
  x$genotypes <- dplyr::coalesce(g, M$genotypes)
  check_gt(x)
})
case("dplyr::case_when() combining two subsets", {
  x <- P
  j <- rev(seq_len(nrow(x)))
  cond <- orc$pseudo[x$key]
  x$genotypes <- dplyr::case_when(cond ~ x$genotypes, .default = x$genotypes[j])
  x$key <- dplyr::case_when(cond ~ x$key, .default = x$key[j])
  check_gt(x)
})

# 6. declared chromosome types and pseudohaploids ------------------------------
case("gt_pseudohaploid() with declared chromosome types (chr 2 as X)", {
  x <- make_gt("chrx", rep(2, 9), pseudo = rep(c(FALSE, TRUE, FALSE), 3))
  loci_x <- show_loci(x)
  # make every non-pseudohaploid individual homozygous on chromosome 1
  d <- oracle_dos(x$key, loci_names(x), FALSE)
  r <- try_quiet(gt_set_chromosome_types(x, types = c("2" = "X")))
  if (inherits(r, "error")) return(paste("declaring failed:", conditionMessage(r)))
  y <- gt_pseudohaploid(r, test_n_loci = NULL)
  auto <- loci_names(x)[loci_x$chromosome == "1"]
  want <- apply(d[, auto, drop = FALSE], 1, function(v) {
    v <- v[!is.na(v)]
    length(v) > 0 && !any(v > 0 & v < 2)
  })
  got <- indiv_ploidy(y) == 1
  c(if (!identical(unname(got), unname(want))) "pseudohaploids identified on the wrong loci",
    if (label_of(y) != if (any(want)) -2 else 2) paste("label", label_of(y)))
})
