# Stress harness for the ploidy handling of tidypopgen: datasets, the oracle
# and the checks. Sourced by run_random.R and targeted.R.
#
# The oracle is kept in plain R: each individual (row of a dataset) has a
# global integer `key`, stored in a metadata column of the gen_tibble, which
# travels with its row through every operation. For each key the oracle
# records the dosages (with NA), the ploidy, whether the individual is a
# pseudohaploid (in its lineage), and its imputed dosages (if any).
# Operations that change what an individual is (gt_pseudohaploid(),
# imputation, rbind() of imputed data) give the rows new keys (see rekey()).

lib <- Sys.getenv("TPG_LIB", .libPaths()[1])
suppressPackageStartupMessages({
  library(tidypopgen, lib.loc = lib)
  library(dplyr)
})
options(warn = 1, bigstatsr.check.parallel.blas = FALSE)

n_loci <- 24
loci_tbl <- data.frame(
  name = paste0("rs", seq_len(n_loci)),
  chromosome = rep(c("1", "2"), each = n_loci / 2),
  position = as.integer(rep(seq_len(n_loci / 2), 2) * 1000),
  genetic_dist = 0,
  allele_ref = rep(c("A", "G"), length.out = n_loci),
  allele_alt = rep(c("C", "T"), length.out = n_loci)
)

# the oracle -----------------------------------------------------------------
orc <- new.env()
orc$dos <- matrix(NA_real_, 0, n_loci, dimnames = list(NULL, loci_tbl$name))
orc$imp <- matrix(NA_real_, 0, n_loci, dimnames = list(NULL, loci_tbl$name))
orc$ploidy <- numeric(0)
orc$pseudo <- logical(0)
orc$has_imp <- logical(0)

# register individuals in the oracle; returns their keys
register <- function(dos, ploidy, pseudo = FALSE, imp = NULL) {
  n <- nrow(dos)
  keys <- nrow(orc$dos) + seq_len(n)
  dos <- dos[, loci_tbl$name, drop = FALSE]
  if (is.null(imp)) {
    imp_m <- matrix(NA_real_, n, n_loci)
    has <- rep(FALSE, n)
  } else {
    imp_m <- imp[, loci_tbl$name, drop = FALSE]
    has <- rep(TRUE, n)
  }
  rownames(dos) <- keys
  rownames(imp_m) <- keys
  orc$dos <- rbind(orc$dos, dos)
  orc$imp <- rbind(orc$imp, imp_m)
  orc$ploidy <- c(orc$ploidy, rep_len(ploidy, n))
  orc$pseudo <- c(orc$pseudo, rep_len(pseudo, n))
  orc$has_imp <- c(orc$has_imp, has)
  keys
}

# simulate dosages for individuals of the given ploidies (pseudo: 0/2
# dosages of ploidy-1 individuals); diploids get at least one heterozygote
sim_dosages <- function(ploidy, pseudo = rep(FALSE, length(ploidy)),
                        miss = 0.1) {
  n <- length(ploidy)
  freq <- stats::runif(n_loci, 0.15, 0.85)
  dos <- matrix(NA_real_, n, n_loci, dimnames = list(NULL, loci_tbl$name))
  for (i in seq_len(n)) {
    if (pseudo[i]) {
      dos[i, ] <- 2 * stats::rbinom(n_loci, 1, freq)
    } else {
      dos[i, ] <- stats::rbinom(n_loci, ploidy[i], freq)
      if (ploidy[i] == 2) dos[i, 1] <- 1
    }
  }
  dos[matrix(stats::runif(n * n_loci) < miss, n)] <- NA
  dos
}

# make a gen_tibble (and register it in the oracle)
make_gt <- function(prefix, ploidy, pseudo = rep(FALSE, length(ploidy)),
                    dos = NULL, label_ploidy = NULL) {
  n <- length(ploidy)
  if (is.null(dos)) dos <- sim_dosages(ploidy, pseudo)
  # simulated pseudohaploids are diploids (0/2 dosages) until
  # gt_pseudohaploid() flags them (see op_pseudohaploid())
  keys <- register(dos, ploidy, FALSE)
  meta <- data.frame(
    id = paste0(prefix, seq_len(n)),
    population = factor(rep(c("p1", "p2", "p3"), length.out = n)),
    key = keys
  )
  gt_ploidy <- ploidy
  if (is.null(label_ploidy)) {
    label_ploidy <- if (length(unique(gt_ploidy)) == 1) gt_ploidy[1] else gt_ploidy
  }
  x <- gen_tibble(dos,
    indiv_meta = meta, loci = loci_tbl, ploidy = label_ploidy,
    backingfile = tempfile(paste0(prefix, "_")), quiet = TRUE
  )
  x
}

# give the rows of x new keys, registering them with `fun` applied to their
# oracle entry (a list with dos, imp, ploidy, pseudo, has_imp)
rekey <- function(x, fun = identity) {
  old <- x$key
  ok <- !is.na(old)
  new_keys <- rep(NA_integer_, length(old))
  for (i in which(ok)) {
    k <- old[i]
    e <- list(
      dos = orc$dos[k, , drop = FALSE], imp = orc$imp[k, , drop = FALSE],
      ploidy = orc$ploidy[k], pseudo = orc$pseudo[k],
      has_imp = orc$has_imp[k]
    )
    e <- fun(e, i)
    new_keys[i] <- register(e$dos, e$ploidy, e$pseudo,
      imp = if (isTRUE(e$has_imp)) e$imp else NULL
    )
  }
  x$key <- new_keys
  x
}

# the oracle's view of x ------------------------------------------------------
gt_keys <- function(x) x$key

# the label implied by the individuals held (NULL if none)
oracle_label <- function(keys) {
  keys <- keys[!is.na(keys)]
  if (length(keys) == 0) {
    return(NULL)
  }
  if (any(orc$pseudo[keys])) {
    return(-2)
  }
  p <- unique(orc$ploidy[keys])
  if (length(p) == 1) p else 0
}

# dosages expected from show_genotypes()
oracle_dos <- function(keys, loci, imputed) {
  d <- orc$dos[keys, loci, drop = FALSE]
  if (imputed) {
    for (i in seq_along(keys)) {
      if (orc$has_imp[keys[i]]) d[i, ] <- orc$imp[keys[i], loci]
    }
  }
  d
}

oracle_counts <- function(d, keys, groups = NULL) {
  w <- ifelse(orc$pseudo[keys], 0.5, 1)
  copies <- orc$ploidy[keys]
  if (is.null(groups)) groups <- rep(1L, length(keys))
  groups <- as.integer(factor(groups))
  ng <- max(groups)
  alt <- valid <- matrix(0, ncol(d), ng)
  for (g in seq_len(ng)) {
    rows <- which(groups == g)
    for (j in seq_len(ncol(d))) {
      v <- d[rows, j]
      ok <- !is.na(v)
      alt[j, g] <- sum(w[rows][ok] * v[ok])
      valid[j, g] <- sum(copies[rows][ok])
    }
  }
  list(alt = alt, valid = valid, freq = ifelse(valid > 0, alt / valid, NA))
}

oracle_het <- function(d, keys) {
  p <- orc$ploidy[keys]
  vapply(seq_along(keys), function(i) {
    v <- d[i, ]
    v <- v[!is.na(v)]
    sum(v > 0 & v < p[i]) / length(v)
  }, numeric(1))
}

# PLINK's flat-missing IBS proportion
oracle_ibs <- function(d) {
  n <- nrow(d)
  out <- matrix(NA_real_, n, n)
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      ok <- !is.na(d[i, ]) & !is.na(d[j, ])
      out[i, j] <- 1 - sum(abs(d[i, ok] - d[j, ok])) / (2 * sum(ok))
    }
  }
  out
}

# the checks ------------------------------------------------------------------
ploidy_msgs <- c(
  "only works on diploid data", "only works on diploid or pseudohaploid",
  "does not support pseudohaploid", "code of data of higher ploidy"
)
is_ploidy_error <- function(e) {
  inherits(e, "error") &&
    any(vapply(ploidy_msgs, grepl, logical(1), x = conditionMessage(e),
      fixed = TRUE))
}
try_quiet <- function(expr) {
  tryCatch(suppressWarnings(suppressMessages(expr)),
    error = function(e) e
  )
}
same_num <- function(a, b, tol = 1e-8) {
  a <- unname(as.numeric(a))
  b <- unname(as.numeric(b))
  length(a) == length(b) && identical(is.na(a), is.na(b)) &&
    all(abs(a[!is.na(a)] - b[!is.na(b)]) < tol)
}

# reference PCA (diploid data, set in the runners) for predict()
ref_pca <- NULL

# the checks of a gen_tibble against the oracle; returns a character vector
# of problems. `prev_label` is the expected label when no individual is left.
# `heavy` adds the slower checks (gt_pca(), predict(), gt_as_plink(),
# windows_indiv_roh(), pairwise_king()).
check_gt <- function(x, prev_label = NULL, heavy = FALSE) {
  problems <- character(0)
  add <- function(...) problems <<- c(problems, paste0(...))
  if (!inherits(x, "gen_tbl")) add("CLASS: not a gen_tbl (", paste(class(x), collapse = "/"), ")")
  g <- x$genotypes
  if (!inherits(g, "vctrs_bigSNP")) {
    add("CLASS: genotypes is not a vctrs_bigSNP")
    return(problems)
  }
  keys <- gt_keys(x)
  rows <- vctrs::vec_data(g)
  if (!identical(unname(is.na(keys)), unname(is.na(rows)))) {
    add("NA: NA genotypes and NA keys differ")
  }
  label <- attr(g, "ploidy")
  want <- oracle_label(keys)
  # (a column whose rows were all set to NA holds no individual: its label is
  # not checked; an empty subset keeps the label it had)
  if (is.null(want) && length(keys) == 0) want <- prev_label
  if (!is.null(want) && !identical(as.numeric(label), as.numeric(want))) {
    add("LABEL: ", format(label), " expected ", want)
  }
  ok_rows <- !is.na(keys) & !is.na(rows)
  # rows without an individual have no ploidy
  if (any(is.na(rows))) {
    ipn <- try_quiet(indiv_ploidy(x))
    if (inherits(ipn, "error")) {
      add("ERROR indiv_ploidy with NA rows: ", conditionMessage(ipn))
    } else if (!all(is.na(ipn[is.na(rows)]))) {
      add("INDIV_PLOIDY: NA rows get a ploidy (", paste(ipn[is.na(rows)], collapse = ","), ")")
    }
  }
  problems <- c(problems, check_raw(x))
  if (!all(ok_rows)) {
    # analyses are only checked without NA rows
    x <- x[ok_rows, ]
    g <- x$genotypes
    keys <- keys[ok_rows]
  }
  if (length(keys) == 0) {
    return(problems)
  }
  loci <- loci_names(x)
  imputed <- isTRUE(gt_has_imputed(x)) && isTRUE(gt_uses_imputed(x))
  want_d <- oracle_dos(keys, loci, imputed)
  # ploidy of the individuals
  ip <- try_quiet(indiv_ploidy(x))
  want_p <- orc$ploidy[keys]
  if (inherits(ip, "error")) {
    add("ERROR indiv_ploidy: ", conditionMessage(ip))
  } else if (!same_num(ip, want_p)) {
    add("INDIV_PLOIDY: wrong (", paste(head(ip, 8), collapse = ","), " vs ",
      paste(head(want_p, 8), collapse = ","), ")")
  }
  # genotypes
  sg <- try_quiet(show_genotypes(x))
  if (inherits(sg, "error")) {
    add("ERROR show_genotypes: ", conditionMessage(sg))
  } else if (!same_num(sg, want_d)) {
    add("GENOTYPES: decoded genotypes differ from the oracle")
  }
  # a single element with [[
  i1 <- sample(length(keys), 1)
  e1 <- try_quiet(g[[i1]])
  if (inherits(e1, "error")) {
    add("ERROR [[: ", conditionMessage(e1))
  } else if (!identical(as.numeric(attr(e1, "ploidy")),
    as.numeric(oracle_label(keys[i1])))) {
    add("LABEL [[: ", attr(e1, "ploidy"), " expected ", oracle_label(keys[i1]))
  }
  # allele frequencies (ungrouped)
  oc <- oracle_counts(want_d, keys)
  af <- try_quiet(loci_alt_freq(x))
  if (inherits(af, "error")) {
    add("ERROR loci_alt_freq: ", conditionMessage(af))
  } else if (!same_num(af, oc$freq)) {
    add("FREQ: loci_alt_freq differs from the oracle")
  }
  ac <- try_quiet(loci_alt_freq(x, as_counts = TRUE))
  if (inherits(ac, "error")) {
    add("ERROR loci_alt_freq(as_counts): ", conditionMessage(ac))
  } else if (!same_num(ac[, 1], oc$alt) || !same_num(ac[, 2], oc$valid)) {
    add("FREQ: loci_alt_freq(as_counts) differs from the oracle")
  }
  mf <- try_quiet(loci_maf(x))
  if (inherits(mf, "error")) {
    add("ERROR loci_maf: ", conditionMessage(mf))
  } else if (!same_num(mf, pmin(oc$freq, 1 - oc$freq))) {
    add("FREQ: loci_maf differs from the oracle")
  }
  # grouped frequencies (by population)
  pops <- x$population
  ogc <- oracle_counts(want_d, keys, groups = pops)
  xg <- dplyr::group_by(x, population)
  gm <- try_quiet(loci_alt_freq(xg, type = "matrix"))
  if (inherits(gm, "error")) {
    add("ERROR grouped loci_alt_freq: ", conditionMessage(gm))
  } else if (!same_num(unclass(gm), ogc$freq)) {
    add("FREQ: grouped loci_alt_freq differs from the oracle")
  }
  gc <- try_quiet(loci_alt_freq(xg, as_counts = TRUE, type = "list"))
  if (inherits(gc, "error")) {
    add("ERROR grouped loci_alt_freq(as_counts): ", conditionMessage(gc))
  } else {
    got_alt <- do.call(cbind, lapply(gc, function(m) m[, 1]))
    got_valid <- do.call(cbind, lapply(gc, function(m) m[, 2]))
    if (!same_num(got_alt, ogc$alt) || !same_num(got_valid, ogc$valid)) {
      add("FREQ: grouped loci_alt_freq(as_counts) differs from the oracle")
    }
  }
  gmf <- try_quiet(loci_maf(xg, type = "matrix"))
  if (inherits(gmf, "error")) {
    add("ERROR grouped loci_maf: ", conditionMessage(gmf))
  } else if (!same_num(unclass(gmf), pmin(ogc$freq, 1 - ogc$freq))) {
    add("FREQ: grouped loci_maf differs from the oracle")
  }
  # missingness
  im <- try_quiet(indiv_missingness(x, as_counts = TRUE))
  if (inherits(im, "error")) {
    add("ERROR indiv_missingness: ", conditionMessage(im))
  } else if (!same_num(im, rowSums(is.na(want_d)))) {
    add("MISS: indiv_missingness differs from the oracle")
  }
  lm <- try_quiet(loci_missingness(x, as_counts = TRUE))
  if (inherits(lm, "error")) {
    add("ERROR loci_missingness: ", conditionMessage(lm))
  } else if (!same_num(lm, colSums(is.na(want_d)))) {
    add("MISS: loci_missingness differs from the oracle")
  }
  # heterozygosity: refused for pseudohaploid data
  want_lab <- oracle_label(keys)
  het <- try_quiet(indiv_het_obs(x))
  if (want_lab == -2) {
    if (!is_ploidy_error(het)) add("GUARD indiv_het_obs: pseudohaploid data not refused")
  } else if (inherits(het, "error")) {
    add("ERROR indiv_het_obs: ", conditionMessage(het))
  } else if (!same_num(het, oracle_het(want_d, keys))) {
    add("HET: indiv_het_obs differs from the oracle")
  }
  # pairwise_ibs: diploid only
  ibs <- try_quiet(pairwise_ibs(x, as_matrix = TRUE))
  if (want_lab != 2) {
    if (!is_ploidy_error(ibs)) add("GUARD pairwise_ibs: label ", want_lab, " not refused")
  } else if (inherits(ibs, "error")) {
    add("ERROR pairwise_ibs: ", conditionMessage(ibs))
  } else {
    oi <- oracle_ibs(want_d)
    off <- row(oi) != col(oi)
    if (!same_num(unclass(ibs)[off], oi[off], 1e-6)) {
      add("IBS: pairwise_ibs differs from the oracle")
    }
  }
  if (heavy) problems <- c(problems, check_heavy(x, keys, want_lab, want_d))
  problems
}

# the raw bytes of the rows and loci held: without imputation, every missing
# genotype is stored in the missing byte of the code256 (its first NA byte);
# with imputation, bytes 0 to 6 (CODE_IMPUTE_PRED)
check_raw <- function(x) {
  g <- x$genotypes
  rows <- vctrs::vec_data(g)
  rows <- rows[!is.na(rows)]
  if (length(rows) == 0) return(character(0))
  fbm <- attr(g, "fbm")
  code <- fbm$code256
  raw <- fbm$copy(code = as.numeric(0:255))[rows, show_loci(x)$big_index, drop = FALSE]
  bytes <- unique(as.vector(raw))
  if (!is.null(attr(g, "imputed"))) {
    bad <- setdiff(bytes, 0:6)
    if (length(bad)) {
      return(paste0("RAW: imputed data with bytes ", paste(sort(bad), collapse = ",")))
    }
    return(character(0))
  }
  na_bytes <- which(is.na(code)) - 1
  bad <- setdiff(intersect(bytes, na_bytes), na_bytes[1])
  if (length(bad)) {
    return(paste0("RAW: missing genotypes in bytes ", paste(sort(bad), collapse = ","),
      " (missing byte ", na_bytes[1], ")"))
  }
  character(0)
}

check_heavy <- function(x, keys, want_lab, want_d) {
  problems <- character(0)
  add <- function(...) problems <<- c(problems, paste0(...))
  dip_pseudo <- want_lab %in% c(2, -2)
  high_code <- any(attr(x$genotypes, "fbm")$code256 > 2, na.rm = TRUE)
  # pairwise_king: diploid only
  kg <- try_quiet(pairwise_king(x, as_matrix = TRUE, n_cores = 1))
  if (want_lab != 2) {
    if (!is_ploidy_error(kg)) add("GUARD pairwise_king: label ", want_lab, " not refused")
  } else if (inherits(kg, "error")) {
    add("ERROR pairwise_king: ", conditionMessage(kg))
  }
  # windows_indiv_roh: diploid only
  if (nrow(x) >= 1) {
    roh <- try_quiet(windows_indiv_roh(x, window_snp = 5, min_snp = 3, min_kb = 1, n_cores = 1))
    if (want_lab != 2) {
      if (!is_ploidy_error(roh)) add("GUARD windows_indiv_roh: label ", want_lab, " not refused")
    } else if (is_ploidy_error(roh)) {
      add("GUARD windows_indiv_roh: refused label 2: ", conditionMessage(roh))
    }
  }
  # gt_pca: diploid or pseudohaploid
  if (nrow(x) >= 4) {
    pc <- try_quiet(gt_pca(x, k = 2, n_cores = 1))
    if (!dip_pseudo) {
      if (!is_ploidy_error(pc)) add("GUARD gt_pca: label ", want_lab, " not refused")
    } else if (high_code) {
      # (diploids stored with the code of mixed data: clear error)
      if (!(inherits(pc, "error") && grepl("gt_update_backingfile", conditionMessage(pc)))) {
        add("GUARD gt_pca: high code256 not refused clearly (",
          if (inherits(pc, "error")) conditionMessage(pc) else "accepted", ")")
      }
    } else if (inherits(pc, "error") &&
      (is_ploidy_error(pc) || grepl("not dosages", conditionMessage(pc)))) {
      # (other errors, e.g. too few positive eigenvalues with duplicated
      # individuals, are not about ploidy)
      add("ERROR gt_pca (label ", want_lab, ", high code ", high_code, "): ",
        conditionMessage(pc))
    }
  }
  # pairwise_grm(method = "plink"): diploid only, CODE_012
  if (nrow(x) >= 2) {
    gp <- try_quiet(pairwise_grm(x, method = "plink", n_cores = 1))
    if (want_lab != 2) {
      if (!is_ploidy_error(gp)) add("GUARD pairwise_grm(plink): label ", want_lab, " not refused")
    } else if (high_code) {
      if (!(inherits(gp, "error") && grepl("gt_update_backingfile", conditionMessage(gp)))) {
        add("GUARD pairwise_grm(plink): high code256 not refused clearly")
      }
    } else if (inherits(gp, "error") && is_ploidy_error(gp)) {
      add("ERROR pairwise_grm(plink): ", conditionMessage(gp))
    }
  }
  # predict on a diploid reference pca
  if (!is.null(ref_pca) && all(ref_pca$loci$name %in% loci_names(x))) {
    pr <- try_quiet(predict(ref_pca, new_data = x))
    if (!dip_pseudo) {
      if (!is_ploidy_error(pr)) add("GUARD predict.gt_pca: label ", want_lab, " not refused")
    } else if (inherits(pr, "error")) {
      add("ERROR predict.gt_pca (label ", want_lab, "): ", conditionMessage(pr))
    }
  }
  # gt_as_plink, with the genotypes read back
  f <- tempfile("plink_")
  bed <- try_quiet(gt_as_plink(x, file = f))
  if (!dip_pseudo) {
    if (!is_ploidy_error(bed)) add("GUARD gt_as_plink: label ", want_lab, " not refused")
  } else if (high_code) {
    if (!is_ploidy_error(bed)) add("GUARD gt_as_plink: high code256 not refused")
  } else if (inherits(bed, "error")) {
    add("ERROR gt_as_plink: ", conditionMessage(bed))
  } else if (!anyDuplicated(x$id)) {
    back <- try_quiet(gen_tibble(bed, quiet = TRUE, backingfile = tempfile("back_")))
    if (inherits(back, "error")) {
      add("ERROR reading back gt_as_plink: ", conditionMessage(back))
    } else {
      bd <- show_genotypes(back)
      # the bed of plink may swap alleles: compare after matching names
      ln <- loci_names(back)
      wd <- want_d[, ln, drop = FALSE]
      sw <- show_loci(back)$allele_alt != show_loci(x)$allele_alt[match(ln, loci_names(x))]
      wd[, which(sw)] <- 2 - wd[, which(sw)]
      if (!same_num(bd, wd)) add("PLINK: genotypes read back differ from the oracle")
    }
  }
  unlink(paste0(f, c(".bed", ".bim", ".fam")))
  problems
}

# gt_pseudohaploid() with the oracle's identification: individuals without
# heterozygotes among their non-missing genotypes (all loci) are pseudohaploid
op_pseudohaploid <- function(x) {
  keys <- x$key
  loci <- loci_names(x)
  imputed <- isTRUE(gt_has_imputed(x)) && isTRUE(gt_uses_imputed(x))
  y <- gt_pseudohaploid(x, test_n_loci = NULL)
  rekey(y, function(e, i) {
    d <- oracle_dos(keys[i], loci, imputed)
    v <- d[!is.na(d)]
    is_pseudo <- length(v) > 0 && !any(v > 0 & v < 2)
    e$pseudo <- is_pseudo
    e$ploidy <- if (is_pseudo) 1 else 2
    e
  })
}

# impute (mode) and use the imputed genotypes; the oracle takes the imputed
# values from the result, after checking they agree with the observed ones
op_impute <- function(x) {
  y <- gt_impute_simple(x, method = "mode", n_cores = 1)
  gt_set_imputed(y, set = TRUE) # (changes the shared FBM, returns the column)
  sg <- show_genotypes(y)
  colnames(sg) <- loci_names(y)
  keys <- x$key
  y <- rekey(y, function(e, i) {
    obs <- e$dos[1, colnames(sg)]
    if (anyNA(sg[i, ]) || any(sg[i, !is.na(obs)] != obs[!is.na(obs)])) {
      stop("HARNESS: imputed values disagree with the observed ones")
    }
    e$imp[1, ] <- e$dos[1, ]
    e$imp[1, colnames(sg)] <- sg[i, ]
    e$has_imp <- TRUE
    e
  })
  y
}

# the datasets ------------------------------------------------------------------
build_datasets <- function(seed = 1, tag = "") {
  set.seed(seed)
  ds <- list()
  make_gt0 <- make_gt
  make_gt <- function(prefix, ...) make_gt0(paste0(tag, prefix), ...)
  ds$dip <- make_gt("d", rep(2, 12))
  ds$pseudo <- op_pseudohaploid(
    make_gt("ps", rep(2, 12), pseudo = rep(c(FALSE, FALSE, TRUE), 4))
  )
  ds$trip <- make_gt("t", rep(3, 9))
  ds$tetra <- make_gt("q", rep(4, 9))
  ds$mix24 <- make_gt("m24_", rep(c(2, 4, 2), 4))
  ds$mix124 <- make_gt("m124_", rep(c(1, 2, 4, 2), 3))
  ds$mix236 <- make_gt("m236_", rep(c(2, 3, 6), 4))
  # mixed 2/4 data with all-missing loci and individuals
  pl <- rep(c(2, 4, 2), 4)
  d <- sim_dosages(pl)
  d[, c(5, 17)] <- NA
  d[c(3, 4), ] <- NA
  ds$allmiss <- make_gt("am", pl, dos = d)
  # mixed 2/4 data whose diploids include pseudohaploids (flagged by
  # gt_pseudohaploid() once the diploids are selected)
  ds$mix24ps <- make_gt("m24p_", rep(c(2, 4, 2), 4),
    pseudo = rep(c(FALSE, FALSE, TRUE), 4)
  )
  # imputed diploid data
  ds$imputed <- op_impute(make_gt("im", rep(2, 12)))
  # imputed pseudohaploid data
  ds$imp_pseudo <- op_impute(op_pseudohaploid(
    make_gt("ip", rep(2, 9), pseudo = rep(c(FALSE, TRUE, FALSE), 3))
  ))
  ds
}
