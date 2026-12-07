#!/usr/bin/env Rscript
# Evaluate GRM diagonal corrections for pseudohaploid individuals in
# gt_pca(method = "partial").
#
# Compares four treatments of pseudohaploid GRM diagonal entries (leaving
# diploid diagonal entries unchanged, as in PLINK 1.9):
#   - "none"      : raw diagonal G_ii (expected value 2 under HWE/structure)
#   - "minus_one" : G_ii - 1 (subtract constant expected extra variance)
#   - "half"      : G_ii / 2 (algebraically equal to GCTA's diagonal summand
#                   (g^2 - (1 + 2 f) g + 2 f^2) / (2 f (1 - f)) for 0/2
#                   genotypes; expectation 1 under HWE, 4x lower variance than
#                   "minus_one", non-negative, works with monomorphic loci)
#   - "one"       : replace pseudohaploid diagonal with 1 (zero diagonal noise)
#
# Usage (environment variables; all optional with sensible defaults):
#   TPG_LIB        library path containing the branch build of tidypopgen
#                  (if unset, uses the default library or pkgload::load_all())
#   TPG_SRC        path to tidypopgen source checkout if using load_all()
#   MODES          comma-separated list from:
#                    sim          - controlled hierarchical BN simulation
#                    neareast     - NearEastPublic (West Eurasian modern + aDNA)
#                    hgdp_sim     - real HGDP650 diploids -> 50%/90%/100% ph
#                    aadr_dg_sim  - real AADR .DG diploids -> 50%/90%/100% ph
#                    aadr         - real AADR mixed modern + ancient (filtered)
#                  default: "sim"
#   AADR_DIR       directory with aadr_v62.0.p1_1240k.gt, .anno, .ind
#                  default: "~/project_temp/claude/rnorne/article_data/aadr"
#   NEAREAST_DIR   directory with HumanOriginsPublic2068.geno and
#                  AncientLazaridis2016.geno
#                  default: "~/git/tidypopgen/vignettes/articles/data/NearEastPublic"
#   HGDP_GT        path to HGDP650 .gt file (optional; auto-detected if unset)
#   OUT_DIR        output directory for TSV/RDS summaries and temp FBMs
#                  default: tempdir()
#   NC             number of cores (default: 4)
#   K              number of PCs to evaluate (default: 20)
#   ENGINE         GRM engine: "auto", "blas", "blas_single", "internal"
#                  (default: "auto")
#   MIN_GENO       minimum genotyped loci per individual in AADR (default: 30000)
#   AADR_SUBSET_N  optional cap on AADR individuals for faster testing
#                  (0 = use all passing MIN_GENO; default: 0)
#   SEED           random seed (default: 42)

# --- 1. Configuration and package loading ------------------------------------

get_env <- function(name, default = "") {
  val <- Sys.getenv(name, unset = "")
  if (nzchar(val)) val else default
}

tpg_lib <- get_env("TPG_LIB")
tpg_src <- get_env("TPG_SRC")
if (nzchar(tpg_lib)) {
  suppressPackageStartupMessages(library(tidypopgen, lib.loc = tpg_lib))
} else if (nzchar(tpg_src)) {
  suppressPackageStartupMessages(
    pkgload::load_all(tpg_src, export_all = FALSE, quiet = TRUE)
  )
} else {
  suppressPackageStartupMessages(library(tidypopgen))
}

ns <- asNamespace("tidypopgen")
modes <- strsplit(get_env("MODES", "sim"), ",", fixed = TRUE)[[1]] |> trimws()
aadr_dir <- path.expand(
  get_env("AADR_DIR", "~/project_temp/claude/rnorne/article_data/aadr")
)
neareast_dir <- path.expand(
  get_env(
    "NEAREAST_DIR",
    "~/git/tidypopgen/vignettes/articles/data/NearEastPublic"
  )
)
hgdp_gt_path <- path.expand(get_env("HGDP_GT", ""))
out_dir <- path.expand(get_env("OUT_DIR", tempdir()))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
tmp_fbm_dir <- file.path(out_dir, "tmp_fbm")
dir.create(tmp_fbm_dir, recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(tmp_fbm_dir, recursive = TRUE), add = TRUE)

n_cores <- as.integer(get_env("NC", "4"))
k_eval <- as.integer(get_env("K", "20"))
engine_req <- get_env("ENGINE", "auto")
min_geno <- as.integer(get_env("MIN_GENO", "30000"))
aadr_subset_n <- as.integer(get_env("AADR_SUBSET_N", "0"))
seed <- as.integer(get_env("SEED", "42"))

cat("====================================================================\n")
cat("Pseudohaploid GRM diagonal experiment\n")
cat(sprintf(
  "tidypopgen %s | modes: %s | n_cores: %d | K: %d | engine: %s | seed: %d\n",
  as.character(utils::packageVersion("tidypopgen")),
  paste(modes, collapse = ","), n_cores, k_eval, engine_req, seed
))
cat("out_dir:", out_dir, "\n")
cat("====================================================================\n")

# --- 2. Core GRM / PCA / evaluation helpers ----------------------------------

# Compute the raw PLINK GRM once (using tidypopgen's compiled kernel) so all
# four diagonal treatments can be compared in seconds even on 16k+ individuals.
compute_raw_grm <- function(gt, nc = n_cores, eng = engine_req) {
  gt <- ns$.gt_autosomes_only(gt)
  ns$local_blas_threads(nc)
  engine <- ns$grm_engine(eng)
  bs <- ns$grm_block_size(nrow(gt))
  t0 <- proc.time()
  scaling <- ns$pca_scaling(gt, NULL, nc)
  grm <- ns$grm_plink(
    gt,
    center = scaling$center, scale = scaling$scale,
    n_cores = nc, block_size = bs, engine = engine, stop_empty = TRUE
  )
  el <- (proc.time() - t0)[["elapsed"]]
  n_empty <- attr(grm, "n_empty")
  if (n_empty > 0) {
    stop(n_empty, " pairs share no genotyped locus; filter individuals first.")
  }
  is_ph <- if (ns$is_pseudohaploid(gt)) {
    indiv_ploidy(gt) == 1
  } else {
    rep(FALSE, nrow(gt))
  }
  list(
    grm = grm,
    scaling = scaling,
    m = nrow(show_loci(gt)),
    n_missing = attr(grm, "n_missing"),
    is_ph = is_ph,
    id = gt$id,
    elapsed_grm = el
  )
}

# Eigendecompose a GRM after applying one of the four diagonal treatments
decompose_grm <- function(raw, k, method, nc = n_cores) {
  grm <- raw$grm
  is_ph <- raw$is_ph
  if (any(is_ph)) {
    if (method == "half") {
      diag(grm)[is_ph] <- diag(grm)[is_ph] / 2
    } else if (method == "minus_one") {
      diag(grm)[is_ph] <- diag(grm)[is_ph] - 1
    } else if (method == "one") {
      diag(grm)[is_ph] <- 1
    }
  }
  ns$local_blas_threads(nc)
  n_ind <- nrow(grm)
  k_use <- min(k, n_ind - 2L)
  if (k_use > n_ind / 4) {
    eig <- eigen(grm, symmetric = TRUE)
    vals <- eig$values[seq_len(k_use)]
    vecs <- eig$vectors[, seq_len(k_use), drop = FALSE]
  } else {
    eig <- RSpectra::eigs_sym(grm, k_use, which = "LA")
    vals <- eig$values
    vecs <- eig$vectors
  }
  # Positive eigenvalues -> singular values and PCA scores (u * d)
  pos <- vals > 0
  d <- rep(NA_real_, k_use)
  d[pos] <- sqrt(vals[pos] * raw$m)
  scores <- sweep(vecs, 2, ifelse(pos, d, 0), "*")
  rownames(scores) <- raw$id
  rownames(vecs) <- raw$id
  d_vec <- diag(grm)
  list(
    method = method,
    values = vals,
    d = d,
    u = vecs,
    scores = scores,
    trace = sum(d_vec),
    var_pct = 100 * vals / sum(d_vec),
    diag_dip_mean = if (any(!is_ph)) mean(d_vec[!is_ph]) else NA_real_,
    diag_dip_sd = if (sum(!is_ph) > 1) stats::sd(d_vec[!is_ph]) else NA_real_,
    diag_ph_mean = if (any(is_ph)) mean(d_vec[is_ph]) else NA_real_,
    diag_ph_sd = if (sum(is_ph) > 1) stats::sd(d_vec[is_ph]) else NA_real_,
    diag_ph_min = if (any(is_ph)) min(d_vec[is_ph]) else NA_real_,
    diag_ph_max = if (any(is_ph)) max(d_vec[is_ph]) else NA_real_,
    n_nonpos = sum(!pos)
  )
}

# Orthogonal Procrustes alignment of matrix X onto Y: min_R || X R - Y ||_F
procrustes_align <- function(x_mat, y_mat) {
  sv <- svd(crossprod(x_mat, y_mat))
  rot <- sv$u %*% t(sv$v)
  x_mat %*% rot
}

# Compare estimated PCA scores (n x K) against reference scores (n x K)
# over a chosen PC window `pcs` (e.g. 1:3, 1:10, 5:10, 1:20).
eval_window <- function(s_hat, u_hat, s_ref, is_ph, pcs, label) {
  pcs <- pcs[pcs <= ncol(s_hat) & pcs <= ncol(s_ref)]
  if (length(pcs) == 0) return(NULL)
  xh <- s_hat[, pcs, drop = FALSE]
  xr <- s_ref[, pcs, drop = FALSE]
  uh <- u_hat[, pcs, drop = FALSE]
  keep <- stats::complete.cases(xh, xr)
  xh <- xh[keep, , drop = FALSE]
  xr <- xr[keep, , drop = FALSE]
  uh <- uh[keep, , drop = FALSE]
  ph <- is_ph[keep]
  dip <- !ph

  # Per-PC absolute correlation (before Procrustes)
  per_pc_cor <- vapply(seq_along(pcs), function(j) {
    if (stats::sd(xh[, j]) == 0 || stats::sd(xr[, j]) == 0) return(NA_real_)
    abs(stats::cor(xh[, j], xr[, j]))
  }, numeric(1))

  # Canonical correlations (principal angles between subspaces)
  cc <- tryCatch(
    stats::cancor(xh, xr)$cor,
    error = function(e) rep(NA_real_, length(pcs))
  )

  # Procrustes-aligned RMSE (normalised by RMS of reference scores in window)
  xh_al <- procrustes_align(xh, xr)
  ref_rms <- sqrt(mean(xr^2))
  rmse_all <- sqrt(mean((xh_al - xr)^2))
  rmse_dip <- if (any(dip)) sqrt(mean((xh_al[dip, ] - xr[dip, ])^2)) else NA_real_
  rmse_ph <- if (any(ph)) sqrt(mean((xh_al[ph, ] - xr[ph, ])^2)) else NA_real_

  # Norm ratio (distance from origin: >1 means inflated, <1 means shrunk)
  n_hat <- sqrt(rowSums(xh^2))
  n_ref <- sqrt(rowSums(xr^2))
  ok_norm <- n_ref > 1e-12
  ratio_dip <- if (any(dip & ok_norm)) {
    stats::median(n_hat[dip & ok_norm] / n_ref[dip & ok_norm])
  } else {
    NA_real_
  }
  ratio_ph <- if (any(ph & ok_norm)) {
    stats::median(n_hat[ph & ok_norm] / n_ref[ph & ok_norm])
  } else {
    NA_real_
  }
  rel_infl <- if (!is.na(ratio_dip) && !is.na(ratio_ph) && ratio_dip > 0) {
    ratio_ph / ratio_dip
  } else {
    ratio_ph
  }

  # Outlier hijacking: max single-individual squared eigenvector loading u_{ik}^2
  max_u2_all <- max(uh^2)
  max_u2_idx <- which(uh^2 == max_u2_all, arr.ind = TRUE)[1, 1]
  max_u2_is_ph <- ph[max_u2_idx]

  data.frame(
    window = label,
    n_pcs = length(pcs),
    cor_mean = mean(per_pc_cor, na.rm = TRUE),
    cor_min = min(per_pc_cor, na.rm = TRUE),
    cancor_mean = mean(cc, na.rm = TRUE),
    cancor_min = min(cc, na.rm = TRUE),
    nrmse_all = rmse_all / ref_rms,
    nrmse_dip = rmse_dip / ref_rms,
    nrmse_ph = rmse_ph / ref_rms,
    norm_ratio_dip = ratio_dip,
    norm_ratio_ph = ratio_ph,
    rel_infl_ph_dip = rel_infl,
    max_u2 = max_u2_all,
    max_u2_is_ph = max_u2_is_ph,
    stringsAsFactors = FALSE
  )
}

# Run all 4 diagonal methods on a raw GRM and compare against reference scores
compare_methods <- function(dataset_name, raw, ref_scores, ref_values = NULL,
                            k = k_eval, windows = NULL) {
  methods <- c("none", "minus_one", "half", "one")
  if (is.null(windows)) {
    k_eff <- min(k, ncol(ref_scores))
    windows <- list("PC1-3" = 1:3)
    if (k_eff >= 4) {
      k10 <- min(10L, k_eff)
      windows[[paste0("PC4-", k10)]] <- 4:k10
      windows[[paste0("PC1-", k10)]] <- 1:k10
    }
    if (k_eff >= 11) {
      k20 <- min(20L, k_eff)
      windows[[paste0("PC11-", k20)]] <- 11:k20
      windows[[paste0("PC1-", k20)]] <- 1:k20
    }
  }
  diag_rows <- list()
  metric_rows <- list()
  eig_rows <- list()

  for (meth in methods) {
    res <- decompose_grm(raw, k = k, method = meth)
    diag_rows[[meth]] <- data.frame(
      dataset = dataset_name,
      method = meth,
      n_ind = nrow(raw$grm),
      n_ph = sum(raw$is_ph),
      n_dip = sum(!raw$is_ph),
      m_loci = raw$m,
      miss_pct = 100 * raw$n_missing / (as.numeric(nrow(raw$grm)) * raw$m),
      diag_dip_mean = res$diag_dip_mean,
      diag_dip_sd = res$diag_dip_sd,
      diag_ph_mean = res$diag_ph_mean,
      diag_ph_sd = res$diag_ph_sd,
      diag_ph_min = res$diag_ph_min,
      diag_ph_max = res$diag_ph_max,
      trace = res$trace,
      var_pc1_pct = res$var_pct[1],
      var_pc1_10_pct = sum(res$var_pct[seq_len(min(10, length(res$var_pct)))]),
      n_nonpos = res$n_nonpos,
      stringsAsFactors = FALSE
    )

    k_show <- min(k, length(res$values), ncol(ref_scores))
    per_cor <- vapply(seq_len(k_show), function(j) {
      keep <- stats::complete.cases(res$scores[, j], ref_scores[, j])
      abs(stats::cor(res$scores[keep, j], ref_scores[keep, j]))
    }, numeric(1))
    eig_rows[[meth]] <- data.frame(
      dataset = dataset_name,
      method = meth,
      pc = seq_len(k_show),
      eigenvalue = res$values[seq_len(k_show)],
      ref_eigenvalue = if (!is.null(ref_values)) {
        ref_values[seq_len(k_show)]
      } else {
        NA_real_
      },
      var_pct = res$var_pct[seq_len(k_show)],
      abs_cor_ref = per_cor,
      stringsAsFactors = FALSE
    )

    for (wname in names(windows)) {
      ev <- eval_window(
        res$scores, res$u, ref_scores, raw$is_ph,
        pcs = windows[[wname]], label = wname
      )
      if (!is.null(ev)) {
        ev$dataset <- dataset_name
        ev$method <- meth
        metric_rows[[paste0(meth, "_", wname)]] <- ev
      }
    }
  }

  diag_df <- do.call(rbind, diag_rows)
  metric_df <- do.call(rbind, metric_rows)
  eig_df <- do.call(rbind, eig_rows)
  rownames(diag_df) <- NULL
  rownames(metric_df) <- NULL
  rownames(eig_df) <- NULL

  cat("\n---", dataset_name, ": Diagonal & Trace Summary ---\n")
  print(
    diag_df[, c(
      "method", "diag_dip_mean", "diag_ph_mean", "diag_ph_sd",
      "diag_ph_min", "diag_ph_max", "var_pc1_pct", "var_pc1_10_pct"
    )],
    digits = 4, row.names = FALSE
  )
  cat("\n---", dataset_name, ": Accuracy vs Reference (by PC window) ---\n")
  print(
    metric_df[, c(
      "window", "method", "cor_mean", "cancor_mean",
      "nrmse_dip", "nrmse_ph", "rel_infl_ph_dip", "max_u2", "max_u2_is_ph"
    )],
    digits = 4, row.names = FALSE
  )
  list(diag = diag_df, metrics = metric_df, eigs = eig_df)
}

# Build a new gen_tibble from a diploid gen_tibble, randomly converting a
# chosen subset of individuals to pseudohaploids (sampling 1 of their 2 alleles
# at heterozygous sites) and optionally applying per-individual missingness.
pseudohaploidize_gt <- function(dip_gt, is_ph, miss_rate = rep(0, nrow(dip_gt)),
                                tag = "phsim") {
  dip_gt <- ns$.gt_autosomes_only(dip_gt)
  geno <- show_genotypes(dip_gt)
  n <- nrow(geno)
  m <- ncol(geno)
  for (i in which(is_ph)) {
    g <- geno[i, ]
    het <- which(g == 1L)
    if (length(het) > 0) {
      g[het] <- 2L * stats::rbinom(length(het), 1L, 0.5)
    }
    geno[i, ] <- g
  }
  for (i in seq_len(n)) {
    if (miss_rate[i] > 0) {
      geno[i, stats::runif(m) < miss_rate[i]] <- NA_integer_
    }
  }
  loci_df <- show_loci(dip_gt) |>
    as.data.frame() |>
    dplyr::select(-"big_index")
  meta_df <- data.frame(
    id = dip_gt$id,
    population = if ("population" %in% names(dip_gt)) {
      dip_gt$population
    } else {
      "pop"
    },
    stringsAsFactors = FALSE
  )
  bf <- file.path(tmp_fbm_dir, paste0(tag, "_", sample.int(1e8, 1)))
  out_gt <- gen_tibble(
    x = geno, indiv_meta = meta_df, loci = loci_df,
    backingfile = bf, quiet = TRUE
  )
  # Mark pseudohaploid individuals explicitly via gt_pseudohaploid()
  out_gt <- gt_pseudohaploid(out_gt, test_n_loci = NULL)
  # Remove loci that became monomorphic after masking/pseudohaploidization
  out_gt <- select_loci_if(out_gt, loci_maf(genotypes, n_cores = n_cores) > 0)
  out_gt
}

# Run the controlled diploid -> pseudohaploid benchmark on any diploid
# gen_tibble (simulated, HGDP650, or AADR .DG)
run_controlled_diploid_bench <- function(dip_gt, prefix, k = k_eval) {
  results <- list()
  dip_gt <- ns$.gt_autosomes_only(dip_gt)
  dip_gt <- select_loci_if(dip_gt, loci_maf(genotypes, n_cores = n_cores) > 0)
  n <- nrow(dip_gt)
  cat(sprintf(
    "\n[Controlled bench: %s] N=%d diploids, M=%d autosomal polymorphic loci\n",
    prefix, n, nrow(show_loci(dip_gt))
  ))

  # Truth: diploid PCA (all diploids, no added missingness)
  raw_true <- compute_raw_grm(dip_gt)
  truth <- decompose_grm(raw_true, k = k, method = "none")
  cat(sprintf(
    "Truth eigenvalues[1..10]: %s\n",
    paste(round(truth$values[seq_len(min(10, length(truth$values)))], 2),
      collapse = ", "
    )
  ))

  # Also verify that gt_pca(..., pseudohaploid_diag = "half") matches
  # decompose_grm(..., method = "half") on the first scenario
  configs <- list(
    list(name = "50pct_ph_complete", frac = 0.5, miss_max = 0.0),
    list(name = "50pct_ph_miss0_80", frac = 0.5, miss_max = 0.8),
    list(name = "90pct_ph_miss0_80", frac = 0.9, miss_max = 0.8),
    list(name = "100pct_ph_miss0_80", frac = 1.0, miss_max = 0.8)
  )

  for (cfg in configs) {
    set.seed(seed)
    n_ph <- round(n * cfg$frac)
    is_ph <- rep(FALSE, n)
    if (n_ph > 0) is_ph[sample.int(n, n_ph)] <- TRUE
    miss_rate <- if (cfg$miss_max > 0) {
      ifelse(is_ph, stats::runif(n, 0.05, cfg$miss_max), 0)
    } else {
      rep(0, n)
    }
    sim_gt <- pseudohaploidize_gt(
      dip_gt, is_ph = is_ph, miss_rate = miss_rate,
      tag = paste0(prefix, "_", cfg$name)
    )
    raw_obs <- compute_raw_grm(sim_gt)
    label <- paste0(prefix, "_", cfg$name)
    results[[label]] <- compare_methods(
      label, raw_obs,
      ref_scores = truth$scores, ref_values = truth$values, k = k
    )
    # Sanity check: verify gt_pca(pseudohaploid_diag = "half") matches
    if (cfg$name == "50pct_ph_complete" && n <= 1200) {
      k_chk <- min(5L, k)
      pca_api <- gt_pca(
        sim_gt, k = k_chk, engine = engine_req, n_cores = n_cores,
        pseudohaploid_diag = "half"
      )
      dec_half <- decompose_grm(raw_obs, k = k_chk, method = "half")
      max_diff <- max(abs(pca_api$d - dec_half$d))
      cat(sprintf(
        "[Sanity check] gt_pca(pseudohaploid_diag='half') vs helper max|d|: %.2e\n",
        max_diff
      ))
    }
  }
  results
}

# Build modern-diploid + lsqproject reference scores for real mixed modern/aDNA
build_lsq_reference <- function(gt_all, is_ph, k = k_eval) {
  gt_all <- ns$.gt_autosomes_only(gt_all)
  mod_gt <- gt_all[!is_ph, ]
  anc_gt <- gt_all[is_ph, ]
  # Filter to loci polymorphic in the modern reference
  mod_freq <- loci_alt_freq(mod_gt, n_cores = n_cores)
  keep_loci <- which(is.finite(mod_freq) & mod_freq > 0 & mod_freq < 1)
  mod_gt <- select_loci(mod_gt, dplyr::all_of(keep_loci))
  anc_gt <- select_loci(anc_gt, dplyr::all_of(keep_loci))
  k_use <- min(k, nrow(mod_gt) - 2L)
  cat(sprintf(
    "[lsqproject ref] %d moderns, %d ancients, %d polymorphic modern loci, k=%d\n",
    nrow(mod_gt), nrow(anc_gt), length(keep_loci), k_use
  ))
  mod_pca <- gt_pca(
    mod_gt, k = k_use, engine = engine_req, n_cores = n_cores
  )
  mod_scores <- predict(mod_pca, as_matrix = TRUE)
  anc_scores <- suppressWarnings(predict(
    mod_pca,
    new_data = anc_gt, project_method = "least_squares",
    n_cores = n_cores, as_matrix = TRUE
  ))
  ref_scores <- matrix(NA_real_, nrow = nrow(gt_all), ncol = k_use)
  rownames(ref_scores) <- gt_all$id
  ref_scores[!is_ph, ] <- mod_scores
  ref_scores[is_ph, ] <- anc_scores
  list(
    scores = ref_scores,
    values = mod_pca$d^2 / nrow(show_loci(mod_gt)),
    n_na_proj = sum(is.na(anc_scores[, 1]))
  )
}

# --- 3. Experiments ----------------------------------------------------------

all_results <- list()

# (A) Synthetic multi-scale hierarchical Balding-Nichols simulation (U-shaped SFS)
if ("sim" %in% modes) {
  cat("\n#################### MODE: sim ####################\n")
  set.seed(seed)
  m_sim <- 15000L
  n_per_pop <- rep(40L, 8L) # 320 individuals across 8 hierarchical pops
  p0 <- pmin(pmax(stats::rbeta(m_sim, 0.3, 0.3), 0.005), 0.995)
  rbeta_bn <- function(p, fst) {
    a <- p * (1 - fst) / fst
    b <- (1 - p) * (1 - fst) / fst
    pmin(pmax(stats::rbeta(length(p), a, b), 1e-6), 1 - 1e-6)
  }
  p_l1 <- rbind(rbeta_bn(p0, 0.08), rbeta_bn(p0, 0.08))
  p_l2 <- matrix(0, 4, m_sim)
  for (i in 1:2) {
    p_l2[2 * i - 1, ] <- rbeta_bn(p_l1[i, ], 0.03)
    p_l2[2 * i, ] <- rbeta_bn(p_l1[i, ], 0.03)
  }
  p_pop <- matrix(0, 8, m_sim)
  for (i in 1:4) {
    p_pop[2 * i - 1, ] <- rbeta_bn(p_l2[i, ], 0.012)
    p_pop[2 * i, ] <- rbeta_bn(p_l2[i, ], 0.012)
  }
  n_tot <- sum(n_per_pop)
  pop_id <- rep(paste0("pop", 1:8), times = n_per_pop)
  geno_dip <- matrix(0L, n_tot, m_sim)
  for (i in seq_len(n_tot)) {
    p_row <- p_pop[as.integer(sub("pop", "", pop_id[i])), ]
    geno_dip[i, ] <- stats::rbinom(m_sim, 2L, p_row)
  }
  loci_df <- data.frame(
    name = paste0("rs", seq_len(m_sim)),
    chromosome = 1L,
    position = seq_len(m_sim) * 100L,
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "T",
    stringsAsFactors = FALSE
  )
  meta_df <- data.frame(
    id = paste0("ind", seq_len(n_tot)),
    population = pop_id,
    stringsAsFactors = FALSE
  )
  sim_dip_gt <- gen_tibble(
    x = geno_dip, indiv_meta = meta_df, loci = loci_df,
    backingfile = file.path(tmp_fbm_dir, "sim_dip"), quiet = TRUE
  )
  res_sim <- run_controlled_diploid_bench(
    sim_dip_gt, prefix = "sim_hier8", k = min(k_eval, 10L)
  )
  all_results <- c(all_results, res_sim)

  # Also test confounded pops (4 pops 100% diploid, 4 pops 100% pseudohaploid)
  set.seed(seed + 1L)
  raw_true <- compute_raw_grm(
    select_loci_if(sim_dip_gt, loci_maf(genotypes, n_cores = n_cores) > 0)
  )
  truth_sim <- decompose_grm(raw_true, k = min(k_eval, 10L), method = "none")
  is_ph_conf <- as.integer(sub("pop", "", sim_dip_gt$population)) %% 2L == 0L
  miss_conf <- ifelse(is_ph_conf, stats::runif(n_tot, 0.1, 0.85), 0)
  conf_gt <- pseudohaploidize_gt(
    sim_dip_gt, is_ph = is_ph_conf, miss_rate = miss_conf, tag = "sim_conf"
  )
  raw_conf <- compute_raw_grm(conf_gt)
  all_results[["sim_hier8_confounded"]] <- compare_methods(
    "sim_hier8_confounded", raw_conf,
    ref_scores = truth_sim$scores, ref_values = truth_sim$values,
    k = min(k_eval, 10L)
  )
  # Verify algebraic identity: GCTA h(g, f) == G_ii / 2 on first sim dataset
  if (nrow(sim_dip_gt) <= 500) {
    geno_chk <- show_genotypes(conf_gt)
    f_chk <- loci_alt_freq(conf_gt, n_cores = n_cores)
    g_ph <- geno_chk[is_ph_conf, , drop = FALSE]
    h_gcta <- sweep(
      g_ph^2 - sweep(g_ph, 2, 1 + 2 * f_chk, "*"),
      2, 2 * f_chk^2, "+"
    )
    h_gcta <- sweep(h_gcta, 2, 2 * f_chk * (1 - f_chk), "/")
    h_gcta[!is.finite(h_gcta)] <- 0
    gcta_d <- rowSums(h_gcta) / rowSums(!is.na(g_ph))
    cat(sprintf(
      "[Algebraic check] max |GCTA_h(g, f) - G_ii/2| on pseudohaploids: %.2e\n",
      max(abs(gcta_d - diag(raw_conf$grm)[is_ph_conf] / 2))
    ))
  }
}

# (B) NearEastPublic: modern West Eurasian diploids + AncientLazaridis2016
if ("neareast" %in% modes) {
  cat("\n#################### MODE: neareast ####################\n")
  ho_path <- file.path(neareast_dir, "HumanOriginsPublic2068.geno")
  anc_path <- file.path(neareast_dir, "AncientLazaridis2016.geno")
  if (!file.exists(ho_path) || !file.exists(anc_path)) {
    stop("NearEastPublic files not found in: ", neareast_dir)
  }
  ho_modern <- gen_tibble(
    ho_path,
    backingfile = file.path(tmp_fbm_dir, "ne_ho"), quiet = TRUE
  )
  ancient <- gen_tibble(
    anc_path,
    backingfile = file.path(tmp_fbm_dir, "ne_anc"), quiet = TRUE
  )
  ancient <- gt_pseudohaploid(ancient, test_n_loci = 100000)

  west_eurasian_pops <- c(
    "Abkhasian", "Adygei", "Albanian", "Armenian", "Assyrian", "Balkar",
    "Basque", "BedouinA", "BedouinB", "Belarusian", "Bulgarian",
    "Canary_Islander", "Chechen", "Croatian", "Cypriot", "Czech", "Druze",
    "English", "Estonian", "Finnish", "French", "Georgian", "German", "Greek",
    "Hungarian", "Icelandic", "Iranian", "Irish", "Irish_Ulster",
    "Italian_North", "Italian_South", "Jew_Ashkenazi", "Jew_Georgian",
    "Jew_Iranian", "Jew_Iraqi", "Jew_Libyan", "Jew_Moroccan", "Jew_Tunisian",
    "Jew_Turkish", "Jew_Yemenite", "Jordanian", "Kumyk", "Lebanese_Christian",
    "Lebanese", "Lebanese_Muslim", "Lezgin", "Lithuanian", "Maltese",
    "Mordovian", "North_Ossetian", "Norwegian", "Orcadian", "Palestinian",
    "Polish", "Romanian", "Russian", "Sardinian", "Saudi", "Scottish",
    "Shetlandic", "Sicilian", "Sorb", "Spanish_North", "Spanish", "Syrian",
    "Turkish", "Ukrainian"
  )
  sample_remove <- c(
    "Mota", "Denisovan", "Chimp", "Mbuti.DG", "Altai", "Vi_merge", "Clovis",
    "Kennewick", "Chuvash", "Ust_Ishim", "AG2", "MA1", "MezE", "hg19ref",
    "Kostenki14"
  )
  ho_we <- ho_modern[ho_modern$population %in% west_eurasian_pops, ]
  anc_we <- ancient[!ancient$population %in% sample_remove, ]

  ne_merged <- rbind(
    ho_we, anc_we,
    backingfile = file.path(tmp_fbm_dir, "ne_merged"), quiet = TRUE
  )
  stopifnot(ns$is_pseudohaploid(ne_merged))
  ne_merged <- ns$.gt_autosomes_only(ne_merged)
  # Filter individuals with at least 10,000 genotyped loci so all pairs overlap
  n_loci_ne <- nrow(show_loci(ne_merged))
  geno_cnt <- n_loci_ne - indiv_missingness(
    ne_merged, as_counts = TRUE, n_cores = n_cores
  )
  ne_merged <- ne_merged[geno_cnt >= 10000, ]
  ne_merged <- select_loci_if(
    ne_merged, loci_maf(genotypes, n_cores = n_cores) > 0
  )
  is_ph_ne <- indiv_ploidy(ne_merged) == 1
  cat(sprintf(
    "NearEastPublic merged: N=%d (dip=%d, ph=%d), M=%d\n",
    nrow(ne_merged), sum(!is_ph_ne), sum(is_ph_ne), nrow(show_loci(ne_merged))
  ))

  ref_ne <- build_lsq_reference(ne_merged, is_ph = is_ph_ne, k = k_eval)
  raw_ne <- compute_raw_grm(ne_merged)
  all_results[["neareast_joint_vs_lsq"]] <- compare_methods(
    "neareast_joint_vs_lsq", raw_ne,
    ref_scores = ref_ne$scores, ref_values = ref_ne$values, k = k_eval
  )
  # Also test all-pseudohaploid subset against lsqproject
  ne_ph_only <- ne_merged[is_ph_ne, ]
  ne_ph_only <- select_loci_if(
    ne_ph_only, loci_maf(genotypes, n_cores = n_cores) > 0
  )
  raw_ne_ph <- compute_raw_grm(ne_ph_only)
  all_results[["neareast_ph_only_vs_lsq"]] <- compare_methods(
    "neareast_ph_only_vs_lsq", raw_ne_ph,
    ref_scores = ref_ne$scores[is_ph_ne, , drop = FALSE],
    ref_values = ref_ne$values, k = min(k_eval, nrow(ne_ph_only) - 2L)
  )
}

# (C) HGDP650 controlled simulation on real modern diploids
if ("hgdp_sim" %in% modes) {
  cat("\n#################### MODE: hgdp_sim ####################\n")
  if (!nzchar(hgdp_gt_path) || !file.exists(hgdp_gt_path)) {
    stop("Set HGDP_GT to an existing HGDP650 .gt file for mode 'hgdp_sim'.")
  }
  hgdp_gt <- gt_load(hgdp_gt_path)
  res_hgdp <- run_controlled_diploid_bench(hgdp_gt, prefix = "hgdp650", k = k_eval)
  all_results <- c(all_results, res_hgdp)
}

# (D) AADR .DG controlled simulation (real modern diploids from AADR)
if ("aadr_dg_sim" %in% modes) {
  cat("\n#################### MODE: aadr_dg_sim ####################\n")
  aadr_gt_path <- file.path(aadr_dir, "aadr_v62.0.p1_1240k.gt")
  if (!file.exists(aadr_gt_path)) {
    stop("AADR .gt file not found: ", aadr_gt_path)
  }
  aadr_gt <- gt_load(aadr_gt_path)
  aadr_gt <- ns$.gt_autosomes_only(aadr_gt)
  # Identify diploid shotgun (.DG) modern samples
  is_dg <- grepl("\\.DG$", aadr_gt$id)
  if (ns$is_pseudohaploid(aadr_gt)) {
    is_dg <- is_dg & (indiv_ploidy(aadr_gt) == 2)
  }
  dg_gt <- aadr_gt[is_dg, ]
  # Keep high-completeness .DG diploids (> 90% genotyped) for clean truth
  m_aadr <- nrow(show_loci(dg_gt))
  miss_dg <- indiv_missingness(dg_gt, as_counts = FALSE, n_cores = n_cores)
  dg_gt <- dg_gt[miss_dg < 0.10, ]
  # Subsample if huge (> 1000 .DG) so the 4 controlled variants run quickly
  if (nrow(dg_gt) > 1000) {
    set.seed(seed)
    dg_gt <- dg_gt[sort(sample.int(nrow(dg_gt), 1000)), ]
  }
  # Thin loci if > 200k? Keep up to 200k evenly spaced loci for fast in-memory
  # pseudohaploidization (800 MB RAM instead of 5 GB)
  m_cur <- nrow(show_loci(dg_gt))
  if (m_cur > 200000) {
    idx_loci <- round(seq(1, m_cur, length.out = 200000))
    dg_gt <- select_loci(dg_gt, dplyr::all_of(idx_loci))
  }
  res_dg <- run_controlled_diploid_bench(
    dg_gt, prefix = "aadr_dg", k = k_eval
  )
  all_results <- c(all_results, res_dg)
}

# (E) Real AADR mixed modern diploids + ancient pseudohaploids (NORNE dataset)
if ("aadr" %in% modes) {
  cat("\n#################### MODE: aadr ####################\n")
  aadr_gt_path <- file.path(aadr_dir, "aadr_v62.0.p1_1240k.gt")
  if (!file.exists(aadr_gt_path)) {
    stop("AADR .gt file not found: ", aadr_gt_path)
  }
  aadr_gt <- gt_load(aadr_gt_path)
  aadr_gt <- ns$.gt_autosomes_only(aadr_gt)
  m_aadr <- nrow(show_loci(aadr_gt))
  geno_cnt <- m_aadr - indiv_missingness(
    aadr_gt, as_counts = TRUE, n_cores = n_cores
  )
  keep <- geno_cnt >= min_geno
  aadr_gt <- aadr_gt[keep, ]
  if (aadr_subset_n > 0 && nrow(aadr_gt) > aadr_subset_n) {
    set.seed(seed)
    aadr_gt <- aadr_gt[sort(sample.int(nrow(aadr_gt), aadr_subset_n)), ]
  }
  if (!ns$is_pseudohaploid(aadr_gt)) {
    cat("Marking pseudohaploids with gt_pseudohaploid(test_n_loci = NULL)...\n")
    aadr_gt <- gt_pseudohaploid(aadr_gt, test_n_loci = NULL)
  }
  is_ph_aadr <- indiv_ploidy(aadr_gt) == 1
  cat(sprintf(
    "AADR (>= %d loci): N=%d (dip=%d, ph=%d [%.1f%%]), M=%d\n",
    min_geno, nrow(aadr_gt), sum(!is_ph_aadr), sum(is_ph_aadr),
    100 * mean(is_ph_aadr), nrow(show_loci(aadr_gt))
  ))
  # Cross-check ploidy label against .DG suffix
  is_dg_id <- grepl("\\.DG$", aadr_gt$id)
  cat("Cross-tab of indiv_ploidy == 1 vs .DG suffix:\n")
  print(table(is_ph = is_ph_aadr, is_dg = is_dg_id))

  # Optional: attach .anno metadata if present for diagnostics
  anno_path <- file.path(aadr_dir, "v62.0.p1_1240k_public.anno")
  if (file.exists(anno_path)) {
    cat("Found AADR .anno file:", anno_path, "\n")
  }

  # Reference: modern diploid PCA + lsqproject of pseudohaploids
  ref_aadr <- build_lsq_reference(aadr_gt, is_ph = is_ph_aadr, k = k_eval)
  raw_aadr <- compute_raw_grm(aadr_gt)
  cat(sprintf("AADR raw GRM computed in %.1f s\n", raw_aadr$elapsed_grm))
  all_results[["aadr_joint_vs_lsq"]] <- compare_methods(
    "aadr_joint_vs_lsq", raw_aadr,
    ref_scores = ref_aadr$scores, ref_values = ref_aadr$values, k = k_eval
  )
}

# --- 4. Save combined results ------------------------------------------------

if (length(all_results) > 0) {
  diag_all <- do.call(rbind, lapply(all_results, `[[`, "diag"))
  metrics_all <- do.call(rbind, lapply(all_results, `[[`, "metrics"))
  eigs_all <- do.call(rbind, lapply(all_results, `[[`, "eigs"))
  rownames(diag_all) <- NULL
  rownames(metrics_all) <- NULL
  rownames(eigs_all) <- NULL

  utils::write.table(
    diag_all, file.path(out_dir, "pseudohaploid_diag_summary.tsv"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  utils::write.table(
    metrics_all, file.path(out_dir, "pseudohaploid_diag_metrics.tsv"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  utils::write.table(
    eigs_all, file.path(out_dir, "pseudohaploid_diag_eigs.tsv"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  saveRDS(all_results, file.path(out_dir, "pseudohaploid_diag_results.rds"))
  cat("\nSaved results to:", out_dir, "\n")
}
