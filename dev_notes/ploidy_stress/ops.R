# The operations of the random sequences. Each takes the current gen_tibble
# `x` and returns the new one; an operation that must be refused calls
# expect_refusal(), which returns the class "refused" when the operation
# errors as intended (the sequence then goes on with x), and a failure
# otherwise. Pieces of x are taken at random; `other_gt(x)` gives a dataset of
# another FBM on the same loci.

refused <- function(msg) structure(list(msg = msg), class = "refused")
# run `expr`, which should fail; `ploidy_only`: the error must be a ploidy one
expect_refusal <- function(expr, what, ploidy_only = FALSE) {
  r <- try_quiet(expr)
  if (inherits(r, "error")) {
    if (ploidy_only && !is_ploidy_error(r)) {
      stop("UNCLEAR REFUSAL ", what, ": ", conditionMessage(r))
    }
    return(refused(conditionMessage(r)))
  }
  stop("NOT REFUSED: ", what)
}

# pseudohaploid genotypes cast into genotypes that are not pseudohaploid
# (rows_update(), x[i, ] <- y, vec_assign(), rows_append() with the diploids
# first, ...) are refused with a clear error since e934b480: `ok` says
# whether the value holds pseudohaploids and the target does not; the result,
# if not refused, is checked as usual
cast_log <- c(refused = 0, accepted = 0)
cast_refusal_ok <- function(target_keys, value_keys) {
  isTRUE(oracle_label(value_keys) == -2) && !isTRUE(oracle_label(target_keys) == -2)
}
maybe_refused <- function(expr, ok) {
  r <- tryCatch(suppressWarnings(suppressMessages(expr)), error = function(e) e)
  if (inherits(r, "error")) {
    if (ok && grepl("pseudohaploid genotypes can not be cast", conditionMessage(r))) {
      cast_log[["refused"]] <<- cast_log[["refused"]] + 1
      return(refused(conditionMessage(r)))
    }
    stop(r)
  }
  if (ok) cast_log[["accepted"]] <<- cast_log[["accepted"]] + 1
  r
}

rand_rows <- function(n, min = 1) {
  if (n == 0) return(integer(0))
  sample(n, sample(seq(min(min, n), n), 1))
}
# a subset of the rows of x: random, or the individuals of one ploidy
piece <- function(x) {
  n <- nrow(x)
  if (stats::runif(1) < 0.5) {
    p <- orc$ploidy[x$key]
    ps <- orc$pseudo[x$key]
    cls <- paste(p, ps)
    pick <- sample(unique(cls), 1)
    which(cls == pick)
  } else {
    rand_rows(n)
  }
}

# the root of the lineage of x (same FBM and attributes, possibly individuals
# that x no longer holds), set by the runner
cur_root <- NULL
# a piece (tibble) to combine with x: rows of x, or of the root on the loci
# of x
src_piece <- function(x) {
  if (!is.null(cur_root) && stats::runif(1) < 0.5) {
    r <- cur_root
    if (!identical(loci_names(r), loci_names(x))) {
      r <- select_loci(r, dplyr::all_of(loci_names(x)))
    }
    r <- dplyr::select(r, dplyr::all_of(names(x)))
    return(r[piece(r), ])
  }
  x[piece(x), ]
}

# a dataset of another FBM on the loci of x, with new ids
other_pool <- NULL
other_gt <- function(x, which = NULL) {
  if (is.null(which)) which <- sample(names(other_pool), 1)
  o <- other_pool[[which]]
  o <- select_loci(o, dplyr::all_of(loci_names(x)))
  o[!o$id %in% x$id, ]
}

ops <- list(
  br_pos = function(x) x[sample(nrow(x), sample(1:(nrow(x) + 3), 1), replace = TRUE), ],
  br_neg = function(x) {
    if (nrow(x) < 3) return(x)
    x[-sample(nrow(x), sample(1:(nrow(x) - 2), 1)), ]
  },
  br_lgl = function(x) {
    keep <- stats::runif(nrow(x)) > 0.3
    keep[sample(nrow(x), 1)] <- TRUE
    x[keep, ]
  },
  br_rev = function(x) x[rev(seq_len(nrow(x))), ],
  slice = function(x) dplyr::slice(x, sample(nrow(x), sample(1:nrow(x), 1))),
  slice_head = function(x) dplyr::slice_head(x, n = sample(1:nrow(x), 1)),
  slice_tail = function(x) dplyr::slice_tail(x, n = sample(1:nrow(x), 1)),
  slice_sample = function(x) dplyr::slice_sample(x, n = nrow(x) + 2, replace = TRUE),
  slice_min = function(x) dplyr::slice_min(x, key, n = sample(1:nrow(x), 1)),
  head = function(x) head(x, sample(1:nrow(x), 1)),
  tail = function(x) tail(x, sample(1:nrow(x), 1)),
  filter_pop = function(x) {
    p <- sample(unique(as.character(x$population)), 1)
    dplyr::filter(x, population == p)
  },
  filter_ploidy = function(x) {
    # a user filtering individuals of one ploidy
    p <- sample(unique(indiv_ploidy(x)), 1)
    dplyr::filter(x, indiv_ploidy(genotypes) == p)
  },
  filter_not_ploidy = function(x) {
    p <- sample(unique(indiv_ploidy(x)), 1)
    out <- dplyr::filter(x, indiv_ploidy(genotypes) != p)
    if (nrow(out) == 0) x else out
  },
  arrange = function(x) dplyr::arrange(x, dplyr::desc(key)),
  arrange_grouped = function(x) {
    dplyr::group_by(x, population) |>
      dplyr::arrange(id, .by_group = TRUE) |>
      dplyr::ungroup()
  },
  distinct = function(x) dplyr::distinct(x[c(seq_len(nrow(x)), 1), ]),
  distinct_id = function(x) dplyr::distinct(x, id, .keep_all = TRUE),
  sample_n = function(x) dplyr::sample_n(x, nrow(x), replace = TRUE),
  split_unsplit = function(x) {
    f <- x$population
    s <- split(x, f)
    out <- tryCatch(unsplit(s, f), error = function(e) e)
    # (base unsplit() fails on duplicated row names, not a ploidy matter)
    if (inherits(out, "error") && grepl("row.names", conditionMessage(out))) {
      return(x)
    }
    if (inherits(out, "error")) stop(out)
    out
  },
  split_bind = function(x) {
    s <- split(x, x$population)
    dplyr::bind_rows(rev(s))
  },
  group_filter = function(x) {
    dplyr::group_by(x, population) |>
      dplyr::filter(dplyr::row_number() <= 2) |>
      dplyr::ungroup()
  },
  group_slice = function(x) {
    dplyr::group_by(x, population) |>
      dplyr::slice(1) |>
      dplyr::ungroup()
  },
  group_mutate = function(x) {
    dplyr::group_by(x, population) |>
      dplyr::mutate(n_pop = dplyr::n(), genotypes = rev(genotypes), key = rev(key)) |>
      dplyr::ungroup() |>
      dplyr::select(-n_pop)
  },
  group_reframe = function(x) {
    out <- dplyr::group_by(x, population) |>
      dplyr::reframe(id = rev(id), key = rev(key), genotypes = rev(genotypes))
    restore_genotypes_tbl(out)
  },
  group_summarise = function(x) {
    out <- dplyr::group_by(x, population) |>
      dplyr::summarise(id = id[1], key = key[1], genotypes = genotypes[1])
    restore_genotypes_tbl(out)
  },
  group_split = function(x) {
    s <- dplyr::group_split(dplyr::group_by(x, population))
    dplyr::bind_rows(rev(s))
  },
  group_map = function(x) {
    s <- dplyr::group_map(dplyr::group_by(x, population), ~ .x[nrow(.x):1, ], .keep = TRUE)
    dplyr::bind_rows(s)
  },
  group_modify = function(x) {
    out <- dplyr::group_by(x, population) |>
      dplyr::group_modify(~ .x[nrow(.x):1, ]) |>
      dplyr::ungroup()
    if (!inherits(out, "gen_tbl")) out <- restore_genotypes_tbl(out)
    out
  },
  nest_unnest = function(x) {
    out <- dplyr::group_by(x, population) |>
      tidyr::nest() |>
      tidyr::unnest(data) |>
      dplyr::ungroup()
    if (!inherits(out, "gen_tbl")) out <- restore_genotypes_tbl(out)
    out
  },
  left_join = function(x) {
    meta <- data.frame(id = sample(x$id), extra = 1)
    dplyr::left_join(x, meta, by = "id") |> dplyr::select(-extra)
  },
  inner_join = function(x) {
    meta <- data.frame(id = x$id[rand_rows(nrow(x))])
    dplyr::inner_join(x, meta, by = "id")
  },
  semi_join = function(x) {
    meta <- data.frame(id = x$id[rand_rows(nrow(x))])
    dplyr::semi_join(x, meta, by = "id")
  },
  anti_join = function(x) {
    meta <- data.frame(id = x$id[sample(nrow(x), 1)])
    out <- dplyr::anti_join(x, meta, by = "id")
    if (nrow(out) == 0) x else out
  },
  right_join_na = function(x) {
    # adds rows with NA genotypes
    meta <- data.frame(id = c(x$id[rand_rows(nrow(x))], "nobody"))
    dplyr::right_join(x, meta, by = "id")
  },
  full_join_na = function(x) {
    meta <- data.frame(id = c(sample(x$id), "nobody2"))
    dplyr::full_join(x, meta, by = "id")
  },
  join_meta_left = function(x) {
    # the gen_tibble on the right of a join
    meta <- data.frame(id = x$id[rand_rows(nrow(x))])
    out <- dplyr::left_join(meta, x, by = "id")
    restore_genotypes_tbl(tibble::as_tibble(out))
  },
  bind_rows_same = function(x) dplyr::bind_rows(src_piece(x), src_piece(x)),
  vec_rbind_same = function(x) vctrs::vec_rbind(src_piece(x), src_piece(x)),
  assign_na = function(x) {
    i <- sample(nrow(x), 1)
    x$genotypes[i] <- NA
    x$key[i] <- NA
    x
  },
  assign_na_dbl = function(x) {
    i <- sample(nrow(x), 1)
    x[["genotypes"]][[i]] <- NA
    x$key[i] <- NA
    x
  },
  vec_c_column = function(x) {
    a <- src_piece(x)
    b <- src_piece(x)
    g <- vctrs::vec_c(a$genotypes, b$genotypes)
    out <- dplyr::bind_rows(dplyr::select(a, -genotypes), dplyr::select(b, -genotypes))
    out$genotypes <- g
    restore_genotypes_tbl(out)
  },
  vec_slice = function(x) vctrs::vec_slice(x, sample(nrow(x), nrow(x), replace = TRUE)),
  vec_assign_rows = function(x) {
    i <- sample(nrow(x), min(2, nrow(x)))
    s <- src_piece(x)
    j <- rep_len(seq_len(nrow(s)), length(i))
    maybe_refused(vctrs::vec_assign(x, i, s[j, ]), cast_refusal_ok(x$key, s$key[j]))
  },
  vec_assign_col = function(x) {
    i <- sample(nrow(x), min(2, nrow(x)))
    s <- src_piece(x)
    j <- rep_len(seq_len(nrow(s)), length(i))
    g <- maybe_refused(vctrs::vec_assign(x$genotypes, i, s$genotypes[j]),
      cast_refusal_ok(x$key, s$key[j]))
    if (inherits(g, "refused")) return(g)
    x$genotypes <- g
    x$key[i] <- s$key[j]
    x
  },
  rbind_df_same = function(x) {
    out <- rbind(as.data.frame(src_piece(x)), as.data.frame(src_piece(x)))
    restore_genotypes_tbl(out)
  },
  rows_append = function(x) {
    a <- src_piece(x)
    b <- src_piece(x)
    maybe_refused(dplyr::rows_append(a, b), cast_refusal_ok(a$key, b$key))
  },
  rows_insert = function(x) {
    a <- src_piece(x)
    b <- src_piece(x)
    maybe_refused(dplyr::rows_insert(a, b, by = "key", conflict = "ignore"),
      cast_refusal_ok(a$key, b$key[!b$key %in% a$key]) || cast_refusal_ok(a$key, b$key))
  },
  rows_update = function(x) {
    # the genotypes (and keys) of rows b replace those of rows a
    a <- sample(nrow(x), min(2, nrow(x)))
    s <- src_piece(x)
    y <- s[rep_len(seq_len(nrow(s)), length(a)), ]
    y$id <- x$id[a]
    y <- dplyr::distinct(y, id, .keep_all = TRUE)
    maybe_refused(dplyr::rows_update(x, y |> dplyr::select(id, key, genotypes), by = "id"),
      cast_refusal_ok(x$key, y$key))
  },
  rows_upsert = function(x) {
    a <- sample(nrow(x), min(2, nrow(x)))
    s <- src_piece(x)
    y <- s[rep_len(seq_len(nrow(s)), length(a)), ]
    y$id <- x$id[a]
    z <- src_piece(x)
    z$id <- paste0(z$id, "_new")
    y <- dplyr::distinct(dplyr::bind_rows(y, z), id, .keep_all = TRUE)
    maybe_refused(dplyr::rows_upsert(x, y |> dplyr::select(id, population, key, genotypes), by = "id"),
      cast_refusal_ok(x$key, y$key))
  },
  set_union = function(x) {
    a <- src_piece(x)
    b <- src_piece(x)
    maybe_refused(dplyr::union(a, b), cast_refusal_ok(a$key, b$key))
  },
  set_union_all = function(x) {
    a <- src_piece(x)
    b <- src_piece(x)
    maybe_refused(dplyr::union_all(a, b), cast_refusal_ok(a$key, b$key))
  },
  set_intersect = function(x) {
    a <- src_piece(x)
    b <- src_piece(x)
    out <- maybe_refused(dplyr::intersect(a, b), cast_refusal_ok(a$key, b$key))
    if (inherits(out, "refused")) return(out)
    if (nrow(out) == 0) x else out
  },
  set_setdiff = function(x) {
    out <- dplyr::setdiff(x, x[sample(nrow(x), 1), ])
    if (nrow(out) == 0) x else out
  },
  assign_bracket = function(x) {
    i <- sample(nrow(x), min(2, nrow(x)))
    s <- src_piece(x)
    j <- rep_len(seq_len(nrow(s)), length(i))
    x$genotypes[i] <- s$genotypes[j]
    x$key[i] <- s$key[j]
    x
  },
  assign_dbl_bracket = function(x) {
    i <- sample(nrow(x), 1)
    s <- src_piece(x)
    j <- sample(nrow(s), 1)
    x[["genotypes"]][[i]] <- s$genotypes[[j]]
    x$key[i] <- s$key[j]
    x
  },
  assign_rows_tibble = function(x) {
    i <- sample(nrow(x), min(2, nrow(x)))
    s <- src_piece(x)
    j <- rep_len(seq_len(nrow(s)), length(i))
    maybe_refused({
      x[i, ] <- s[j, ]
      x
    }, cast_refusal_ok(x$key, s$key[j]))
  },
  if_else = function(x) {
    s <- src_piece(x)
    j <- rep_len(sample(nrow(s)), nrow(x))
    cond <- stats::runif(nrow(x)) < 0.5
    x$genotypes <- dplyr::if_else(cond, x$genotypes, s$genotypes[j])
    x$key <- dplyr::if_else(cond, x$key, s$key[j])
    x
  },
  update_bk = function(x) {
    out <- gt_update_backingfile(x, backingfile = tempfile("upd_"), quiet = TRUE)
    # diploid or pseudohaploid data are stored with CODE_012 (unless imputed)
    lab <- oracle_label(x$key)
    if (!is.null(lab) && lab %in% c(2, -2) && is.null(attr(out$genotypes, "imputed")) &&
      !identical(attr(out$genotypes, "fbm")$code256, bigsnpr::CODE_012)) {
      stop("UPDATE CHECK: diploid data not stored with CODE_012")
    }
    out
  },
  save_load = function(x) {
    f <- tempfile("saved_")
    gt_save(x, file_name = f, quiet = TRUE)
    gt_load(paste0(f, ".gt"))
  },
  pseudohaploid = function(x) {
    lab <- oracle_label(x$key)
    if (lab %in% c(2, -2)) {
      op_pseudohaploid(x)
    } else {
      expect_refusal(gt_pseudohaploid(x, test_n_loci = NULL),
        "gt_pseudohaploid on label 0/polyploid",
        ploidy_only = TRUE
      )
    }
  },
  select_loci = function(x) {
    nm <- loci_names(x)
    if (length(nm) < 8) return(x)
    keep <- sample(nm, length(nm) - 2)
    select_loci(x, dplyr::all_of(keep))
  },
  select_loci_if = function(x) {
    if (count_loci(x) < 8) return(x)
    keep <- stats::runif(count_loci(x)) > 0.15
    select_loci_if(x, keep)
  },
  impute = function(x) {
    lab <- oracle_label(x$key)
    if (isTRUE(gt_has_imputed(x))) return(x)
    y <- gt_update_backingfile(x, backingfile = tempfile("pre_imp_"), quiet = TRUE)
    if (lab %in% c(2, -2)) {
      op_impute(y)
    } else {
      expect_refusal(gt_impute_simple(y, n_cores = 1), "gt_impute_simple on non-diploid")
    }
  },
  rbind_other = function(x) {
    o <- other_gt(x)
    lab_x <- oracle_label(x$key)
    lab_o <- oracle_label(o$key)
    if (lab_x %in% c(2, -2) && lab_o %in% c(2, -2)) {
      imp_x <- isTRUE(gt_has_imputed(x)) && isTRUE(gt_uses_imputed(x))
      imp_o <- isTRUE(gt_has_imputed(o)) && isTRUE(gt_uses_imputed(o))
      n_x <- nrow(x)
      out <- rbind(x, o, quiet = TRUE, backingfile = tempfile("rb_"))
      # the merged data keep only the observed genotypes, in CODE_012
      # (c1797990)
      if (!identical(attr(out$genotypes, "fbm")$code256, bigsnpr::CODE_012)) {
        stop("RBIND CHECK: the merged code256 is not CODE_012")
      }
      if (!is.null(attr(out$genotypes, "imputed"))) {
        stop("RBIND CHECK: the merged data are flagged as imputed")
      }
      rekey(out, function(e, i) {
        e$has_imp <- FALSE
        e
      })
    } else {
      expect_refusal(rbind(x, o, quiet = TRUE, backingfile = tempfile("rb_")),
        "rbind of non-diploid data",
        ploidy_only = TRUE
      )
    }
  },
  bind_rows_other = function(x) {
    o <- other_gt(x)
    expect_refusal(dplyr::bind_rows(x, o), "bind_rows of different FBMs")
  },
  vec_c_other = function(x) {
    o <- other_gt(x)
    expect_refusal(vctrs::vec_c(x$genotypes, o$genotypes), "vec_c of different FBMs")
  },
  assign_other = function(x) {
    o <- other_gt(x)
    expect_refusal({
      x$genotypes[1] <- o$genotypes[1]
      x
    }, "[<- of another FBM")
  },
  rows_append_other = function(x) {
    o <- other_gt(x)
    expect_refusal(dplyr::rows_append(x, o), "rows_append of different FBMs")
  }
)
