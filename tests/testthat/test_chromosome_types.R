# a small gen_tibble with autosomes, sex chromosomes and mtDNA, named in
# several ways
test_indiv_meta <- data.frame(
  id = c("a", "b", "c"),
  population = c("pop1", "pop1", "pop2")
)
test_genotypes <- rbind(
  c(1, 1, 0, 2, 2, 0, 2, 0),
  c(2, 1, 0, 1, 0, NA, 0, 2),
  c(2, 2, 0, 0, 2, 2, 2, 0)
)
test_loci <- data.frame(
  name = paste0("rs", 1:8),
  chromosome = c("1", "1", "23", "chrX", "chrX", "Y", "chrM", "PAR1"),
  position = as.integer(c(3, 5, 65, 1000, 3e6, 23, 456, 10)),
  genetic_dist = as.double(rep(0, 8)),
  allele_ref = c("A", "T", "C", "G", "C", "T", "A", "G"),
  allele_alt = c("T", "C", "G", "C", "G", "A", "G", "A")
)

test_that("chromosome types are recognised from names, not numbers", {
  test_gt <- gen_tibble(
    x = test_genotypes, loci = test_loci, indiv_meta = test_indiv_meta,
    quiet = TRUE, backingfile = tempfile()
  )
  expect_identical(
    as.character(loci_chromosome_types(test_gt)),
    c("autosome", "autosome", "autosome", "X", "X", "Y", "MT", "PAR")
  )
  expect_identical(
    levels(loci_chromosome_types(test_gt$genotypes)),
    c("autosome", "X", "Y", "Z", "W", "PAR", "MT")
  )
  # (sorted in the C locale, as the order of levels depends on the locale)
  types <- gt_chromosome_types(test_gt) %>%
    dplyr::arrange(chromosome, type)
  expect_identical(types$chromosome, c("1", "23", "PAR1", "Y", "chrM", "chrX"))
  expect_identical(
    as.character(types$type),
    c("autosome", "autosome", "PAR", "Y", "MT", "X")
  )
  expect_identical(types$n_loci, c(2L, 1L, 1L, 1L, 1L, 2L))
  # the types are found in a loci table subset
  test_gt <- test_gt %>%
    select_loci_if(loci_chromosome_types(genotypes) == "autosome")
  expect_identical(loci_names(test_gt), c("rs1", "rs2", "rs3"))
})

test_that("names of all lengths and encodings are classified", {
  # the names that can be recognised or declared are found in C++ (from
  # their length in bytes): short and long names, missing and non-ASCII
  # names, declared names longer than any recognised name, and a recognised
  # name declared as an autosome
  chr_names <- c(
    "1", "chrX", "chromosome_PAR1", "chromosome_PAR12", NA, "chrW",
    "contig_0000000001", "contig_0000000002", "chré",
    "contig_é_0000000003"
  )
  chr_types <- list(types = c(
    contig_0000000002 = "Y", chrW = "autosome",
    "contig_é_0000000003" = "MT"
  ))
  expect_identical(
    chromosome_name_type_index(chr_names),
    c(1L, 2L, 6L, 1L, 1L, 5L, 1L, 1L, 1L, 1L)
  )
  expect_identical(
    chromosome_name_type_index(chr_names, chr_types),
    c(1L, 2L, 6L, 1L, 1L, 1L, 1L, 3L, 1L, 7L)
  )
  # the same as a gen_tibble (a factor of chromosomes), whose loci of other
  # types are left out by the analyses of autosomes
  loci <- test_loci
  loci$chromosome <- chr_names[c(1, 7, 8, 2, 2, 10, 9, 4)]
  test_gt <- gen_tibble(
    x = test_genotypes, loci = loci, indiv_meta = test_indiv_meta,
    quiet = TRUE, backingfile = tempfile()
  ) %>%
    gt_set_chromosome_types(types = chr_types$types)
  expect_identical(
    as.character(loci_chromosome_types(test_gt)),
    c("autosome", "autosome", "Y", "X", "X", "MT", "autosome", "autosome")
  )
  expect_message(
    indiv_het_obs(test_gt),
    "4 loci on X, Y, MT are left out"
  )
})

test_that("gt_chromosome_types counts the loci of each chromosome and type", {
  # few chromosomes for many loci (a table of all the combinations), and
  # more chromosomes than a seventh of the loci (the loci of other types
  # than autosomes counted apart), each with a pseudo-autosomal region that
  # splits X in two rows
  sex_gt <- gen_tibble(
    test_path("testdata", "plink_sexcheck", "sexcheck.bed"),
    backingfile = tempfile(), quiet = TRUE
  )
  x_pos <- sort(show_loci(sex_gt)$position[show_loci(sex_gt)$chromosome == "X"])
  sex_gt <- gt_set_chromosome_types(sex_gt,
    par = data.frame(chromosome = "X", start = 0, end = x_pos[50])
  )
  small_gt <- gen_tibble(
    x = test_genotypes, loci = test_loci, indiv_meta = test_indiv_meta,
    quiet = TRUE, backingfile = tempfile()
  ) %>%
    gt_set_chromosome_types(par = "b37")
  for (test_gt in list(sex_gt, small_gt)) {
    # the same counts as dplyr::count() of the type of each locus (in the
    # order of the levels of the chromosomes, then of the types)
    expected <- dplyr::count(
      tibble::tibble(
        chromosome = show_loci(test_gt)$chromosome,
        type = loci_chromosome_types(test_gt)
      ),
      chromosome, type,
      name = "n_loci"
    )
    expected$chromosome <- as.character(expected$chromosome)
    expect_identical(
      as.data.frame(gt_chromosome_types(test_gt)),
      as.data.frame(expected)
    )
  }
  expect_identical(
    as.character(gt_chromosome_types(sex_gt)$type),
    c("autosome", "MT", "X", "PAR", "Y")
  )
})

test_that("gt_set_chromosome_types declares types and PARs", {
  test_gt <- gen_tibble(
    x = test_genotypes, loci = test_loci, indiv_meta = test_indiv_meta,
    quiet = TRUE, backingfile = tempfile()
  )
  # the human codes of PLINK
  human_gt <- gt_set_chromosome_types(test_gt, chr_set = "human")
  expect_identical(
    as.character(loci_chromosome_types(human_gt))[3],
    "X"
  )
  # explicit types take precedence, and bring chromosomes back to autosomes
  decl_gt <- gt_set_chromosome_types(test_gt,
    types = c("23" = "MT", chrX = "autosome"), chr_set = 22
  )
  expect_identical(
    as.character(loci_chromosome_types(decl_gt))[3:5],
    c("MT", "autosome", "autosome")
  )
  # a call without a declaration clears it
  expect_null(attr(gt_set_chromosome_types(decl_gt)$genotypes, "chr_types"))
  # pseudo-autosomal regions of a build (rs4 at 1000 is in PAR1 of b37)
  par_gt <- gt_set_chromosome_types(test_gt, par = "b37")
  expect_identical(
    as.character(loci_chromosome_types(par_gt))[4:5],
    c("PAR", "X")
  )
  par_types <- gt_chromosome_types(par_gt) %>%
    dplyr::filter(chromosome == "chrX")
  expect_identical(as.character(par_types$type), c("X", "PAR"))
  expect_identical(par_types$n_loci, c(1L, 1L))
  # or given for a chromosome (positions included)
  par_gt <- gt_set_chromosome_types(test_gt,
    par = data.frame(chromosome = "chrX", start = 1000, end = 3e6)
  )
  expect_identical(
    as.character(loci_chromosome_types(par_gt))[4:5],
    c("PAR", "PAR")
  )
  # bad declarations
  expect_error(
    gt_set_chromosome_types(test_gt, types = c("X", "Y")),
    "named character vector"
  )
  expect_error(
    gt_set_chromosome_types(test_gt, types = c("23" = "sex")),
    "should be one of"
  )
  expect_error(gt_set_chromosome_types(test_gt, chr_set = "dog"), "chr_set")
  expect_error(gt_set_chromosome_types(test_gt, par = "b39"), "'par'")
})

test_that("declared chromosome types are kept with the gen_tibble", {
  test_gt <- gen_tibble(
    x = test_genotypes, loci = test_loci, indiv_meta = test_indiv_meta,
    quiet = TRUE, backingfile = tempfile()
  ) %>%
    gt_set_chromosome_types(chr_set = "human", par = "b37")
  expected <- attr(test_gt$genotypes, "chr_types")
  # subsetting individuals and loci
  sub_gt <- test_gt %>%
    dplyr::filter(id != "b") %>%
    select_loci(-1)
  expect_identical(attr(sub_gt$genotypes, "chr_types"), expected)
  # saving and loading
  gt_file <- gt_save(test_gt, quiet = TRUE)[1]
  expect_identical(
    attr(gt_load(gt_file)$genotypes, "chr_types"),
    expected
  )
  # new backing files
  new_gt <- gt_update_backingfile(sub_gt,
    backingfile = tempfile(),
    quiet = TRUE
  )
  expect_identical(attr(new_gt$genotypes, "chr_types"), expected)
  # binding rows: the union of the declarations, which must agree
  other_gt <- gen_tibble(
    x = test_genotypes, loci = test_loci,
    indiv_meta = data.frame(id = c("d", "e", "f"), population = "pop3"),
    quiet = TRUE, backingfile = tempfile()
  ) %>%
    gt_set_chromosome_types(types = c(chrM = "MT", "26" = "MT"))
  bound_gt <- rbind(test_gt, other_gt,
    quiet = TRUE,
    backingfile = tempfile()
  )
  expect_identical(
    attr(bound_gt$genotypes, "chr_types")$types,
    c(expected$types, "chrM" = "MT")
  )
  other_gt <- gt_set_chromosome_types(other_gt, types = c("23" = "autosome"))
  expect_error(
    rbind(test_gt, other_gt, quiet = TRUE, backingfile = tempfile()),
    "different types"
  )
})

test_that("chromosome types are found for integer chromosomes", {
  vcf_path <- write_merge_vcf(c("a", "b"),
    data.frame(
      chrom = c("chr1", "chrX", "chrM"), pos = c(10, 20, 30),
      id = c("rs1", "rs2", "rs3"), ref = c("A", "C", "G"),
      alt = c("T", "G", "A")
    ),
    rbind(c("0/1", "1/1"), c("0/1", "1/1"), c("0/0", "1/1"))
  )
  test_gt <- gen_tibble(vcf_path,
    backingfile = tempfile(), quiet = TRUE,
    chromosomes_as_int = TRUE
  )
  expect_true(is.integer(show_loci(test_gt)$chromosome))
  expect_identical(
    as.character(loci_chromosome_types(test_gt)),
    c("autosome", "X", "MT")
  )
  expect_identical(
    gt_chromosome_types(test_gt)$chromosome,
    c("chr1", "chrX", "chrM")
  )
})

test_that("analyses of diploid autosomes leave out the other loci", {
  # the fixture of indiv_sex_check(): loci on 1, X, Y and MT, with two
  # populations
  sex_gt <- gen_tibble(
    test_path("testdata", "plink_sexcheck", "sexcheck.bed"),
    backingfile = tempfile(), quiet = TRUE
  )
  sex_gt$population <- rep(c("pop1", "pop2"), length.out = nrow(sex_gt))
  auto_gt <- sex_gt %>%
    select_loci_if(loci_chromosome_types(genotypes) == "autosome")
  msg <- "Using autosomal loci only: 215 loci on X, Y, MT are left out"
  # individual, pairwise and population statistics, and the PCA
  expect_message(het <- indiv_het_obs(sex_gt), msg)
  expect_identical(het, indiv_het_obs(auto_gt))
  expect_message(king <- pairwise_king(sex_gt), msg)
  expect_identical(king, pairwise_king(auto_gt))
  expect_message(pca <- gt_pca(sex_gt, k = 2), msg)
  expect_identical(pca$loci, gt_pca(auto_gt, k = 2)$loci)
  grouped_gt <- dplyr::group_by(sex_gt, population)
  grouped_auto_gt <- dplyr::group_by(auto_gt, population)
  expect_message(fst <- pairwise_pop_fst(grouped_gt), msg)
  expect_identical(fst, pairwise_pop_fst(grouped_auto_gt))
  expect_message(fis <- pop_fis(grouped_gt), msg)
  expect_identical(fis, pop_fis(grouped_auto_gt))
  # a single message when a function calls others
  expect_message(qc_report_indiv(sex_gt, kings_threshold = "first"), msg)
  # no message without loci of other types
  expect_no_message(indiv_het_obs(auto_gt))
  # declaring the sex chromosomes as autosomes keeps them
  all_gt <- gt_set_chromosome_types(sex_gt,
    types = c(X = "autosome", Y = "autosome", MT = "autosome")
  )
  expect_no_message(het_all <- indiv_het_obs(all_gt))
  expect_false(identical(het_all, het))
  # without autosomes
  x_gt <- sex_gt %>%
    select_loci_if(loci_chromosome_types(genotypes) == "X")
  expect_error(pairwise_king(x_gt), "there are no autosomal loci")
})

test_that("autosome filtering matches pre-filtered data across all families", {
  sex_gt <- gen_tibble(
    test_path("testdata", "plink_sexcheck", "sexcheck.bed"),
    backingfile = tempfile(), quiet = TRUE
  )
  # three populations so PBS and nwise SFS work too
  sex_gt$population <- rep(c("pop1", "pop2", "pop3"), length.out = nrow(sex_gt))
  auto_gt <- sex_gt |>
    select_loci_if(loci_chromosome_types(genotypes) == "autosome")
  grouped_gt <- dplyr::group_by(sex_gt, population)
  grouped_auto <- dplyr::group_by(auto_gt, population)
  msg <- "Using autosomal loci only: 215 loci on X, Y, MT are left out"

  # individual & QC (tbl_df, grouped, vctrs_bigSNP, single message)
  expect_message(
    v_het <- indiv_het_obs(sex_gt$genotypes, as_counts = TRUE),
    msg
  )
  expect_identical(v_het, indiv_het_obs(auto_gt$genotypes, as_counts = TRUE))
  expect_identical(
    suppressMessages(indiv_inbreeding(sex_gt)),
    indiv_inbreeding(auto_gt)
  )
  expect_identical(
    suppressMessages(indiv_inbreeding(sex_gt$genotypes)),
    indiv_inbreeding(auto_gt$genotypes)
  )
  expect_identical(
    suppressMessages(indiv_inbreeding(grouped_gt)),
    indiv_inbreeding(grouped_auto)
  )
  # qc_report_indiv emits exactly one message even with kings_threshold
  msgs <- testthat::capture_messages(
    qc_sex <- qc_report_indiv(grouped_gt, kings_threshold = "first")
  )
  expect_length(msgs, 1L)
  expect_match(msgs, msg)
  expect_identical(
    qc_sex,
    qc_report_indiv(grouped_auto, kings_threshold = "first")
  )

  # pairwise statistics (tbl_df, grouped, vctrs_bigSNP)
  expect_identical(
    suppressMessages(pairwise_king(sex_gt$genotypes, as_matrix = TRUE)),
    pairwise_king(auto_gt$genotypes, as_matrix = TRUE)
  )
  expect_identical(
    suppressMessages(pairwise_king(grouped_gt, as_matrix = TRUE)),
    pairwise_king(grouped_auto, as_matrix = TRUE)
  )
  expect_identical(
    suppressMessages(pairwise_ibs(sex_gt, type = "adjusted_counts")),
    pairwise_ibs(auto_gt, type = "adjusted_counts")
  )
  expect_identical(
    suppressMessages(pairwise_ibs(sex_gt$genotypes, as_matrix = TRUE)),
    pairwise_ibs(auto_gt$genotypes, as_matrix = TRUE)
  )
  expect_identical(
    suppressMessages(pairwise_dist(sex_gt, score = "nucleotide")),
    pairwise_dist(auto_gt, score = "nucleotide")
  )
  expect_identical(
    suppressMessages(pairwise_dist(sex_gt$genotypes, as_matrix = TRUE)),
    pairwise_dist(auto_gt$genotypes, as_matrix = TRUE)
  )
  expect_identical(
    suppressMessages(
      pairwise_allele_sharing(sex_gt$genotypes, as_matrix = TRUE)
    ),
    pairwise_allele_sharing(auto_gt$genotypes, as_matrix = TRUE)
  )
  expect_identical(
    suppressMessages(pairwise_grm(sex_gt, method = "WG17")),
    pairwise_grm(auto_gt, method = "WG17")
  )
  expect_identical(
    suppressMessages(pairwise_grm(sex_gt, method = "plink")),
    pairwise_grm(auto_gt, method = "plink")
  )

  # population statistics (default and by_locus = TRUE)
  expect_identical(
    suppressMessages(pop_het_obs(grouped_gt, include_global = TRUE)),
    pop_het_obs(grouped_auto, include_global = TRUE)
  )
  expect_identical(
    suppressMessages(pop_het_obs(grouped_gt, by_locus = TRUE)),
    pop_het_obs(grouped_auto, by_locus = TRUE)
  )
  expect_identical(
    suppressMessages(pop_het_exp(grouped_gt, by_locus = TRUE)),
    pop_het_exp(grouped_auto, by_locus = TRUE)
  )
  expect_identical(
    suppressMessages(pop_gene_div(grouped_gt)),
    pop_gene_div(grouped_auto)
  )
  expect_identical(
    suppressMessages(pop_fis(grouped_gt, method = "Nei87", by_locus = TRUE)),
    pop_fis(grouped_auto, method = "Nei87", by_locus = TRUE)
  )
  expect_identical(
    suppressMessages(pop_fis(grouped_gt, method = "WG17")),
    pop_fis(grouped_auto, method = "WG17")
  )
  expect_identical(
    suppressMessages(pop_fst(grouped_gt)),
    pop_fst(grouped_auto)
  )
  expect_identical(
    suppressMessages(pop_global_stats(grouped_gt)),
    pop_global_stats(grouped_auto)
  )
  expect_identical(
    suppressMessages(pop_global_stats(grouped_gt, by_locus = TRUE)),
    pop_global_stats(grouped_auto, by_locus = TRUE)
  )
  expect_identical(
    suppressMessages(pop_tajimas_d(sex_gt)),
    pop_tajimas_d(auto_gt)
  )
  expect_identical(
    suppressMessages(pop_tajimas_d(sex_gt$genotypes)),
    pop_tajimas_d(auto_gt$genotypes)
  )
  expect_identical(
    suppressMessages(pop_tajimas_d(grouped_gt)),
    pop_tajimas_d(grouped_auto)
  )
  expect_identical(
    suppressMessages(
      pairwise_pop_fst(grouped_gt, by_locus = TRUE, by_locus_type = "matrix")
    ),
    pairwise_pop_fst(grouped_auto, by_locus = TRUE, by_locus_type = "matrix")
  )
  expect_identical(
    suppressMessages(
      pairwise_pop_fst(grouped_gt, by_locus = TRUE, return_num_dem = TRUE)
    ),
    pairwise_pop_fst(grouped_auto, by_locus = TRUE, return_num_dem = TRUE)
  )
  expect_identical(
    suppressMessages(nwise_pop_pbs(grouped_gt, type = "matrix")),
    nwise_pop_pbs(grouped_auto, type = "matrix")
  )

  # SFS (folded, unfolded with ancestral column and vector, preview, bootstrap)
  expect_identical(
    suppressMessages(pop_sfs(grouped_gt, n_proj = 2)),
    pop_sfs(grouped_auto, n_proj = 2)
  )
  expect_identical(
    suppressMessages(pop_sfs(sex_gt$genotypes, n_proj = 4)),
    pop_sfs(auto_gt$genotypes, n_proj = 4)
  )
  expect_identical(
    suppressMessages(pop_sfs_preview(grouped_gt)),
    pop_sfs_preview(grouped_auto)
  )
  expect_identical(
    suppressMessages(pairwise_pop_sfs(grouped_gt, n_proj = 2)),
    pairwise_pop_sfs(grouped_auto, n_proj = 2)
  )
  expect_identical(
    suppressMessages(nwise_pop_sfs(grouped_gt, n_proj = 2)),
    nwise_pop_sfs(grouped_auto, n_proj = 2)
  )
  # ancestral column on loci table
  sex_anc <- sex_gt
  show_loci(sex_anc)$aa <- show_loci(sex_anc)$allele_alt
  auto_anc <- sex_anc |>
    select_loci_if(loci_chromosome_types(genotypes) == "autosome")
  expect_identical(
    suppressMessages(
      pop_sfs(sex_anc, n_proj = 4, folded = FALSE, ancestral = "aa")
    ),
    pop_sfs(auto_anc, n_proj = 4, folded = FALSE, ancestral = "aa")
  )
  expect_identical(
    suppressMessages(pop_sfs_preview(sex_anc, ancestral = "aa")),
    pop_sfs_preview(auto_anc, ancestral = "aa")
  )
  set.seed(1)
  b_sex <- suppressMessages(
    bootstrap_pop_sfs(grouped_gt, n_bootstrap = 4, block_size = 5, n_proj = 2)
  )
  set.seed(1)
  b_auto <- bootstrap_pop_sfs(
    grouped_auto,
    n_bootstrap = 4, block_size = 5, n_proj = 2
  )
  expect_identical(b_sex, b_auto)

  # windows, jackknife and ROH
  expect_identical(
    suppressMessages(
      windows_pairwise_pop_fst(
        grouped_gt,
        window_size = 10, step_size = 5, size_unit = "snp"
      )
    ),
    windows_pairwise_pop_fst(
      grouped_auto,
      window_size = 10, step_size = 5, size_unit = "snp"
    )
  )
  expect_identical(
    suppressMessages(
      windows_pop_tajimas_d(
        grouped_gt,
        window_size = 1e5, step_size = 5e4, size_unit = "bp"
      )
    ),
    windows_pop_tajimas_d(
      grouped_auto,
      window_size = 1e5, step_size = 5e4, size_unit = "bp"
    )
  )
  expect_identical(
    suppressMessages(
      windows_nwise_pop_pbs(
        grouped_gt,
        window_size = 10, step_size = 5, size_unit = "snp"
      )
    ),
    windows_nwise_pop_pbs(
      grouped_auto,
      window_size = 10, step_size = 5, size_unit = "snp"
    )
  )
  expect_identical(
    suppressMessages(
      jackknife_pairwise_pop_fst(grouped_gt, block_size = 10, size_unit = "snp")
    ),
    jackknife_pairwise_pop_fst(grouped_auto, block_size = 10, size_unit = "snp")
  )
  expect_identical(
    suppressMessages(
      jackknife_pop_tajimas_d(grouped_gt, block_size = 10, size_unit = "snp")
    ),
    jackknife_pop_tajimas_d(grouped_auto, block_size = 10, size_unit = "snp")
  )
  expect_identical(
    suppressMessages(
      jackknife_nwise_pop_pbs(grouped_gt, block_size = 10, size_unit = "snp")
    ),
    jackknife_nwise_pop_pbs(grouped_auto, block_size = 10, size_unit = "snp")
  )
  expect_identical(
    suppressMessages(windows_indiv_roh(sex_gt, window_snp = 10, min_snp = 10)),
    windows_indiv_roh(auto_gt, window_snp = 10, min_snp = 10)
  )

  # PCA and pcadapt return identical loci tables and statistics
  sex_poly <- sex_gt |>
    select_loci_if(loci_maf(genotypes) > 0)
  auto_poly <- sex_poly |>
    select_loci_if(loci_chromosome_types(genotypes) == "autosome")
  pca_sex <- suppressMessages(gt_pca(sex_poly, k = 2))
  pca_auto <- gt_pca(auto_poly, k = 2)
  expect_identical(pca_sex$loci, pca_auto$loci)
  expect_identical(pca_sex$d, pca_auto$d)
  expect_identical(row_names(pca_sex$v), row_names(pca_auto$v))
  pcad_sex <- suppressMessages(gt_pcadapt(sex_poly, pca_sex, k = 2))
  pcad_auto <- gt_pcadapt(auto_poly, pca_auto, k = 2)
  expect_identical(attr(pcad_sex, "loci"), attr(pcad_auto, "loci"))
  expect_identical(pcad_sex$score, pcad_auto$score)

  # gt_pseudohaploid keeps original loci intact on returned gen_tibble
  ph_sex <- suppressMessages(gt_pseudohaploid(sex_gt, test_n_loci = 20))
  expect_identical(count_loci(ph_sex), count_loci(sex_gt))
  expect_identical(
    indiv_ploidy(ph_sex),
    indiv_ploidy(gt_pseudohaploid(auto_gt, test_n_loci = 20))
  )
})

test_that("autosome filter handles non-contiguous loci, PARs, ints & extras", {
  # interleaved autosome, X, PAR, Y, MT (exercises non-contiguous C++ path)
  loci <- test_loci
  loci$position[4] <- NA_integer_
  gt <- gen_tibble(
    x = test_genotypes, loci = loci, indiv_meta = test_indiv_meta,
    quiet = TRUE, backingfile = tempfile()
  )
  # custom PAR on chrX: rs4 has NA position (must stay X), rs5 at 3e6 is PAR
  par_gt <- gt_set_chromosome_types(
    gt,
    par = data.frame(chromosome = "chrX", start = 1000, end = 3e6)
  )
  auto_par <- par_gt |>
    select_loci_if(loci_chromosome_types(genotypes) %in% c("autosome", "PAR"))
  expect_message(
    het_par <- indiv_het_obs(par_gt),
    "3 loci on X, Y, MT are left out"
  )
  expect_identical(het_par, indiv_het_obs(auto_par))

  # when all X loci are inside PAR and no other non-autosomal loci exist,
  # nothing is left out and no message is emitted
  x_only_gt <- gt |>
    select_loci_if(show_loci(gt)$chromosome %in% c("1", "chrX"))
  show_loci(x_only_gt)$position <- c(3L, 5L, 1000L, 2000L)
  x_par_all <- gt_set_chromosome_types(
    x_only_gt,
    par = data.frame(chromosome = "chrX", start = 1, end = 5000)
  )
  expect_no_message(het_all_par <- indiv_het_obs(x_par_all))
  expect_identical(
    het_all_par,
    indiv_het_obs(
      gt_set_chromosome_types(x_only_gt, types = c(chrX = "autosome"))
    )
  )

  # custom S3 column in loci table exercises vctrs::vec_slice() fallback
  extra_gt <- gt
  show_loci(extra_gt)$added_date <- as.Date("2026-01-01") + seq_len(8)
  filtered <- suppressMessages(.gt_autosomes_only(extra_gt))
  expect_identical(
    show_loci(filtered)$added_date,
    show_loci(extra_gt)$added_date[c(1, 2, 3, 8)]
  )

  # integer chromosomes with sidecar and with declared types
  vcf_path <- write_merge_vcf(
    c("a", "b"),
    data.frame(
      chrom = c("chr1", "chrX", "chrM", "chr2"),
      pos = c(10, 20, 30, 40),
      id = c("rs1", "rs2", "rs3", "rs4"),
      ref = c("A", "C", "G", "T"),
      alt = c("T", "G", "A", "C")
    ),
    rbind(
      c("0/1", "1/1"), c("0/1", "1/1"),
      c("0/0", "1/1"), c("0/1", "0/0")
    )
  )
  int_gt <- gen_tibble(
    vcf_path,
    backingfile = tempfile(), quiet = TRUE,
    chromosomes_as_int = TRUE
  )
  int_auto <- int_gt |>
    select_loci_if(loci_chromosome_types(genotypes) == "autosome")
  expect_message(
    het_int <- indiv_het_obs(int_gt),
    "2 loci on X, MT are left out"
  )
  expect_identical(het_int, indiv_het_obs(int_auto))
  # declared type on integer chromosomes
  int_decl <- gt_set_chromosome_types(int_gt, types = c(chr1 = "MT"))
  expect_message(
    het_decl <- indiv_het_obs(int_decl),
    "3 loci on X, MT are left out"
  )
  expect_identical(
    het_decl,
    indiv_het_obs(int_gt |> select_loci(4))
  )

  # clearing autosomes_only flag when chromosome types or loci change
  marked <- suppressMessages(.gt_autosomes_only(gt))
  expect_true(isTRUE(attr(marked$genotypes, "autosomes_only")))
  redeclared <- gt_set_chromosome_types(marked, types = c("1" = "MT"))
  expect_null(attr(redeclared$genotypes, "autosomes_only"))
  expect_message(indiv_het_obs(redeclared), "2 loci on MT are left out")

  # grouped gen_tibble with an empty group preserves empty groups after
  # filtering out non-autosomal loci
  grouped_empty <- gt |>
    dplyr::group_by(population) |>
    dplyr::filter(population != "pop2", .preserve = TRUE)
  res_ho <- suppressMessages(pop_het_obs(grouped_empty))
  expect_identical(names(res_ho), c("pop1", "pop2"))
  expect_true(is.nan(res_ho[["pop2"]]))
})

test_that("chromosome_name_candidates_cpp filters short ASCII contig names", {
  names_in <- c(
    "contig_1", "contig_999999", "chr1", "chr_1", "chromosome_1",
    "chrchromosome_X", "chromosome_", "PAR3", "0MT", "cX",
    "x", "CHR_Y", "chrZ", "ChromosomeW", "chromosome_par1", "chromosomePAR2",
    "chr_0m", "MT", "m", "XY", "chr_par", "caf\u00e9", NA_character_
  )
  cands <- chromosome_name_candidates_cpp(names_in, 15L, c("contig_999999"))
  expect_identical(
    names_in[cands],
    c(
      "contig_999999",
      "x", "CHR_Y", "chrZ", "ChromosomeW", "chromosome_par1", "chromosomePAR2",
      "chr_0m", "MT", "m", "XY", "chr_par", "caf\u00e9"
    )
  )
  # recognised types agree with the full R path
  sp <- chromosome_name_special_types(
    names_in,
    list(types = c(contig_999999 = "X"))
  )
  expect_identical(
    names_in[sp$index],
    c(
      "contig_999999",
      "x", "CHR_Y", "chrZ", "ChromosomeW", "chromosome_par1", "chromosomePAR2",
      "chr_0m", "MT", "m", "XY", "chr_par"
    )
  )
})

test_that("custom par regions apply to Z chromosomes in ZW systems", {
  geno <- rbind(
    c(0, 1, 0, 2, 0),
    c(1, 0, 2, 0, 2),
    c(2, 1, 0, 2, 0),
    c(0, 1, 2, 0, 2)
  )
  loci <- data.frame(
    name = paste0("s", 1:5),
    chromosome = c("1", "Z", "Z", "Z", "W"),
    position = c(100L, 500L, 5000L, 9000L, 100L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  gt_zw <- gen_tibble(
    geno,
    loci = loci,
    indiv_meta = data.frame(
      id = paste0("b", 1:4),
      sex = c("male", "male", "female", "female")
    ),
    backingfile = tempfile("zw_par_"),
    quiet = TRUE
  )
  gt_zw <- gt_set_chromosome_types(
    gt_zw,
    par = data.frame(chromosome = "Z", start = 1, end = 1000)
  )
  expect_identical(
    as.character(loci_chromosome_types(gt_zw)),
    c("autosome", "PAR", "Z", "Z", "W")
  )
  # .gt_autosomes_only() keeps both autosome and the Z PAR locus
  auto_only <- suppressMessages(.gt_autosomes_only(gt_zw))
  expect_identical(show_loci(auto_only)$name, c("s1", "s2"))
  # unused "X" factor level does not break Z PAR detection
  gt_zw_unused_x <- gt_zw
  show_loci(gt_zw_unused_x)$chromosome <- factor(
    as.character(show_loci(gt_zw)$chromosome),
    levels = c("1", "X", "Z", "W")
  )
  auto_unused_x <- suppressMessages(.gt_autosomes_only(gt_zw_unused_x))
  expect_identical(show_loci(auto_unused_x)$name, c("s1", "s2"))
  # human build names (chromosome = NA) apply only to X, never to Z
  gt_zw_b37 <- gt_set_chromosome_types(gt_zw, par = "b37")
  expect_identical(
    as.character(loci_chromosome_types(gt_zw_b37)),
    c("autosome", "Z", "Z", "Z", "W")
  )
})

test_that("gt_as_vcf writes extended phased codes on X as haploid", {
  # two individuals (female and male), two loci (chr 1 and chr X), phased with
  # an extended 2-block phased code (bytes 5..9 encode a second ancestry block)
  haps <- rbind(
    c(0, 0), c(1, 1),
    c(1, 1), c(1, 1)
  )
  loci <- data.frame(
    name = c("a1", "x1"),
    chromosome = c("1", "X"),
    position = c(100L, 200L),
    genetic_dist = 0,
    allele_ref = "A",
    allele_alt = "G"
  )
  meta <- data.frame(id = c("f1", "m1"), sex = c("female", "male"))
  gt <- gen_tibble(
    haps,
    loci = loci, indiv_meta = meta, phased = TRUE,
    backingfile = tempfile("ext_phased_sex_"), quiet = TRUE
  )
  # switch to a 2-block extended phased code and shift raw bytes into block 2
  # (bytes 5 = 0|0, 6 = 0|1, 7 = 1|1, 8 = NA, 9 = 1|0)
  ext_code <- c(rep(code_phased[1:5], 2), rep(NA_real_, 246))
  fbm <- .gt_get_fbm(gt)
  raw_fbm <- fbm$copy(code = as.numeric(0:255))
  raw_fbm[1, 1] <- 6 # female chr 1: 0|1 (block 2)
  raw_fbm[1, 2] <- 9 # female chr X: 1|0 (block 2)
  raw_fbm[2, 1] <- 7 # male chr 1: 1|1 (block 2)
  raw_fbm[2, 2] <- 7 # male chr X: 1|1 (block 2 -> haploid "1")
  fbm$code256 <- ext_code
  vcf_path <- gt_as_vcf(gt, file = tempfile(fileext = ".vcf"))
  vcf_lines <- readLines(vcf_path)
  body <- vcf_lines[!startsWith(vcf_lines, "#")]
  fields <- strsplit(body, "\t")
  expect_identical(fields[[1]][10:11], c("0|1", "1|1"))
  expect_identical(fields[[2]][10:11], c("1|0", "1"))
})

test_that("creating and loading a gen_tibble does not read the sidecar", {
  # (the names of integer chromosomes, which are millions in RAD data)
  vcf <- write_merge_vcf("a", data.frame(
    chrom = c("1", "chrX"), pos = c(10, 20), id = c("s1", "s2"),
    ref = "A", alt = "G"
  ), cbind(c("0/1", "0/1")))
  gt <- gen_tibble(vcf,
    backingfile = tempfile(), quiet = TRUE, chromosomes_as_int = TRUE
  )
  gt_file <- gt_save(gt, quiet = TRUE)[1]
  sidecar <- chromosomes_sidecar_path(gt$genotypes)
  expect_true(file.exists(sidecar))
  in_cache <- function() {
    any(startsWith(ls(sidecar_cache), normalizePath(sidecar)))
  }
  expect_false(in_cache())
  gt <- gt_load(gt_file)
  expect_false(in_cache())
  # we do not know yet whether there are only autosomes
  expect_null(attr(gt$genotypes, "autosomes_only"))
  # it is read when the types are needed
  expect_equal(as.character(loci_chromosome_types(gt)), c("autosome", "X"))
  expect_true(in_cache())
})
