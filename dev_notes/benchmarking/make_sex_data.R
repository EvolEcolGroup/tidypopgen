# Simulated data with sex chromosomes for the benchmarks of the January 2027
# review (bench_extra_cr27.R): 2,000 individuals (half males, in 5
# populations) and 500,000 loci (460,000 on 22 autosomes, 35,000 on X, 4,000
# on Y and 1,000 on MT), with 2% of missing genotypes and haploid males on X
# and Y. About 1 GB, made in about a minute.
#
#   Rscript make_sex_data.R <lib> <out_dir> [n_indiv] [n_loci]
#
# Writes sexbig.gt (and its .bk and .rds files) in <out_dir>.
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(tidypopgen, lib.loc = args[1]))
out_dir <- args[2]
n <- if (length(args) > 2) as.integer(args[3]) else 2000L
m <- if (length(args) > 3) as.integer(args[4]) else 500000L
set.seed(1)
n_y <- round(m * 0.008)
n_mt <- round(m * 0.002)
n_x <- round(m * 0.07)
chromosome <- c(
  sort(rep_len(1:22, m - n_x - n_y - n_mt)),
  rep(c("X", "Y", "MT"), c(n_x, n_y, n_mt))
)
position <- stats::ave(seq_len(m), factor(chromosome, unique(chromosome)),
  FUN = function(i) seq_along(i) * 4000L)
position[chromosome == "MT"] <- seq_len(n_mt) * 10L
sex <- rep_len(c(1L, 2L), n)
pop <- rep_len(1:5, n)

tmp <- tempfile("sexbig_")
fbm <- bigstatsr::FBM.code256(n, m, code = bigsnpr::CODE_012, backingfile = tmp)
type <- match(chromosome, c("X", "Y", "MT"), nomatch = 0L)
for (cols in split(seq_len(m), ceiling(seq_len(m) / 5000))) {
  k <- length(cols)
  # allele frequencies of each population around an ancestral one
  p0 <- stats::runif(k, 0.02, 0.5)
  p <- pmin(pmax(vapply(1:5, function(i) p0 + stats::rnorm(k, 0, 0.08), p0),
                 0.005), 0.995)
  p_ind <- t(p)[pop, , drop = FALSE]
  a1 <- stats::runif(n * k) < p_ind
  a2 <- stats::runif(n * k) < p_ind
  g <- matrix(a1 + a2, n)
  hap <- outer(sex == 1L, type[cols] %in% 1:2, "&") |
    outer(rep(TRUE, n), type[cols] == 3L, "&")
  g[hap] <- 2L * a1[hap]
  g[outer(sex == 2L, type[cols] == 2L, "&")] <- 3L
  g[sample.int(n * k, round(n * k * 0.02))] <- 3L
  fbm[, cols] <- as.raw(g)
}
bigsnp <- structure(list(
  genotypes = fbm,
  fam = data.frame(
    family.ID = paste0("pop", pop), sample.ID = sprintf("i%05d", seq_len(n)),
    paternal.ID = 0L, maternal.ID = 0L, sex = sex, affection = -9L
  ),
  map = data.frame(
    chromosome = chromosome, marker.ID = paste0("snp", seq_len(m)),
    genetic.dist = 0, physical.pos = position, allele1 = "A", allele2 = "G"
  )
), class = "bigSNP")
saveRDS(bigsnp, paste0(tmp, ".rds"))
x <- gen_tibble(paste0(tmp, ".rds"),
  backingfile = file.path(out_dir, "sexbig"), quiet = TRUE
)
unlink(paste0(tmp, c(".bk", ".rds")))
print(x)
print(table(loci_chromosome_types(x)))
