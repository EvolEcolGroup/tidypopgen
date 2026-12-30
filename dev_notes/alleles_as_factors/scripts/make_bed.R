# a synthetic PLINK fileset: n_indiv individuals x n_loci biallelic SNPs on
# 22 chromosomes, with random ACGT allele pairs and random genotypes
args <- commandArgs(TRUE)
prefix <- args[1]; n_indiv <- as.integer(args[2]); n_loci <- as.integer(args[3])
set.seed(42)
pairs <- rbind(c("A","C"),c("A","G"),c("A","T"),c("C","A"),c("C","G"),c("C","T"),
               c("G","A"),c("G","C"),c("G","T"),c("T","A"),c("T","C"),c("T","G"))
p <- sample.int(12, n_loci, replace = TRUE)
chr <- rep(1:22, length.out = n_loci); chr <- sort(chr)
pos <- ave(seq_len(n_loci), chr, FUN = seq_along) * 100L
bim <- data.frame(chromosome = chr, marker.ID = paste0("rs", seq_len(n_loci)),
                  genetic.dist = 0, physical.pos = pos,
                  allele1 = pairs[p, 2], allele2 = pairs[p, 1])
G <- bigstatsr::FBM.code256(n_indiv, n_loci, code = bigsnpr::CODE_012,
                            backingfile = paste0(prefix, "_tmp"))
for (j in seq(1, n_loci, by = 1e6)) {
  cols <- j:min(j + 1e6 - 1, n_loci)
  G[, cols] <- as.raw(sample(0:3, n_indiv * length(cols), TRUE, prob = c(.4,.3,.25,.05)))
}
fam <- data.frame(family.ID = "pop", sample.ID = paste0("i", seq_len(n_indiv)),
                  paternal.ID = 0, maternal.ID = 0, sex = 0, affection = -9)
obj <- structure(list(genotypes = G, fam = fam, map = bim), class = "bigSNP")
bigsnpr::snp_writeBed(obj, paste0(prefix, ".bed"))
unlink(paste0(prefix, "_tmp", c(".bk", ".rds")))
