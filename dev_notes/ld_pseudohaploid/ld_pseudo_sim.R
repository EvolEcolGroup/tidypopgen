# Does pseudohaploid sampling divide r^2 by 4, and does the corrected
# estimator recover it? Diploid present-day genomes, chromosome 22.
suppressMessages(library(tidypopgen))
# the 5,739 AADR individuals of the Southern Arc article of tidygenf,
# chromosomes 20-22 (a gen_tibble on the laptop's Elements drive)
d <- Sys.getenv("SA_DEV", "/media/andrea/Elements1/claude/tidygenf/aadr/dev/southern_arc_dev")
x <- gt_load(d, reattach_to = paste0(d, ".rds"))
x <- dplyr::filter(x, date_bp == 0)
x <- select_loci_if(x, loci_chromosomes(genotypes) == "22")
g <- show_genotypes(x)
g <- g[, colMeans(is.na(g)) < 0.05 & colMeans(g, na.rm = TRUE) / 2 > 0.05 &
  colMeans(g, na.rm = TRUE) / 2 < 0.95]
cat("individuals", nrow(g), "loci", ncol(g), "\n")
set.seed(1)
# pseudohaploid copies: a heterozygote becomes 0 or 2 at random
ph <- g
het <- !is.na(ph) & ph == 1
ph[het] <- sample(c(0, 2), sum(het), replace = TRUE)
# pairs of loci up to 20 SNPs apart
pairs <- do.call(rbind, lapply(1:20, function(k) cbind(1:(ncol(g) - k), (1 + k):ncol(g))))
pairs <- pairs[sample(nrow(pairs), 20000), ]
r2_plink <- function(m, a, b) {
  ok <- !is.na(m[, a]) & !is.na(m[, b])
  stats::cor(m[ok, a], m[ok, b])^2
}
r2_corrected <- function(m, a, b) {
  ok <- !is.na(m[, a]) & !is.na(m[, b])
  xa <- m[ok, a]; xb <- m[ok, b]
  pa <- mean(xa) / 2; pb <- mean(xb) / 2
  cv <- mean((xa - 2 * pa) * (xb - 2 * pb))
  # (capped at 1, as in the package)
  min(1, cv^2 / (2 * pa * (1 - pa) * 2 * pb * (1 - pb)))
}
res <- t(apply(pairs, 1, function(p) c(
  true = r2_plink(g, p[1], p[2]),
  ph_plink = r2_plink(ph, p[1], p[2]),
  ph_corrected = r2_corrected(ph, p[1], p[2]),
  dip_corrected = r2_corrected(g, p[1], p[2])
)))
res <- res[stats::complete.cases(res), ]
high <- res[, "true"] > 0.4
cat("pairs", nrow(res), "with true r2 > 0.4:", sum(high), "\n")
cat("mean ratio to true r2 (pairs with true r2 > 0.2):\n")
sel <- res[, "true"] > 0.2
print(round(colMeans(res[sel, ]) / mean(res[sel, "true"]), 3))
cat("pairs called linked at r2 > 0.4: true", sum(high),
  " pseudohaploid PLINK", sum(res[, "ph_plink"] > 0.4),
  " pseudohaploid corrected", sum(res[, "ph_corrected"] > 0.4), "\n")
cat("of the truly linked, found: PLINK", sum(high & res[, "ph_plink"] > 0.4),
  " corrected", sum(high & res[, "ph_corrected"] > 0.4), "\n")
res <- cbind(res, ph_plink_x4 = pmin(1, 4 * res[, "ph_plink"]))
cat("\nwith 4 x PLINK r2 on pseudohaploids:\n")
print(round(colMeans(res[sel, ]) / mean(res[sel, "true"]), 3))
cat("called at 0.4: 4 x PLINK", sum(res[, "ph_plink_x4"] > 0.4), " of the truly linked:", sum(high & res[, "ph_plink_x4"] > 0.4), "\n")
cat("correlation with true r2: PLINK x4", round(cor(res[, "true"], res[, "ph_plink_x4"]), 3), " corrected", round(cor(res[, "true"], res[, "ph_corrected"]), 3), "\n")
# a mixed sample: half of the individuals pseudohaploid
mix <- g
half <- seq_len(nrow(g)) %% 2 == 0
mix[half, ] <- ph[half, ]
res_mix <- t(apply(pairs, 1, function(p) c(true = r2_plink(g, p[1], p[2]), mix_plink = r2_plink(mix, p[1], p[2]), mix_corrected = r2_corrected(mix, p[1], p[2]))))
res_mix <- res_mix[stats::complete.cases(res_mix), ]
s2 <- res_mix[, "true"] > 0.2
cat("\nmixed sample (half pseudohaploid):\n"); print(round(colMeans(res_mix[s2, ]) / mean(res_mix[s2, "true"]), 3))
h2 <- res_mix[, "true"] > 0.4
cat("truly linked found at 0.4: PLINK", sum(h2 & res_mix[, "mix_plink"] > 0.4), " corrected", sum(h2 & res_mix[, "mix_corrected"] > 0.4), " of", sum(h2), "\n")
