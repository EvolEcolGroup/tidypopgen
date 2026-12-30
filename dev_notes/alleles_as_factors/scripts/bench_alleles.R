# one timing run of the operations that touch the alleles of the loci table
# usage: Rscript bench_alleles.R <lib> <bed> <names_as_int TRUE/FALSE> <label> <out.tsv>
args <- commandArgs(TRUE)
lib <- args[1]; bed <- args[2]; nai <- as.logical(args[3]); label <- args[4]
out <- args[5]
suppressMessages(library(tidypopgen, lib.loc = lib))
suppressMessages(library(dplyr))
data.table::setDTthreads(1)
tmp <- tempfile("bench_", tmpdir = dirname(out))
dir.create(tmp)
el <- function(expr) unname(system.time(expr, gcFirst = TRUE)[3])
res <- list(label = label, names_as_int = nai)
invisible(gc(reset = TRUE))
res$read <- el(x <- gen_tibble(bed, backingfile = file.path(tmp, "x"),
                               quiet = TRUE, names_as_int = nai, n_cores = 1))
res$read_peak_mb <- sum(gc()[, 6])
loci <- show_loci(x)
res$loci_mb <- as.numeric(lobstr::obj_size(loci)) / 2^20
res$alleles_mb <- as.numeric(lobstr::obj_size(loci$allele_ref, loci$allele_alt)) / 2^20
res$allele_class <- class(loci$allele_ref)[1]
rm(loci)
res$gc_full <- median(replicate(3, unname(system.time(gc(full = TRUE))[3])))
gt_file <- file.path(tmp, "saved.gt")
res$save <- el(gt_save(x, file_name = gt_file, quiet = TRUE))
res$gt_mb <- file.size(gt_file) / 2^20
res$load <- el(y <- gt_load(gt_file))
rm(y)
res$transversions <- el(tv <- loci_transversions(x))
y <- x
y$id <- paste0("j", y$id)
res$dry_run <- el(rep <- rbind_dry_run(x, y, quiet = TRUE))
res$rbind <- el(m <- rbind(x, y, backingfile = file.path(tmp, "merged"),
                           quiet = TRUE))
res$plink_bed <- el(gt_as_plink(x, file = file.path(tmp, "out.bed"),
                                type = "bed"))
# digests of the outputs (identical across versions)
res$md5_bim <- unname(tools::md5sum(file.path(tmp, "out.bim")))
res$md5_tv <- digest_vec <- {
  f <- file.path(tmp, "tv.txt"); data.table::fwrite(list(tv), f)
  unname(tools::md5sum(f))
}
ml <- show_loci(m)
f <- file.path(tmp, "merged_alleles.txt")
data.table::fwrite(list(as.character(ml$allele_ref), as.character(ml$allele_alt)), f)
res$md5_rbind <- unname(tools::md5sum(f))
res$md5_report <- {
  f <- file.path(tmp, "rep.txt")
  data.table::fwrite(rep$target[, c("new_id", "to_flip", "to_swap", "missing_allele")], f)
  unname(tools::md5sum(f))
}
rm(x, y, m, rep)
invisible(gc())
unlink(tmp, recursive = TRUE)
df <- as.data.frame(res)
write.table(df, out, sep = "\t", row.names = FALSE, quote = FALSE,
            append = file.exists(out), col.names = !file.exists(out))
print(df)
