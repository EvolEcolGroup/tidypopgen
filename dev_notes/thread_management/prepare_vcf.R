# Input files for the readers in threads_cpu.R, on the SSD (VCF_DIR): the
# complete data of prepare_data.R as a plain VCF and a bgzipped one, as two
# bgzipped VCFs of different individuals (for gt_merge_vcfs()) and as two of
# different chromosomes (for gt_concat_vcfs()), and a copy of its PLINK .bed.
# Usage: Rscript prepare_vcf.R <library> <data folder> <VCF folder>
args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
data_dir <- args[2]
vcf_dir <- args[3]
suppressPackageStartupMessages(library(tidypopgen, lib.loc = lib))
suppressPackageStartupMessages(library(dplyr))
dir.create(vcf_dir, showWarnings = FALSE, recursive = TRUE)

x <- gt_load(file.path(data_dir, "complete.gt"))

# bgzip a VCF (keeping the plain file if asked)
bgzip <- function(file, keep = FALSE) {
  status <- system2("bgzip", c(if (keep) "-k", "-f", file))
  stopifnot(status == 0)
}

# all individuals and loci, plain and bgzipped
gt_as_vcf(x, file = file.path(vcf_dir, "all.vcf"), overwrite = TRUE)
bgzip(file.path(vcf_dir, "all.vcf"), keep = TRUE)

# the same loci in two sets of individuals (populations 1-2 and 3-4)
pops <- sort(unique(x$population))
gt_as_vcf(filter(x, population %in% pops[1:2]),
  file = file.path(vcf_dir, "merge_a.vcf"), overwrite = TRUE
)
gt_as_vcf(filter(x, population %in% pops[3:4]),
  file = file.path(vcf_dir, "merge_b.vcf"), overwrite = TRUE
)
# the same individuals on two sets of chromosomes (1-5 and 6-10)
chr <- as.integer(show_loci(x)$chromosome)
gt_as_vcf(select_loci_if(x, chr <= 5),
  file = file.path(vcf_dir, "concat_a.vcf"), overwrite = TRUE
)
gt_as_vcf(select_loci_if(x, chr > 5),
  file = file.path(vcf_dir, "concat_b.vcf"), overwrite = TRUE
)
for (f in c("merge_a", "merge_b", "concat_a", "concat_b")) {
  bgzip(file.path(vcf_dir, paste0(f, ".vcf")))
}

# the PLINK files
file.copy(
  file.path(data_dir, paste0("complete_plink.", c("bed", "bim", "fam"))),
  vcf_dir,
  overwrite = TRUE
)
print(file.info(list.files(vcf_dir, full.names = TRUE))[, "size", drop = FALSE])
