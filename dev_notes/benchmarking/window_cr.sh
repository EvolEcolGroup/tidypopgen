#!/bin/bash
# Timing window 4 of the C++ review: the combined branch codereview_cpp
# (lib_cr2, ab582c06: kernels, pairwise with aligned loops, readers) against dev
# (lib_dev, 29603e19): the readers (gen_tibble() from .bed, .geno and VCF,
# gt_merge_vcfs()), then a check of the other suites on HGDP, since merging
# the branches moves the code again. Builds lib_cr2 and the phased VCF
# first, then waits for a quiet machine.
#   bash window_cr.sh            (on manica01)
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT
D="$S/bench_driver.sh"
R=$BENCH_ROOT/results
log=$R/window_cr.log
mkdir -p "$R/markers"
# phase <name> <estimated minutes> <env assignments...> <driver> <args>:
# runs unless its marker exists, or unless it would end after the deadline
# (epoch seconds in results/deadline_cr, agreed with the other users of the
# machine)
phase() {
  local name=$1 est=$2; shift 2
  if [ -e "$R/markers/$name" ]; then return; fi
  if [ -s "$R/deadline_cr" ] && [ $(( $(date +%s) + est * 60 )) -gt "$(cat "$R/deadline_cr")" ]; then
    echo "$(date '+%F %T') skip $name (would end after the deadline)" >> "$log"
    return
  fi
  echo "$(date '+%F %T') load=$(cut -d' ' -f1-3 /proc/loadavg) start $name" >> "$log"
  env "$@" && touch "$R/markers/$name"
  echo "$(date '+%F %T') end $name" >> "$log"
}
if [ ! -e "$L/lib_cr2/tidypopgen/libs/tidypopgen.so" ]; then
  echo "$(date '+%F %T') installing lib_cr2" >> "$log"
  (cd "$L" && TMPDIR=$L/rtmp MAKEFLAGS=-j16 R CMD INSTALL --no-test-load \
    --library=$L/lib_cr2 src_cr2 > install_cr2.log 2>&1) || { echo "install failed" >> "$log"; exit 1; }
fi
# a phased VCF: the first 2 million variants of the SGDP subset of the big
# data article, with its unphased genotypes written as phased ("/" -> "|")
if [ ! -s "$BENCH_DATA/sgdp_phased.vcf" ]; then
  echo "$(date '+%F %T') making sgdp_phased.vcf" >> "$log"
  zcat "$BENCH_ARTICLE_DATA/sgdp/all_subset.vcf.gz" | awk 'BEGIN{OFS="\t"}
    /^#/ {print; next}
    {for (i = 10; i <= NF; i++) sub("/", "|", $i); print; if (++n >= 2000000) exit}' \
    > "$BENCH_DATA/sgdp_phased.vcf"
fi
until awk '{exit !($1 < 1)}' /proc/loadavg; do sleep 15; done
A="dev $L/lib_dev"
B="cr2 $L/lib_cr2"
# Trimmed to 1 and 4 threads on 28 Nov (Andrea: skip thread counts to save
# time). First the suites whose code is final in lib_cr2: the readers, and
# the pairwise suite on HGDP.
T="1 4"
phase cr_rd_small 4  BENCH_ONLY=read_bed_hgdp,read_geno_ho,read_vcf_phased "$D" w4_rd_small $A $B files only "$T"
phase cr_rd_big   25 BENCH_ONLY=read_vcf_rad,read_vcf_sgdp,merge_vcfs "$D" w4_rd_big $A $B files only "$T"
phase cr_hgdp_pairwise 5 BENCH_ONLY= "$D" w4_hgdp_pairwise $A $B hgdp pairwise "$T"
# Then the per-locus suite (and the grouped one on HGDP) on lib_cr3: lib_cr2
# plus the fixes of the single-group regression found in window 2
# (loci_alt_freq, loci_maf, loci_pi, loci_missingness 2-12% more
# instructions than dev; 1.2-1.5x slower on SGDP and RAD). Its source
# (src_cr3, a git archive) is copied from the laptop, then the flag
# src_cr3.ready is written.
until [ -e "$L/src_cr3.ready" ]; do sleep 60; done
if [ ! -e "$L/lib_cr3/tidypopgen/libs/tidypopgen.so" ]; then
  echo "$(date '+%F %T') installing lib_cr3" >> "$log"
  mkdir -p "$L/lib_cr3"
  (cd "$L" && TMPDIR=$L/rtmp MAKEFLAGS=-j16 R CMD INSTALL --no-test-load \
    --library=$L/lib_cr3 src_cr3 > install_cr3.log 2>&1) || { echo "install failed" >> "$log"; exit 1; }
fi
until awk '{exit !($1 < 1)}' /proc/loadavg; do sleep 15; done
C="cr3 $L/lib_cr3"
for d in hgdp aadr_dg sgdp rad; do
  phase cr3_${d}_locus 10 BENCH_ONLY= "$D" w4_${d}_locus_cr3 $A $C $d locus "$T"
done
phase cr3_hgdp_grouped 9 BENCH_ONLY= "$D" w4_hgdp_grouped_cr3 $A $C hgdp grouped "$T"
echo "$(date '+%F %T') window finished" >> "$log"
