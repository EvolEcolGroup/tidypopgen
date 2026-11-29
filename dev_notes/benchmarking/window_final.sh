#!/bin/bash
# Final regression window of the C++ review: dev (lib_dev, 29603e19) against
# the final codereview_cpp (lib_final, 370c0df4), after every change made
# since the big windows: per-locus, grouped and pairwise suites, predict(),
# rbind(), gt_pca() on AADR-DG and the readers.
# 1 and 4 threads.
#   bash window_final.sh             (on manica01)
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT
D="$S/bench_driver.sh"
R=$BENCH_ROOT/results
log=$R/window_final.log
mkdir -p "$R/markers"
# phase <name> <estimated minutes> <env assignments...> <driver> <args>:
# runs unless its marker exists (a rerun continues where it stopped)
phase() {
  local name=$1 est=$2; shift 2
  if [ -e "$R/markers/$name" ]; then return; fi
  echo "$(date '+%F %T') load=$(cut -d' ' -f1-3 /proc/loadavg) start $name" >> "$log"
  env "$@" && touch "$R/markers/$name"
  echo "$(date '+%F %T') end $name" >> "$log"
}
until awk '{exit !($1 < 1)}' /proc/loadavg; do sleep 15; done
A="dev $L/lib_dev"
B="final $L/lib_final"
T="1 4"
phase fin_hgdp_locus     2  BENCH_ONLY= "$D" wf_hgdp_locus $A $B hgdp locus "$T"
phase fin_hgdp_pairwise  6  BENCH_ONLY= "$D" wf_hgdp_pairwise $A $B hgdp pairwise "$T"
phase fin_hgdp_extra     2  BENCH_ONLY=gt_pca_predict,rbind_halves "$D" wf_hgdp_extra $A $B hgdp only "$T"
phase fin_hgdp_grouped   9  BENCH_ONLY= "$D" wf_hgdp_grouped $A $B hgdp grouped "$T"
phase fin_aadrdg_locus   4  BENCH_ONLY= "$D" wf_aadrdg_locus $A $B aadr_dg locus "$T"
phase fin_sgdp_locus     5  BENCH_ONLY= "$D" wf_sgdp_locus $A $B sgdp locus "$T"
phase fin_aadrdg_pca     10 BENCH_ONLY=gt_pca,gt_pca_predict "$D" wf_aadrdg_pca $A $B aadr_dg only "4"
phase fin_readers        10 BENCH_ONLY=read_bed_hgdp,read_geno_ho,read_vcf_sgdp,merge_vcfs "$D" wf_readers $A $B files only "$T"
echo "$(date '+%F %T') window finished" >> "$log"
