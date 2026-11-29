#!/bin/bash
# Timing window 1 of the C++ review: the pairwise branch (lib_pw, 0d45dd61)
# against dev (lib_dev, 29603e19), then the ld_pack experiment alone
# (lib_pw7f, 7f32cad4, against lib_pw). Each phase is a balanced A B B A A B
# run per thread count (bench_driver.sh). A phase that finished leaves a
# marker, so that a rerun continues where it stopped.
#   bash window_pw.sh            (run from anywhere, on manica01)
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT
D="$S/bench_driver.sh"
T="1 2 4 8"
R=$BENCH_ROOT/results
log=$R/window_pw.log
mkdir -p "$R/markers"
# run one phase unless its marker exists: phase <name> <env assignments...> -- <driver args>
phase() {
  local name=$1; shift
  if [ -e "$R/markers/$name" ]; then return; fi
  echo "$(date '+%F %T') load=$(cut -d' ' -f1-3 /proc/loadavg) start $name" >> "$log"
  env "$@" && touch "$R/markers/$name"
  echo "$(date '+%F %T') end $name" >> "$log"
}
KIA=pairwise_king,pairwise_ibs,pairwise_allele_sharing
phase pw_hgdp    BENCH_ONLY= "$D" w1_hgdp_pairwise dev "$L/lib_dev" pw "$L/lib_pw" hgdp pairwise "$T"
phase pw_sgdp    BENCH_ONLY=$KIA "$D" w1_sgdp_kia dev "$L/lib_dev" pw "$L/lib_pw" sgdp only "$T"
phase pw_rad     BENCH_ONLY=$KIA "$D" w1_rad_kia dev "$L/lib_dev" pw "$L/lib_pw" rad only "$T"
phase pw_aadrdg  BENCH_ONLY=$KIA,loci_ld_clump,loci_ld_prune "$D" w1_aadrdg_pw dev "$L/lib_dev" pw "$L/lib_pw" aadr_dg only "$T"
phase ldpack_hgdp   BENCH_ONLY=loci_ld_clump,loci_ld_prune "$D" w1_ldpack_hgdp pw7f "$L/lib_pw7f" pw "$L/lib_pw" hgdp only "$T"
phase ldpack_aadrdg BENCH_ONLY=loci_ld_clump,loci_ld_prune "$D" w1_ldpack_aadrdg pw7f "$L/lib_pw7f" pw "$L/lib_pw" aadr_dg only "$T"
echo "$(date '+%F %T') window finished" >> "$log"
