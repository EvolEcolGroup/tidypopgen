#!/bin/bash
# Timing window 5 of the C++ review: the word loop of the pairwise row
# kernels unrolled twice (lib_unr, 0e0e7537 = codereview_cpp with the
# experiment) against dev (lib_dev, 29603e19). With the loops aligned to 64
# bytes only (window 3), pairwise_ibs() stayed 7-12% slower than dev at one
# thread: its closing compare and branch straddled a cache line. Installs
# lib_unr from src_unr first (all cores), then waits for a quiet machine.
# Run at 1 and 4 threads (Andrea, 28 Nov: skip thread counts to save time).
#   bash window_unr.sh            (on manica01)
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT
D="$S/bench_driver.sh"
R=$BENCH_ROOT/results
log=$R/window_unr.log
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
if [ ! -e "$L/lib_unr/tidypopgen/libs/tidypopgen.so" ]; then
  echo "$(date '+%F %T') installing lib_unr" >> "$log"
  mkdir -p "$L/lib_unr"
  (cd "$L" && TMPDIR=$L/rtmp MAKEFLAGS=-j16 R CMD INSTALL --no-test-load \
    --library=$L/lib_unr src_unr > install_unr.log 2>&1) || { echo "install failed" >> "$log"; exit 1; }
fi
until awk '{exit !($1 < 1)}' /proc/loadavg; do sleep 15; done
A="dev $L/lib_dev"
B="unr $L/lib_unr"
T="1 4"
# IBS at large n first (the case that matters most), then the other users
# of the row kernels on HGDP: allele sharing, IBS with frequencies, the
# valid counts of gt_pca(), and KING without AVX2 (the scalar POPCNT kernel)
phase unr_aadrdg_ibs 12 BENCH_ONLY=pairwise_ibs "$D" w5_aadrdg_ibs $A $B aadr_dg only "$T"
phase unr_hgdp       5  BENCH_ONLY=pairwise_ibs,pairwise_allele_sharing,pairwise_ibs_freq,gt_pca "$D" w5_hgdp $A $B hgdp only "$T"
phase unr_hgdp_noavx2 2 BENCH_ONLY=pairwise_king TIDYPOPGEN_NO_AVX2=1 "$D" w5_hgdp_king_noavx2 $A $B hgdp only "$T"
phase unr_aadrdg_as  13 BENCH_ONLY=pairwise_allele_sharing "$D" w5_aadrdg_as $A $B aadr_dg only "$T"
echo "$(date '+%F %T') window finished" >> "$log"
