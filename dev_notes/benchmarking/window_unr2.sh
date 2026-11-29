#!/bin/bash
# Timing window 6 of the C++ review: the AVX2 KING kernel with its loops aligned
# (lib_unr2, 783116ec = the unrolled row kernels of 0e0e7537 plus the
# alignment) against dev (lib_dev, 29603e19). Single-threaded KING on HGDP
# ranged from 6% faster to 13% slower than dev between builds, its loop
# placement varying. Installs lib_unr2 from src_unr2 first (all cores),
# then waits for a quiet machine.
# Run at 1 and 4 threads (Andrea, 28 Nov: skip thread counts to save time).
#   bash window_unr2.sh           (on manica01)
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT
D="$S/bench_driver.sh"
R=$BENCH_ROOT/results
log=$R/window_unr2.log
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
if [ ! -e "$L/lib_unr2/tidypopgen/libs/tidypopgen.so" ]; then
  echo "$(date '+%F %T') installing lib_unr2" >> "$log"
  mkdir -p "$L/lib_unr2"
  (cd "$L" && TMPDIR=$L/rtmp MAKEFLAGS=-j16 R CMD INSTALL --no-test-load \
    --library=$L/lib_unr2 src_unr2 > install_unr2.log 2>&1) || { echo "install failed" >> "$log"; exit 1; }
fi
until awk '{exit !($1 < 1)}' /proc/loadavg; do sleep 15; done
A="dev $L/lib_dev"
B="unr2 $L/lib_unr2"
T="1 4"
# KING (AVX2 kernel) on HGDP and AADR-DG, and IBS on HGDP as a check that
# the row kernels are unchanged from lib_unr
phase unr2_hgdp   3  BENCH_ONLY=pairwise_king,pairwise_ibs "$D" w6_hgdp $A $B hgdp only "$T"
phase unr2_aadrdg 13 BENCH_ONLY=pairwise_king "$D" w6_aadrdg_king $A $B aadr_dg only "$T"
echo "$(date '+%F %T') window finished" >> "$log"
