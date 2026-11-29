#!/bin/bash
# Timing window 6c of the C++ review: single-thread KING (AVX2) on AADR-DG,
# lib_unr (0e0e7537) against lib_unr2 (783116ec, the KING loops aligned):
# in window 6, lib_unr2 was 6% slower than dev at one thread on AADR-DG
# (95 s, against 83 s for the pairwise build in window 1); this says
# whether the alignment is the cause.
# One thread only (4 threads were 25% faster than dev in window 6).
#   bash window_6c.sh             (on manica01)
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT
D="$S/bench_driver.sh"
R=$BENCH_ROOT/results
log=$R/window_6c.log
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
T="1"
phase w6c_unr_unr2 10 BENCH_ONLY=pairwise_king "$D" w6c_aadrdg_king_unr_unr2 unr "$L/lib_unr" unr2 "$L/lib_unr2" aadr_dg only "$T"
echo "$(date '+%F %T') window finished" >> "$log"
