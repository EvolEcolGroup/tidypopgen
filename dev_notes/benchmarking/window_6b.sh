#!/bin/bash
# Timing window 6b of the C++ review: single- and 4-thread KING (AVX2) on
# HGDP, lib_cr2 (ab582c06) against lib_unr (0e0e7537) and lib_unr2
# (783116ec): in window 6, lib_unr2 was 18% faster than lib_cr2 at one
# thread but 12% slower at 4 threads; these two runs separate the effect
# of the unroll build from that of the KING alignment.
# Run at 1 and 4 threads (Andrea, 28 Nov: skip thread counts to save time).
#   bash window_6b.sh             (on manica01)
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT
D="$S/bench_driver.sh"
R=$BENCH_ROOT/results
log=$R/window_6b.log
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
T="1 4"
phase w6b_cr2_unr  3 BENCH_ONLY=pairwise_king "$D" w6b_king_cr2_unr  cr2 "$L/lib_cr2" unr  "$L/lib_unr"  hgdp only "$T"
phase w6b_cr2_unr2 3 BENCH_ONLY=pairwise_king "$D" w6b_king_cr2_unr2 cr2 "$L/lib_cr2" unr2 "$L/lib_unr2" hgdp only "$T"
echo "$(date '+%F %T') window finished" >> "$log"
