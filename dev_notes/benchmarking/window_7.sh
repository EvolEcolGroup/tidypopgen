#!/bin/bash
# Timing window 7 of the C++ review: KING (AVX2) with its planes on a
# 64-byte boundary (lib_al_nok: 0e0e7537 + aligned planes, without the
# KING loop alignment of 783116ec) against dev (lib_dev). Split loads
# (11-32% of the loads, by build and threads) explained the KING swings.
# 1 and 4 threads.
#   bash window_7.sh              (on manica01)
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT
D="$S/bench_driver.sh"
R=$BENCH_ROOT/results
log=$R/window_7.log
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
B="al $L/lib_al_nok"
T="1 4"
phase w7_hgdp   3  BENCH_ONLY=pairwise_king,pairwise_ibs "$D" w7_hgdp $A $B hgdp only "$T"
phase w7_aadrdg 14 BENCH_ONLY=pairwise_king "$D" w7_aadrdg_king $A $B aadr_dg only "$T"
echo "$(date '+%F %T') window finished" >> "$log"
