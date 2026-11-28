#!/bin/bash
# Timing window 3 of the C++ review: the pairwise branch with its loops
# aligned to 64 bytes (lib_pw2, 2793a4ed) against dev (lib_dev, 29603e19),
# to check that the IBS slowdown of 0d45dd61 (code placement only) is gone.
# Builds lib_pw2 first (all cores), then waits for a quiet machine.
#   bash window_pw2.sh            (on manica01)
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT
D="$S/bench_driver.sh"
R=$BENCH_ROOT/results
log=$R/window_pw2.log
mkdir -p "$R/markers"
# phase <name> <estimated minutes> <env assignments...> <driver> <args>:
# runs unless its marker exists, or unless it would end after the deadline
# (epoch seconds in results/deadline_pw2, agreed with the other users of the
# machine)
phase() {
  local name=$1 est=$2; shift 2
  if [ -e "$R/markers/$name" ]; then return; fi
  if [ -s "$R/deadline_pw2" ] && [ $(( $(date +%s) + est * 60 )) -gt "$(cat "$R/deadline_pw2")" ]; then
    echo "$(date '+%F %T') skip $name (would end after the deadline)" >> "$log"
    return
  fi
  echo "$(date '+%F %T') load=$(cut -d' ' -f1-3 /proc/loadavg) start $name" >> "$log"
  env "$@" && touch "$R/markers/$name"
  echo "$(date '+%F %T') end $name" >> "$log"
}
if [ ! -e "$L/lib_pw2/tidypopgen/libs/tidypopgen.so" ]; then
  echo "$(date '+%F %T') installing lib_pw2" >> "$log"
  (cd "$L" && TMPDIR=$L/rtmp MAKEFLAGS=-j16 R CMD INSTALL --no-test-load \
    --library=$L/lib_pw2 src_pw2 > install_pw2.log 2>&1) || { echo "install failed" >> "$log"; exit 1; }
fi
until awk '{exit !($1 < 1)}' /proc/loadavg; do sleep 15; done
A="dev $L/lib_dev"
B="pw2 $L/lib_pw2"
PW=pairwise_king,pairwise_ibs,pairwise_ibs_freq,pairwise_allele_sharing,gt_pca
# trimmed to 1 and 4 threads on 28 Nov (Andrea: skip thread counts to save time)
phase pw2_hgdp        9 BENCH_ONLY=$PW "$D" w3_hgdp_pw2 $A $B hgdp only "1 4"
phase pw2_hgdp_noavx2 4 BENCH_ONLY=pairwise_king TIDYPOPGEN_NO_AVX2=1 "$D" w3_hgdp_king_noavx2 $A $B hgdp only "1 4"
phase pw2_aadrdg      25 BENCH_ONLY=pairwise_ibs,pairwise_allele_sharing "$D" w3_aadrdg_pw2 $A $B aadr_dg only "1 4"
echo "$(date '+%F %T') window finished" >> "$log"
