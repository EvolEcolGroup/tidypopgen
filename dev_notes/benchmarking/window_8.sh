#!/bin/bash
# Timing window 8 of the C++ review: gt_pca() before (lib_base, ef0e99b6)
# and after (lib_new) the last fixes: the engine chosen from the BLAS
# library, the loadings on n_cores, Eigen single-threaded inside our
# OpenMP regions. Installs lib_new from src_new first (all cores).
# 1 and 4 threads.
#   bash window_8.sh              (on manica01)
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT
D="$S/bench_driver.sh"
R=$BENCH_ROOT/results
log=$R/window_8.log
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
if [ ! -e "$L/lib_new/tidypopgen/libs/tidypopgen.so" ]; then
  echo "$(date '+%F %T') installing lib_new" >> "$log"
  mkdir -p "$L/lib_new"
  (cd "$L" && TMPDIR=$L/rtmp MAKEFLAGS=-j16 R CMD INSTALL --no-test-load \
    --library=$L/lib_new src_new > install_new.log 2>&1) || { echo "install failed" >> "$log"; exit 1; }
fi
until awk '{exit !($1 < 1)}' /proc/loadavg; do sleep 15; done
A="base $L/lib_base"
B="new $L/lib_new"
T="1 4"
phase w8_hgdp_pca   4  BENCH_ONLY=gt_pca "$D" w8_hgdp_pca $A $B hgdp only "$T"
phase w8_aadrdg_pca 25 BENCH_ONLY=gt_pca "$D" w8_aadrdg_pca $A $B aadr_dg only "$T"
echo "$(date '+%F %T') window finished" >> "$log"
