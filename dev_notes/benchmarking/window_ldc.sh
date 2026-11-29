#!/bin/bash
# Timing window of loci_ld_clump() in one C++ call (branch
# ld_prune_parallel at c1932dbb, lib_clump) against dev (lib_dev): clumping
# on HGDP650 and SGDP (their chromosomes are large, so they take the path of
# before), and pruning on HGDP650 (unchanged since window_ldp.sh). RAD
# (13M contigs) is left out: dev takes too long there for a balanced A/B
# (smoke runs instead). About 20 min once the machine is idle.
#   BENCH_ROOT=~/project_temp/claude/tidypopgen/ld_prune bash window_ldc.sh
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT
D="$S/bench_driver.sh"
R=$BENCH_ROOT/results
log=$R/window_ldc.log
mkdir -p "$R/markers"
# phase <name> <estimated minutes> <env assignments...> <driver> <args>
phase() {
  local name=$1 est=$2; shift 2
  if [ -e "$R/markers/$name" ]; then return; fi
  echo "$(date '+%F %T') load=$(cut -d' ' -f1-3 /proc/loadavg) start $name (~$est min)" >> "$log"
  if ! env "$@"; then
    echo "$(date '+%F %T') failed $name" >> "$log"
    return 1
  fi
  touch "$R/markers/$name"
  echo "$(date '+%F %T') end $name" >> "$log"
}
until awk '{exit !($1 < 1)}' /proc/loadavg; do sleep 15; done
A=(dev "$L/lib_dev")
B=(clump "$L/lib_clump")
phase ldc_hgdp 6 BENCH_ONLY=loci_ld_clump,loci_ld_prune,loci_ld_prune_kb \
  "$D" ldc_hgdp "${A[@]}" "${B[@]}" hgdp only "1 2 4 8" || exit 1
phase ldc_sgdp_clump 9 BENCH_ONLY=loci_ld_clump \
  "$D" ldc_sgdp_clump "${A[@]}" "${B[@]}" sgdp only "8" || exit 1
echo "$(date '+%F %T') window finished" >> "$log"
