#!/bin/bash
# Timing window of loci_ld_prune() with the chromosomes in parallel (branch
# ld_prune_parallel, lib_new) against dev (lib_dev): pruning with windows of
# 50 loci and of 500 kb, and clumping (whose packing was refactored), on
# HGDP650 (22 chromosomes) and SGDP (25 chromosomes, 20.8M loci). RAD (13M
# contigs of 1-5 loci) is left out: dev takes about 18 min per call there
# (smoke runs, against 16 s), too long for a balanced A/B. Phases in order
# of priority, each skipped once its marker exists (a rerun continues where
# it stopped); about 35 min once the machine is idle.
#   BENCH_ROOT=~/project_temp/claude/tidypopgen/ld_prune bash window_ldp.sh
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT
D="$S/bench_driver.sh"
R=$BENCH_ROOT/results
log=$R/window_ldp.log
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
B=(new "$L/lib_new")
phase ldp_hgdp 6 BENCH_ONLY=loci_ld_prune,loci_ld_prune_kb,loci_ld_clump \
  "$D" ldp_hgdp "${A[@]}" "${B[@]}" hgdp only "1 2 4 8" || exit 1
phase ldp_sgdp 14 BENCH_ONLY=loci_ld_prune \
  "$D" ldp_sgdp "${A[@]}" "${B[@]}" sgdp only "1 2 4 8" || exit 1
phase ldp_sgdp_kb 7 BENCH_ONLY=loci_ld_prune_kb \
  "$D" ldp_sgdp_kb "${A[@]}" "${B[@]}" sgdp only "8" || exit 1
phase ldp_sgdp_clump 9 BENCH_ONLY=loci_ld_clump \
  "$D" ldp_sgdp_clump "${A[@]}" "${B[@]}" sgdp only "8" || exit 1
echo "$(date '+%F %T') window finished" >> "$log"
