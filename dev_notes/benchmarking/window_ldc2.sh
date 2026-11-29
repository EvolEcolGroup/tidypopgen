#!/bin/bash
# Timing window of a81a36f6 (clumping with the positions as doubles) against dev
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT; D="$S/bench_driver.sh"; R=$BENCH_ROOT/results; log=$R/window_ldc2.log
mkdir -p "$R/markers"
phase() {
  local name=$1 est=$2; shift 2
  if [ -e "$R/markers/$name" ]; then return; fi
  echo "$(date "+%F %T") load=$(cut -d" " -f1-3 /proc/loadavg) start $name (~$est min)" >> "$log"
  if ! env "$@"; then
    echo "$(date "+%F %T") failed $name" >> "$log"
    return 1
  fi
  touch "$R/markers/$name"
  echo "$(date "+%F %T") end $name" >> "$log"
}
until awk "{exit !(\$1 < 1)}" /proc/loadavg; do sleep 15; done
A=(dev "$L/lib_dev"); B=(clump2 "$L/lib_clump2")
phase ldc2_sgdp 7 BENCH_ONLY=loci_ld_clump "$D" ldc2_sgdp "${A[@]}" "${B[@]}" sgdp only "8" || exit 1
phase ldc2_hgdp 2 BENCH_ONLY=loci_ld_clump "$D" ldc2_hgdp "${A[@]}" "${B[@]}" hgdp only "1 8" || exit 1
echo "$(date "+%F %T") window finished" >> "$log"
