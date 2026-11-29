#!/usr/bin/env bash
# Time cases of threads_cpu.R with n_cores = A and B in the balanced order
# A B B A A B, each run in its own process and cgroup, without the untimed
# first call (both arms pay the same first-call costs). The thread settings
# inherited from the shell are removed.
# Usage: run_speed.sh <lib> <data> <out.csv> <A> <B> [cases...]
set -u
lib=$1; data=$2; out=$3; a=$4; b=$5; shift 5
here=$(cd "$(dirname "$0")" && pwd)
log=${out%.csv}.log
for case in "$@"; do
  for nc in "$a" "$b" "$b" "$a" "$a" "$b"; do
    echo "$(date +%T) $(cut -d' ' -f1-3 /proc/loadavg) $case $nc" >> "$log"
    env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT -u OPENBLAS_NUM_THREADS \
      -u MKL_NUM_THREADS WARMUP=0 \
      systemd-run --user --scope -q \
      Rscript "$here/threads_cpu.R" "$lib" "$data" "$case" "$nc" "$out" \
      >> "$log" 2>&1 || echo "FAILED $case $nc" >> "$log"
  done
done
