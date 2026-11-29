#!/usr/bin/env bash
# Run every case of threads_cpu.R for one build, with n_cores = 1 and 2
# (and the default), each in its own cgroup. Thread settings inherited from
# the shell are removed, so that the BLAS and OpenMP use their defaults.
# Usage: run_threads.sh <lib> <data> <out.csv> [cases...]
set -u
lib=$1; data=$2; out=$3; shift 3
here=$(cd "$(dirname "$0")" && pwd)
cases=("$@")
if [ ${#cases[@]} -eq 0 ]; then
  mapfile -t cases < <(grep -oE '^  [a-zA-Z_0-9]+ = list\(' "$here/threads_cpu.R" | sed -E 's/^  ([a-zA-Z_0-9]+) = list\(/\1/')
fi
log=${out%.csv}.log
for case in "${cases[@]}"; do
  for nc in 1 2 default; do
    echo "$(date +%T) $(cut -d' ' -f1-3 /proc/loadavg) $case $nc" >> "$log"
    env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT -u OPENBLAS_NUM_THREADS \
      -u MKL_NUM_THREADS \
      systemd-run --user --scope -q \
      Rscript "$here/threads_cpu.R" "$lib" "$data" "$case" "$nc" "$out" \
      >> "$log" 2>&1 || echo "FAILED $case $nc" >> "$log"
  done
done
