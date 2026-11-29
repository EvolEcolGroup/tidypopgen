#!/bin/bash
# Balanced A/B benchmark of two tidypopgen libraries on manica01.
#   bench_driver.sh <tag> <labelA> <libA> <labelB> <libB> <dataset> <suite> "<threads>"
# For each thread count, runs A B B A A B (one R process per run). 1-thread runs
# are pinned to P-core 2; multi-thread runs to P-cores 0-7 with OpenMP threads
# bound to cores. Results: $BENCH_ROOT/results/<tag>/*.rds, log in run.log.
set -u
source "$(dirname "$0")/bench_env.sh"
tag=$1; la=$2; liba=$3; lb=$4; libb=$5; dataset=$6; suite=$7; threads=$8
out=$BENCH_ROOT/results/$tag
mkdir -p "$out"
failed=0
for t in $threads; do
  k=0
  for which in A B B A A B; do
    k=$((k + 1))
    if [ "$which" = A ]; then label=$la; lib=$liba; else label=$lb; lib=$libb; fi
    if [ "$t" -eq 1 ]; then cpus=2; else cpus=0-7; fi
    f=$out/${label}_${dataset}_${suite}_t${t}_r${k}.rds
    echo "$(date '+%F %T') load=$(cut -d' ' -f1-3 /proc/loadavg) $label $dataset $suite t=$t r=$k" >> "$out/run.log"
    OMP_NUM_THREADS=$t OPENBLAS_NUM_THREADS=$t OMP_PROC_BIND=close OMP_PLACES=cores \
      taskset -c $cpus Rscript "$(dirname "$0")/bench_run.R" "$lib" "$dataset" "$t" "$suite" "$f" "$label" \
      >> "$out/run.log" 2>&1 || failed=1
    sleep 5
  done
done
echo "$(date '+%F %T') finished (failed runs: $failed)" >> "$out/run.log"
# (non-zero if any run failed: its phase is then not marked as done)
exit $failed
