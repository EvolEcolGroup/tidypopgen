#!/bin/bash
# Hardware counters of KING (pairwise_king(as_matrix = TRUE), 3 calls plus
# loading) for several builds and thread counts, on the P-cores of manica01
# (1 thread: core 2; t threads: cores 0..t-1). Events are counted per
# process with the cpu_core PMU (the topdown-* events cannot be: they need
# system-wide counting). Two groups, so that no event is multiplexed:
#   G1: instruction supply (decoded micro-op cache vs legacy decoders)
#   G2: stalls, cache misses and split loads (mem_inst_retired.split_loads
#       found the cause of KING's swings between builds, see benchmarking.md)
#   bash king_counters.sh <gt file> "<lib names>" "<threads>" > out.txt
# Libraries are $L/lib_<name>. Output: threads lib group event count.
L=${BENCH_ROOT:-~/project_temp/claude/tidypopgen/cr_cpp}
S=$(cd "$(dirname "$0")" && pwd)
G1=cpu_core/cycles/u,cpu_core/instructions/u,cpu_core/idq.dsb_uops/u,cpu_core/idq.mite_uops/u,cpu_core/lsd.uops/u,cpu_core/uops_issued.any/u,cpu_core/idq_bubbles.core/u,cpu_core/frontend_retired.dsb_miss/u
G2=cpu_core/cycles/u,cpu_core/cycle_activity.stalls_total/u,cpu_core/cycle_activity.stalls_l1d_miss/u,cpu_core/cycle_activity.stalls_l2_miss/u,cpu_core/l2_rqsts.miss/u,cpu_core/mem_inst_retired.split_loads/u,cpu_core/mem_inst_retired.all_loads/u,cpu_core/br_misp_retired.all_branches/u
for t in $3; do
  if [ "$t" = 1 ]; then cpus=2; else cpus=0-$((t - 1)); fi
  for g in G1 G2; do
    for l in $2; do
      OMP_NUM_THREADS=$t OMP_PROC_BIND=close OMP_PLACES=cores TMPDIR=$L/rtmp \
        taskset -c $cpus perf stat -x, -e "${!g}" \
        Rscript "$S/king_calls.R" "$L/lib_$l" "$t" 3 "$1" 2>&1 |
        awk -F, -v t="$t" -v l="$l" -v g="$g" '/cpu_core/ {print t, l, g, $3, $1}'
    done
  done
done
