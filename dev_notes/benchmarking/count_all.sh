#!/bin/bash
# Instructions and cycles per call of R expressions, for several builds:
# (run with K = 11 calls - run with K = 1 call) / 10, on one core, so that
# the cost of loading the data cancels out. Instruction counts do not depend
# on the load: this works on a busy laptop (see benchmarking.md).
#   LIBS="dev fix" COUNT_LIBS="dev=/path/lib_dev fix=/path/lib_fix" \
#     bash count_all.sh < fns.txt > counts.txt
# fns.txt has one line per expression: name|expr|gt file (optional), e.g.
#   alt_freq|loci_alt_freq(g, n_cores = 1)
# Output: name lib K instructions cycles digest-of-result
S=$(cd "$(dirname "$0")" && pwd)
declare -A L
for kv in $COUNT_LIBS; do L[${kv%%=*}]=${kv#*=}; done
while IFS='|' read -r name expr gt; do
  for l in $LIBS; do
    for K in 1 11; do
      out=$(OMP_NUM_THREADS=1 taskset -c 2 perf stat -x, -e instructions:u,cycles:u \
        Rscript "$S/fn_calls.R" "${L[$l]}" "$expr" $K $gt 2>&1)
      d=$(echo "$out" | head -1)
      i=$(echo "$out" | grep instructions | cut -d, -f1)
      c=$(echo "$out" | grep cycles | cut -d, -f1)
      echo "$name $l $K $i $c $d"
    done
  done
done
# per-call counts:
#   awk '{k[$1" "$2" "$3]=$4} END {for (x in k) if (x ~ / 11$/) {split(x,a," ");
#     printf "%s %s %.3f G\n", a[1], a[2], (k[x]-k[a[1]" "a[2]" 1"])/1e10}}' counts.txt
