#!/bin/bash
# A B B A A B runs of bench_alleles.R on the synthetic 10M-locus fileset, with
# integer and character names, one R process per run, pinned to one core.
# usage: run_window.sh <dir>, where <dir> has lib_base/ and lib_branch/ (-O2
# installs from git archive), data/syn10m.bed (make_bed.R <dir>/data/syn10m 20
# 10000000) and results/
B=$1
here=$(dirname "$0")
out=$B/results/syn10m.tsv
rm -f $out
for nai in TRUE FALSE; do
  for v in base branch branch base base branch; do
    echo "$(date +%T) $v names_as_int=$nai load=$(cut -d' ' -f1 /proc/loadavg)"
    taskset -c 2 Rscript $here/bench_alleles.R $B/lib_$v $B/data/syn10m.bed $nai $v $out > /dev/null 2>$B/results/err_$v.log || echo "FAILED $v"
  done
done
echo "$(date +%T) done"
