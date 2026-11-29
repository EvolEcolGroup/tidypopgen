#!/bin/bash
# Timing window 2 of the C++ review: the per-locus kernels branch (lib_kn,
# 391a09af) against dev (lib_dev, 29603e19), then item 7 alone (the shared
# block loop of the population statistics and Fst, f2b941ef: lib_kn7 =
# c7f106db, the commit before it, against lib_kn). Each phase is a balanced
# A B B A A B run per thread count (bench_driver.sh). A phase that finished
# leaves a marker, so that a rerun continues where it stopped.
#   bash window_kn.sh            (on manica01)
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT
D="$S/bench_driver.sh"
T="1 2 4 8"
R=$BENCH_ROOT/results
log=$R/window_kn.log
mkdir -p "$R/markers"
# phase <name> <estimated minutes> <env assignments...> <driver> <args>:
# runs unless its marker exists, or unless it would end after the deadline
# (epoch seconds in results/deadline_kn, agreed with the other users of the
# machine)
phase() {
  local name=$1 est=$2; shift 2
  if [ -e "$R/markers/$name" ]; then return; fi
  if [ -s "$R/deadline_kn" ] && [ $(( $(date +%s) + est * 60 )) -gt "$(cat "$R/deadline_kn")" ]; then
    echo "$(date '+%F %T') skip $name (would end after the deadline)" >> "$log"
    return
  fi
  echo "$(date '+%F %T') load=$(cut -d' ' -f1-3 /proc/loadavg) start $name" >> "$log"
  env "$@" && touch "$R/markers/$name"
  echo "$(date '+%F %T') end $name" >> "$log"
}
A="dev $L/lib_dev"
B="kn $L/lib_kn"
# the per-locus suite without the two single-threaded indiv_* functions,
# which are timed at 1 thread only on AADR
LOCUS_MT=loci_alt_freq,loci_alt_freq_counts,loci_maf,loci_pi,loci_missingness,loci_hwe,qc_report_loci
POPSTATS=pop_het_obs,pop_het_exp,pop_global_stats,pop_fis,pairwise_pop_fst_hudson,pairwise_pop_fst_nei87,pairwise_pop_fst_wc84
for d in hgdp aadr_dg sgdp rad; do
  phase kn_${d}_locus     10 BENCH_ONLY= "$D" w2_${d}_locus $A $B $d locus "$T"
  phase kn_${d}_grouped   20 BENCH_ONLY= "$D" w2_${d}_grouped $A $B $d grouped "$T"
done
phase kn_aadr_locus_t1   22 BENCH_ONLY= "$D" w2_aadr_locus_t1 $A $B aadr locus "1"
phase kn_aadr_locus_mt   20 BENCH_ONLY=$LOCUS_MT "$D" w2_aadr_locus_mt $A $B aadr only "2 4 8"
phase item7_hgdp         10 BENCH_ONLY=$POPSTATS "$D" w2_item7_hgdp kn7 "$L/lib_kn7" kn "$L/lib_kn" hgdp only "$T"
phase item7_aadrdg       15 BENCH_ONLY=$POPSTATS "$D" w2_item7_aadrdg kn7 "$L/lib_kn7" kn "$L/lib_kn" aadr_dg only "$T"
echo "$(date '+%F %T') window finished" >> "$log"
