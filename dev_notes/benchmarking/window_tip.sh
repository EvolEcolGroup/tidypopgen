#!/bin/bash
# Last check of the C++ review: dev (lib_dev, 29603e19) against the tip of
# codereview_cpp (lib_tip, a16cddfa: the indiv_ploidy() reference-count fix
# and the parallel indiv_*). loci_maf() memory diagnostic, per-locus suites,
# indiv_het_obs()/indiv_missingness() with n_cores, and hardware counters of
# indiv_missingness() on AADR-DG with 1 thread (the 8% seen with lib_indiv).
# 1 and 4 threads.
#   bash window_tip.sh             (on manica01)
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT
D="$S/bench_driver.sh"
R=$BENCH_ROOT/results
log=$R/window_tip.log
mkdir -p "$R/markers"
phase() {
  local name=$1 est=$2; shift 2
  if [ -e "$R/markers/$name" ]; then return; fi
  echo "$(date '+%F %T') load=$(cut -d' ' -f1-3 /proc/loadavg) start $name" >> "$log"
  env "$@" && touch "$R/markers/$name"
  echo "$(date '+%F %T') end $name" >> "$log"
}
echo "$(date '+%F %T') waiting for load < 1" >> "$log"
until awk '{exit !($1 < 1)}' /proc/loadavg; do sleep 15; done
if [ ! -e "$R/markers/tip_diag_maf" ]; then
  echo "$(date '+%F %T') load=$(cut -d' ' -f1-3 /proc/loadavg) start diag_maf" >> "$log"
  for l in dev tip dev tip; do
    OMP_NUM_THREADS=1 TMPDIR=$L/rtmp taskset -c 2 Rscript $S/diag_maf.R $L/lib_$l $l >> $R/diag_maf_tip.txt 2>&1
  done
  touch "$R/markers/tip_diag_maf"
  echo "$(date '+%F %T') end diag_maf" >> "$log"
fi
A="dev $L/lib_dev"
B="tip $L/lib_tip"
T="1 4"
phase tip_sgdp_locus    4 BENCH_ONLY= "$D" wt_sgdp_locus $A $B sgdp locus "$T"
phase tip_hgdp_locus    2 BENCH_ONLY= "$D" wt_hgdp_locus $A $B hgdp locus "$T"
phase tip_aadrdg_locus  3 BENCH_ONLY= "$D" wt_aadrdg_locus $A $B aadr_dg locus "$T"
for d in aadr_dg hgdp sgdp; do
  phase tip_ind_$d 2 BENCH_ONLY=indiv_het_obs_nc,indiv_missingness_nc "$D" wt_ind_$d $A $B $d only "$T"
done
if [ ! -e "$R/markers/tip_counters" ]; then
  echo "$(date '+%F %T') load=$(cut -d' ' -f1-3 /proc/loadavg) start counters" >> "$log"
  E=cpu_core/cycles/u,cpu_core/instructions/u,cpu_core/idq.dsb_uops/u,cpu_core/idq.mite_uops/u,cpu_core/lsd.uops/u,cpu_core/cycle_activity.stalls_l1d_miss/u,cpu_core/mem_inst_retired.split_loads/u,cpu_core/br_misp_retired.all_branches/u
  # (dev's indiv_missingness() has no n_cores: it always used one core)
  X='if ("n_cores" %in% names(formals(tidypopgen:::indiv_missingness.vctrs_bigSNP))) indiv_missingness(g, n_cores = 1) else indiv_missingness(g)'
  for l in dev tip dev tip; do
    OMP_NUM_THREADS=1 TMPDIR=$L/rtmp taskset -c 2 perf stat -x, -e "$E" \
      Rscript $S/fn_calls.R $L/lib_$l "$X" 1 $BENCH_DATA/aadr_dg.gt 2>&1 |
      awk -F, -v l="$l" -v k=1 '/cpu_core/ {print l, k, $3, $1}' >> $R/counters_tip.txt
    OMP_NUM_THREADS=1 TMPDIR=$L/rtmp taskset -c 2 perf stat -x, -e "$E" \
      Rscript $S/fn_calls.R $L/lib_$l "$X" 6 $BENCH_DATA/aadr_dg.gt 2>&1 |
      awk -F, -v l="$l" -v k=6 '/cpu_core/ {print l, k, $3, $1}' >> $R/counters_tip.txt
  done
  touch "$R/markers/tip_counters"
  echo "$(date '+%F %T') end counters" >> "$log"
fi
echo "$(date '+%F %T') window finished" >> "$log"
