#!/bin/bash
# indiv_het_obs() and indiv_missingness() with n_cores (lib_indiv, 9bc3440a)
# against dev (lib_dev, 29603e19, single-threaded), 1 2 4 8 threads, on HGDP,
# AADR-DG and SGDP; first the loci_maf() memory diagnostic (dev and final).
# 1 and 4 threads.
#   bash window_indiv.sh             (on manica01)
set -u
S=$(cd "$(dirname "$0")" && pwd)
source "$S/bench_env.sh"
L=$BENCH_ROOT
D="$S/bench_driver.sh"
R=$BENCH_ROOT/results
log=$R/window_indiv.log
mkdir -p "$R/markers"
# phase <name> <estimated minutes> <env assignments...> <driver> <args>:
# runs unless its marker exists (a rerun continues where it stopped)
phase() {
  local name=$1 est=$2; shift 2
  if [ -e "$R/markers/$name" ]; then return; fi
  echo "$(date '+%F %T') load=$(cut -d' ' -f1-3 /proc/loadavg) start $name" >> "$log"
  env "$@" && touch "$R/markers/$name"
  echo "$(date '+%F %T') end $name" >> "$log"
}
until grep -q "window final finished" $R/windows_all.log 2>/dev/null; do sleep 30; done
if [ ! -e "$L/lib_indiv/tidypopgen/libs/tidypopgen.so" ]; then
  echo "$(date '+%F %T') installing lib_indiv" >> "$log"
  mkdir -p "$L/lib_indiv"
  (cd "$L" && TMPDIR=$L/rtmp MAKEFLAGS=-j16 R CMD INSTALL --no-test-load \
    --library=$L/lib_indiv src_indiv > install_indiv.log 2>&1) || { echo "install failed" >> "$log"; exit 1; }
fi
until awk '{exit !($1 < 1)}' /proc/loadavg; do sleep 15; done
echo "$(date '+%F %T') load=$(cut -d' ' -f1-3 /proc/loadavg) start diag_maf" >> "$log"
for l in dev final dev final; do
  OMP_NUM_THREADS=1 TMPDIR=$L/rtmp taskset -c 2 Rscript $S/diag_maf.R $L/lib_$l $l >> $R/diag_maf.txt 2>&1
done
echo "$(date '+%F %T') end diag_maf" >> "$log"
until awk '{exit !($1 < 1)}' /proc/loadavg; do sleep 15; done
A="dev $L/lib_dev"
B="indiv $L/lib_indiv"
T="1 2 4 8"
for d in hgdp aadr_dg sgdp; do
  phase ind_$d 8 BENCH_ONLY=indiv_het_obs_nc,indiv_missingness_nc "$D" wi_$d $A $B $d only "$T"
done
echo "$(date '+%F %T') window finished" >> "$log"
