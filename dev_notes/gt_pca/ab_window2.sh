#!/bin/bash
# Second A/B window: the branch with blocks of whole sub-blocks (lib_new2,
# 22e00578) against dev, in balanced order where the runs are short; on the
# AADR, one run of dev as the reference of this window.
W=~/project_temp/claude/tidypopgen/grm_single
cd $W
export TMPDIR=$W/rtmp OMP_PROC_BIND=close OMP_PLACES=cores
R=$W/results2
mkdir -p $R
run8() { OMP_NUM_THREADS=8 taskset -c 0-7 Rscript ab_run.R "$@" $R; sleep 5; }
run23() { env -u OMP_PROC_BIND -u OMP_PLACES OMP_NUM_THREADS=23 Rscript ab_run.R "$@" $R; sleep 5; }
HGDP=$W/data/hgdp650.gt; SUB=$W/data/aadr4k.gt; AADR=$W/data/aadr30k.gt
echo "start $(date) $(cat /proc/loadavg)" >> $R/window.log
for d in $HGDP $SUB; do
  for v in dev new2 new2 dev dev new2; do run8 $W/lib_$v $v $d 8 default; done
done
for v in new2 dev new2; do run8 $W/lib_$v $v $AADR 8 default; done
run23 $W/lib_new2 new2 $AADR 23 default
echo "end $(date) $(cat /proc/loadavg)" >> $R/window.log
