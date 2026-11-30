#!/bin/bash
# A/B timing window of gt_pca(): dev against the branch, in balanced order.
# Run on manica01 with the machine quiet. Paths: W (work folder), LIB_DEV,
# LIB_NEW, data files.
W=~/project_temp/claude/tidypopgen/grm_single
cd $W
export TMPDIR=$W/rtmp OMP_PROC_BIND=close OMP_PLACES=cores
run8() { OMP_NUM_THREADS=8 taskset -c 0-7 Rscript ab_run.R "$@" $W/results; sleep 5; }
run23() { env -u OMP_PROC_BIND -u OMP_PLACES OMP_NUM_THREADS=23 Rscript ab_run.R "$@" $W/results; sleep 5; }
HGDP=~/project_temp/claude/tidypopgen/ld_prune/data/hgdp650.gt; SUB=$W/data/aadr4k.gt; AADR=$W/data/aadr30k.gt
echo "start $(date) $(cat /proc/loadavg)" >> results/window.log
# 1. HGDP650 and the 4,000-individual AADR subset: A B B A A B, 8 P-cores
for d in $HGDP $SUB; do
  for v in dev new new dev dev new; do run8 $W/lib_$v $v $d 8 default; done
done
# identity checks: the branch with engine "blas" against dev; the internal
# engine of both
for d in $HGDP $SUB; do
  run8 $W/lib_new new $d 8 blas; run8 $W/lib_new new $d 8 internal
  run8 $W/lib_dev dev $d 8 internal
done
# 2. AADR (>= 30k loci, 16,161 individuals): A B B A on 8 P-cores, then the
# default n_cores (23 threads, unpinned) once each
for v in dev new new dev; do run8 $W/lib_$v $v $AADR 8 default; done
for v in dev new; do run23 $W/lib_$v $v $AADR 23 default; done
echo "end $(date) $(cat /proc/loadavg)" >> results/window.log
