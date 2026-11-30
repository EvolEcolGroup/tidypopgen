#!/bin/bash
# Timing window of the overnight pcadapt job (branch speed_pcadapt, commits
# 14c07b39 and 8d0cf945): dev ($B/lib_dev) against the new build
# ($B/pcadapt/lib), suite pcadapt ($B/pcadapt/bench_extra.R), on hgdp, sgdp
# and rad, at 1 and 8 threads (A B B A A B each). The suite times
# gt_pcadapt(k = 5) on each dataset, and on the hgdp runs also on hgdp_m (a
# copy of HGDP650 with 25% missing genotypes). Its untimed set-up is cached
# in $B/pcadapt/data/ (made with lib_dev beforehand): the loci that
# gt_pcadapt() can test (keep_*.rds), the PCA (pca_*.rds, gt_pca(k = 10),
# stripped of what gt_pcadapt() does not use) and the scores of dev
# (ref_*.rds, for the digest: rounding-level differences only, see
# bench_extra.R). Estimated 35 min (dev at 1 thread: about 65 s per call on
# sgdp, 35 s on rad; 25-35 s of loading and set-up per sgdp or rad run).
# Run by the main session with run_window.sh pcadapt.
B=/home/andrea/project_temp/claude/tidypopgen/overnight
status=0
for d in hgdp sgdp rad; do
  echo "$(date '+%F %T') start pcadapt_$d load=$(cut -d' ' -f1-3 /proc/loadavg)"
  BENCH_EXTRA=$B/pcadapt/bench_extra.R $B/scripts/bench_driver.sh pcadapt_$d \
    dev $B/lib_dev new $B/pcadapt/lib $d pcadapt "1 8" || status=1
  echo "$(date '+%F %T') end pcadapt_$d"
done
for d in hgdp sgdp rad; do
  Rscript $B/scripts/bench_summary.R $B/results/pcadapt_$d dev new || status=1
done
exit $status
