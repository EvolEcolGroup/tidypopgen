#!/bin/bash
# Timing window of the January 2027 review: dev before it (lib_dev27,
# 37e41389) against the reviewed branch (lib_cr27, $1), on the real data of
# the articles: the readers (the full RAD VCF, 18.6M variants, and the SGDP
# VCF), the suites for the functions that the review changed
# (bench_extra_cr27.R: RAD with names and chromosomes as integers, and
# simulated data with sex chromosomes), then the usual suites, which should
# not change. Both builds are installed from git archives of the repository,
# so a clone with the two commits is needed. A rerun continues where it
# stopped (results/markers).
#   bash window_cr27.sh <commit of the reviewed branch> [clone]   (on manica01)
# About 1 h 30 at 1 and 4 threads (a guess from the timings on a 4-core
# machine in the cloud). Then, for each tag:
#   Rscript bench_summary.R $BENCH_ROOT/results/<tag> dev27 cr27
set -u
S=$(cd "$(dirname "$0")" && pwd)
export BENCH_ROOT=${BENCH_ROOT:-$HOME/project_temp/claude/tidypopgen/cr27}
# (the data of the November 2026 review, if they are still there)
old_data=$HOME/project_temp/claude/tidypopgen/cr_cpp/data
if [ -z "${BENCH_DATA:-}" ] && [ -s "$old_data/hgdp650.gt" ]; then
  export BENCH_DATA=$old_data
fi
source "$S/bench_env.sh"
new=${1:?give the commit of the reviewed branch}
repo=${2:-$HOME/git/tidypopgen}
L=$BENCH_ROOT
D="$S/bench_driver.sh"
R=$BENCH_ROOT/results
log=$R/window_cr27.log
mkdir -p "$R/markers" "$BENCH_DATA" "$TMPDIR"
phase() {
  local name=$1; shift
  if [ -e "$R/markers/$name" ]; then return; fi
  echo "$(date '+%F %T') load=$(cut -d' ' -f1-3 /proc/loadavg) start $name" >> "$log"
  env "$@" && touch "$R/markers/$name"
  echo "$(date '+%F %T') end $name" >> "$log"
}
install_commit() {
  local label=$1 commit=$2
  if [ -e "$L/lib_$label/tidypopgen/libs/tidypopgen.so" ]; then return; fi
  echo "$(date '+%F %T') installing lib_$label ($commit)" >> "$log"
  mkdir -p "$L/src_$label" "$L/lib_$label"
  git -C "$repo" archive "$commit" | tar -x -C "$L/src_$label"
  (cd "$L" && MAKEFLAGS=-j16 R CMD INSTALL --no-test-load \
    --library="$L/lib_$label" "src_$label" > "install_$label.log" 2>&1) ||
    { echo "install of $label failed" >> "$log"; exit 1; }
}
install_commit dev27 37e41389
install_commit cr27 "$new"
if [ ! -s "$BENCH_DATA/sexbig.gt" ]; then
  Rscript "$S/make_sex_data.R" "$L/lib_dev27" "$BENCH_DATA" >> "$log" 2>&1 || exit 1
fi
# without hgdp650.gt (made by prepare_data.R), the phases on HGDP fail and are
# not marked as done; the others run
until awk '{exit !($1 < 1)}' /proc/loadavg; do sleep 15; done
A="dev27 $L/lib_dev27"
B="cr27 $L/lib_cr27"
T="1 4"
X="$S/bench_extra_cr27.R"
phase sex     BENCH_EXTRA="$X" BENCH_ONLY= "$D" cr27_sex $A $B sexbig cr27_sex "$T"
phase rad     BENCH_EXTRA="$X" BENCH_ONLY= "$D" cr27_rad $A $B rad_int cr27_rad "$T"
phase readers BENCH_ONLY=read_bed_hgdp,read_geno_ho,read_vcf_rad,read_vcf_sgdp,merge_vcfs \
  "$D" cr27_readers $A $B files only "$T"
for d in hgdp sgdp rad; do
  phase locus_$d BENCH_ONLY= "$D" cr27_${d}_locus $A $B $d locus "$T"
done
phase grouped_hgdp  BENCH_ONLY= "$D" cr27_hgdp_grouped $A $B hgdp grouped "$T"
phase pairwise_hgdp BENCH_ONLY= "$D" cr27_hgdp_pairwise $A $B hgdp pairwise "$T"
echo "$(date '+%F %T') window finished" >> "$log"
