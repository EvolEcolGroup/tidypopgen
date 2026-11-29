#!/bin/bash
# The memory check of tidypopgen (see README.md): run workflow.R on HGDP650
# with the memory of R, page cache included, capped below the size of the
# data, from a cold page cache, and record the peak anonymous memory (the
# memory that is not the page cache) of each step.
#
# The cap is a transient scope of the user's systemd (Linux, cgroups v2;
# no root): `systemd-run --user --scope -p MemoryMax=<cap>`, with no swap,
# so that the kernel kills R if the workflow needs more than the cap. The
# backing file of HGDP650 is 670 MB and R with tidypopgen and HGDP loaded
# takes 340-430 MB of anonymous memory once HGDP650 is read, so a cap of
# 1 GB leaves less page cache than the backing file: part of every pass over
# the genotypes reads the disk (see README.md).
#
# Usage: run_check.sh <lib> <out_dir> [cap, default 1G] [n_cores, default 4]
# <lib> is a library with tidypopgen installed by R CMD INSTALL. The PLINK
# files are those of the articles (vignettes/articles/data/hgdp/, not in
# git); MEMCHECK_BED and MEMCHECK_POPS give other paths. Results, in
# <out_dir>: steps.csv (the steps that ended: time and hash of the result),
# samples.tsv (time, step, RssAnon and RssFile of R in kB, every 0.2 s),
# summary.csv (the peak RssAnon of each step), workflow.log (R's output),
# result.txt (passed, or the step that was killed).
set -u
lib=$(readlink -f "$1")
out_dir=$(readlink -f "$2")
cap=${3:-1G}
n_cores=${4:-4}
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../.." && pwd)
bed=${MEMCHECK_BED:-$repo/vignettes/articles/data/hgdp/hgdp650.qc.hg19.bed}
pops=${MEMCHECK_POPS:-$(dirname "$bed")/hgdp650_id_pop.txt}
bed=$(readlink -f "$bed")
pops=$(readlink -f "$pops")
mkdir -p "$out_dir/work" "$out_dir/rtmp"
rm -rf "$out_dir/work/"* "$out_dir/rtmp/"*
rm -f "$out_dir"/{steps.csv,samples.tsv,summary.csv,workflow.log,result.txt,current_step}

# a cold page cache for the input files (posix_fadvise DONTNEED, no root)
for f in "${bed%.bed}".bed "${bed%.bed}".bim "${bed%.bed}".fam; do
  dd if="$f" iflag=nocache count=0 status=none
done

# the processes started by a process, those they started, and so on
# (workers of parallel R code count towards the cap too)
descendants() {
  local c
  for c in $(pgrep -P "$1"); do
    echo "$c"
    descendants "$c"
  done
}

echo "$(date -Is) start: cap $cap, $n_cores cores, $(uptime)" \
  > "$out_dir/workflow.log"
# (systemd-run --scope runs the command in its own process, so $! is R)
TMPDIR=$out_dir/rtmp OMP_NUM_THREADS=$n_cores \
  systemd-run --user --scope --quiet -p MemoryMax="$cap" -p MemorySwapMax=0 \
  Rscript "$here/workflow.R" "$lib" "$bed" "$pops" "$out_dir" "$n_cores" \
  >> "$out_dir/workflow.log" 2>&1 &
pid=$!
printf "time\tstep\trss_anon_kb\trss_file_kb\n" > "$out_dir/samples.tsv"
while kill -0 "$pid" 2> /dev/null; do
  step=$(tail -n 1 "$out_dir/current_step" 2> /dev/null)
  anon=0
  file=0
  for p in "$pid" $(descendants "$pid"); do
    a=$(awk '/^RssAnon/ {print $2}' "/proc/$p/status" 2> /dev/null)
    f=$(awk '/^RssFile/ {print $2}' "/proc/$p/status" 2> /dev/null)
    anon=$((anon + ${a:-0}))
    file=$((file + ${f:-0}))
  done
  printf "%s\t%s\t%s\t%s\n" "$(date +%s.%N)" "${step:-start}" "$anon" "$file" \
    >> "$out_dir/samples.tsv"
  sleep 0.2
done
wait "$pid"
status=$?
last=$(tail -n 1 "$out_dir/current_step" 2> /dev/null)
if [ "$status" -eq 0 ] && [ "$last" = "done" ]; then
  echo "passed (cap $cap)" > "$out_dir/result.txt"
elif [ "$status" -eq 137 ]; then
  echo "killed in step ${last:-start} (over the cap of $cap)" \
    > "$out_dir/result.txt"
else
  echo "failed in step ${last:-start} (exit status $status)" \
    > "$out_dir/result.txt"
fi
echo "$(date -Is) end: $(cat "$out_dir/result.txt")" >> "$out_dir/workflow.log"

# the peak RssAnon of each step (MB), with its time; a step shorter than the
# sampling interval has no sample, and no peak
Rscript -e '
out <- commandArgs(trailingOnly = TRUE)[1]
s <- utils::read.delim(file.path(out, "samples.tsv"))
peak <- tapply(s$rss_anon_kb, s$step, max) / 1024
steps <- utils::read.csv(file.path(out, "steps.csv"))
order_steps <- unique(c("start", steps$step, s$step))
res <- data.frame(step = order_steps)
res$peak_anon_mb <- round(as.numeric(peak[res$step]))
res <- merge(res, steps, all.x = TRUE, sort = FALSE)
res <- res[order(match(res$step, order_steps)), ]
utils::write.csv(res, file.path(out, "summary.csv"), row.names = FALSE)
print(res, row.names = FALSE)
' "$out_dir"
cat "$out_dir/result.txt"
# (non-zero unless the workflow passed)
grep -q "^passed" "$out_dir/result.txt"
