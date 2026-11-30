#!/bin/bash
# Run the timing window of one area on a quiet manica01:
#   run_window.sh <area>
# Sets the QUIET flag ($B/QUIET: every agent or job that follows the rule
# pauses its heavy steps), waits until the 1-minute load stays below 1 (two
# checks 30 s apart; at most 30 min), runs $B/<area>/window.sh (A B B A A B
# runs through bench_driver.sh or a driver of its own), then removes the
# flag. Used for the overnight speed-ups of 30 Nov 2026; B is the job's
# folder in ~/project_temp/claude/tidypopgen/.
B=${BENCH_ROOT:-$HOME/project_temp/claude/tidypopgen/overnight}
area=$1
touch $B/QUIET
echo "$(date '+%F %T') QUIET set for $area" >> $B/windows.log
ok=0
for i in $(seq 1 60); do
  l=$(cut -d' ' -f1 /proc/loadavg)
  if awk "BEGIN{exit !($l < 1.0)}"; then ok=$((ok + 1)); else ok=0; fi
  [ $ok -ge 2 ] && break
  sleep 30
done
echo "$(date '+%F %T') start $area load=$(cut -d' ' -f1-3 /proc/loadavg)" >> $B/windows.log
bash $B/$area/window.sh >> $B/$area/window.log 2>&1
status=$?
echo "$(date '+%F %T') end $area status=$status load=$(cut -d' ' -f1-3 /proc/loadavg)" >> $B/windows.log
rm -f $B/QUIET
