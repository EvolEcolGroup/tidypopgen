#!/bin/bash
# Run the windows of the areas listed in $B/queue.txt one at a time, the
# first line first (removed when it starts), with run_window.sh; "gapNN"
# leaves NN minutes without QUIET (for builds and tests between windows).
# The queue can be appended to while it runs; it exits after 60 min with an
# empty queue, or when $B/STOP_QUEUE exists. Never edit this script while it
# runs (bash reads it as it goes), and stop it by PID, not `pkill -f` from
# ssh (the pattern matches the ssh command itself).
B=${BENCH_ROOT:-$HOME/project_temp/claude/tidypopgen/overnight}
idle=0
while [ $idle -lt 120 ]; do
  [ -e $B/STOP_QUEUE ] && { echo "$(date '+%F %T') fifo stopped" >> $B/windows.log; exit 0; }
  a=$(head -1 $B/queue.txt 2>/dev/null)
  if [ -z "$a" ]; then idle=$((idle + 1)); sleep 30; continue; fi
  sed -i 1d $B/queue.txt
  idle=0
  case $a in
    gap*) m=${a#gap}; echo "$(date '+%F %T') gap of $m min (no QUIET)" >> $B/windows.log; sleep $((m * 60)) ;;
    *) $(dirname "$0")/run_window.sh $a ;;
  esac
done
echo "$(date '+%F %T') fifo idle for 60 min: exit" >> $B/windows.log
