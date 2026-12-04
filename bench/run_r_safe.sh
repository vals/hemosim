#!/bin/sh
# Guarded run of any R simulator: R's memory capped per process, and a watchdog that kills the
# whole process tree if its total memory passes a limit, system free memory runs low, or a
# time limit is reached.
#   sh run_r_safe.sh <benchmark> <method> [rss_limit_gb=24] [r_cap=8Gb] [max_minutes=45]
B=$1; M=$2; LIMIT=${3:-24}; CAP=${4:-8Gb}; MAXMIN=${5:-45}
LOG=$HOME/sparsim-data/bench/$B/log_${M}_safe.txt
R_MAX_VSIZE=$CAP Rscript run_r_simulators.R $B $M > $LOG 2>&1 &
PID=$!; PEAK=0; START=$(date +%s)
tree() { echo $1; for c in $(pgrep -P $1); do tree $c; done; }
while kill -0 $PID 2>/dev/null; do
  PIDS=$(tree $PID | tr '\n' ' ')
  RSS=$(ps -o rss= -p $PIDS 2>/dev/null | awk '{s+=$1} END {printf "%d", s/1048576*10}')
  [ "${RSS:-0}" -gt "$PEAK" ] && PEAK=$RSS
  FREE=$(vm_stat | awk '/Pages free|Pages inactive|Pages speculative/ {s+=$NF} END {printf "%d", s*16384/1073741824}')
  EL=$(( ($(date +%s) - START) / 60 ))
  if [ "${RSS:-0}" -gt $((LIMIT * 10)) ] || [ "$FREE" -lt 6 ] || [ "$EL" -ge "$MAXMIN" ]; then
    kill -9 $PIDS 2>/dev/null
    echo "KILLED by watchdog after $EL min: R tree at $((RSS / 10)).$((RSS % 10)) GB, system free $FREE GB" | tee -a $LOG; break
  fi
  sleep 3
done
wait $PID 2>/dev/null
echo "$M $B: $(( $(date +%s) - START )) s, peak R memory $((PEAK / 10)).$((PEAK % 10)) GB (limit $LIMIT GB, R cap $CAP per process, time limit $MAXMIN min)"
tail -1 $LOG | cut -c1-200
