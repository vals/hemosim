#!/bin/sh
# Guarded SERGIO run: killed if its memory passes a limit, system free memory runs low, or a time limit is reached.
#   sh run_sergio_safe.sh <benchmark> [rss_limit_gb=12] [max_minutes=120] [network genes requested]
B=$1; LIMIT=${2:-12}; MAXMIN=${3:-120}; LOG=$HOME/sparsim-data/bench/$B/log_sergio_safe.txt
[ -n "$4" ] && export SERGIO_GENES=$4
$HOME/sparsim-data/.venv-sergio/bin/python -W ignore run_sergio.py $B > $LOG 2>&1 &
PID=$!; PEAK=0; START=$(date +%s)
while kill -0 $PID 2>/dev/null; do
  RSS=$(ps -o rss= -p $PID 2>/dev/null | awk '{printf "%d", $1/1048576*10}'); [ "${RSS:-0}" -gt "$PEAK" ] && PEAK=$RSS
  FREE=$(vm_stat | awk '/Pages free|Pages inactive|Pages speculative/ {s+=$NF} END {printf "%d", s*16384/1073741824}')
  EL=$(( ($(date +%s) - START) / 60 ))
  if [ "${RSS:-0}" -gt $((LIMIT * 10)) ] || [ "$FREE" -lt 6 ] || [ "$EL" -ge "$MAXMIN" ]; then
    kill -9 $PID 2>/dev/null; echo "KILLED by watchdog after $EL min: $((RSS / 10)).$((RSS % 10)) GB, system free $FREE GB" | tee -a $LOG; break
  fi
  sleep 5
done
wait $PID 2>/dev/null
echo "sergio $B: $(( $(date +%s) - START )) s, peak memory $((PEAK / 10)).$((PEAK % 10)) GB (limit $LIMIT GB, time limit $MAXMIN min)"
grep -E "^network|clean simulation|/ sergio:|Error|Traceback" $LOG | cut -c1-200
