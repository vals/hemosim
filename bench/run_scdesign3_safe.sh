#!/bin/sh
# Run scDesign3 with guards, after it exhausted memory and froze the machine twice:
#   one worker, R's vector heap capped (R errors instead of thrashing), and a watchdog that
#   kills R if its resident memory passes a limit or the system runs low on free memory.
#   sh run_scdesign3_safe.sh <benchmark> <n_genes or 0 for all> [rss_limit_gb=14] [r_cap=12Gb]
B=$1; NG=$2; LIMIT=${3:-14}; CAP=${4:-12Gb}
LOG=$HOME/sparsim-data/bench/$B/log_scdesign3_safe_$NG.txt
R_MAX_VSIZE=$CAP SCD3_GENES=$NG Rscript run_r_simulators.R $B scdesign3 > $LOG 2>&1 &
PID=$!; PEAK=0; START=$(date +%s)
while kill -0 $PID 2>/dev/null; do
  RSS=$(ps -o rss= -p $PID $(pgrep -P $PID | tr '\n' ' ') 2>/dev/null | awk '{s+=$1} END {printf "%d", s/1048576*10}')
  [ "${RSS:-0}" -gt "$PEAK" ] && PEAK=$RSS
  FREE=$(vm_stat | awk '/Pages free|Pages inactive|Pages speculative/ {s+=$NF} END {printf "%d", s*16384/1073741824}')
  if [ "${RSS:-0}" -gt $((LIMIT * 10)) ] || [ "$FREE" -lt 6 ]; then
    kill -9 $PID $(pgrep -P $PID | tr '\n' ' ') 2>/dev/null
    echo "KILLED by watchdog: R at $((RSS / 10)).$((RSS % 10)) GB, system free $FREE GB" | tee -a $LOG; break
  fi
  sleep 2
done
wait $PID 2>/dev/null
echo "scdesign3 $B genes=$NG: $(( $(date +%s) - START )) s, peak R memory $((PEAK / 10)).$((PEAK % 10)) GB (limit $LIMIT GB, R cap $CAP)"
tail -2 $LOG | cut -c1-200
