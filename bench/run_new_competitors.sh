#!/bin/sh
# scDesign2 and SPsimSeq on the benchmarks where the other per-label simulators were scored.
# One guarded job at a time: 4 forked workers, R capped at 6 GB per process, tree killed at 24 GB.
PY=$HOME/sparsim-data/.venv/bin/python; B=$HOME/sparsim-data/bench
for b in "$@"; do
  for m in scdesign2 spsimseq; do
    R_CORES=4 sh run_r_safe.sh $b $m 24 6Gb 90 2>&1 | grep -E "peak|KILLED" | cut -c1-200
    grep -E "labels failed" $B/$b/log_${m}_safe.txt | cut -c1-120
    [ -f $B/$b/r_$m/S.mtx ] && $PY -W ignore import_r_sim.py $b $m 2>&1 | tail -1 | cut -c1-120 && OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore score.py $b $m 2>&1 | tail -1 | cut -c1-330
  done
done
