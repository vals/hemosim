#!/bin/sh
# SPARSim as shipped on the two human 4,000-gene benchmarks (it had been run on the mouse one only),
# through the guarded launcher, then every score the other simulators have.
PY=$HOME/sparsim-data/.venv/bin/python; B=$HOME/sparsim-data/bench
export OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3
for b in human_h5n1 human_flu_abx; do
  sh run_r_safe.sh $b sparsim 24 16Gb 30 2>&1 | grep -E "peak|KILLED" | cut -c1-200
  [ -f $B/$b/r_sparsim/S.mtx ] || { echo "FAILED $b"; continue; }
  $PY -W ignore import_r_sim.py $b sparsim 2>&1 | tail -1 | cut -c1-120
  $PY -W ignore score.py $b sparsim 2>&1 | tail -1 | cut -c1-330
  $PY -W ignore paper_metrics.py $b sparsim 2>&1 | tail -2 | cut -c1-200
  $PY -W ignore de_effects.py $b sparsim 2>&1 | tail -2 | cut -c1-200
done
echo "ALL DONE"
