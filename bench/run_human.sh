#!/bin/sh
# One job at a time: hemosim, then scVI on the GPU, then scoring, for each benchmark in turn.
PY=$HOME/sparsim-data/.venv/bin/python; H=$HOME/sparsim-data/hemosim-build/hemosim; B=$HOME/sparsim-data/bench
for b in human_h5n1 human_flu_abx human_sle; do
  ctrl=$($PY -c "import json;print(json.load(open('$B/$b/meta.json'))['control'])")
  $H fit --in $B/$b/A --out $B/$b/hemosim_model --condition condition --control $ctrl --threads 6 2>&1 | tail -1 | cut -c1-110
  $H simulate --model $B/$b/hemosim_model --out $B/$b/sim_hemosim --threads 6 2>&1 | tail -1 | cut -c1-170
  OMP_NUM_THREADS=2 $PY -W ignore run_scvi.py $b 150 mps 512 > $B/$b/log_scvi.txt 2>&1; tail -1 $B/$b/log_scvi.txt | cut -c1-120
  for m in real_A real_A_resampled hemosim scvi; do OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore score.py $b $m 2>&1 | tail -1 | cut -c1-330; done
done
for b in blood_compact blood_mid blood_full; do OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore score.py $b hemosim 2>&1 | tail -1 | cut -c1-330; done
