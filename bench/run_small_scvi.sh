#!/bin/sh
# scVI (default training) and hemosim (current defaults) on the three small tuning subsamples.
PY=$HOME/sparsim-data/.venv/bin/python; H=$HOME/sparsim-data/hemosim-build/hemosim; B=$HOME/sparsim-data/bench
sc() { OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore score.py $1 $2 2>&1 | tail -1 | cut -c1-330; }
for b in blood_small human_sle_small human_timecourse_small; do
  ctrl=$($PY -c "import json;print(json.load(open('$B/$b/meta.json'))['control'])")
  sc $b real_A_resampled
  $H fit --in $B/$b/A --out $B/$b/hemosim_model --condition condition --control $ctrl --threads 4 > /dev/null 2>&1
  $H simulate --model $B/$b/hemosim_model --out $B/$b/sim_hemosim --threads 4 > /dev/null 2>&1; sc $b hemosim
  OMP_NUM_THREADS=2 $PY -W ignore run_scvi.py $b default mps 128 scvi_default > $B/$b/log_scvi_default.txt 2>&1; sc $b scvi_default
done
