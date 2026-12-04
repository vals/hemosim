#!/bin/sh
# Refit, resimulate and rescore hemosim with the final defaults on every benchmark, after the
# competitor chain has finished (its last step writes blood_full__scvi_default.json).
PY=$HOME/sparsim-data/.venv/bin/python; H=$HOME/sparsim-data/hemosim-build/hemosim; B=$HOME/sparsim-data/bench
until [ ../results/blood_full__scvi_default.json -nt $B/.chain2_marker ]; do sleep 30; done
for b in blood_compact blood_compact_1k blood_mid blood_full human_h5n1 human_h5n1_1k human_flu_abx human_sle human_timecourse; do
  ctrl=control; [ -f $B/$b/meta.json ] && ctrl=$($PY -c "import json;print(json.load(open('$B/$b/meta.json'))['control'])")
  $H fit --in $B/$b/A --out $B/$b/hemosim_model --condition condition --control $ctrl --threads 6 > /dev/null 2>&1
  $H simulate --model $B/$b/hemosim_model --out $B/$b/sim_hemosim --threads 6 > /dev/null 2>&1
  OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore score.py $b hemosim 2>&1 | tail -1 | cut -c1-200
done
