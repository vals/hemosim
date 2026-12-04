#!/bin/sh
# Final defaults (exclusive molecules, balanced reuse, variance restoration 0.5, anchor share 0.5):
# refit, resimulate and rescore hemosim on every benchmark, seed replicates on human H5N1, planted checks.
PY=$HOME/sparsim-data/.venv/bin/python; H=$HOME/sparsim-data/hemosim-build/hemosim; B=$HOME/sparsim-data/bench
sc() { OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore score.py $1 $2 2>&1 | tail -1 | cut -c1-200; }
for b in human_h5n1 human_flu_abx human_h5n1_1k blood_compact blood_compact_1k human_sle human_timecourse blood_mid blood_full; do
  ctrl=control; [ -f $B/$b/meta.json ] && ctrl=$($PY -c "import json;print(json.load(open('$B/$b/meta.json'))['control'])")
  $H fit --in $B/$b/A --out $B/$b/hemosim_model --condition condition --control $ctrl --threads 4 > /dev/null 2>&1
  $H simulate --model $B/$b/hemosim_model --out $B/$b/sim_hemosim --threads 4 > /dev/null 2>&1
  sc $b hemosim
done
for b in human_h5n1 human_h5n1_1k; do
  for s in 1 2 3 4 5; do
    $H simulate --model $B/$b/hemosim_model --out $B/$b/sim_hemosim_s$s --seed $s --threads 4 > /dev/null 2>&1; sc $b hemosim_s$s
  done
done
M=$B/blood_full/hemosim_model
$H simulate --model $M --out $B/blood_full/sim_planted_estimated --design planted --treatment sepsis --effects estimated --donors 3 --cells-per-donor 5000 --threads 4 > /dev/null 2>&1
$H simulate --model $M --out $B/blood_full/sim_planted_shuffled --design planted --treatment sepsis --effects shuffled --donors 6 --cells-per-donor 3000 --threads 4 > /dev/null 2>&1
OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore planted_check.py 2>&1 | tail -22
