#!/bin/sh
# Fresh-noise experiments on the tuning subsamples only (test build).
#   sh try_fresh.sh <tag> <fresh share> <cells per fit cell> [fit flags...]
PY=$HOME/sparsim-data/.venv/bin/python; H=$HOME/sparsim-data/hemosim-build2/hemosim; B=$HOME/sparsim-data/bench
tag=$1; fr=$2; k=$3; shift 3
for b in human_sle_small human_timecourse_small blood_small; do
  n=$(($(wc -l < $B/$b/A/obs.tsv)-1)); ctrl=$($PY -c "import json;print(json.load(open('$B/$b/meta.json'))['control'])")
  $H fit --in $B/$b/A --out $B/$b/model_try --condition condition --control $ctrl --threads 6 "$@" > /dev/null 2>&1
  $H simulate --model $B/$b/model_try --out $B/$b/sim_hemosim_try --fresh $fr --n-cells $((n*k)) --threads 6 > /dev/null 2>&1
  OMP_NUM_THREADS=4 $PY -W ignore score.py $b hemosim_try 2>&1 | tail -1 | $PY -c "
import sys,re
l=sys.stdin.read(); g=lambda k: re.search(k+r'=([0-9.]+)', l).group(1)
print('$b', '$tag fresh=$fr x$k:', 'auc', g('auc_expression'), 'within', g('within_type_auc_expression'), 'summ', g('auc_cell_summaries'), 'corr', g('within_type_corr_shared'), 'eig1', g('within_type_eig1_ratio'), 'zero', g('rmse_zero_frac'), 'var', g('rmse_log2_var'), 'nn', g('nn_distance_ratio'))"
done
