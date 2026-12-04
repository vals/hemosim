#!/bin/sh
# A fit/simulate setting on the two large tuning datasets (human SLE, human time course), full scoring.
#   sh try_big.sh <tag> "<fit flags>" "<simulate flags>"
PY=$HOME/sparsim-data/.venv/bin/python; H=${HEMOSIM_BIN:-$HOME/sparsim-data/hemosim-build/hemosim}; B=$HOME/sparsim-data/bench
for b in human_sle human_timecourse; do
  ctrl=$($PY -c "import json;print(json.load(open('$B/$b/meta.json'))['control'])")
  $H fit --in $B/$b/A --out $B/$b/model_try_$1 --condition condition --control $ctrl --threads 4 $2 2>&1 | grep -E "latent axes" | awk '{s+=$5; n++} END {printf "mean latent axes %.1f; ", s/n}'
  $H simulate --model $B/$b/model_try_$1 --out $B/$b/sim_try_$1 --threads 4 $3 > /dev/null 2>&1
  OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore score.py $b try_$1 2>&1 | tail -1 | $PY -c "
import sys,re
l=sys.stdin.read(); g=lambda k: (re.search(k+r'=(-?[0-9.]+)', l) or [None,'nan'])[1]
print('$b', '[$1]', 'auc', g('auc_expression'), 'within', g('within_type_auc_expression'), 'corr', g('within_type_corr_shared'), 'spec', g('within_type_spectrum_rmse'), 'zero', g('rmse_zero_frac'), 'de', g('de_lfc_corr'))"
done
