#!/bin/sh
# Try a fit setting on the tuning benchmarks only:  sh try_fit.sh <tag> "<benchmarks>" <fit flags...>
# Results are scored under the method name hemosim_<tag>; nothing here touches the clean test sets
# unless they are named explicitly.
PY=$HOME/sparsim-data/.venv/bin/python; H=$HOME/sparsim-data/hemosim-build/hemosim; B=$HOME/sparsim-data/bench
tag=$1; benches=$2; shift 2
for b in $benches; do
  ctrl=control; [ -f $B/$b/meta.json ] && ctrl=$($PY -c "import json;print(json.load(open('$B/$b/meta.json'))['control'])")
  $H fit --in $B/$b/A --out $B/$b/model_$tag --condition condition --control $ctrl --threads 4 "$@" > /dev/null 2>&1
  $H simulate --model $B/$b/model_$tag --out $B/$b/sim_hemosim_$tag --threads 4 $SIMFLAGS > /dev/null 2>&1
  OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore score.py $b hemosim_$tag 2>&1 | tail -1 | $PY -c "
import sys,re
l=sys.stdin.read(); g=lambda k: re.search(k+r'=([0-9.]+)', l).group(1)
print('$b', '$tag', 'auc', g('auc_expression'), 'within', g('within_type_auc_expression'), 'corr', g('within_type_corr_shared'), 'eig1', g('within_type_eig1_ratio'), 'zero', g('rmse_zero_frac'), 'var', g('rmse_log2_var'), 'nn', g('nn_distance_ratio'))"
done
