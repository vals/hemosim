#!/bin/sh
# Prototype generative model on the tuning subsamples:  sh try_gen.sh <tag> <cells per fit cell> [key=value ...]
PY=$HOME/sparsim-data/.venv/bin/python; cd "$(dirname "$0")/../bench"
tag=$1; k=$2; shift 2
for b in human_sle_small human_timecourse_small blood_small; do
  OMP_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4 $PY -W ignore ../prototype/proto.py $b gen_try $k "$@" > $HOME/sparsim-data/logs/gen_$b.txt 2>&1 || { tail -5 $HOME/sparsim-data/logs/gen_$b.txt; continue; }
  OMP_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4 $PY -W ignore score.py $b gen_try 2>&1 | tail -1 | $PY -c "
import sys,re
l=sys.stdin.read(); g=lambda k: (re.search(k+r'=(-?[0-9.]+)', l) or [None,'nan'])[1]
print('$b', '$tag x$k:', 'auc', g('auc_expression'), 'within', g('within_type_auc_expression'), 'summ', g('auc_cell_summaries'), 'corr', g('within_type_corr_shared'), 'eig1', g('within_type_eig1_ratio'), 'spec', g('within_type_spectrum_rmse'), 'zero', g('rmse_zero_frac'), 'var', g('rmse_log2_var'), 'de', g('de_lfc_corr'), 'nn', g('nn_distance_ratio'))"
done
