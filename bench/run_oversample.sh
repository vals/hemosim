#!/bin/sh
# Beyond the molecule budget: 1x, 2x and 4x as many simulated cells as fit cells, hemosim against
# scVI (k posterior-predictive samples per fit cell). Tuning subsamples only.
PY=$HOME/sparsim-data/.venv/bin/python; H=$HOME/sparsim-data/hemosim-build/hemosim; B=$HOME/sparsim-data/bench
sc() { OMP_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4 $PY -W ignore score.py $1 $2 2>&1 | tail -1 | $PY -c "
import sys,re
l=sys.stdin.read(); g=lambda k: re.search(k+r'=([0-9.]+)', l).group(1)
print('$1', '$2', 'auc', g('auc_expression'), 'within', g('within_type_auc_expression'), 'corr', g('within_type_corr_shared'), 'nn', g('nn_distance_ratio'))"; }
for b in human_sle_small human_timecourse_small blood_small; do
  n=$(($(wc -l < $B/$b/A/obs.tsv)-1))
  for k in 1 2 4; do $H simulate --model $B/$b/hemosim_model --out $B/$b/sim_hemosim_over$k --n-cells $((n*k)) --threads 4 >/dev/null 2>&1; sc $b hemosim_over$k; done
done
[ "$1" = "hemosim" ] && exit 0
for b in human_sle_small human_timecourse_small blood_small; do
  for k in 2 4; do SCVI_NSAMPLES=$k OMP_NUM_THREADS=2 $PY -W ignore run_scvi.py $b default mps 128 scvi_over$k > $B/$b/log_scvi_over$k.txt 2>&1; sc $b scvi_over$k; done
done
