#!/bin/sh
# State-density bandwidth on the tuning data only: the three subsamples at 1x and 4x the reference size,
# then the two large tuning datasets at 1x. One line per run.
#   sh bandwidth_sweep.sh "0.15 0.2 0.25" [small|big ...]
PY=$HOME/sparsim-data/.venv/bin/python; H=${HEMOSIM:-$HOME/sparsim-data/hemosim-build/hemosim}; B=$HOME/sparsim-data/bench
export OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3
hs=$1; shift; sets=${*:-small big}
one() {  # benchmark, h, cells per reference cell
  tag=bw$(echo $2 | tr -d .)_x$3; n=$(($(wc -l < $B/$1/A/obs.tsv) - 1))
  ctrl=$([ -f $B/$1/meta.json ] && $PY -c "import json;print(json.load(open('$B/$1/meta.json'))['control'])" || echo control)
  $H fit --in $B/$1/A --out $B/$1/model_$tag --condition condition --control $ctrl --threads 4 --bandwidth $2 2> /dev/null || { echo "fit failed $1 $tag"; return; }
  $H simulate --model $B/$1/model_$tag --out $B/$1/sim_$tag --threads 4 --n-cells $((n * $3)) 2> /dev/null || { echo "simulate failed $1 $tag"; return; }
  $PY -W ignore score.py $1 $tag > /dev/null 2>&1
  $PY -c "
import json; from paths import RESULTS
r = json.load(open(RESULTS / '$1__$tag.json'))
print('$1 h=$2 x$3 auc %.3f within %.3f corr %.3f spec %.3f nn %.2f' % (r['auc_expression'], r['within_type_auc_expression'], r['within_type_corr_shared'], r['within_type_spectrum_rmse'], r.get('nn_distance_ratio') or float('nan')))"
  rm -rf "$B/$1/sim_$tag" "$B/$1/model_$tag"
}
for s in $sets; do case $s in
  small) for b in human_sle_small human_timecourse_small blood_small; do for h in $hs; do for k in 1 4; do one $b $h $k; done; done; done ;;
  big) for b in human_sle human_timecourse; do for h in $hs; do one $b $h 1; done; done ;;
esac; done
