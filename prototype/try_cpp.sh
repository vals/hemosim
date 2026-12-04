#!/bin/sh
# C++ generative simulator on the tuning subsamples, fast scorecard.
#   sh prototype/try_cpp.sh <tag> "<fit flags>" "<simulate flags>" [cells per reference cell]
H=${HEMOSIM_BIN:-$HOME/sparsim-data/hemosim-build/hemosim-gen}; B=$HOME/sparsim-data/bench; PY=$HOME/sparsim-data/.venv/bin/python
cd "$(dirname "$0")/.."; tag=$1; mult=${4:-1}
for b in human_sle_small human_timecourse_small blood_small; do
  ctrl=$($PY -c "import json;print(json.load(open('$B/$b/meta.json'))['control'])")
  n=$(($(wc -l < $B/$b/A/obs.tsv) - 1))
  $H fit --in $B/$b/A --out $B/$b/model_cpp_$tag --condition condition --control $ctrl --threads 4 $2 > /dev/null 2>&1 || echo "fit failed on $b"
  $H simulate --model $B/$b/model_cpp_$tag --out $B/$b/sim_cpp_$tag --threads 4 --n-cells $((n * mult)) $3 > /dev/null 2>&1 || echo "simulate failed on $b"
done
r=$(OMP_NUM_THREADS=5 VECLIB_MAXIMUM_THREADS=5 $PY -W ignore prototype/dev.py all ref:cpp_$tag 2>&1 | tail -1 | cut -c1-200)
echo "[$tag | $2 | $3 | x$mult] $r"
