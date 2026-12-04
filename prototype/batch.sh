#!/bin/sh
# Run a list of option sets through the fast scorecard; one line of means per set.  sh batch.sh "<opts>" "<opts>" ...
PY=$HOME/sparsim-data/.venv/bin/python; cd "$(dirname "$0")/.."
for kw in "$@"; do
  r=$(OMP_NUM_THREADS=5 VECLIB_MAXIMUM_THREADS=5 $PY -W ignore prototype/dev.py all $kw 2>&1 | tail -1 | cut -c1-200)
  echo "[$kw] $r"
done
