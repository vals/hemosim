#!/bin/sh
# scVI with its default training on the mouse benchmarks, after run_1k.sh has finished its own scVI run.
PY=$HOME/sparsim-data/.venv/bin/python; B=$HOME/sparsim-data/bench
until [ ../results/blood_compact_1k__scvi_default.json -nt $B/.chain1_marker ]; do sleep 30; done
for b in blood_compact blood_mid; do
  OMP_NUM_THREADS=2 $PY -W ignore run_scvi.py $b default mps 128 scvi_default > $B/$b/log_scvi_default.txt 2>&1
  grep -E "epochs run|scvi_default:" $B/$b/log_scvi_default.txt | tr '\n' ' ' | cut -c1-160; echo
  OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore score.py $b scvi_default 2>&1 | tail -1 | cut -c1-330
done
