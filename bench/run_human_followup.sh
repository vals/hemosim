#!/bin/sh
# Runs after run_human.sh has finished (its last step rewrites blood_full__hemosim.json).
# Still one job at a time: fourth human benchmark, then scVI with default training on all four.
PY=$HOME/sparsim-data/.venv/bin/python; H=$HOME/sparsim-data/hemosim-build/hemosim; B=$HOME/sparsim-data/bench
until [ ../results/blood_full__hemosim.json -nt $B/.chain1_marker ]; do sleep 30; done
b=human_timecourse
$H fit --in $B/$b/A --out $B/$b/hemosim_model --condition condition --control Day0 --threads 6 2>&1 | tail -1 | cut -c1-110
$H simulate --model $B/$b/hemosim_model --out $B/$b/sim_hemosim --threads 6 2>&1 | tail -1 | cut -c1-170
OMP_NUM_THREADS=2 $PY -W ignore run_scvi.py $b 150 mps 512 > $B/$b/log_scvi.txt 2>&1; tail -1 $B/$b/log_scvi.txt | cut -c1-120
for m in real_A real_A_resampled hemosim scvi; do OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore score.py $b $m 2>&1 | tail -1 | cut -c1-330; done
for b in human_h5n1 human_flu_abx human_sle human_timecourse; do
  OMP_NUM_THREADS=2 $PY -W ignore run_scvi.py $b default mps 128 scvi_default > $B/$b/log_scvi_default.txt 2>&1
  grep -E "epochs run|scvi_default:" $B/$b/log_scvi_default.txt | tr '\n' ' ' | cut -c1-160; echo
  OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore score.py $b scvi_default 2>&1 | tail -1 | cut -c1-330
done
