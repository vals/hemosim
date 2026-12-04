#!/bin/sh
# Remaining comparisons, one job at a time, every R job through the guarded launcher.
PY=$HOME/sparsim-data/.venv/bin/python; H=$HOME/sparsim-data/hemosim-build/hemosim; B=$HOME/sparsim-data/bench
sc() { OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore score.py $1 $2 2>&1 | tail -1 | cut -c1-330; }
for b in human_h5n1 human_flu_abx; do
  $PY -W ignore export_for_r.py $b | cut -c1-120
  for m in sparsim_repaired splat muscat; do
    sh run_r_safe.sh $b $m 24 16Gb 30 2>&1 | grep -E "peak|KILLED" | cut -c1-200
    [ -f $B/$b/r_$m/S.mtx ] && $PY -W ignore import_r_sim.py $b $m 2>&1 | tail -1 | cut -c1-120 && sc $b $m
  done
done
# 1,000-gene human benchmark for the two memory-hungry R simulators
b=human_h5n1_1k
$PY -W ignore - <<'PYEOF'
import numpy as np, shutil
from paths import BENCH
import hemosim_io as io
A, oA, genes = io.read_dir(BENCH / "human_h5n1" / "A"); Bm, oB, _ = io.read_dir(BENCH / "human_h5n1" / "B")
keep = np.sort(np.argsort(-np.asarray(A.sum(0)).ravel())[:1000]); ok = lambda X: np.asarray(X[:, keep].sum(1)).ravel() > 0
io.write_dir(A[ok(A)][:, keep], oA[ok(A)], genes[keep], BENCH / "human_h5n1_1k" / "A")
io.write_dir(Bm[ok(Bm)][:, keep], oB[ok(Bm)], genes[keep], BENCH / "human_h5n1_1k" / "B")
shutil.copy(BENCH / "human_h5n1" / "meta.json", BENCH / "human_h5n1_1k" / "meta.json")
PYEOF
$PY -W ignore export_for_r.py $b | cut -c1-120
$H fit --in $B/$b/A --out $B/$b/hemosim_model --condition condition --control d0 --threads 4 > /dev/null 2>&1
$H simulate --model $B/$b/hemosim_model --out $B/$b/sim_hemosim --threads 4 > /dev/null 2>&1
for m in real_A real_A_resampled hemosim; do sc $b $m; done
sh run_scdesign3_safe.sh $b 0 26 24Gb 2>&1 | grep -E "peak|KILLED" | cut -c1-200
[ -f $B/$b/r_scdesign3/S.mtx ] && $PY -W ignore import_r_sim.py $b scdesign3 2>&1 | tail -1 | cut -c1-120 && sc $b scdesign3
sh run_r_safe.sh $b zinbwave 28 8Gb 45 2>&1 | grep -E "peak|KILLED" | cut -c1-200
[ -f $B/$b/r_zinbwave/S.mtx ] && $PY -W ignore import_r_sim.py $b zinbwave 2>&1 | tail -1 | cut -c1-120 && sc $b zinbwave
OMP_NUM_THREADS=2 $PY -W ignore run_scvi.py $b default mps 128 scvi_default > $B/$b/log_scvi_default.txt 2>&1; sc $b scvi_default
# scVI on the full-size mouse benchmark, alone, sampling in chunks
b=blood_full
OMP_NUM_THREADS=2 $PY -W ignore run_scvi.py $b default mps 128 scvi_default > $B/$b/log_scvi_default.txt 2>&1
grep -E "epochs run|scvi_default:" $B/$b/log_scvi_default.txt | tr '\n' ' ' | cut -c1-160; echo; sc $b scvi_default
