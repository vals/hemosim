#!/bin/sh
# 1,000-gene version of the compact mouse benchmark, the largest scDesign3 fits in memory here
# (it needs about 1.7 GB per 100 genes at 6,300 cells). Every method gets the same input.
PY=$HOME/sparsim-data/.venv/bin/python; H=$HOME/sparsim-data/hemosim-build/hemosim; B=$HOME/sparsim-data/bench; b=blood_compact_1k
$PY -W ignore - <<'PYEOF'
import numpy as np
from paths import BENCH
import hemosim_io as io
A, oA, genes = io.read_dir(BENCH / "blood_compact" / "A"); Bm, oB, _ = io.read_dir(BENCH / "blood_compact" / "B")
keep = np.sort(np.argsort(-np.asarray(A.sum(0)).ravel())[:1000])
ok = lambda X: np.asarray(X[:, keep].sum(1)).ravel() > 0
io.write_dir(A[ok(A)][:, keep], oA[ok(A)], genes[keep], BENCH / "blood_compact_1k" / "A")
io.write_dir(Bm[ok(Bm)][:, keep], oB[ok(Bm)], genes[keep], BENCH / "blood_compact_1k" / "B")
print("blood_compact_1k", int(ok(A).sum()), "fit cells x", len(keep), "genes")
PYEOF
$PY -W ignore export_for_r.py $b | cut -c1-120
$H fit --in $B/$b/A --out $B/$b/hemosim_model --condition condition --control control --threads 4 2>&1 | tail -1 | cut -c1-110
$H simulate --model $B/$b/hemosim_model --out $B/$b/sim_hemosim --threads 4 2>&1 | tail -1 | cut -c1-150
sh run_scdesign3_safe.sh $b 0 26 24Gb 2>&1 | grep -E "peak|KILLED|scdesign3:" | cut -c1-200
[ -f $B/$b/r_scdesign3/S.mtx ] && $PY -W ignore import_r_sim.py $b scdesign3 2>&1 | tail -1 | cut -c1-150
for m in real_A real_A_resampled hemosim scdesign3; do OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore score.py $b $m 2>&1 | tail -1 | cut -c1-330; done
# scVI last, and only once the human follow-up chain has finished, so two GPU jobs never overlap
until [ ../results/human_timecourse__scvi_default.json -nt $B/.chain1_marker ]; do sleep 30; done
OMP_NUM_THREADS=2 $PY -W ignore run_scvi.py $b default mps 128 scvi_default > $B/$b/log_scvi_default.txt 2>&1
grep -E "epochs run|scvi_default:" $B/$b/log_scvi_default.txt | tr '\n' ' ' | cut -c1-160; echo
OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore score.py $b scvi_default 2>&1 | tail -1 | cut -c1-330
