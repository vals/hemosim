"""Is a large simulation less realistic cell for cell, or is the classifier just better informed?
Take the 4x simulation of each tuning subsample, keep a random quarter of it (as many cells as the 1x simulation),
and score that quarter exactly as the 1x simulation is scored. For a generative simulator the two should agree."""
import importlib, json
import numpy as np, pandas as pd
from paths import BENCH, RESULTS, SEED
import hemosim_io as io
M = importlib.import_module("03_metrics")
rows = []
for bench in ["human_sle_small", "human_timecourse_small", "blood_small"]:
    A, oA, genes = io.read_dir(BENCH / bench / "A"); B, oB, _ = io.read_dir(BENCH / bench / "B")
    A, B = A.astype(np.float64).tocsr(), B.astype(np.float64).tocsr()
    types = [t for t, n in oB.cell_type.value_counts().items() if n >= 300]
    for name, frac in [("hemosim_over1", 1.0), ("hemosim_over4", 0.25), ("hemosim_over4", 1.0)]:
        S, oS, _ = io.read_dir(BENCH / bench / f"sim_{name}"); S = S.astype(np.float64).tocsr()
        rng = np.random.default_rng(SEED + 7); keep = rng.random(S.shape[0]) < frac if frac < 1 else np.ones(S.shape[0], bool)
        aucs = []
        for t in types:
            ms = np.where((oS.cell_type == t).values & keep)[0]
            if len(ms) < 100: continue
            b = B[(oB.cell_type == t).values]; a = A[(oA.cell_type == t).values]
            tp = np.sort(np.argsort(-(np.asarray(a.mean(0)).ravel() + np.asarray(b.mean(0)).ravel()))[:2000])
            aucs.append(M.classifier_auc(M.lognorm(S[ms], tp), M.lognorm(b, tp), n_pcs=30))
        rows.append(dict(benchmark=bench, simulation=name, fraction_scored=frac, cells=int(keep.sum()), auc_within_type=float(np.mean(aucs)))); print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(RESULTS / "oversampling_subset.csv", index=False)
