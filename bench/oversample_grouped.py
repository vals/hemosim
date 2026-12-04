"""Oversampling, scored two ways. Tuning subsamples only.

At k simulated cells per fit cell, several simulated cells come from the same reference cell ("siblings").
  ungrouped: the usual 5-fold classifier test. Siblings can fall in different folds, so a classifier that
             has seen one sibling recognises the other. This asks whether the simulated SET is like a real set.
  grouped:   siblings are kept in the same fold (as is done for resampled real cells). This asks whether
             individual simulated cells are like real cells.
Siblings are cells drawn from the same kernel of the state density (hemosim), cells with the same anchor (the
earlier thinning resampler), or cells generated from the same fit cell (scVI).
"""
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
    for k in [1, 2, 4]:
        for meth, name in [("hemosim", f"hemosim_over{k}"), ("resampler", f"resampler_over{k}"), ("scVI", "scvi_default" if k == 1 else f"scvi_over{k}")]:
            d = BENCH / bench / f"sim_{name}"
            if not d.exists(): continue
            S, oS, _ = io.read_dir(d); S = S.astype(np.float64).tocsr()
            grp = pd.factorize(oS.cell_type + "/" + oS["state_component"] if "state_component" in oS else (oS["anchor"] if "anchor" in oS else (oS["cell"] if "cell" in oS else oS.index)))[0]
            for mode in ["ungrouped", "grouped"]:
                aucs = []
                for t in types:
                    rng = np.random.default_rng(SEED)
                    ms = np.where((oS.cell_type == t).values)[0]
                    if len(ms) < 300: continue
                    ms = np.sort(rng.choice(ms, 4000, replace=False)) if len(ms) > 4000 else ms
                    b = B[(oB.cell_type == t).values]; a = A[(oA.cell_type == t).values]
                    tp = np.sort(np.argsort(-(np.asarray(a.mean(0)).ravel() + np.asarray(b.mean(0)).ravel()))[:2000])
                    aucs.append(M.classifier_auc(M.lognorm(S[ms], tp), M.lognorm(b, tp), n_pcs=30, groups1=grp[ms] if mode == "grouped" else None))
                rows.append(dict(benchmark=bench, cells_per_fit_cell=k, method=meth, folds=mode, auc_within_type=float(np.mean(aucs))))
                print(rows[-1], flush=True)
d = pd.DataFrame(rows); d.to_csv(RESULTS / "oversampling_grouped_folds.csv", index=False)
print(d.pivot_table(index=["benchmark", "cells_per_fit_cell"], columns=["folds", "method"], values="auc_within_type").round(3).to_string())
