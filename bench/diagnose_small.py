"""What does the within-cell-type classifier pick up? Tuning subsamples only.
usage: diagnose_small.py <benchmark> <sim name> [n_types]"""
import sys, importlib
import numpy as np, pandas as pd
from sklearn.decomposition import PCA
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
from paths import BENCH, SEED
import hemosim_io as io
M = importlib.import_module("03_metrics")
bench, name = sys.argv[1], sys.argv[2]; ntypes = int(sys.argv[3]) if len(sys.argv) > 3 else 2
assert bench.endswith("_small") or bench.startswith("blood"), "tuning sets only"
A, oA, genes = io.read_dir(BENCH / bench / "A"); B, oB, _ = io.read_dir(BENCH / bench / "B")
S, oS, _ = io.read_dir(BENCH / bench / f"sim_{name}")
A, B, S = (x.astype(np.float64).tocsr() for x in (A, B, S))
mdl = BENCH / bench / "hemosim_model"
nnd = np.load(mdl / "nnd.npy") if (mdl / "nnd.npy").exists() else None; bw = np.load(mdl / "bandwidth.npy") if nnd is not None else None
for t in oB.cell_type.value_counts().index[:ntypes]:
    s, b, a = S[(oS.cell_type == t).values], B[(oB.cell_type == t).values], A[(oA.cell_type == t).values]
    tot = np.asarray(a.sum(0)).ravel() + np.asarray(b.sum(0)).ravel(); tp = np.sort(np.argsort(-tot)[:2000])
    F1, F0 = M.lognorm(s, tp), M.lognorm(b, tp); X = np.vstack([F1, F0]); y = np.r_[np.ones(len(F1)), np.zeros(len(F0))]
    P = PCA(30, random_state=SEED).fit(X - X.mean(0)); Z = P.transform(X - X.mean(0))
    pred = np.zeros(len(y))
    for tr, te in StratifiedKFold(5, shuffle=True, random_state=SEED).split(Z, y):
        pred[te] = HistGradientBoostingClassifier(max_iter=200, random_state=SEED).fit(Z[tr], y[tr]).predict_proba(Z[te])[:, 1]
    print(f"\n== {bench} / {name} / {t}: sim {len(F1)}, held-out {len(F0)}, AUC (PCA on all) {roc_auc_score(y, pred):.3f}")
    rows = []
    for k in range(30):
        z1, z0 = Z[y == 1, k], Z[y == 0, k]
        rows.append(dict(pc=k + 1, var_expl=P.explained_variance_ratio_[k], mean_shift_sd=(z1.mean() - z0.mean()) / z0.std(), var_ratio=z1.var() / z0.var(),
                         auc_1d=max(roc_auc_score(y, Z[:, k]), 1 - roc_auc_score(y, Z[:, k])), auc_abs=roc_auc_score(y, np.abs(Z[:, k] - np.median(z0)))))
    d = pd.DataFrame(rows)
    print(d.head(8).round(3).to_string(index=False))
    print("PCs 9-30: mean var_ratio %.3f, mean |mean_shift| %.3f, max 1-d AUC %.3f" % (d.var_ratio[8:].mean(), d.mean_shift_sd[8:].abs().mean(), d.auc_1d[8:].max()))
    lib1, lib0 = np.asarray(s.sum(1)).ravel(), np.asarray(b.sum(1)).ravel(); ng1, ng0 = np.diff(s.indptr), np.diff(b.indptr)
    q = [5, 25, 50, 75, 95]
    print("lib quantiles   sim", np.percentile(lib1, q).round(0), "held-out", np.percentile(lib0, q).round(0))
    print("genes quantiles sim", np.percentile(ng1, q).round(0), "held-out", np.percentile(ng0, q).round(0))
    # genes detected given depth: residual of log genes on log lib (fit on held-out)
    c = np.polyfit(np.log(lib0), np.log(ng0), 2); r1, r0 = np.log(ng1) - np.polyval(c, np.log(lib1)), np.log(ng0) - np.polyval(c, np.log(lib0))
    print("genes-given-depth residual: sim mean %.4f sd %.4f | held-out mean %.4f sd %.4f" % (r1.mean(), r1.std(), r0.mean(), r0.std()))
    if name.startswith("hemosim") and nnd is not None and "anchor" in oS:
        an = oS.anchor.values[(oS.cell_type == t).values].astype(int)
        far = np.nanmean(np.where(nnd[an] > 0, nnd[an], np.nan), 1) / np.maximum(bw[an], 1e-9)
        p1 = pred[y == 1]
        print("sim-cell classifier score vs anchor's mean neighbour distance / noise distance: spearman %.3f; score by distance tercile %s; distance terciles %s"
              % (pd.Series(p1).corr(pd.Series(far), method="spearman"), pd.Series(p1).groupby(pd.qcut(far, 3, labels=False)).mean().round(3).tolist(),
                 np.nanpercentile(far, [17, 50, 83]).round(2).tolist()))
        print("  score vs log lib: spearman %.3f" % pd.Series(p1).corr(pd.Series(np.log(lib1)), method="spearman"))
