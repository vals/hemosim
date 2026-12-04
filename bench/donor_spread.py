"""Donor-to-donor spread of pseudobulk expression within a condition, simulated against held-out, by gene count.
A simulator whose donors are too alike makes differential expression tests anti-conservative.
usage: donor_spread.py <benchmark> [method ...]"""
import sys
import numpy as np, pandas as pd
from paths import BENCH, RESULTS
import hemosim_io as io
b = sys.argv[1]; methods = sys.argv[2:] or ["hemosim", "scvi_default", "resampler", "scdesign2", "sparsim_repaired", "muscat"]
def load(d):
    X, o, _ = io.read_dir(d); return X.tocsr(), o.reset_index(drop=True)
def pseudo(X, o, t):
    out = {}
    m = (o.cell_type == t).values
    for (c, s), ix in o[m].groupby(["condition", "sample"]).indices.items():
        rows = np.where(m)[0][ix]
        if len(rows) < 20: continue
        v = np.asarray(X[rows].sum(0)).ravel(); out.setdefault(c, []).append(v)
    return {c: np.array(v) for c, v in out.items() if len(v) >= 3}
XB, oB = load(BENCH / b / "B"); types = [t for t, n in oB.cell_type.value_counts().items() if n >= 300]
sets = {"real fit half": load(BENCH / b / "A")}
for m in methods:
    if (BENCH / b / f"sim_{m}").exists(): sets[m] = load(BENCH / b / f"sim_{m}")
rows = []
for t in types:
    pB = pseudo(XB, oB, t)
    for name, (X, o) in sets.items():
        pS = pseudo(X, o, t)
        for c in pB:
            if c not in pS or len(pS[c]) != len(pB[c]): continue
            lv = lambda P: np.log2((P + 0.5) / (P.sum(1, keepdims=True) + 1) * 1e6).var(0, ddof=1)
            vS, vB, cnt = lv(pS[c]), lv(pB[c]), pB[c].mean(0)
            for lo, hi in [(5, 20), (20, 100), (100, 1000), (1000, 1e12)]:
                k = (cnt >= lo) & (cnt < hi)
                if k.sum() >= 30: rows.append(dict(method=name, cell_type=t, condition=c, counts=f"{lo}-{hi:g}" if hi < 1e12 else f"{lo}+", sd_ratio=float(np.sqrt(vS[k].mean() / vB[k].mean()))))
d = pd.DataFrame(rows); d.to_csv(RESULTS / f"donor_spread__{b}.csv", index=False)
order = ["5-20", "20-100", "100-1000", "1000+"]
print(b); print(d.groupby(["method", "counts"]).sd_ratio.mean().unstack()[[c for c in order if c in set(d.counts)]].round(3).to_string())
