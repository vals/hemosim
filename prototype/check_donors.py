"""Do simulated new donors differ from each other as much as real donors do?

For each large cell type, the spread across donors of a gene's log2 pseudobulk expression (control donors only):
real fit donors, real held-out halves of the same donors, and simulated control donors of a null experiment.
Sampling noise is not removed, so the simulated experiment should use about as many cells per donor as the reference has.

usage: check_donors.py <benchmark> <sim dir>
"""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bench"))
import hemosim_io as io
from paths import BENCH

bench, simdir = sys.argv[1], Path(sys.argv[2])
A, oA, genes = io.read_dir(BENCH / bench / "A"); S, oS, _ = io.read_dir(simdir)
ctrl = json.loads((BENCH / bench / "meta.json").read_text())["control"]


def donor_sd(X, obs, t, cond, n_per=None, rng=np.random.default_rng(0)):
    rows = []
    for s, ix in obs[(obs.cell_type == t) & (obs.condition == cond)].groupby("sample").indices.items():
        ii = np.where(((obs.cell_type == t) & (obs.condition == cond) & (obs["sample"] == s)).values)[0]
        if len(ii) < 50: continue
        if n_per: ii = rng.choice(ii, min(n_per, len(ii)), replace=False)
        c = np.asarray(X[ii].sum(0)).ravel(); rows.append(c)
    return np.array(rows)


for t in oA.cell_type.value_counts().index[:4]:
    R = donor_sd(A, oA, t, ctrl)
    if len(R) < 3: print(t, "fewer than 3 control donors"); continue
    n_real = int(np.median([((oA.cell_type == t) & (oA.condition == ctrl) & (oA["sample"] == s)).sum() for s in oA[oA.condition == ctrl]["sample"].unique()]))
    Sm = donor_sd(S, oS, t, "control", n_per=n_real)
    if len(Sm) < 3: print(t, "fewer than 3 simulated control donors"); continue
    ok = (R.min(0) >= 10) & (Sm.min(0) >= 10)
    lr = np.log2((R[:, ok] + 0.5) / R.sum(1, keepdims=True)); ls = np.log2((Sm[:, ok] + 0.5) / Sm.sum(1, keepdims=True))
    sr, ss = lr.std(0, ddof=1), ls.std(0, ddof=1)
    q = [10, 50, 90]
    print(f"{t:>12}: donors real {len(R)} sim {len(Sm)}, ~{n_real} cells per donor, {ok.sum()} genes | sd of log2 expression across donors, quantiles {q}: "
          f"real {np.percentile(sr, q).round(3).tolist()} sim {np.percentile(ss, q).round(3).tolist()} | ratio of medians {np.median(ss) / np.median(sr):.2f} | corr of per-gene sd {np.corrcoef(sr, ss)[0, 1]:.2f}")
