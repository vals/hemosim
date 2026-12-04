"""Fast development loop for the generative prototype: fit, simulate, and print a compact scorecard.
Tuning subsamples only.

usage: dev.py <benchmark|all> [cells per fit cell] [key=value ...]
"""
import importlib, sys, time, warnings
import numpy as np, pandas as pd
from pathlib import Path
warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bench"))
import proto as P
import hemosim_io as io
from paths import BENCH, SEED
M = importlib.import_module("03_metrics")


def sub(n, k, rng): return np.sort(rng.choice(n, k, replace=False)) if n > k else np.arange(n)

def pb(X, obs, keys): return {k: np.asarray(X[ix].sum(0)).ravel() for k, ix in obs.groupby(keys, observed=True).indices.items()}

def scorecard(S, oS, A, oA, B, oB, contrasts, genes, ntypes=4):
    rng = np.random.default_rng(SEED); out = {}
    gA, gB = np.asarray(A.mean(0)).ravel(), np.asarray(B.mean(0)).ravel(); top = np.sort(np.argsort(-(gA + gB))[:2000])
    iS, iB = sub(S.shape[0], 6000, rng), sub(B.shape[0], 6000, rng)
    out["auc_all"] = M.classifier_auc(M.lognorm(S[iS], top), M.lognorm(B[iB], top), n_pcs=30)
    big = [t for t, n in oB.cell_type.value_counts().items() if n >= 300]
    mS, mB = np.where(oS.cell_type.isin(big).values)[0], np.where(oB.cell_type.isin(big).values)[0]
    out["auc_big_types"] = M.classifier_auc(M.lognorm(S[mS[sub(len(mS), 6000, rng)]], top), M.lognorm(B[mB[sub(len(mB), 6000, rng)]], top), n_pcs=30)
    cols = ["lib", "n_genes", "top20_frac"]
    wt, ws, eig = [], [], []
    for t in big[:ntypes]:
        s = S[(oS.cell_type == t).values]; s = s[sub(s.shape[0], 3000, rng)]; b = B[(oB.cell_type == t).values]; a = A[(oA.cell_type == t).values]
        tp = np.sort(np.argsort(-(np.asarray(a.mean(0)).ravel() + np.asarray(b.mean(0)).ravel()))[:2000])
        wt.append(M.classifier_auc(M.lognorm(s, tp), M.lognorm(b, tp), n_pcs=30))
        ws.append(M.classifier_auc(M.cell_stats(s, genes)[cols].values, M.cell_stats(b, genes)[cols].values))
        cs, cb = M.corr_structure(s, tp[:1000] if len(tp) > 1000 else tp), M.corr_structure(b, tp[:1000] if len(tp) > 1000 else tp); eig.append(cs[1][0] / cb[1][0])
    out["auc_within"] = float(np.mean(wt)); out["auc_within_summ"] = float(np.nanmean(ws)); out["eig1"] = float(np.mean(eig))
    # treatment effect: pseudobulk log fold change per cell type against held-out, and per-sample profile agreement with the fit half
    lS, lB = pb(S, oS, ["cell_type", "condition"]), pb(B, oB, ["cell_type", "condition"]); cc = []
    for t in big:
        for a_, b_ in contrasts:
            if all((t, c) in d for c in (a_, b_) for d in (lS, lB)):
                f = lambda d: np.log2((d[(t, a_)] + 0.5) / (d[(t, a_)].sum() + 1)) - np.log2((d[(t, b_)] + 0.5) / (d[(t, b_)].sum() + 1))
                ok = np.asarray(B[(oB.cell_type == t).values].mean(0)).ravel() >= 0.05
                cc.append(np.corrcoef(f(lS)[ok], f(lB)[ok])[0, 1])
    out["de_lfc_corr"] = float(np.mean(cc)) if cc else np.nan
    gs, gb = np.asarray(S.mean(0)).ravel(), np.asarray(B.mean(0)).ravel()
    out["rmse_log2_mean"] = float(np.sqrt(np.mean((np.log2(gs + .01) - np.log2(gb + .01)) ** 2)))
    out["zero_rmse"] = float(np.sqrt(np.mean(((S > 0).mean(0).A1 - (B > 0).mean(0).A1) ** 2)))
    return out


def run(bench, mult, o):
    import json
    rng = np.random.default_rng(SEED + int(o.get("seed", 0)))
    A, oA, genes = io.read_dir(BENCH / bench / "A"); B, oB, _ = io.read_dir(BENCH / bench / "B")
    meta = json.loads((BENCH / bench / "meta.json").read_text())
    t0 = time.time()
    if o.get("_ref"): S, oS, _ = io.read_dir(BENCH / bench / f"sim_{o['_ref']}")
    else: model = P.fit(A, oA, o, rng); S, oS = P.simulate(model, oA, o, rng, mult)
    A, B, S = (x.astype(np.float64).tocsr() for x in (A, B, S))
    r = scorecard(S, oS, A, oA, B, oB, [tuple(c) for c in meta["contrasts"]], genes); r["secs"] = time.time() - t0
    return r


if __name__ == "__main__":
    which = sys.argv[1]; mult = 1; o = dict(P.OPT)
    for a in sys.argv[2:]:
        if a.startswith("ref:"): o["_ref"] = a[4:]
        elif "=" in a: k, v = a.split("="); o[k] = type(P.OPT[k])(float(v))
        else: mult = int(a)
    benches = ["human_sle_small", "human_timecourse_small", "blood_small"] if which == "all" else [which]
    rows = []
    for b in benches:
        r = run(b, mult, o); rows.append(r)
        print(b, " ".join(f"{k}={v:.3f}" for k, v in r.items()), flush=True)
    if len(rows) > 1: print("mean", " ".join(f"{k}={np.mean([r[k] for r in rows]):.3f}" for k in rows[0]))
