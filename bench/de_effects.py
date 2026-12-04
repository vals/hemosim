"""Are the simulated treatment-versus-control effects realistic?

For every contrast (treatment vs control) and cell type of a benchmark, each simulator's output is compared
with the held-out half of the real data on four things:

  lfc_corr        correlation of pseudobulk log2 fold changes with the held-out ones
  top_recall      share of the held-out top-100 genes by |log2 fold change| that are in the simulated top 100
  t_corr          correlation of per-gene DE statistics (Welch t on log-CPM pseudobulks, samples as replicates)
  sig_ratio       genes with |t| > 4 in the simulation divided by the same count in held-out data
  transfer_auc    a treatment-vs-control classifier trained on simulated cells, tested on held-out real cells
  auc_ctrl/treat  simulated vs held-out cells of the control condition, and of the treatment condition

The reference row "real fit cells" is the fit half of the real data scored the same way: what a perfect
simulator could reach given sampling noise.

usage: de_effects.py <benchmark> [method ...]   ->  results/de_effects__<benchmark>.csv
"""
import importlib, json, sys, warnings
import numpy as np, pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score
from paths import BENCH, RESULTS, SEED
import hemosim_io as io

warnings.filterwarnings("ignore")
M = importlib.import_module("03_metrics")
METHODS = ["hemosim", "resampler", "scvi_default", "zinbwave", "scdesign3", "scdesign2", "spsimseq", "sparsim_repaired", "sparsim", "muscat", "splat", "symsim", "scmultisim", "sergio"]


def sub(ix, k, rng): return np.sort(rng.choice(ix, k, replace=False)) if len(ix) > k else ix

def pb_lfc(X, obs, t, a, b):
    xa = np.asarray(X[((obs.cell_type == t) & (obs.condition == a)).values].sum(0)).ravel()
    xb = np.asarray(X[((obs.cell_type == t) & (obs.condition == b)).values].sum(0)).ravel()
    return np.log2((xa + 0.5) / (xa.sum() + 1)) - np.log2((xb + 0.5) / (xb.sum() + 1)), xa + xb

def pb_t(X, obs, t, a, b, min_cells=20):
    """Welch t per gene on log2 CPM pseudobulks of each sample (samples as replicates)."""
    def reps(c):
        out = []
        for s, ix in obs[(obs.cell_type == t) & (obs.condition == c)].groupby("sample").indices.items():
            rows = np.where(((obs.cell_type == t) & (obs.condition == c) & (obs["sample"] == s)).values)[0]
            if len(rows) >= min_cells:
                v = np.asarray(X[rows].sum(0)).ravel(); out.append(np.log2((v + 0.5) / (v.sum() + 1) * 1e6))
        return np.array(out)
    ra, rb = reps(a), reps(b)
    if len(ra) < 2 or len(rb) < 2: return None
    return np.nan_to_num(stats.ttest_ind(ra, rb, axis=0, equal_var=False).statistic)

def transfer_auc(Xtr, ytr, Xte, yte, top, rng):
    """Condition classifier trained on one dataset and tested on another (30 PCs of log-normalised counts)."""
    Ftr, Fte = M.lognorm(Xtr, top), M.lognorm(Xte, top); mu = Ftr.mean(0)
    pca = PCA(min(30, len(Ftr) - 1), random_state=SEED).fit(Ftr - mu)
    clf = HistGradientBoostingClassifier(max_iter=200, random_state=SEED).fit(pca.transform(Ftr - mu), ytr)
    return float(roc_auc_score(yte, clf.predict_proba(pca.transform(Fte - mu))[:, 1]))


def main():
    bench = sys.argv[1]; want = sys.argv[2:] or METHODS
    meta = json.loads((BENCH / bench / "meta.json").read_text()) if (BENCH / bench / "meta.json").exists() else {"contrasts": [["sepsis", "control"], ["sepsis_ART", "sepsis"]]}
    A, oA, genes = io.read_dir(BENCH / bench / "A"); B, oB, _ = io.read_dir(BENCH / bench / "B")
    A, B = A.astype(np.float64).tocsr(), B.astype(np.float64).tocsr()
    sims = {"real fit cells": (A, oA)}
    for m in want:
        d = BENCH / bench / f"sim_{m}"
        if d.exists():
            S, oS, _ = io.read_dir(d); sims[m] = (S.astype(np.float64).tocsr(), oS)
    types = [t for t, n in oB.cell_type.value_counts().items() if n >= 300]
    rows = []
    for a, b in [tuple(c) for c in meta["contrasts"]]:
        for t in types:
            nB = [int(((oB.cell_type == t) & (oB.condition == c)).sum()) for c in (a, b)]
            if min(nB) < 60: continue
            rng = np.random.default_rng(SEED)
            lB, cB = pb_lfc(B, oB, t, a, b); ok = cB >= 30; tB = pb_t(B, oB, t, a, b)
            topB = set(np.where(ok)[0][np.argsort(-np.abs(lB[ok]))[:100]])
            tot = np.asarray(B[(oB.cell_type == t).values].sum(0)).ravel() + np.asarray(A[(oA.cell_type == t).values].sum(0)).ravel()
            top = np.sort(np.argsort(-tot)[:2000])
            te = {c: sub(np.where(((oB.cell_type == t) & (oB.condition == c)).values)[0], 2000, rng) for c in (a, b)}
            Xte = B[np.r_[te[a], te[b]]]; yte = np.r_[np.ones(len(te[a])), np.zeros(len(te[b]))]
            for m, (S, oS) in sims.items():
                n = [int(((oS.cell_type == t) & (oS.condition == c)).sum()) for c in (a, b)]
                if min(n) < 60: continue
                r = dict(benchmark=bench, contrast=f"{a} vs {b}", cell_type=t, method=m, n_treat=n[0], n_ctrl=n[1])
                lS, _ = pb_lfc(S, oS, t, a, b)
                r["lfc_corr"] = float(np.corrcoef(lS[ok], lB[ok])[0, 1])
                r["top_recall"] = len(topB & set(np.where(ok)[0][np.argsort(-np.abs(lS[ok]))[:100]])) / 100.0
                tS = pb_t(S, oS, t, a, b)
                if tS is not None and tB is not None:
                    r["t_corr"] = float(np.corrcoef(tS[ok], tB[ok])[0, 1])
                    r["sig_ratio"] = float((np.abs(tS[ok]) > 4).sum() / max(1, (np.abs(tB[ok]) > 4).sum())); r["sig_heldout"] = int((np.abs(tB[ok]) > 4).sum())
                rs = np.random.default_rng(SEED + 1)
                tr = {c: sub(np.where(((oS.cell_type == t) & (oS.condition == c)).values)[0], 2000, rs) for c in (a, b)}
                r["transfer_auc"] = transfer_auc(S[np.r_[tr[a], tr[b]]], np.r_[np.ones(len(tr[a])), np.zeros(len(tr[b]))], Xte, yte, top, rs)
                if m != "real fit cells":
                    for name, c in (("auc_treat", a), ("auc_ctrl", b)):
                        r[name] = float(M.classifier_auc(M.lognorm(S[tr[c]], top), M.lognorm(B[te[c]], top), n_pcs=30))
                rows.append(r)
            print(a, "vs", b, t, "done", flush=True)
    d = pd.DataFrame(rows); f = RESULTS / f"de_effects__{bench}.csv"
    if sys.argv[2:] and f.exists():          # a subset of methods was asked for: keep the other methods' rows
        old = pd.read_csv(f); d = pd.concat([old[~old.method.isin(set(d.method))], d], ignore_index=True)
    d.to_csv(f, index=False)
    cols = [c for c in ["lfc_corr", "top_recall", "t_corr", "sig_ratio", "transfer_auc", "auc_treat", "auc_ctrl"] if c in d]
    pd.set_option("display.width", 250)
    print(d.groupby("method")[cols].mean().round(3).sort_values("transfer_auc", ascending=False).to_string())


if __name__ == "__main__":
    main()
