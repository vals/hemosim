"""Copy of scripts/03_metrics.py from the SPARSim assessment, so that the bench scripts run in a
standalone checkout. bench/paths.py puts that project's scripts/ first on the path when it exists.

Compare SPARSim output with held-out real cells.

For every group and label granularity there are four count matrices over the same genes:
  A   real cells SPARSim was fitted on
  B   real held-out cells (never seen by SPARSim)
  S        SPARSim as shipped, parameters estimated on A
  S0       same intensities, variability forced to 0 (sampling noise only)
  S_loess  variability from edgeR with a non-extrapolating trend
  S_mom    variability from a method-of-moments NB dispersion

  A_boot   cells of A resampled with replacement: a "simulator" that just copies real
           cells. It carries the same two layers of noise as a model fitted on A and then
           sampled from, so it is the fair best case for any simulator fitted on A.

Everything is scored against B. The A-vs-B score is the real-vs-real floor.
"""
import json
import sys

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from scipy.stats import ks_2samp
from sklearn.decomposition import PCA
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

try:  # inside the SPARSim assessment project, its own paths win
    from project_paths import GROUPS, RESULTS
except ImportError:  # standalone hemosim checkout
    from pathlib import Path
    GROUPS = Path.home() / "sparsim-data" / "groups"
    RESULTS = Path(__file__).resolve().parents[1] / "results"

SEED = 20261201
N_CORR_GENES = 1000
N_CLF_GENES = 2000


def load(path):
    return sp.csr_matrix(scipy.io.mmread(path, spmatrix=True).T).astype(np.float64)  # cells x genes


def gene_stats(X):
    n = X.shape[0]
    mean = np.asarray(X.mean(0)).ravel()
    sq = np.asarray(X.multiply(X).mean(0)).ravel()
    var = (sq - mean**2) * n / (n - 1)
    zero = 1 - np.asarray((X > 0).sum(0)).ravel() / n
    return mean, var, zero


def cell_stats(X, genes):
    lib = np.asarray(X.sum(1)).ravel()
    ngenes = np.asarray((X > 0).sum(1)).ravel()
    low = np.char.lower(genes.astype(str))
    mito = np.char.startswith(low, "mt-")
    ribo = np.char.startswith(low, "rps") | np.char.startswith(low, "rpl")
    top20 = np.empty(X.shape[0])
    for i in range(X.shape[0]):
        d = X.data[X.indptr[i]:X.indptr[i + 1]]
        top20[i] = np.sort(d)[-20:].sum() if d.size else 0.0
    return pd.DataFrame(dict(
        lib=lib, n_genes=ngenes,
        top20_frac=top20 / lib,
        mito_frac=np.asarray(X[:, mito].sum(1)).ravel() / lib,
        ribo_frac=np.asarray(X[:, ribo].sum(1)).ravel() / lib,
    ))


def pearson_residuals(X, theta=100.0):
    X = X.toarray()
    lib = X.sum(1, keepdims=True)
    p = X.sum(0, keepdims=True) / X.sum()
    mu = lib * p
    r = (X - mu) / np.sqrt(mu + mu**2 / theta)
    lim = np.sqrt(X.shape[0])
    return np.clip(r, -lim, lim)


def corr_structure(X, idx):
    R = pearson_residuals(X[:, idx])
    sd = R.std(0)
    ok = sd > 0
    C = np.zeros((len(idx), len(idx)))
    C[np.ix_(ok, ok)] = np.corrcoef(R[:, ok], rowvar=False)
    ev = np.linalg.eigvalsh(C[np.ix_(ok, ok)])[::-1]
    iu = np.triu_indices(len(idx), 1)
    return C[iu], ev


def lognorm(X, idx):
    lib = np.asarray(X.sum(1)).ravel()
    Y = X[:, idx].multiply(1e4 / lib[:, None])
    return np.log1p(sp.csr_matrix(Y).toarray())


def classifier_auc(F1, F0, n_pcs=None, groups1=None):
    """5-fold CV AUC for telling F1 rows from F0 rows. 0.5 = indistinguishable.

    `groups1` keeps copies of the same original cell in one fold; without it the
    resampled-real reference is separable just by memorising duplicated cells.
    """
    X = np.vstack([F1, F0])
    y = np.r_[np.ones(len(F1)), np.zeros(len(F0))]
    g1 = np.arange(len(F1)) if groups1 is None else np.asarray(groups1)
    groups = np.r_[g1, g1.max() + 1 + np.arange(len(F0))]
    pred = np.zeros(len(y))
    for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=SEED).split(X, y, groups):
        Xtr, Xte = X[tr], X[te]
        if n_pcs:
            mu = Xtr.mean(0)
            pca = PCA(n_pcs, random_state=SEED).fit(Xtr - mu)
            Xtr, Xte = pca.transform(Xtr - mu), pca.transform(Xte - mu)
        clf = HistGradientBoostingClassifier(max_iter=200, random_state=SEED).fit(Xtr, y[tr])
        pred[te] = clf.predict_proba(Xte)[:, 1]
    return roc_auc_score(y, pred)


def rmse(a, b):
    return float(np.sqrt(np.mean((a - b) ** 2)))


def run(group, variant):
    d = GROUPS / group
    genes = np.array((d / "genes.txt").read_text().split("\n")[:-1])
    mats = dict(A=load(d / "A.mtx"), B=load(d / "B.mtx"),
                S=load(d / f"sim_{variant}.mtx"), S0=load(d / f"sim_{variant}_novar.mtx"),
                S_loess=load(d / f"sim_{variant}_loess.mtx"), S_mom=load(d / f"sim_{variant}_mom.mtx"))
    rng = np.random.default_rng(SEED)
    boot = rng.integers(0, mats["A"].shape[0], mats["A"].shape[0])
    mats["A_boot"] = mats["A"][boot]
    tag = f"{group}__{variant}"

    # ---- gene level
    gs = {}
    for k, X in mats.items():
        gs[k] = gene_stats(X)
    gdf = pd.DataFrame({f"{stat}_{k}": gs[k][i] for k in mats for i, stat in enumerate(["mean", "var", "zero"])})
    gdf.insert(0, "gene", genes)
    gdf.to_parquet(RESULTS / "gene_stats" / f"{tag}.parquet")

    # ---- cell level
    cs = {k: cell_stats(X, genes) for k, X in mats.items()}
    pd.concat([c.assign(source=k) for k, c in cs.items()]).to_parquet(RESULTS / "cell_stats" / f"{tag}.parquet")

    # ---- correlation structure on the most expressed genes (chosen from real data only)
    real_mean = (gs["A"][0] + gs["B"][0]) / 2
    idx_corr = np.sort(np.argsort(-real_mean)[:N_CORR_GENES])
    idx_clf = np.sort(np.argsort(-real_mean)[:N_CLF_GENES])
    cor = {k: corr_structure(X, idx_corr) for k, X in mats.items()}
    ev = pd.DataFrame({k: pd.Series(c[1][:50]) for k, c in cor.items()})
    ev.insert(0, "rank", np.arange(1, len(ev) + 1))
    ev.to_csv(RESULTS / "eigen" / f"{tag}.csv", index=False)

    ln = {k: lognorm(X, idx_clf) for k, X in mats.items()}
    summ_cols = ["lib", "n_genes", "top20_frac", "mito_frac", "ribo_frac"]

    rows = []
    for k in ["A", "A_boot", "S", "S0", "S_loess", "S_mom"]:
        m, v, z = gs[k]
        mB, vB, zB = gs["B"]
        expr = (mB >= 0.1) & (m > 0) & (v > 0) & (vB > 0)
        row = dict(
            group=group, variant=variant, source=k,
            n_cells=mats[k].shape[0], n_genes_total=len(genes),
            genes_detected=int((m > 0).sum()), genes_detected_B=int((mB > 0).sum()),
            rmse_log2_mean=rmse(np.log2(m + 0.01), np.log2(mB + 0.01)),
            rmse_log2_var=rmse(np.log2(v + 0.01), np.log2(vB + 0.01)),
            rmse_zero_frac=rmse(z, zB),
            bias_zero_frac=float(np.mean(z - zB)),
            bias_log2_var_expressed=float(np.median(np.log2(v[expr] / vB[expr]))),
            sparsity=float(1 - mats[k].nnz / np.prod(mats[k].shape)),
            sparsity_B=float(1 - mats["B"].nnz / np.prod(mats["B"].shape)),
            median_n_genes=float(cs[k].n_genes.median()), median_n_genes_B=float(cs["B"].n_genes.median()),
            corr_sd=float(cor[k][0].std()), corr_sd_B=float(cor["B"][0].std()),
            corr_reproducibility=float(np.corrcoef(cor[k][0], cor["B"][0])[0, 1]),
            eig1=float(cor[k][1][0]), eig1_B=float(cor["B"][1][0]),
            auc_expression=classifier_auc(ln[k], ln["B"], n_pcs=30, groups1=boot if k == "A_boot" else None),
            auc_cell_summaries=classifier_auc(cs[k][summ_cols].values, cs["B"][summ_cols].values,
                                              groups1=boot if k == "A_boot" else None),
        )
        for c in ["n_genes", "top20_frac", "mito_frac", "ribo_frac"]:
            row[f"ks_{c}"] = float(ks_2samp(cs[k][c], cs["B"][c]).statistic)
            row[f"sd_{c}"] = float(cs[k][c].std())
            row[f"sd_{c}_B"] = float(cs["B"][c].std())
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(RESULTS / "summary_parts" / f"{tag}.csv", index=False)
    print(out[["group", "variant", "source", "rmse_log2_mean", "rmse_log2_var", "rmse_zero_frac",
               "median_n_genes", "corr_sd", "eig1", "auc_expression", "auc_cell_summaries"]].round(3).to_string(index=False))


if __name__ == "__main__":
    for sub in ["gene_stats", "cell_stats", "eigen", "summary_parts"]:
        (RESULTS / sub).mkdir(exist_ok=True)
    todo = []
    for info in sorted(GROUPS.glob("*/info.json")):
        meta = json.loads(info.read_text())
        variants = ["single"] if meta["kind"] == "single" else ["cond_none", "cond_celltype", "cond_celltype_donor"]
        todo += [(meta["name"], v) for v in variants]
    if len(sys.argv) > 1:
        todo = [t for t in todo if t[0] in sys.argv[1:]]
    for g, v in todo:
        if (GROUPS / g / f"sim_{v}_mom.mtx").exists():
            run(g, v)
        else:
            print("missing simulation:", g, v)
    parts = sorted((RESULTS / "summary_parts").glob("*.csv"))
    pd.concat([pd.read_csv(p) for p in parts]).to_csv(RESULTS / "summary.csv", index=False)
