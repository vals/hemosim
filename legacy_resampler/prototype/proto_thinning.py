"""Python prototype of neighbourhood thinning, to settle the design before the C++ build.

A simulated cell is built from a real anchor cell and its nearest neighbours (same cell
type, same sample). Each neighbour's UMIs are kept with probability w_n * L_anchor / L_n,
so the new cell has the anchor's depth and a random blend of nearby real profiles.
Optionally a per-gene gamma multiplier restores the cell-specific overdispersion that
pooling averages away.
"""
import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.decomposition import TruncatedSVD
from sklearn.neighbors import NearestNeighbors

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "scripts"))
import importlib
M = importlib.import_module("03_metrics")
from project_paths import GROUPS

SEED = 20261201


def embed(X, n_hvg=2000, d=20):
    lib = np.asarray(X.sum(1)).ravel()
    Y = sp.csr_matrix(X.multiply(1e4 / lib[:, None])); Y.data = np.log1p(Y.data)
    mean = np.asarray(Y.mean(0)).ravel(); var = np.asarray(Y.multiply(Y).mean(0)).ravel() - mean**2
    disp = np.where(mean > 0.0125, var / np.maximum(mean, 1e-12), 0)
    idx = np.argsort(-disp)[:n_hvg]
    Z = Y[:, idx].toarray(); Z = (Z - Z.mean(0)) / np.maximum(Z.std(0), 1e-6); Z = np.clip(Z, -10, 10)
    d = min(d, Z.shape[0] - 1)
    return TruncatedSVD(d, random_state=SEED).fit_transform(Z)


def neighbours(X, strata, K):
    """K nearest neighbours (self first) within each stratum, in a per-stratum PCA space."""
    nn = np.full((X.shape[0], K), -1, dtype=np.int64)
    for s in pd.unique(strata):
        ix = np.where(strata == s)[0]
        k = min(K, len(ix))
        if len(ix) <= 3:
            for i in ix: nn[i, :len(ix)] = np.r_[i, ix[ix != i]]
            continue
        E = embed(X[ix])
        _, j = NearestNeighbors(n_neighbors=k).fit(E).kneighbors(E)
        for r, i in enumerate(ix):
            row = ix[j[r]]; row = np.r_[i, row[row != i]][:k]
            nn[i, :k] = row
    return nn


def residual_phi(X, nn, strata):
    """Per-stratum, per-gene dispersion of real cells around their leave-one-out neighbourhood mean."""
    lib = np.asarray(X.sum(1)).ravel()
    phi = {}
    for s in pd.unique(strata):
        ix = np.where(strata == s)[0]
        num = np.zeros(X.shape[1]); den = np.zeros(X.shape[1]); kk = []
        for i in ix:
            nb = nn[i, 1:]; nb = nb[nb >= 0]
            if len(nb) < 2: continue
            c = np.asarray(X[nb].sum(0)).ravel(); P = lib[nb].sum(); r = lib[i] / P
            mu = c * r; y = X[i].toarray().ravel()
            num += (y - mu) ** 2 - mu * (1 + r); den += mu**2 - mu * r; kk.append(len(nb))
        K = np.mean(kk) if kk else 1
        with np.errstate(all="ignore"):
            p = num / (den * (1 + 1 / K))
        p[~np.isfinite(p) | (den <= 0)] = 0
        phi[s] = np.clip(p, 0, 50)
    return phi


def simulate(X, nn, strata, rng, m=8, alpha=1.0, phi=None, anchor_weight=None):
    lib = np.asarray(X.sum(1)).ravel()
    n, g = X.shape
    rows, cols, vals = [], [], []
    w_sq = []
    for a in range(n):
        cand = nn[a]; cand = cand[cand >= 0]
        k = min(m, len(cand))
        pick = np.r_[cand[0], rng.choice(cand[1:], k - 1, replace=False)] if k > 1 else cand[:1]
        w = rng.dirichlet(np.full(k, alpha))
        if anchor_weight is not None and k > 1:
            w = np.r_[anchor_weight, (1 - anchor_weight) * rng.dirichlet(np.full(k - 1, alpha))]
        w_sq.append((w**2).sum())
        acc = np.zeros(g)
        f = None
        if phi is not None:
            ph = phi[strata[a]] * (1 - (w**2).sum())
            f = np.ones(g); pos = ph > 1e-3
            f[pos] = rng.gamma(1 / ph[pos], ph[pos])
        for nb, wn in zip(pick, w):
            s, e = X.indptr[nb], X.indptr[nb + 1]
            idx, cnt = X.indices[s:e], X.data[s:e].astype(np.int64)
            q = wn * lib[a] / lib[nb]
            q = q * f[idx] if f is not None else np.full(len(idx), q)
            y = np.where(q <= 1, rng.binomial(cnt, np.minimum(q, 1)), rng.poisson(cnt * q))
            acc[idx] += y
        nz = np.nonzero(acc)[0]
        rows.append(np.full(len(nz), a)); cols.append(nz); vals.append(acc[nz])
    S = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, g))
    return S, float(np.mean(w_sq))


def score(S, A, B, genes, label):
    gsS, gsB, gsA = M.gene_stats(S), M.gene_stats(B), M.gene_stats(A)
    real_mean = (gsA[0] + gsB[0]) / 2
    ic = np.sort(np.argsort(-real_mean)[:1000]); il = np.sort(np.argsort(-real_mean)[:2000])
    cS, cB = M.corr_structure(S, ic), M.corr_structure(B, ic)
    csS, csB = M.cell_stats(S, genes), M.cell_stats(B, genes)
    cols = ["lib", "n_genes", "top20_frac", "mito_frac", "ribo_frac"]
    # memorisation: distance from each cell to its nearest fit cell, relative to held-out cells
    E = TruncatedSVD(30, random_state=SEED).fit(M.lognorm(A, il))
    eA, eS, eB = (E.transform(M.lognorm(x, il)) for x in (A, S, B))
    nnA = NearestNeighbors(n_neighbors=1).fit(eA)
    dS, dB = nnA.kneighbors(eS)[0].ravel(), nnA.kneighbors(eB)[0].ravel()
    return dict(source=label,
                auc_expr=M.classifier_auc(M.lognorm(S, il), M.lognorm(B, il), n_pcs=30),
                auc_summ=M.classifier_auc(csS[cols].values, csB[cols].values),
                rmse_zero=M.rmse(gsS[2], gsB[2]), rmse_log2var=M.rmse(np.log2(gsS[1] + .01), np.log2(gsB[1] + .01)),
                med_genes=csS.n_genes.median(), sd_top20=csS.top20_frac.std(),
                corr_repro=float(np.corrcoef(cS[0], cB[0])[0, 1]), eig1=float(cS[1][0]),
                nn_dist_ratio=float(np.median(dS) / np.median(dB)))


if __name__ == "__main__":
    group = sys.argv[1]
    d = GROUPS / group
    genes = np.array((d / "genes.txt").read_text().split("\n")[:-1])
    A, B = M.load(d / "A.mtx"), M.load(d / "B.mtx")
    obs = pd.read_csv(d / "obsA.csv", index_col=0)
    strata = obs["cond_celltype_donor"].values if "cond_celltype_donor" in obs else np.zeros(A.shape[0], dtype=int)
    types = obs["cond_celltype"].values if "cond_celltype" in obs else strata
    rng = np.random.default_rng(SEED)
    nn = neighbours(A, strata, K=16)
    phi = residual_phi(A, nn, types)
    out = [score(A, A, B, genes, "real A (floor)")]
    configs = {
        "thin m=8": dict(m=8), "thin m=4": dict(m=4), "thin m=16": dict(m=16),
        "thin m=8 +gamma": dict(m=8, phi=phi), "thin m=16 +gamma": dict(m=16, phi=phi),
        "thin m=8 anchor .5 +gamma": dict(m=8, phi=phi, anchor_weight=0.5),
    }
    for name, kw in configs.items():
        S, wsq = simulate(A, nn, types, rng, **kw)
        r = score(S, A, B, genes, name); r["sum_w2"] = wsq; out.append(r)
        scipy = __import__("scipy.io"); 
    df = pd.DataFrame(out)
    pd.set_option("display.width", 250)
    print(group); print(df.round(3).to_string(index=False))
    df.to_csv(d / "proto_thinning.csv", index=False)
