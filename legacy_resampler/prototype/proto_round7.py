"""Prototype 7: expression-weighted embedding with an empirical noise floor, kernel weights.

The standardized embedding under-weights small, highly expressed modules (mitochondrial
genes, immediate-early genes), and those are what still separate thinned cells from real
ones. Here the embedding is unscaled log-normalized expression, the noise floor comes from
a Poisson null with the same depths ("parallel analysis"), and neighbour weights follow a
distance kernel so isolated cells are blended less.
"""
import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.neighbors import NearestNeighbors

import proto_thinning as T
from proto_thinning import M, GROUPS, SEED


def latent2(X, n_genes=2000, d_max=40, rng=None, margin=1.1):
    rng = rng or np.random.default_rng(SEED)
    n = X.shape[0]; lib = np.asarray(X.sum(1)).ravel(); tot = np.asarray(X.sum(0)).ravel()
    idx = np.sort(np.argsort(-tot)[: min(n_genes, int((tot > 0).sum()))])
    def ln(C): return np.log1p(C * (1e4 / lib[:, None]))
    Y = ln(X[:, idx].toarray()); Y -= Y.mean(0)
    U, S, _ = np.linalg.svd(Y, full_matrices=False); lam = S**2 / (n - 1)
    Y0 = ln(rng.poisson(np.outer(lib, tot[idx] / lib.sum())).astype(float)); Y0 -= Y0.mean(0)
    lam0 = np.linalg.svd(Y0, compute_uv=False) ** 2 / (n - 1)
    edge = margin * lam0[0]
    d = int(min(d_max, (lam > edge).sum()))
    r = (lam[:d] - lam0[0]) / lam[:d]
    return dict(d=d, lam=lam[:6], edge=edge, that=U[:, :d] * S[:d] * r)


def knn(f, K):
    n = f["that"].shape[0]
    if f["d"] == 0:
        rng = np.random.default_rng(SEED)
        return np.array([np.r_[i, rng.choice(np.delete(np.arange(n), i), K - 1, replace=False)] for i in range(n)]), np.ones((n, K))
    dist, j = NearestNeighbors(n_neighbors=K).fit(f["that"]).kneighbors(f["that"])
    for i in range(n):          # make sure self is first
        if j[i, 0] != i:
            k = np.where(j[i] == i)[0]; k = k[0] if len(k) else K - 1
            j[i, k], dist[i, k] = j[i, 0], dist[i, 0]; j[i, 0], dist[i, 0] = i, 0.0
    return j, dist


def simulate(X, nn, dist, rng, m=8, alpha=1.0, kernel=None, anchor_cap=0.5):
    lib = np.asarray(X.sum(1)).ravel(); n, g = X.shape
    rows, cols, vals, w2 = [], [], [], []
    h = np.median(dist[:, min(4, dist.shape[1] - 1)]) if kernel else None
    for a in range(n):
        pick = np.r_[0, 1 + rng.choice(nn.shape[1] - 1, m - 1, replace=False)]
        w = rng.dirichlet(np.full(m, alpha))
        if kernel:
            w = w * np.exp(-0.5 * (dist[a, pick] / (kernel * h)) ** 2); w /= w.sum()
            if w[0] > anchor_cap: w = np.r_[anchor_cap, (1 - anchor_cap) * w[1:] / w[1:].sum()]
        w2.append((w**2).sum()); acc = np.zeros(g)
        for k, wn in zip(pick, w):
            nb = nn[a, k]; s, e = X.indptr[nb], X.indptr[nb + 1]
            q = wn * lib[a] / lib[nb]; cnt = X.data[s:e].astype(np.int64)
            acc[X.indices[s:e]] += rng.binomial(cnt, q) if q <= 1 else rng.poisson(cnt * q)
        nz = np.nonzero(acc)[0]; rows.append(np.full(len(nz), a)); cols.append(nz); vals.append(acc[nz])
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, g)), float(np.mean(w2))


if __name__ == "__main__":
    group = sys.argv[1]; d = GROUPS / group
    genes = np.array((d / "genes.txt").read_text().split("\n")[:-1])
    A, B = M.load(d / "A.mtx"), M.load(d / "B.mtx")
    rng = np.random.default_rng(SEED)
    f = latent2(A); print("d =", f["d"], "top eig", np.round(f["lam"], 2), "edge", round(f["edge"], 3))
    nn, dist = knn(f, 17)
    out = [T.score(A, A, B, genes, "real A (floor)")]
    cfg = {"m=4": dict(m=4), "m=8": dict(m=8), "m=16": dict(m=16),
           "m=8 kernel 1.0": dict(m=8, kernel=1.0), "m=8 kernel 0.6": dict(m=8, kernel=0.6),
           "m=16 kernel 1.0": dict(m=16, kernel=1.0), "m=16 kernel 0.6 cap .35": dict(m=16, kernel=0.6, anchor_cap=0.35)}
    for name, kw in cfg.items():
        S, w2 = simulate(A, nn, dist, rng, **kw); r = T.score(S, A, B, genes, name); r["sum_w2"] = w2
        cs = M.cell_stats(S, genes); r["sd_mito"] = cs.mito_frac.std(); out.append(r)
    out[0]["sd_mito"] = M.cell_stats(B, genes).mito_frac.std()
    df = pd.DataFrame(out); pd.set_option("display.width", 250)
    print(group); print(df.round(3).to_string(index=False)); df.to_csv(d / "proto_round7.csv", index=False)
