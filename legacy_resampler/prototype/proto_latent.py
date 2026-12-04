"""Prototype 4: one denoised latent embedding, then compare generators built on it.

Embedding per stratum: analytic Pearson residuals of the most expressed genes -> PCA.
Components above the Marchenko-Pastur noise edge are kept and each score is shrunk by its
reliability, so distances only count dimensions that carry signal.
"""
import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.neighbors import NearestNeighbors

import proto_thinning as T
import proto_eb as E
from proto_thinning import M, GROUPS, SEED


def latent(X, n_genes=2000, d_max=30):
    n, g = X.shape
    lib = np.asarray(X.sum(1)).ravel()
    tot = np.asarray(X.sum(0)).ravel()
    idx = np.sort(np.argsort(-tot)[: min(n_genes, int((tot > 0).sum()))])
    R = M.pearson_residuals(X[:, idx])
    R = (R - R.mean(0)) / np.maximum(R.std(0), 1e-6)
    U, S, Vt = np.linalg.svd(R, full_matrices=False)
    lam = S**2 / (n - 1)
    edge = (1 + np.sqrt(len(idx) / n)) ** 2
    d = int(min(d_max, (lam > 1.1 * edge).sum()))
    rho = tot / lib.sum()
    z = U[:, :d] * S[:d]
    r = (lam[:d] - edge) / lam[:d]
    return dict(d=d, lam=lam[:8], edge=edge, r=r, s=lam[:d] - edge, that=z * r, post_sd=np.sqrt(r * edge), rho=rho, lib=lib)


def neighbours(X, strata, K, lat):
    nn = np.full((X.shape[0], K), -1, dtype=np.int64)
    for s in pd.unique(strata):
        ix = np.where(strata == s)[0]; k = min(K, len(ix)); f = lat[s]
        if len(ix) <= 3 or f["d"] == 0:
            rng = np.random.default_rng(SEED)
            for i in ix:
                others = rng.permutation(ix[ix != i])[: k - 1]
                nn[i, : len(others) + 1] = np.r_[i, others]
            continue
        _, j = NearestNeighbors(n_neighbors=k).fit(f["that"]).kneighbors(f["that"])
        for r_, i in enumerate(ix):
            row = ix[j[r_]]; nn[i, :k] = np.r_[i, row[row != i]][:k]
    return nn


def factor_fit(X, f):
    """Log-linear loadings of every gene on the latent factors, by depth-weighted moments."""
    if f["d"] == 0:
        return np.zeros((X.shape[1], 0))
    lib, rho, that = f["lib"], f["rho"], f["that"]
    cov = (X.T @ that - np.outer(rho, lib @ that)) / lib.sum()
    scale = (f["r"] * f["s"])[None, :]
    beta = cov / (rho[:, None] + 1e-30) / scale
    se2 = ((lib[:, None] * that**2).sum(0)[None, :] / lib.sum() ** 2) / (rho[:, None] + 1e-30) / scale**2
    with np.errstate(all="ignore"):
        sh = np.clip(1 - se2 / beta**2, 0, 1)
    beta = np.where(np.isfinite(sh), beta * sh, 0.0)
    lim = 2.0 / np.sqrt(f["s"])[None, :]
    return np.clip(beta, -lim, lim)


def factor_rates(f, beta, t):
    if f["d"] == 0:
        return np.tile(f["rho"], (t.shape[0], 1))
    eta = t @ beta.T - 0.5 * (beta**2 @ f["s"])[None, :]
    mu = f["rho"][None, :] * np.exp(np.clip(eta, -8, 8))
    return mu / mu.sum(1, keepdims=True)


def sim_factor(A, types, lat, rng, resid=True):
    lib = np.asarray(A.sum(1)).ravel()
    mu_fit = np.zeros(A.shape, dtype=np.float32); betas = {}
    for s in pd.unique(types):
        ix = np.where(types == s)[0]; betas[s] = factor_fit(A[ix], lat[s])
        mu_fit[ix] = factor_rates(lat[s], betas[s], lat[s]["that"])
    phi = E.fit_phi(A, mu_fit, types)
    blocks = [None] * A.shape[0]
    for s in pd.unique(types):
        ix = np.where(types == s)[0]; f = lat[s]
        t = f["that"] + rng.normal(size=f["that"].shape) * f["post_sd"]
        mu = factor_rates(f, betas[s], t) * lib[ix, None]
        if resid: mu = mu * rng.gamma(1 / phi[s], phi[s], size=mu.shape)
        Y = rng.poisson(mu)
        for r_, i in enumerate(ix): blocks[i] = sp.csr_matrix(Y[r_])
    return sp.vstack(blocks).astype(np.float64).tocsr()


if __name__ == "__main__":
    group = sys.argv[1]
    d = GROUPS / group
    genes = np.array((d / "genes.txt").read_text().split("\n")[:-1])
    A, B = M.load(d / "A.mtx"), M.load(d / "B.mtx")
    obs = pd.read_csv(d / "obsA.csv", index_col=0)
    strata = obs["cond_celltype_donor"].values if "cond_celltype_donor" in obs else np.zeros(A.shape[0], dtype=int)
    rng = np.random.default_rng(SEED)
    lat = {s: latent(A[np.where(strata == s)[0]]) for s in pd.unique(strata)}
    print("strata (n, d, top eigenvalues, edge):", {str(s)[:16]: (int((strata == s).sum()), f["d"], np.round(f["lam"][:4], 1).tolist(), round(f["edge"], 1)) for s, f in list(lat.items())[:5]})
    out = [T.score(A, A, B, genes, "real A (floor)")]
    nn = neighbours(A, strata, 17, lat)
    for name, kw in {"thin m=2": dict(m=2), "thin m=4": dict(m=4), "thin m=8": dict(m=8)}.items():
        S, _ = T.simulate(A, nn, strata, rng, **kw); out.append(T.score(S, A, B, genes, name))
    for K in (4, 8, 16):
        nnK = nn[:, : K + 1]
        mu = E.pools(A, nnK, strata); phi = E.fit_phi(A, mu, strata)
        S = E.simulate(A, nnK, mu, phi, strata, rng); out.append(T.score(S, A, B, genes, f"EB K={K}"))
    out.append(T.score(sim_factor(A, strata, lat, rng), A, B, genes, "factor + residual"))
    out.append(T.score(sim_factor(A, strata, lat, rng, resid=False), A, B, genes, "factor, no residual"))
    df = pd.DataFrame(out)
    pd.set_option("display.width", 250)
    print(group); print(df.round(3).to_string(index=False))
    df.to_csv(d / "proto_latent.csv", index=False)
