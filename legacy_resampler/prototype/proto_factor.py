"""Prototype 3: low-rank latent factors per stratum, posterior-sampled, plus NB residual.

Per stratum (cell type):
  1. PCA of standardized log-normalized HVGs. Components above the Marchenko-Pastur noise
     edge are kept; each score is split into signal and noise by its reliability
     r_k = (lambda_k - lambda_noise) / lambda_k.
  2. Every gene gets log-linear loadings on the latent factors from depth-weighted
     covariances of its counts with the shrunken scores (moment fit of a Poisson
     log-linear factor model; no iterative optimisation).
  3. A new cell takes an anchor's shrunken scores plus posterior noise, so the latent
     distribution has the population's signal variance (neither shrunk nor noise-inflated),
     and counts are NB around L * rho_i * exp(beta_i . t), with per-gene residual dispersion.
"""
import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp

import proto_thinning as T
import proto_eb as E
from proto_thinning import M, GROUPS, SEED


def fit_stratum(X, n_hvg=2000, d_max=30, edge_mult=1.0):
    n, g = X.shape
    lib = np.asarray(X.sum(1)).ravel()
    Y = sp.csr_matrix(X.multiply(1e4 / lib[:, None])); Y.data = np.log1p(Y.data)
    mean = np.asarray(Y.mean(0)).ravel(); var = np.asarray(Y.multiply(Y).mean(0)).ravel() - mean**2
    disp = np.where(mean > 0.0125, var / np.maximum(mean, 1e-12), 0)
    hv = np.argsort(-disp)[: min(n_hvg, int((disp > 0).sum()))]
    Z = Y[:, hv].toarray(); Z = (Z - Z.mean(0)) / np.maximum(Z.std(0), 1e-6); Z = np.clip(Z, -10, 10)
    U, S, Vt = np.linalg.svd(Z, full_matrices=False)
    lam = S**2 / (n - 1)
    edge = edge_mult * (1 + np.sqrt(len(hv) / n)) ** 2
    d = int(min(d_max, (lam > edge).sum()))
    rho = np.asarray(X.sum(0)).ravel() / lib.sum()
    if d == 0:
        return dict(d=0, rho=rho, that=np.zeros((n, 0)), post_sd=np.zeros(0), beta=np.zeros((g, 0)), s=np.zeros(0), lam=lam[:10], edge=edge)
    z = U[:, :d] * S[:d]
    r = (lam[:d] - edge) / lam[:d]; s = lam[:d] - edge
    that = z * r; post_sd = np.sqrt(r * edge)
    # depth-weighted covariance of counts with shrunken scores -> relative log-linear slopes
    R = X.T @ that - np.outer(rho, lib @ that)          # sum_j (y_ij - L_j rho_i) that_jk
    cov = R / lib.sum()
    beta = cov / (rho[:, None] + 1e-30) / (r * s)[None, :]
    # shrink noisy slopes: sampling variance of cov under Poisson
    se2 = (rho[:, None] * (lib[:, None] * that**2).sum(0)[None, :] / lib.sum() ** 2) / (rho[:, None] + 1e-30) ** 2 / (r * s)[None, :] ** 2
    with np.errstate(all="ignore"):
        shrink = np.clip(1 - se2 / beta**2, 0, 1)
    beta = np.where(np.isfinite(shrink), beta * shrink, 0.0)
    beta = np.clip(beta, -3 / np.sqrt(s)[None, :], 3 / np.sqrt(s)[None, :])
    return dict(d=d, rho=rho, that=that, post_sd=post_sd, beta=beta, s=s, lam=lam[:10], edge=edge)


def rates(fit, t):
    """Relative expression rates for latent positions t (n x d), mean-preserving."""
    if fit["d"] == 0:
        return np.tile(fit["rho"], (t.shape[0], 1))
    eta = t @ fit["beta"].T - 0.5 * (fit["beta"] ** 2 @ fit["s"])[None, :]
    mu = fit["rho"][None, :] * np.exp(np.clip(eta, -10, 10))
    return mu / mu.sum(1, keepdims=True)


def run(A, types, rng, resid=True, edge_mult=1.0, d_max=30, posterior=True):
    lib = np.asarray(A.sum(1)).ravel()
    S = sp.lil_matrix(A.shape)
    info = {}
    mu_all = np.zeros(A.shape, dtype=np.float32)
    fits = {}
    for s in pd.unique(types):
        ix = np.where(types == s)[0]
        f = fit_stratum(A[ix], edge_mult=edge_mult, d_max=d_max); fits[s] = f
        mu_all[ix] = rates(f, f["that"])
        info[str(s)[:14]] = (len(ix), f["d"], np.round(f["lam"][:4], 1).tolist(), round(f["edge"], 1))
    phi = E.fit_phi(A, mu_all, types) if resid else None
    out = sp.lil_matrix(A.shape)
    blocks = [None] * A.shape[0]
    for s in pd.unique(types):
        ix = np.where(types == s)[0]; f = fits[s]
        t = f["that"] + (rng.normal(size=f["that"].shape) * f["post_sd"] if posterior else 0)
        mu = rates(f, t) * lib[ix, None]
        if resid:
            ph = phi[s]
            mu = mu * rng.gamma(1 / ph, ph, size=mu.shape)
        Ysim = rng.poisson(mu)
        for r_, i in enumerate(ix):
            blocks[i] = sp.csr_matrix(Ysim[r_])
    return sp.vstack(blocks).astype(np.float64).tocsr(), info


if __name__ == "__main__":
    group = sys.argv[1]
    d = GROUPS / group
    genes = np.array((d / "genes.txt").read_text().split("\n")[:-1])
    A, B = M.load(d / "A.mtx"), M.load(d / "B.mtx")
    obs = pd.read_csv(d / "obsA.csv", index_col=0)
    types = obs["cond_celltype_donor"].values if "cond_celltype_donor" in obs else np.zeros(A.shape[0], dtype=int)
    rng = np.random.default_rng(SEED)
    out = [T.score(A, A, B, genes, "real A (floor)")]
    for name, kw in {"factor": {}, "factor, no posterior noise": dict(posterior=False), "factor, no residual": dict(resid=False),
                     "factor, edge x0.8": dict(edge_mult=0.8), "factor, edge x1.3": dict(edge_mult=1.3)}.items():
        S, info = run(A, types, rng, **kw)
        if name == "factor": print("strata (n, d, top eigenvalues, noise edge):", dict(list(info.items())[:6]))
        out.append(T.score(S, A, B, genes, name))
    df = pd.DataFrame(out)
    pd.set_option("display.width", 250)
    print(group); print(df.round(3).to_string(index=False))
    df.to_csv(d / "proto_factor.csv", index=False)
