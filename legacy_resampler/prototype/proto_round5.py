"""Prototype 5: calibrated residual dispersion on top of the denoised-latent neighbours."""
import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp

import proto_thinning as T
import proto_eb as E
import proto_latent as PL
from proto_thinning import M, GROUPS, SEED


def pools(X, nn, strata, kappa=0.5):
    lib = np.asarray(X.sum(1)).ravel(); n, g = X.shape
    mu = np.zeros((n, g), dtype=np.float32); ratio = np.zeros(n)
    for s in pd.unique(strata):
        ix = np.where(strata == s)[0]
        tot = np.asarray(X[ix].sum(0)).ravel(); rho = tot / tot.sum(); pseudo = kappa * np.median(lib[ix])
        for i in ix:
            nb = nn[i, 1:]; nb = nb[nb >= 0]
            c = np.asarray(X[nb].sum(0)).ravel() if len(nb) else np.zeros(g); P = lib[nb].sum() if len(nb) else 0.0
            mu[i] = (c + pseudo * rho) / (P + pseudo); ratio[i] = lib[i] / (P + pseudo)
    return mu, ratio


def fit_phi(X, mu, ratio, strata, n_bins=20, shrink=10.0):
    """NB dispersion around the neighbour-pool mean, net of Poisson noise in the pool itself."""
    lib = np.asarray(X.sum(1)).ravel(); phi = {}
    for s in pd.unique(strata):
        ix = np.where(strata == s)[0]
        Y = X[ix].toarray(); Mu = mu[ix] * lib[ix, None]; rt = ratio[ix, None]
        num = ((Y - Mu) ** 2 - Mu * (1 + rt)).sum(0); den = (Mu**2 - Mu * rt).sum(0)
        mean = Mu.mean(0); order = np.argsort(mean); p = np.zeros(X.shape[1])
        noise = (2 * Mu**2 + Mu).sum(0)           # approx. sampling variance of each gene's numerator
        prev = 0.0
        for b in np.array_split(order[mean[order] > 0], n_bins)[::-1]:   # from high to low expression
            D = max(den[b].sum(), 1e-12); pb = max(num[b].sum() / D, 0.0); se = np.sqrt(noise[b].sum()) / D
            if se > max(0.1, 0.5 * pb): pb = prev   # bin carries no information: reuse the trend from above
            prev = pb; dbar = max(den[b].mean(), 1e-12)
            p[b] = np.maximum((num[b] + shrink * dbar * pb) / (np.maximum(den[b], 0) + shrink * dbar), 0)
        phi[s] = np.clip(p, 1e-4, 100)
    return phi


if __name__ == "__main__":
    group = sys.argv[1]
    d = GROUPS / group
    genes = np.array((d / "genes.txt").read_text().split("\n")[:-1])
    A, B = M.load(d / "A.mtx"), M.load(d / "B.mtx")
    obs = pd.read_csv(d / "obsA.csv", index_col=0)
    if "cond_celltype_donor" in obs: strata = obs["cond_celltype_donor"].values
    elif "sample_id" in obs and obs.sample_id.nunique() > 1: strata = obs["sample_id"].astype(str).values
    elif "donor" in obs and obs.donor.nunique() > 1: strata = obs["donor"].astype(str).values
    else: strata = np.zeros(A.shape[0], dtype=int)
    rng = np.random.default_rng(SEED)
    lat = {s: PL.latent(A[np.where(strata == s)[0]]) for s in pd.unique(strata)}
    print("n strata", len(lat), " d per stratum:", sorted([f["d"] for f in lat.values()])[::max(1, len(lat) // 12)])
    nn = PL.neighbours(A, strata, 31, lat)
    out = [T.score(A, A, B, genes, "real A (floor)")]
    mu16, r16 = pools(A, nn[:, :17], strata); phi16 = fit_phi(A, mu16, r16, strata)
    print("median phi among expressed genes:", round(float(np.median(np.concatenate([v[v > 1e-3] for v in phi16.values()]))), 3))
    cfg = {"thin m=4": dict(m=4), "thin m=8": dict(m=8),
           "thin m=4 + resid": dict(m=4, phi=phi16), "thin m=8 + resid": dict(m=8, phi=phi16), "thin m=16 + resid": dict(m=16, phi=phi16),
           "thin m=8 a=.3 + resid": dict(m=8, phi=phi16, alpha=0.3)}
    for name, kw in cfg.items():
        S, _ = T.simulate(A, nn[:, :17], strata, rng, **kw); out.append(T.score(S, A, B, genes, name))
    S = E.simulate(A, nn[:, :17], mu16, phi16, strata, rng); out.append(T.score(S, A, B, genes, "EB K=16"))
    mu30, r30 = pools(A, nn, strata); phi30 = fit_phi(A, mu30, r30, strata)
    S = E.simulate(A, nn, mu30, phi30, strata, rng); out.append(T.score(S, A, B, genes, "EB K=30"))
    df = pd.DataFrame(out)
    pd.set_option("display.width", 250)
    print(group); print(df.round(3).to_string(index=False))
    df.to_csv(d / "proto_round5.csv", index=False)
