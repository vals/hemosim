"""Prototype 2: empirical-Bayes posterior-predictive replicates.

For anchor cell a with counts y_a and depth L_a:
  prior      rate_i ~ Gamma(mean mu_i, CV^2 phi_i), mu_i from the leave-one-out pool of
             its K nearest neighbours (same cell type, same sample), lightly shrunk to the
             stratum mean so no gene has prior mean 0
  posterior  rate_i | y ~ Gamma(shape 1/phi_i + y_ai, rate 1/(phi_i mu_i) + L_a)
  new cell   y*_i ~ Poisson(L* x rate_i)

If the prior is right, y* has exactly the marginal distribution of y: nothing is shrunk.
Optionally the pseudo-observation is a thinned blend of the anchor and one neighbour
(`mix`), which creates latent states between real cells.
"""
import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp

import proto_thinning as T
from proto_thinning import M, GROUPS, SEED


def pools(X, nn, strata, kappa=0.5):
    """Leave-one-out neighbour pool rate per cell (dense), shrunk toward the stratum mean."""
    lib = np.asarray(X.sum(1)).ravel()
    n, g = X.shape
    mu = np.zeros((n, g), dtype=np.float32)
    for s in pd.unique(strata):
        ix = np.where(strata == s)[0]
        tot = np.asarray(X[ix].sum(0)).ravel(); rho = tot / tot.sum()
        for i in ix:
            nb = nn[i, 1:]; nb = nb[nb >= 0]
            c = np.asarray(X[nb].sum(0)).ravel() if len(nb) else np.zeros(g)
            P = lib[nb].sum() if len(nb) else 0.0
            pseudo = kappa * np.median(lib[ix])
            mu[i] = (c + pseudo * rho) / (P + pseudo)
    return mu


def fit_phi(X, mu, strata, n_bins=20, shrink=10.0):
    """NB dispersion of real counts around L*mu, per stratum and gene.

    Moment estimate, pooled within expression bins (ratio of sums, so no clipping bias),
    then each gene is shrunk toward its bin in proportion to how much information it has.
    """
    lib = np.asarray(X.sum(1)).ravel()
    phi = {}
    for s in pd.unique(strata):
        ix = np.where(strata == s)[0]
        Y = X[ix].toarray(); Mu = mu[ix] * lib[ix, None]
        num = ((Y - Mu) ** 2 - Mu).sum(0); den = (Mu**2).sum(0)
        mean = Mu.mean(0)
        order = np.argsort(mean); bins = np.array_split(order[mean[order] > 0], n_bins)
        p = np.zeros(X.shape[1])
        for b in bins:
            pb = max(num[b].sum() / max(den[b].sum(), 1e-12), 0.0)
            dbar = den[b].mean()
            p[b] = np.maximum((num[b] + shrink * dbar * pb) / (den[b] + shrink * dbar), 0)
        phi[s] = np.clip(p, 1e-4, 100)
    return phi


def simulate(X, nn, mu, phi, strata, rng, mix=None, phi_scale=1.0):
    lib = np.asarray(X.sum(1)).ravel()
    n, g = X.shape
    out = []
    for a in range(n):
        y = X[a].toarray().ravel(); m_ = mu[a].astype(np.float64); La = lib[a]
        if mix is not None:
            nb = nn[a, 1:]; nb = nb[nb >= 0]
            if len(nb):
                b = rng.choice(nb[: min(len(nb), 5)]); w = rng.uniform(mix, 1.0)
                yb = X[b].toarray().ravel()
                y = rng.binomial(y.astype(np.int64), w) + rng.binomial(yb.astype(np.int64), min(1.0, (1 - w) * La / lib[b]))
                La = y.sum()
        ph = phi[strata[a]] * phi_scale
        shape = 1 / ph + y
        rate = 1 / (ph * np.maximum(m_, 1e-12)) + La
        lam = rng.gamma(shape, 1 / rate)
        out.append(sp.csr_matrix(rng.poisson(lib[a] * lam)))
    return sp.vstack(out).astype(np.float64).tocsr()


if __name__ == "__main__":
    group = sys.argv[1]
    d = GROUPS / group
    genes = np.array((d / "genes.txt").read_text().split("\n")[:-1])
    A, B = M.load(d / "A.mtx"), M.load(d / "B.mtx")
    obs = pd.read_csv(d / "obsA.csv", index_col=0)
    strata = obs["cond_celltype_donor"].values if "cond_celltype_donor" in obs else np.zeros(A.shape[0], dtype=int)
    types = obs["cond_celltype"].values if "cond_celltype" in obs else strata
    rng = np.random.default_rng(SEED)
    out = [T.score(A, A, B, genes, "real A (floor)")]
    for K in [int(k) for k in (sys.argv[2].split(",") if len(sys.argv) > 2 else ["16"])]:
        nn = T.neighbours(A, strata, K=K + 1)
        mu = pools(A, nn, strata)
        phi = fit_phi(A, mu, types)
        print("K", K, "median phi (expressed genes):", {str(k)[:12]: round(float(np.median(v[v > 1e-3])), 3) for k, v in list(phi.items())[:4]})
        for name, kw in {f"EB K={K}": {}, f"EB K={K} phi x0.5": dict(phi_scale=0.5), f"EB K={K} phi x2": dict(phi_scale=2.0),
                         f"EB K={K} mix .5-1": dict(mix=0.5)}.items():
            S = simulate(A, nn, mu, phi, types, rng, **kw)
            out.append(T.score(S, A, B, genes, name))
    df = pd.DataFrame(out)
    pd.set_option("display.width", 250)
    print(group); print(df.round(3).to_string(index=False))
    df.to_csv(d / "proto_eb.csv", index=False)
