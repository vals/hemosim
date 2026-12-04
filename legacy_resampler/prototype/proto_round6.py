"""Prototype 6: residual dispersion calibrated on zeros where zeros are informative.

Moment dispersions of lowly expressed genes are driven by a few outlier cells and are far
too large for a gamma model (they would wipe out detections). So: where a gene has
informative zeros, pick the dispersion that reproduces its zero fraction around the
neighbour-pool means; only for genes that are almost never zero use the moment estimate.
"""
import sys
import numpy as np
import pandas as pd

import proto_thinning as T
import proto_eb as E
import proto_latent as PL
import proto_round5 as R5
from proto_thinning import M, GROUPS, SEED


def fit_phi_zero(X, mu, ratio, strata, cap=3.0):
    lib = np.asarray(X.sum(1)).ravel(); out = {}
    mom = R5.fit_phi(X, mu, ratio, strata)
    grid = np.r_[0.0, np.geomspace(0.01, cap, 24)]
    for s in pd.unique(strata):
        ix = np.where(strata == s)[0]
        Y = X[ix]; Mu = (mu[ix] * lib[ix, None]).astype(np.float64)
        z_obs = 1 - np.asarray((Y > 0).sum(0)).ravel() / len(ix)
        z_pois = np.exp(-Mu).mean(0)
        zg = np.empty((len(grid), X.shape[1])); zg[0] = z_pois
        for k, ph in enumerate(grid[1:], 1):
            zg[k] = np.exp(-np.log1p(ph * Mu) / ph).mean(0)
        # first grid point whose predicted zero fraction reaches the observed one (linear interpolation)
        phi = np.zeros(X.shape[1])
        for g in np.where(z_obs > z_pois)[0]:
            k = np.searchsorted(zg[:, g], z_obs[g])
            if k >= len(grid): phi[g] = cap
            elif k > 0:
                a, b = zg[k - 1, g], zg[k, g]
                phi[g] = grid[k - 1] + (grid[k] - grid[k - 1]) * (z_obs[g] - a) / max(b - a, 1e-12)
        informative = (z_pois > 0.02) & (z_pois < 0.995)
        dense = z_pois <= 0.02
        phi = np.where(informative, phi, np.where(dense, np.minimum(mom[s], cap), 0.0))
        out[s] = np.clip(phi, 1e-6, cap)
    return out


if __name__ == "__main__":
    group = sys.argv[1]
    d = GROUPS / group
    genes = np.array((d / "genes.txt").read_text().split("\n")[:-1])
    A, B = M.load(d / "A.mtx"), M.load(d / "B.mtx")
    strata = np.zeros(A.shape[0], dtype=int)
    rng = np.random.default_rng(SEED)
    lat = {0: PL.latent(A)}; print("d =", lat[0]["d"], "top eig", np.round(lat[0]["lam"][:5], 1), "edge", round(lat[0]["edge"], 2))
    nn = PL.neighbours(A, strata, 31, lat)
    mu, rt = R5.pools(A, nn[:, :17], strata); phi = fit_phi_zero(A, mu, rt, strata)
    m_ = np.asarray(A.mean(0)).ravel(); q = pd.cut(np.log10(np.maximum(m_, 1e-9)), [-10, -2, -1.5, -1, -0.5, 0, 0.5, 4])
    print("phi by expression bin:", pd.Series(phi[0]).groupby(q, observed=True).median().round(3).values)
    out = [T.score(A, A, B, genes, "real A (floor)")]
    cfg = {"thin m=4": dict(m=4), "thin m=8": dict(m=8), "thin m=8 a=.3": dict(m=8, alpha=0.3),
           "thin m=4 + resid": dict(m=4, phi=phi), "thin m=8 + resid": dict(m=8, phi=phi),
           "thin m=8 a=.3 + resid": dict(m=8, phi=phi, alpha=0.3), "thin m=16 + resid": dict(m=16, phi=phi)}
    for name, kw in cfg.items():
        S, w2 = T.simulate(A, nn[:, :17], strata, rng, **kw); r = T.score(S, A, B, genes, name); r["sum_w2"] = w2; out.append(r)
    S = E.simulate(A, nn[:, :17], mu, phi, strata, rng); out.append(T.score(S, A, B, genes, "EB K=16"))
    df = pd.DataFrame(out)
    pd.set_option("display.width", 250)
    print(group); print(df.round(3).to_string(index=False))
    df.to_csv(d / "proto_round6.csv", index=False)
