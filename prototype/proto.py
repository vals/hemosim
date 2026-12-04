"""Prototype of a generative blood scRNA-seq simulator (Python, for model development on small data).

No reference molecule is reused. A model is fitted, and every count is drawn from it.

Model, per cell type t (version 1: latent factor model):
    expected count of gene g in a cell with library size L, donor s and latent state z:
        mu_g = L * p_tg * donor_tsg                               baseline (cell type profile x donor multiplier)
        mu*_g = max(mu_g + (c_g + z . V_g) * sqrt(mu_g + mu_g^2 / theta), floor * mu_g)
                                                                  a linear model in Pearson-residual space, V = gene loadings
    z is drawn from the cell type's latent density in that donor: a kernel density estimate over the fitted
        latent positions, rescaled so that each component carries its estimated *signal* variance
        (sample eigenvalue corrected for sampling noise with the spiked-covariance formula)
    L from a log-linear model on donor and latent state, with the cell type's empirical residual shape
    count_g ~ Poisson(mu*_g * gamma_g / normaliser),  gamma_g ~ Gamma(mean 1, CV^2 = phi_tg)
    phi_tg is calibrated so that the model's expected zero fraction of each gene equals the observed one.

usage: proto.py <benchmark> <out name> [cells per fit cell = 1] [key=value ...]
"""
import sys, time, warnings
import numpy as np, pandas as pd, scipy.sparse as sp
from pathlib import Path

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bench"))
import hemosim_io as io
from paths import BENCH, SEED

OPT = dict(n_genes=2000, d_max=40, theta=100.0, margin=1.1, eta=1.0, donor_prior=20.0, cond_prior=5.0, phi_max=100.0, h=0.3, floor=0.05,
           spiked=1, phi_scale=0.7, all_genes=1, joint_lib=1, seed=0, lib_ridge=10.0, phi_mode=0, zi=0, gmm=0, cpc=40.0, kmax=64, wprior=2.0, vfloor=0.05)


def fit_type(X, obs_t, o, rng):
    """X: cells x genes dense counts of one cell type."""
    n, G = X.shape; L = X.sum(1); M = dict(n=n)
    p = X.sum(0) / L.sum(); M["p"] = p
    # donor multipliers: shrunken pseudobulk ratio per sample
    # condition multiplier (shrunk toward 1), donor multiplier (shrunk toward its condition's): both gamma-Poisson posterior means
    samples = obs_t["sample"].values; conds = obs_t["condition"].values; M["samples"] = sorted(set(samples)); donor = {}; M["cond"] = {}
    for cnd in sorted(set(conds)):
        ix = conds == cnd; E = L[ix].sum() * p
        rc = (X[ix].sum(0) + o["cond_prior"]) / (E + o["cond_prior"]); M["cond"][cnd] = rc / np.sum(p * rc)
    for s in M["samples"]:
        ix = samples == s; rc = M["cond"][conds[ix][0]]; E = L[ix].sum() * p * rc
        r = rc * (X[ix].sum(0) + o["donor_prior"]) / (E + o["donor_prior"])
        donor[s] = r / np.sum(p * r)
    M["donor"] = donor
    base = np.vstack([p * donor[s] for s in samples])                 # cells x genes, each row sums to 1
    # latent space: Pearson residuals of the most expressed genes -> SVD -> components above the noise edge
    top = np.sort(np.argsort(-p)[:min(o["n_genes"], int((p > 0).sum()))]); M["top"] = top; Gt = len(top)
    mu = np.maximum(L[:, None] * base[:, top], 1e-12)
    R = (X[:, top] - mu) / np.sqrt(mu + mu ** 2 / o["theta"]); clip = np.sqrt(n); R = np.clip(R, -clip, clip)
    c = R.mean(0); R = R - c
    noise = np.median(R.var(0, ddof=1)); gam = Gt / n; edge = noise * (1 + np.sqrt(gam)) ** 2
    U, s, Vt = np.linalg.svd(R, full_matrices=False); lam = s ** 2 / (n - 1)
    d = int(min(o["d_max"], np.sum(lam > o["margin"] * edge)))
    Z = U[:, :d] * s[:d]; lam = lam[:d]
    if o["spiked"]:      # population spike l from the sample eigenvalue (in noise units): lam' = l * (1 + gam / (l - 1))
        lp = lam / noise; b = lp + 1 - gam; ell = (b + np.sqrt(np.maximum(b * b - 4 * lp, 0))) / 2
        S = (ell - 1) * noise
    else: S = lam - edge
    genes_l, V, cc = top, Vt[:d], c
    if o["all_genes"] and d:                 # loadings of every gene: regression of its Pearson residuals on the latent scores
        mua = np.maximum(L[:, None] * base, 1e-12)
        Ra = np.clip((X - mua) / np.sqrt(mua + mua ** 2 / o["theta"]), -clip, clip); cc = Ra.mean(0); Ra = Ra - cc
        V = (Z / (s[:d] ** 2)).T @ Ra; V[:, top] = Vt[:d]; genes_l = np.arange(G)
    M.update(d=d, V=V, c=cc, genes_l=genes_l, lam=lam, S=np.maximum(S, 0), Z=Z, noise=noise, logL=np.log(L),
             by_sample={s_: np.where(samples == s_)[0] for s_ in M["samples"]})
    if o["gmm"]:
        # State density: a Gaussian mixture (diagonal, in the latent axes plus standardised log library size), shared by the
        # donors of the cell type, with donor-specific weights. Fitted to the noisy latent scores; the known sampling-noise
        # variance of each latent axis is then subtracted from every component (deconvolution).
        from sklearn.mixture import GaussianMixture
        ll0 = np.log(L); lm, lsd = ll0.mean(), ll0.std() + 1e-9
        F = np.column_stack([Z / np.sqrt(lam), (ll0 - lm) / lsd]) if d else ((ll0 - lm) / lsd)[:, None]
        K = int(np.clip(n // o["cpc"], 1, o["kmax"]))
        gm = GaussianMixture(K, covariance_type="diag", reg_covar=1e-3, n_init=1, max_iter=60, random_state=SEED).fit(F)
        resp = gm.predict_proba(F); Nv = np.r_[(lam - np.maximum(S, 0)) / lam, 0.0] if d else np.zeros(1)      # noise share per axis (standardised units)
        var = np.maximum(gm.covariances_ - Nv[None, :], o["vfloor"] * gm.covariances_)
        wt = resp.mean(0); W = {}
        for s_ in M["samples"]:
            r_ = resp[samples == s_]; W[s_] = (r_.sum(0) + o["wprior"] * wt) / (r_.shape[0] + o["wprior"])
        M.update(gmm=dict(K=K, mean=gm.means_, sd=np.sqrt(var), w=W, lm=lm, lsd=lsd))
    # library size: log L = donor level + b . z (ridge) + residual with the cell type's empirical shape
    ll = np.log(L); lvl = {s_: float(ll[samples == s_].mean()) for s_ in M["samples"]}
    y = ll - np.array([lvl[s_] for s_ in samples])
    if d:
        Zs = Z / np.sqrt(lam); beta = np.linalg.solve(Zs.T @ Zs + o["lib_ridge"] * np.eye(d), Zs.T @ y); res = y - Zs @ beta
    else: beta = np.zeros(0); res = y
    M.update(lib_lvl=lvl, lib_beta=beta, lib_q=np.quantile(res, np.linspace(0, 1, 201)))
    return M


def rates(M, o, rng, sample, n_cells):
    """Draw n_cells cells of this type for one donor: expected counts before gene noise (cells x genes) and library sizes."""
    d = M["d"]; G = len(M["p"])
    rho = np.tile(M["p"] * M["donor"][sample], (n_cells, 1))
    q = np.interp(rng.uniform(size=n_cells), np.linspace(0, 1, 201), M["lib_q"])
    if o["gmm"]:
        g = M["gmm"]; k = rng.choice(g["K"], n_cells, p=g["w"][sample] / g["w"][sample].sum())
        f = g["mean"][k] + g["sd"][k] * rng.standard_normal((n_cells, d + 1))
        L = np.exp(g["lm"] + g["lsd"] * f[:, -1])
        if d:
            z = f[:, :d] * np.sqrt(M["lam"]) * o["eta"]
            gl = M["genes_l"]; mu = np.maximum(L[:, None] * rho[:, gl], 1e-12)
            r = M["c"][None, :] + z @ M["V"]
            rho[:, gl] = np.maximum(mu + r * np.sqrt(mu + mu ** 2 / o["theta"]), o["floor"] * mu) / L[:, None]
        rho = rho / rho.sum(1, keepdims=True)
        return rho, L
    i = rng.choice(M["by_sample"][sample], n_cells)                                      # a fitted cell state of this donor ...
    if o["joint_lib"]:                       # log library size is one more coordinate of the state: same kernel, variance kept
        ls = M["logL"][M["by_sample"][sample]]; m, sd = ls.mean(), ls.std() if len(ls) > 1 else 0.3
        L = np.exp(m + np.sqrt(1 - o["h"] ** 2) * (M["logL"][i] - m) + o["h"] * sd * rng.standard_normal(n_cells))
    if d:
        zr = np.sqrt(1 - o["h"] ** 2) * M["Z"][i] + o["h"] * np.sqrt(M["lam"]) * rng.standard_normal((n_cells, d))   # ... smoothed (variance kept)
        if not o["joint_lib"]: L = np.exp(M["lib_lvl"][sample] + (zr / np.sqrt(M["lam"])) @ M["lib_beta"] + q)
        z = zr * np.sqrt(M["S"] / M["lam"]) * o["eta"]                                    # rescaled to the signal variance
        gl = M["genes_l"]; mu = np.maximum(L[:, None] * rho[:, gl], 1e-12)
        r = M["c"][None, :] + z @ M["V"]
        rho[:, gl] = np.maximum(mu + r * np.sqrt(mu + mu ** 2 / o["theta"]), o["floor"] * mu) / L[:, None]
    elif not o["joint_lib"]:
        L = np.exp(M["lib_lvl"][sample] + q)
    rho = rho / rho.sum(1, keepdims=True)
    return rho, L


def calibrate_phi(M, X, obs_t, o, rng):
    """Per-gene gamma CV^2 such that the model's expected zero fraction matches the real one (variance for genes rarely zero)."""
    n, G = X.shape; samples = obs_t["sample"].values
    grid = np.array([0.0, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0, o["phi_max"]])
    Z = np.zeros((len(grid), G)); m1 = np.zeros(G); m2 = np.zeros(G); tot = 0
    for s in M["samples"]:
        ns = int((samples == s).sum()); nc = max(20, int(round(2000 * ns / n)))
        rho, L = rates(M, o, rng, s, nc); mu = L[:, None] * rho; tot += nc
        m1 += mu.sum(0); m2 += (mu ** 2).sum(0); Z[0] += np.exp(-mu).sum(0)
        for j in range(1, len(grid)): Z[j] += np.exp(-np.log1p(grid[j] * mu) / grid[j]).sum(0)
    Z /= tot; m1 /= tot; m2 /= tot
    zobs = (X == 0).mean(0); var = X.var(0); phi = np.zeros(G)
    M["pi0"] = np.zeros(G)
    if o["phi_mode"] == 1:      # phi from the variance alone; optional zero inflation for the zeros that leaves unexplained
        phi = np.clip(np.where(m2 > 0, (var - m1 - (m2 - m1 ** 2)) / np.maximum(m2, 1e-300), 0.0), 0, grid[-1])
        if o["zi"]:
            zmod = np.array([np.interp(phi[g], grid, Z[:, g]) for g in range(G)])
            M["pi0"] = np.clip((zobs - zmod) / np.maximum(1 - zmod, 1e-9), 0, 0.95)
        return phi * o["phi_scale"]
    for g in range(G):
        if Z[0, g] < 0.02:
            phi[g] = (var[g] - m1[g] - (m2[g] - m1[g] ** 2)) / m2[g] if m2[g] > 0 else 0.0
        elif zobs[g] > Z[0, g]:
            j = np.searchsorted(Z[:, g], zobs[g])
            phi[g] = grid[-1] if j >= len(grid) else grid[j - 1] + (grid[j] - grid[j - 1]) * (zobs[g] - Z[j - 1, g]) / max(Z[j, g] - Z[j - 1, g], 1e-12)
    return np.clip(phi, 0, grid[-1]) * o["phi_scale"]


def fit(A, obs, o, rng):
    model = {}
    for t, ix in obs.groupby("cell_type").indices.items():
        X = np.asarray(A[ix].todense(), dtype=np.float64); ot = obs.iloc[ix]
        M = fit_type(X, ot, o, rng); M["phi"] = calibrate_phi(M, X, ot, o, rng)
        model[t] = M
    return model


def simulate(model, obs, o, rng, mult=1):
    """Replicate design: `mult` simulated cells for every reference cell, with its cell type and sample."""
    parts, rows = [], []
    cond = obs.groupby("sample").condition.first().to_dict()
    for (t, s), n in obs.groupby(["cell_type", "sample"]).size().items():
        M = model[t]; left = n * mult
        while left > 0:
            b = min(left, 2000); left -= b
            rho, L = rates(M, o, rng, s, b)
            mu = L[:, None] * rho; phi = M["phi"]; g = phi > 1e-3
            if g.any(): mu[:, g] *= rng.gamma(1.0 / phi[g], phi[g], size=(b, int(g.sum())))
            y = rng.poisson(mu)
            if o["zi"] and M["pi0"].any(): y = y * (rng.uniform(size=y.shape) >= M["pi0"][None, :])
            parts.append(sp.csr_matrix(y.astype(np.float32)))
            rows += [(t, s, cond[s])] * b
    S = sp.vstack(parts).tocsr(); oS = pd.DataFrame(rows, columns=["cell_type", "sample", "condition"])
    oS.index = [f"sim{i}" for i in range(len(oS))]
    return S, oS


if __name__ == "__main__":
    bench, name = sys.argv[1], sys.argv[2]; mult = 1
    o = dict(OPT)
    for a in sys.argv[3:]:
        if "=" in a: k, v = a.split("="); o[k] = type(OPT[k])(float(v))
        else: mult = int(a)
    rng = np.random.default_rng(SEED + int(o["seed"]))
    A, oA, genes = io.read_dir(BENCH / bench / "A")
    t0 = time.time(); model = fit(A, oA, o, rng); t1 = time.time()
    S, oS = simulate(model, oA, o, rng, mult); t2 = time.time()
    keep = np.asarray(S.sum(1)).ravel() > 0
    io.write_dir(S[keep], oS[keep], genes, BENCH / bench / f"sim_{name}")
    print(f"{bench}: fit {t1 - t0:.1f} s, simulate {t2 - t1:.1f} s, {S.shape[0]} cells; latent dims per type "
          + str({t: int(m['d']) for t, m in model.items()}))
