"""Prototype 8: Pearson-residual embedding, scaled vs unscaled, with and without kernel weights."""
import sys
import numpy as np
import pandas as pd

import proto_thinning as T
import proto_round7 as R7
from proto_thinning import M, GROUPS, SEED


def latent3(X, n_genes=2000, d_max=40, scale=False, margin=1.1, theta=100.0):
    n = X.shape[0]; tot = np.asarray(X.sum(0)).ravel()
    idx = np.sort(np.argsort(-tot)[: min(n_genes, int((tot > 0).sum()))])
    R = M.pearson_residuals(X[:, idx], theta=theta); R = R - R.mean(0)
    if scale: R = R / np.maximum(R.std(0), 1e-6)
    U, S, _ = np.linalg.svd(R, full_matrices=False); lam = S**2 / (n - 1)
    noise = 1.0 if scale else float(np.median(R.var(0)))      # per-gene noise variance of a null gene
    edge = noise * (1 + np.sqrt(len(idx) / n)) ** 2
    d = int(min(d_max, (lam > margin * edge).sum()))
    r = (lam[:d] - edge) / lam[:d]
    return dict(d=d, lam=lam[:6], edge=edge, that=U[:, :d] * S[:d] * r)


if __name__ == "__main__":
    group = sys.argv[1]; d = GROUPS / group
    genes = np.array((d / "genes.txt").read_text().split("\n")[:-1])
    A, B = M.load(d / "A.mtx"), M.load(d / "B.mtx")
    rng = np.random.default_rng(SEED)
    out = [T.score(A, A, B, genes, "real A (floor)")]; out[0]["sd_mito"] = M.cell_stats(B, genes).mito_frac.std()
    for label, kw in {"scaled": dict(scale=True), "unscaled": dict(scale=False), "unscaled 4000 genes": dict(scale=False, n_genes=4000)}.items():
        f = latent3(A, **kw); print(label, "d =", f["d"], "top eig", np.round(f["lam"], 1), "edge", round(f["edge"], 2))
        nn, dist = R7.knn(f, 17)
        for name, skw in {"m=4": dict(m=4), "m=8": dict(m=8), "m=8 kernel 1.0": dict(m=8, kernel=1.0), "m=16 kernel 0.7": dict(m=16, kernel=0.7)}.items():
            S, w2 = R7.simulate(A, nn, dist, rng, **skw); r = T.score(S, A, B, genes, f"{label} | {name}"); r["sum_w2"] = w2
            r["sd_mito"] = M.cell_stats(S, genes).mito_frac.std(); out.append(r)
    df = pd.DataFrame(out); pd.set_option("display.width", 250)
    print(group); print(df.round(3).to_string(index=False)); df.to_csv(d / "proto_round8.csv", index=False)
