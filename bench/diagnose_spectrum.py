"""Eigenvalue spectrum of each set's own covariance (equal-size subsamples). Tuning subsamples only."""
import sys, importlib
import numpy as np
from paths import BENCH, SEED
import hemosim_io as io
M = importlib.import_module("03_metrics")
bench = sys.argv[1]; names = sys.argv[2].split(","); ntypes = int(sys.argv[3]) if len(sys.argv) > 3 else 2
assert bench.endswith("_small") or bench.startswith("blood"), "tuning sets only"
A, oA, genes = io.read_dir(BENCH / bench / "A"); B, oB, _ = io.read_dir(BENCH / bench / "B")
sims = {n: io.read_dir(BENCH / bench / f"sim_{n}")[:2] for n in names}
for t in oB.cell_type.value_counts().index[:ntypes]:
    b, a = B[(oB.cell_type == t).values].astype(float), A[(oA.cell_type == t).values].astype(float)
    tot = np.asarray(a.sum(0)).ravel() + np.asarray(b.sum(0)).ravel(); tp = np.sort(np.argsort(-tot)[:2000])
    sets = {"held-out": b, "fit": a}
    for n, (S, oS) in sims.items(): sets[n] = S[(oS.cell_type == t).values].astype(float)
    k = min(x.shape[0] for x in sets.values()); rng = np.random.default_rng(SEED)
    print(f"\n== {bench} / {t} ({k} cells each): eigenvalues of the set's own covariance")
    for n, X in sets.items():
        F = M.lognorm(X[np.sort(rng.choice(X.shape[0], k, replace=False))], tp); F = F - F.mean(0)
        ev = np.linalg.svd(F, compute_uv=False) ** 2 / (k - 1)
        print(f"{n:>16}: 1-4 {ev[:4].round(2).tolist()}  5-8 {ev[4:8].round(2).tolist()}  mean 9-30 {ev[8:30].mean():.3f}  mean 31-100 {ev[30:100].mean():.3f}  total {ev.sum():.1f}")
