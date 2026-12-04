"""Are simulated cells redundant with each other, or individually too noisy? Tuning subsamples only.
usage: diagnose_redundancy.py <benchmark> <sim name> [n_types]"""
import sys, importlib
import numpy as np, pandas as pd
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from paths import BENCH, SEED
import hemosim_io as io
M = importlib.import_module("03_metrics")
bench, name = sys.argv[1], sys.argv[2]; ntypes = int(sys.argv[3]) if len(sys.argv) > 3 else 2
assert bench.endswith("_small") or bench.startswith("blood"), "tuning sets only"
A, oA, genes = io.read_dir(BENCH / bench / "A"); B, oB, _ = io.read_dir(BENCH / bench / "B")
S, oS, _ = io.read_dir(BENCH / bench / f"sim_{name}")
A, B, S = (x.astype(np.float64).tocsr() for x in (A, B, S))
for t in oB.cell_type.value_counts().index[:ntypes]:
    s, b, a = S[(oS.cell_type == t).values], B[(oB.cell_type == t).values], A[(oA.cell_type == t).values]
    tot = np.asarray(a.sum(0)).ravel() + np.asarray(b.sum(0)).ravel(); tp = np.sort(np.argsort(-tot)[:2000])
    Fs, Fb, Fa = M.lognorm(s, tp), M.lognorm(b, tp), M.lognorm(a, tp)
    vs, vb, va = Fs.var(0), Fb.var(0), Fa.var(0); ok = vb > 1e-3
    det = (Fb > 0).mean(0)
    bins = pd.cut(det[ok], [0, .05, .15, .4, .8, 1.01])
    print(f"\n== {bench} / {name} / {t}")
    print("per-gene variance ratio (lognorm) by detection rate:  sim/held-out ", pd.Series(vs[ok] / vb[ok]).groupby(bins.codes).median().round(3).tolist(),
          " fit/held-out ", pd.Series(va[ok] / vb[ok]).groupby(bins.codes).median().round(3).tolist())
    print("total variance: sim %.1f  fit %.1f  held-out %.1f" % (vs.sum(), va.sum(), vb.sum()))
    # distance to nearest cell of the same set, in full lognorm space
    def nn_within(F):
        d, _ = NearestNeighbors(n_neighbors=2).fit(F).kneighbors(F); return d[:, 1]
    def nn_to(F, R):
        d, _ = NearestNeighbors(n_neighbors=1).fit(R).kneighbors(F); return d[:, 0]
    k = min(len(Fs), len(Fb), len(Fa)); rng = np.random.default_rng(SEED)
    pick = lambda F: F[rng.choice(len(F), k, replace=False)]
    Fs_, Fb_, Fa_ = pick(Fs), pick(Fb), pick(Fa)
    print("median distance to nearest cell of own set: sim %.2f  fit %.2f  held-out %.2f | to nearest fit cell: sim %.2f  held-out %.2f" %
          (np.median(nn_within(Fs_)), np.median(nn_within(Fa_)), np.median(nn_within(Fb_)), np.median(nn_to(Fs_, Fa_)), np.median(nn_to(Fb_, Fa_))))
    # PCs fitted on held-out cells only: variance of each set along them
    P = PCA(30, random_state=SEED).fit(Fb - Fb.mean(0)); zs, za, zb = (P.transform(F - Fb.mean(0)).var(0) for F in (Fs, Fa, Fb))
    print("PCs of held-out cells, variance ratio sim/fit: PCs 1-8 %s | PCs 9-30 mean %.3f" % ((zs / za)[:8].round(2).tolist(), (zs / za)[8:].mean()))
    P = PCA(30, random_state=SEED).fit(Fs - Fs.mean(0)); zs, za, zb = (P.transform(F - Fs.mean(0)).var(0) for F in (Fs, Fa, Fb))
    print("PCs of simulated cells, variance ratio sim/held-out: PCs 1-8 %s | PCs 9-30 mean %.3f ; fit/held-out 9-30 mean %.3f" % ((zs / zb)[:8].round(2).tolist(), (zs / zb)[8:].mean(), (za / zb)[8:].mean()))
    P = PCA(30, random_state=SEED).fit(Fa - Fa.mean(0)); zs, za, zb = (P.transform(F - Fa.mean(0)).var(0) for F in (Fs, Fa, Fb))
    print("PCs of fit cells, variance ratio: fit/held-out 9-30 mean %.3f ; sim/held-out 9-30 mean %.3f" % ((za / zb)[8:].mean(), (zs / zb)[8:].mean()))
