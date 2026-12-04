"""Per-cell summary statistics of the prototype's cells against fit and held-out cells, for the largest cell types.
Tuning subsamples only.   usage: diag_summ.py <benchmark> [key=value ...]"""
import sys, warnings
import numpy as np, pandas as pd
from pathlib import Path
warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bench"))
import proto as P, hemosim_io as io
from paths import BENCH, SEED

bench = sys.argv[1]; o = dict(P.OPT)
for a in sys.argv[2:]:
    k, v = a.split("="); o[k] = type(P.OPT[k])(float(v))
rng = np.random.default_rng(SEED)
A, oA, genes = io.read_dir(BENCH / bench / "A"); B, oB, _ = io.read_dir(BENCH / bench / "B")
model = P.fit(A, oA, o, rng); S, oS = P.simulate(model, oA, o, rng, 1)
A, B, S = (x.astype(np.float64).tocsr() for x in (A, B, S))

def stats(X):
    lib = np.asarray(X.sum(1)).ravel(); ng = np.diff(X.indptr)
    top20 = np.array([np.sort(X.data[X.indptr[i]:X.indptr[i + 1]])[-20:].sum() for i in range(X.shape[0])]) / lib
    mx = np.array([X.data[X.indptr[i]:X.indptr[i + 1]].max() for i in range(X.shape[0])]) / lib
    return lib, ng, top20, mx

q = [1, 5, 25, 50, 75, 95, 99]
for t in oB.cell_type.value_counts().index[:3]:
    print(f"\n== {bench} / {t}")
    sets = {"fit": A[(oA.cell_type == t).values], "held-out": B[(oB.cell_type == t).values], "sim": S[(oS.cell_type == t).values]}
    lb, nb, _, _ = stats(sets["held-out"]); c = np.polyfit(np.log(lb), np.log(nb), 2)
    for n, X in sets.items():
        lib, ng, top20, mx = stats(X); r = np.log(ng) - np.polyval(c, np.log(lib))
        print(f"{n:>9}: n={X.shape[0]:5d} lib q{q} {np.percentile(lib, q).round(0).astype(int).tolist()} | sd log lib {np.log(lib).std():.3f} | genes|depth resid mean {r.mean():+.4f} sd {r.std():.4f} "
              f"| top20 frac mean {top20.mean():.4f} sd {top20.std():.4f} | corr(resid, top20) {np.corrcoef(r, top20)[0,1]:+.2f} | max-gene frac sd {mx.std():.4f}")
