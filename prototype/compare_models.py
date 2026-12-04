"""Compare the C++ fit with the Python prototype's fit on one tuning subsample.  usage: compare_models.py <benchmark> <model name>"""
import sys, warnings, numpy as np, pandas as pd
from pathlib import Path
warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bench"))
import proto as P, hemosim_io as io
from paths import BENCH, SEED
bench, name = sys.argv[1], sys.argv[2]; o = dict(P.OPT); rng = np.random.default_rng(SEED)
A, oA, genes = io.read_dir(BENCH / bench / "A"); md = BENCH / bench / name
ty = pd.read_csv(md / "types.tsv", sep="\t")
for t in oA.cell_type.value_counts().index[:4]:
    ix = np.where((oA.cell_type == t).values)[0]; X = np.asarray(A[ix].todense(), dtype=np.float64); ot = oA.iloc[ix]
    M = P.fit_type(X, ot, o, rng); phi = P.calibrate_phi(M, X, ot, o, rng)
    k = int(np.where(ty.cell_type == t)[0][0]); L = lambda f: np.load(md / f"t{k}.{f}.npy")
    lam, S, V, c, ph = L("lam"), L("S"), L("V"), L("c"), L("phi")
    d = min(M["d"], len(lam)); top = M["top"]
    cosv = [abs(np.dot(M["V"][j], V[j])) / (np.linalg.norm(M["V"][j]) * np.linalg.norm(V[j]) + 1e-30) for j in range(d)]
    ex = M["p"] > np.quantile(M["p"], 0.5)
    print(f"{t}: n={len(ix)} d proto {M['d']} cpp {len(lam)} | lam ratio (cpp/proto) first {lam[0]/M['lam'][0]:.3f} last-common {lam[d-1]/M['lam'][d-1]:.3f} | S sum proto {M['S'].sum():.2f} cpp {S.sum():.2f}"
          f" | loading cosine first5 {np.round(cosv[:5],3).tolist()} min {min(cosv):.3f} | c corr {np.corrcoef(M['c'], c)[0,1]:.4f}"
          f" | phi: corr {np.corrcoef(phi[ex], ph[ex])[0,1]:.3f} mean proto {phi[ex].mean():.3f} cpp {ph[ex].mean():.3f} median {np.median(phi[ex]):.3f} / {np.median(ph[ex]):.3f} frac>0 {np.mean(phi>0):.3f} / {np.mean(ph>0):.3f}")
