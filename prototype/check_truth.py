"""Does a simulated experiment contain the effects its truth file says it does?  usage: check_truth.py <sim dir>"""
import sys, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hemosim_io as io
X, obs, genes = io.read_dir(Path(sys.argv[1])); tr = pd.read_csv(Path(sys.argv[1]) / "truth.tsv", sep="\t")
X = X.tocsr().astype(np.float64); gi = {g: i for i, g in enumerate(genes)}
for t in obs.cell_type.value_counts().index[:4]:
    a = (obs.cell_type == t).values & (obs.condition == "control").values; b = (obs.cell_type == t).values & (obs.condition == "treatment").values
    ca = np.asarray(X[a].sum(0)).ravel(); cb = np.asarray(X[b].sum(0)).ravel()
    lfc = np.log2((cb + 0.5) / cb.sum()) - np.log2((ca + 0.5) / ca.sum())
    tt = tr[tr.cell_type == t].set_index("gene").loc[list(genes)]
    ok = (ca + cb) >= 200; de = ok & (tt.log2fc_planted.values != 0)
    for col in ("log2fc_relative", "log2fc_total"):
        v = tt[col].values
        print(f"{t:>12} {col:>16}: genes {ok.sum()}, planted non-zero {de.sum()}, corr(observed, truth) all {np.corrcoef(lfc[ok], v[ok])[0,1]:.3f}"
              + (f", planted {np.corrcoef(lfc[de], v[de])[0,1]:.3f}, slope {np.polyfit(v[de], lfc[de], 1)[0]:.3f}" if de.sum() > 5 else "")
              + f", sd of observed among null genes {lfc[ok & ~de].std():.3f}")
