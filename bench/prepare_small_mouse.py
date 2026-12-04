"""Small mouse tuning benchmark that mimics a small human reference: 500 fit cells per mouse and
12 k-means clusters as labels, so strata hold about 40 cells. Used to tune small-reference
behaviour without touching the human test sets."""
import anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp
from paths import CONDITION, SEED, WORK
from prepare_human import prepare
a = ad.read_h5ad(WORK / "source/OMIX002221.h5ad")
rng = np.random.default_rng(SEED + 5)
s = a.obs["sample_folder"].astype(str).values
keep = np.sort(np.concatenate([rng.choice(np.where(s == m)[0], 1000, replace=False) for m in np.unique(s)]))
o = pd.DataFrame(dict(sample=s[keep], condition=pd.Series(s[keep]).str[:2].map(CONDITION).values), index=a.obs_names[keep])
prepare("blood_small", sp.csr_matrix(a.X)[keep], a.var_names, o, "control", [["sepsis", "control"], ["sepsis_ART", "sepsis"]])
