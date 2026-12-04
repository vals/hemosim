"""Blood treatment-vs-control benchmark from OMIX002221 (mouse blood, 9 mice).

Conditions: control (sham, SC1-3), sepsis (CLP model, SM1-3), sepsis_ART (CLP plus
artesunate, SA1-3). Every sample x cell type stratum is split 50/50 into a fit half A
and a held-out half B. Simulators only ever see A.

  full     all 90,852 cells, all detected genes
  compact  at most 700 fit cells per mouse and the 4,000 most expressed genes, so the
           slow R simulators can run on exactly the same input as everything else
"""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from paths import BENCH, CONDITION, SEED, WORK
import hemosim_io as io

a = ad.read_h5ad(WORK / "source/OMIX002221.h5ad")
lab = ad.read_h5ad(WORK / "source/OMIX002221_scvi_adata.h5ad", backed="r")
assert (a.obs_names == lab.obs_names).all()
obs = pd.DataFrame(dict(cell_type=lab.obs["cell_type"].astype(str).values, sample=a.obs["sample_folder"].astype(str).values), index=a.obs_names)
obs["condition"] = obs["sample"].str[:2].map(CONDITION)
X = sp.csr_matrix(a.X)
lib = np.asarray(X.sum(1)).ravel(); assert lib.min() > 0
rng = np.random.default_rng(SEED)
half = np.empty(len(obs), dtype=object)
for _, ix in obs.groupby(["sample", "cell_type"]).indices.items():
    p = rng.permutation(ix); half[p[: len(p) // 2]] = "A"; half[p[len(p) // 2:]] = "B"
obs["half"] = half

def write(name, cells, genes):
    out = BENCH / name
    for h in "AB":
        m = cells & (half == h)
        io.write_dir(X[m][:, genes], obs.loc[m, ["cell_type", "sample", "condition"]], a.var_names[genes], out / h)
        print(name, h, int(m.sum()), "cells", len(genes), "genes")

genes_full = np.where(np.asarray(X.sum(0)).ravel() > 0)[0]
write("blood_full", np.ones(len(obs), bool), genes_full)

keep = np.zeros(len(obs), bool)
for (s, h), ix in obs.groupby(["sample", "half"]).indices.items():
    keep[rng.choice(ix, min(len(ix), 700), replace=False)] = True
tot = np.asarray(X[keep].sum(0)).ravel()
genes_compact = np.sort(np.argsort(-tot)[:4000])
write("blood_compact", keep, genes_compact)
print(pd.crosstab(obs.cell_type[keep & (half == "A")], obs["sample"][keep & (half == "A")]).to_string())
