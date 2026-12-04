"""Human PBMC benchmarks with a treatment or condition contrast, same protocol as the mouse one.

Each dataset: at most 60,000 cells, the 4,000 most expressed genes, cell-type labels from
k-means on 30 PCs when the deposit has none, and every sample x cell type stratum split
50/50 into a fit half A and a held-out half B. meta.json records the control condition and
the contrasts scored.
"""
import json
import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from sklearn.cluster import MiniBatchKMeans
from sklearn.decomposition import TruncatedSVD

from paths import BENCH, SEED, WORK
import hemosim_io as io

SRC = WORK / "source" / "human"


def cluster(X, k=12):
    lib = np.asarray(X.sum(1)).ravel()
    tot = np.asarray(X.sum(0)).ravel(); top = np.sort(np.argsort(-tot)[:3000])
    Y = sp.csr_matrix(X[:, top].multiply(1e4 / lib[:, None])); Y.data = np.log1p(Y.data)
    Z = TruncatedSVD(30, random_state=SEED).fit_transform(Y)
    lab = MiniBatchKMeans(k, random_state=SEED, n_init=5, batch_size=4096).fit_predict(Z[:, 1:])   # first component is mostly depth
    return np.array([f"cluster{c:02d}" for c in lab])


def prepare(name, X, genes, obs, control, contrasts, max_cells=60000, n_genes=4000):
    rng = np.random.default_rng(SEED)
    X = sp.csr_matrix(X); lib = np.asarray(X.sum(1)).ravel()
    keep = np.where(lib >= 500)[0]
    if len(keep) > max_cells: keep = np.sort(rng.choice(keep, max_cells, replace=False))
    X, obs = X[keep], obs.iloc[keep].copy()
    assert np.asarray(X.sum(1)).min() > 0 and np.allclose(X.data, np.round(X.data))
    assert obs.groupby("sample").condition.nunique().max() == 1
    obs["cell_type"] = cluster(X)
    tot = np.asarray(X.sum(0)).ravel(); g = np.sort(np.argsort(-tot)[:n_genes])
    half = np.empty(len(obs), dtype=object)
    for _, ix in obs.groupby(["sample", "cell_type"]).indices.items():
        p = rng.permutation(ix); half[p[: len(p) // 2]] = "A"; half[p[len(p) // 2:]] = "B"
    out = BENCH / name; out.mkdir(parents=True, exist_ok=True)
    for h in "AB":
        io.write_dir(X[half == h][:, g], obs.loc[half == h, ["cell_type", "sample", "condition"]], np.asarray(genes)[g], out / h)
    meta = dict(name=name, control=control, contrasts=contrasts, n_fit=int((half == "A").sum()), n_heldout=int((half == "B").sum()),
                n_genes=len(g), samples=int(obs["sample"].nunique()), median_umi=float(np.median(lib[keep])),
                conditions=obs.groupby("condition")["sample"].nunique().to_dict())
    (out / "meta.json").write_text(json.dumps(meta, indent=1)); print(meta)


def main():
    a = ad.read_h5ad(SRC / "GSE306378_combined.h5ad")
    o = pd.DataFrame(dict(sample=a.obs["sample_id"].astype(str).values, condition=a.obs["condition"].astype(str).map({"N": "healthy", "SLE": "SLE"}).values), index=a.obs_names)
    prepare("human_sle", a.X, a.var_names, o, "healthy", [["SLE", "healthy"]])

    c = pd.read_csv(SRC / "GSE165905_cells.csv", index_col=0); g = pd.read_csv(SRC / "GSE165905_genes.csv", index_col=0)
    M = sp.csr_matrix(scipy.io.mmread(SRC / "GSE165905_counts.mtx", spmatrix=True))
    M = M if M.shape[0] == len(c) else M.T.tocsr()
    gn = (g.iloc[:, 0] if g.shape[1] else pd.Series(g.index)).astype(str).values
    if len(set(gn)) < len(gn): gn = np.array([f"{x}_{i}" for i, x in enumerate(gn)])
    o = pd.DataFrame(dict(sample=(c.donor.astype(str) + "_" + c.time.astype(str)).values, condition=c.time.astype(str).values), index=c.index.astype(str))
    prepare("human_flu_abx", M, gn, o, "d0", [["d1", "d0"], ["d30", "d0"]])

    c = pd.read_csv(SRC / "GSE165903_H5N1_cell_annotations.csv", index_col=0)
    M = sp.csr_matrix(scipy.io.mmread(SRC / "GSE165903_counts.mtx", spmatrix=True)); M = M if M.shape[0] == len(c) else M.T.tocsr()
    o = pd.DataFrame(dict(sample=(c.donor.astype(str) + "_" + c.time.astype(str)).values, condition=c.time.astype(str).values), index=c.index.astype(str))
    prepare("human_h5n1", M, np.array([f"gene{i}" for i in range(M.shape[1])]), o, "d0", [["d21", "d0"], ["d42", "d0"]])


if __name__ == "__main__":
    main()
