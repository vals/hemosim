"""Convert between AnnData/.h5ad and the plain directory format hemosim reads and writes.

A directory holds a cells x genes CSR count matrix as three NumPy files (indptr.npy,
indices.npy, data.npy), obs.tsv (one row per cell, with header) and var.tsv (header line
"gene", then one gene name per line).

  python hemosim_io.py to-dir  counts.h5ad  ref_dir   [--layer counts]
  python hemosim_io.py to-h5ad sim_dir      sim.h5ad
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp


def write_dir(X, obs, genes, path):
    path = Path(path); path.mkdir(parents=True, exist_ok=True)
    X = sp.csr_matrix(X); X.sum_duplicates(); X.sort_indices()
    np.save(path / "indptr.npy", X.indptr.astype(np.int64))
    np.save(path / "indices.npy", X.indices.astype(np.int32))
    np.save(path / "data.npy", np.asarray(X.data).astype(np.int32))
    obs = pd.DataFrame(obs).copy()
    obs.insert(0, "cell", obs.index.astype(str))
    obs.to_csv(path / "obs.tsv", sep="\t", index=False)
    (path / "var.tsv").write_text("gene\n" + "\n".join(map(str, genes)) + "\n")


def read_dir(path):
    """Returns (csr matrix, obs DataFrame, gene names)."""
    path = Path(path)
    genes = (path / "var.tsv").read_text().split("\n")[1:]
    genes = [g for g in genes if g != ""]
    indptr = np.load(path / "indptr.npy"); indices = np.load(path / "indices.npy"); data = np.load(path / "data.npy")
    X = sp.csr_matrix((data.astype(np.float32), indices.astype(np.int32), indptr.astype(np.int64)), shape=(len(indptr) - 1, len(genes)))
    obs = pd.read_csv(path / "obs.tsv", sep="\t", index_col=0, dtype=str)
    return X, obs, np.array(genes)


if __name__ == "__main__":
    import anndata as ad
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    if sys.argv[1] == "to-dir":
        a = ad.read_h5ad(sys.argv[2])
        X = a.layers[sys.argv[5]] if len(sys.argv) > 5 and sys.argv[4] == "--layer" else a.X
        write_dir(X, a.obs, a.var_names, sys.argv[3])
    elif sys.argv[1] == "to-h5ad":
        X, obs, genes = read_dir(sys.argv[2])
        ad.AnnData(X, obs=obs, var=pd.DataFrame(index=genes)).write_h5ad(sys.argv[3])
    else:
        sys.exit(__doc__)
