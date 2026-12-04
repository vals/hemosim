"""Fourth human benchmark: GSE212093 PBMC, three subjects sampled at day 0, 4 hours and day 7."""
import gzip, re
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
from paths import WORK
from prepare_human import prepare   # noqa: also re-runs nothing, see guard below

SRC = WORK / "source" / "human" / "GSE212093"
mats, obs, genes = [], [], None
for f in sorted(SRC.glob("*_PBMC_matrix.mtx.gz")):
    stem = f.name.replace("_matrix.mtx.gz", ""); subj, time = re.search(r"_(Subject\d+)_(\w+)_PBMC", stem).groups()
    M = sp.csr_matrix(scipy.io.mmread(f, spmatrix=True).T)
    feat = pd.read_csv(SRC / f"{stem}_features.tsv.gz", sep="\t", header=None)
    g = (feat[1] if feat.shape[1] > 1 else feat[0]).astype(str).values
    keepg = (feat[2] == "Gene Expression").values if feat.shape[1] > 2 else np.ones(len(g), bool)
    M, g = M[:, keepg], g[keepg]
    assert genes is None or (genes == g).all(); genes = g
    lib = np.asarray(M.sum(1)).ravel(); keep = lib >= 500
    mats.append(M[keep]); obs.append(pd.DataFrame(dict(sample=f"{subj}_{time}", condition=time), index=[f"{stem}_{i}" for i in np.where(keep)[0]]))
    print(stem, M.shape[0], "barcodes,", int(keep.sum()), "with >= 500 UMIs")
X = sp.vstack(mats).tocsr(); o = pd.concat(obs)
gn = np.array([f"{x}_{i}" if d else x for i, (x, d) in enumerate(zip(genes, pd.Series(genes).duplicated(keep=False)))])
prepare("human_timecourse", X, gn, o, "Day0", [["4h", "Day0"], ["Day7", "Day0"]])
