"""Convert an R simulator's MatrixMarket output into the benchmark's directory format."""
import sys
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
from paths import BENCH
import hemosim_io as io
bench, method = sys.argv[1:3]
d = BENCH / bench / f"r_{method}"
S = sp.csr_matrix(scipy.io.mmread(d / "S.mtx", spmatrix=True).T)
S.data = np.round(S.data); S.eliminate_zeros()
obs = pd.read_csv(d / "obs.csv", index_col=0, dtype=str)
genes = (BENCH / bench / "for_r" / "genes.txt").read_text().split("\n")[:-1]
keep = np.asarray(S.sum(1)).ravel() > 0
io.write_dir(S[keep], obs[keep], genes, BENCH / bench / f"sim_{method}")
print(method, S.shape, "empty cells dropped:", int((~keep).sum()))
