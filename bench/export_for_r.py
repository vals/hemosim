"""Write the fit half of a benchmark as MatrixMarket + CSV for the R simulators, with the
labels they are given. `sim_label` is cell type x mouse where that has at least 20 cells,
otherwise cell type x condition, so every method gets the finest labels it can be fitted on."""
import sys
import numpy as np, scipy.io, scipy.sparse as sp
from paths import BENCH
import hemosim_io as io
bench = sys.argv[1]
A, obs, genes = io.read_dir(BENCH / bench / "A")
key = obs.cell_type + "|" + obs["sample"]
n = key.map(key.value_counts())
obs["sim_label"] = np.where(n >= 20, key, obs.cell_type + "|" + obs.condition + "|pooled")
small = obs.sim_label.map(obs.sim_label.value_counts()) < 20
obs.loc[small, "sim_label"] = "rare|" + obs.condition[small]
out = BENCH / bench / "for_r"; out.mkdir(exist_ok=True)
scipy.io.mmwrite(out / "A.mtx", sp.coo_matrix(A.T.astype(np.int32)))
obs.to_csv(out / "obs.csv"); (out / "genes.txt").write_text("\n".join(genes) + "\n")
print(bench, A.shape, "labels:", obs.sim_label.nunique(), "smallest label:", obs.sim_label.value_counts().min())
