"""Score hemosim on one prepared single-stratum group with the prototype's metrics."""
import subprocess, sys, time
from pathlib import Path
import numpy as np, pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1])); sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "prototype"))
import hemosim_io as io
import proto_thinning as T
from proto_thinning import M, GROUPS

BIN = Path.home() / "sparsim-data/hemosim-build/hemosim"
group = sys.argv[1]; extra = sys.argv[2:]
d = GROUPS / group; work = d / "hemosim"
genes = np.array((d / "genes.txt").read_text().split("\n")[:-1])
A, B = M.load(d / "A.mtx"), M.load(d / "B.mtx")
obs = pd.read_csv(d / "obsA.csv", index_col=0)
obs2 = pd.DataFrame(dict(cell_type="all", sample="s"), index=obs.index)
io.write_dir(A, obs2, genes, work / "ref")
t = time.time(); subprocess.run([BIN, "fit", "--in", work / "ref", "--out", work / "model"], check=True); tf = time.time() - t
t = time.time(); subprocess.run([BIN, "simulate", "--model", work / "model", "--out", work / "sim", *extra], check=True); ts = time.time() - t
S, sobs, _ = io.read_dir(work / "sim")
S = S.astype(np.float64)
out = pd.DataFrame([T.score(A, A, B, genes, "real A (floor)"), T.score(S, A, B, genes, "hemosim " + " ".join(extra))])
pd.set_option("display.width", 250)
print(group, f"fit {tf:.2f}s simulate {ts:.2f}s (wall, incl. process start and I/O)")
print(out.round(3).to_string(index=False))
