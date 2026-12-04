"""Small versions of the two larger human benchmarks (1,000 cells per sample, so about 40 fit
cells per sample and cluster). Used to tune small-reference behaviour, so that the genuinely
small human dataset (H5N1) stays an untouched test."""
import json
import numpy as np, pandas as pd, scipy.sparse as sp
from paths import BENCH, SEED
from prepare_human import prepare
import hemosim_io as io
for src in ["human_sle", "human_timecourse"]:
    A, oA, genes = io.read_dir(BENCH / src / "A"); B, oB, _ = io.read_dir(BENCH / src / "B")
    X = sp.vstack([A, B]).tocsr(); o = pd.concat([oA, oB])[["sample", "condition"]]
    rng = np.random.default_rng(SEED + 9)
    keep = np.sort(np.concatenate([rng.choice(ix, min(len(ix), 1000), replace=False) for ix in o.groupby("sample").indices.values()]))
    meta = json.loads((BENCH / src / "meta.json").read_text())
    prepare(src + "_small", X[keep], genes, o.iloc[keep], meta["control"], meta["contrasts"])
