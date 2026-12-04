"""Where do significant genes come from? Welch t on log-CPM pseudobulks (as de_effects.py), genes binned by pseudobulk count.
usage: sig_by_count.py <benchmark> <treatment> <control> [method ...]"""
import sys
import numpy as np, pandas as pd
from scipy import stats
from paths import BENCH
import hemosim_io as io
b, trt, ctl = sys.argv[1:4]; methods = sys.argv[4:]
def load(d):
    X, o, _ = io.read_dir(d); return X.tocsr(), o.reset_index(drop=True)
def reps(X, o, t, c):
    out, raw = [], []
    m = ((o.cell_type == t) & (o.condition == c)).values
    for s, ix in o[m].groupby("sample").indices.items():
        rows = np.where(m)[0][ix]
        if len(rows) >= 20: v = np.asarray(X[rows].sum(0)).ravel(); out.append(np.log2((v + 0.5) / (v.sum() + 1) * 1e6)); raw.append(v)
    return np.array(out), np.array(raw)
XB, oB = load(BENCH / b / "B"); types = [t for t, n in oB.cell_type.value_counts().items() if n >= 300]
sets = {"held-out": (XB, oB), "real fit half": load(BENCH / b / "A")}
for m in methods: sets[m] = load(BENCH / b / f"sim_{m}")
edges = [0, 1, 5, 20, 100, 1000, 1e12]; labs = ["<1", "1-5", "5-20", "20-100", "100-1000", "1000+"]
rows = []
for t in types:
    ra, wa = reps(XB, oB, t, trt); rb, wb = reps(XB, oB, t, ctl)
    if len(ra) < 2 or len(rb) < 2: continue
    cnt = np.concatenate([wa, wb]).mean(0); bins = np.digitize(cnt, edges) - 1
    for name, (X, o) in sets.items():
        sa, _ = reps(X, o, t, trt); sb, _ = reps(X, o, t, ctl)
        if len(sa) < 2 or len(sb) < 2: continue
        tt = np.nan_to_num(stats.ttest_ind(sa, sb, axis=0, equal_var=False).statistic)
        num = np.abs(sa.mean(0) - sb.mean(0)); den = np.sqrt(sa.var(0, ddof=1) / len(sa) + sb.var(0, ddof=1) / len(sb))
        for k, lab in enumerate(labs):
            m = bins == k
            rows.append(dict(method=name, cell_type=t, counts=lab, genes=int(m.sum()), sig=int((np.abs(tt[m]) > 4).sum()), num=float(np.median(num[m])) if m.any() else np.nan, den=float(np.median(den[m])) if m.any() else np.nan))
d = pd.DataFrame(rows); pd.set_option("display.width", 250)
print(b, trt, "vs", ctl, "| genes per bin:", d[d.method == "held-out"].groupby("counts").genes.sum().reindex(labs).to_dict())
print("significant genes (|t| > 4), summed over cell types"); print(d.groupby(["method", "counts"]).sig.sum().unstack()[labs].assign(total=lambda x: x.sum(1)).to_string())
print("median |difference of means| (log2)"); print(d.groupby(["method", "counts"]).num.mean().unstack()[labs].round(3).to_string())
print("median standard error (log2)"); print(d.groupby(["method", "counts"]).den.mean().unstack()[labs].round(3).to_string())
