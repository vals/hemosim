"""Gene-gene correlation spectrum metric for the hemosim benchmark.

  python spectrum.py [<benchmark> ...]          # add the metric to existing result JSONs
  python spectrum.py --figure <benchmark> [<cell_type>]

Per cell type (>= 300 cells in both sets), simulated and held-out cells are subsampled to the
SAME number of cells (at most 4,000), since the noise part of a correlation spectrum depends on
the cell count. For each, take the eigenvalues of the gene-gene correlation matrix of analytic
Pearson residuals of the 1,000 most expressed genes (03_metrics.corr_structure, as in the SPARSim
spectra of Results.md). Score = RMSE over the top K = 50 ranks of log2(simulated / held-out).
0 is a perfect match; it penalises a spectrum that is too flat (no gene-gene structure, as in
SPARSim) and one that is too peaked equally. `within_type_spectrum_rmse` is the mean over cell types.

Spectra are written to results/spectra/<benchmark>__<method>.csv for figures.
"""
import importlib
import json
import sys

import numpy as np
import pandas as pd

from paths import BENCH, RESULTS, SEED, ROOT
import hemosim_io as io
M = importlib.import_module("03_metrics")

K = 50
MAX_CELLS = 4000
MIN_CELLS = 300
SPECTRA = RESULTS / "spectra"


def spectra_pair(s, b, idx, rng):
    """Top-K correlation eigenvalues of s and b after subsampling both to the same cell count."""
    n = min(s.shape[0], b.shape[0], MAX_CELLS)
    s = s[np.sort(rng.choice(s.shape[0], n, replace=False))]
    b = b[np.sort(rng.choice(b.shape[0], n, replace=False))]
    es, eb = M.corr_structure(s, idx)[1][:K], M.corr_structure(b, idx)[1][:K]
    return n, es, eb


def spectrum_rmse(es, eb):
    k = min(len(es), len(eb))
    return float(np.sqrt(np.mean(np.log2(np.maximum(es[:k], 1e-3) / np.maximum(eb[:k], 1e-3)) ** 2)))


def load(bench):
    A, oA, genes = io.read_dir(BENCH / bench / "A"); B, oB, _ = io.read_dir(BENCH / bench / "B")
    return A.astype(np.float64).tocsr(), oA, B.astype(np.float64).tocsr(), oB


def simulated(bench, method, A, oA):
    if method == "real_A": return A, oA
    if method == "real_A_resampled":   # same draw as score.py: first use of a fresh SEED rng
        rng = np.random.default_rng(SEED)
        ix = np.concatenate([rng.choice(v, len(v)) for v in oA.groupby("sample").indices.values()])
        return A[ix], oA.iloc[ix]
    d = BENCH / bench / f"sim_{method}"
    if not d.exists(): return None
    S, oS, _ = io.read_dir(d)
    return S.astype(np.float64).tocsr(), oS


def score_one(bench, method, A, oA, B, oB):
    sim = simulated(bench, method, A, oA)
    if sim is None: return None
    S, oS = sim
    types = [t for t, n in oB.cell_type.value_counts().items() if n >= MIN_CELLS and (oS.cell_type == t).sum() >= MIN_CELLS]
    per, rows = {}, []
    for t in types:
        s, b, a = S[(oS.cell_type == t).values], B[(oB.cell_type == t).values], A[(oA.cell_type == t).values]
        tot = np.asarray(a.mean(0)).ravel() + np.asarray(b.mean(0)).ravel()
        tc = np.sort(np.argsort(-tot)[:1000])          # same gene choice as score.py
        n, es, eb = spectra_pair(s, b, tc, np.random.default_rng(SEED + 7))
        per[t] = spectrum_rmse(es, eb)
        rows.append(pd.DataFrame(dict(cell_type=t, n=n, rank=np.arange(1, len(es) + 1), simulated=es, heldout=eb[:len(es)])))
    if rows:
        SPECTRA.mkdir(exist_ok=True)
        pd.concat(rows).to_csv(SPECTRA / f"{bench}__{method}.csv", index=False)
    return per


def update_json(f, cache):
    r = json.loads(f.read_text()); bench, method = r["benchmark"], r["method"]
    if not (BENCH / bench / "B").exists(): print(f"skip {f.name}: no data for {bench}"); return
    if bench not in cache: cache.clear(); cache[bench] = load(bench)
    per = score_one(bench, method, *cache[bench])
    if per is None: print(f"skip {f.name}: no sim_{method} directory"); return
    for row in r.get("per_type", []):
        if row["cell_type"] in per: row["spectrum_rmse"] = per[row["cell_type"]]
    r["within_type_spectrum_rmse"] = float(np.mean(list(per.values()))) if per else float("nan")
    f.write_text(json.dumps(r, indent=1))
    print(f"{bench:>24} / {method:<22} spectrum_rmse={r['within_type_spectrum_rmse']:.3f}  ({len(per)} cell types)", flush=True)


def figure(bench, cell_type=None):
    from plotnine import aes, geom_line, ggplot, labs, scale_color_manual, scale_size_manual, scale_y_log10, theme
    from theme_nxn import theme_nxn, get_nxn_palette
    from report import NAMES
    pal = get_nxn_palette()
    HELDOUT, OTHER = "held-out real cells", "other simulators"
    hi = {"SPARSim, as shipped": pal[1], "SPARSim, repaired": pal[5], "hemosim": pal[2], "scDesign2": pal[4]}   # scVI and the resampler are not simulators: left out
    rows, have_heldout = [], False
    for f in sorted(SPECTRA.glob(f"{bench}__*.csv")):
        method = f.stem.split("__", 1)[1]
        if method not in NAMES or method in ("real_A_resampled", "resampler", "scvi_default"): continue
        d = pd.read_csv(f)
        if cell_type is None: cell_type = d.cell_type.iloc[0]
        d = d[d.cell_type == cell_type]
        if not len(d): continue
        if not have_heldout:
            have_heldout = True
            rows.append(pd.DataFrame(dict(rank=d["rank"], eigenvalue=d.heldout, source=HELDOUT, method="heldout")))
        name = NAMES[method]
        rows.append(pd.DataFrame(dict(rank=d["rank"], eigenvalue=d.simulated, source=name if name in hi else OTHER, method=method)))
    e = pd.concat(rows)
    levels = [s for s in [HELDOUT, *hi, OTHER] if s in set(e.source)]
    e["source"] = pd.Categorical(e.source, levels, ordered=True)
    # grey lines first, highlighted ones on top, held-out last
    e["layer"] = e.source.map(lambda s: 0 if s == OTHER else (2 if s == HELDOUT else 1)).astype(int)
    e = e.sort_values(["layer", "method", "rank"])
    colors = {HELDOUT: "black", OTHER: "#C8C8C8", **hi}
    sizes = {HELDOUT: 1.6, OTHER: 0.5, **{k: 1.0 for k in hi}}
    p = (ggplot(e, aes("rank", "eigenvalue", color="source", size="source", group="method")) + geom_line() + scale_y_log10()
         + scale_color_manual(values={k: colors[k] for k in levels}) + scale_size_manual(values={k: sizes[k] for k in levels})
         + labs(x="Component rank", y="Eigenvalue of gene-gene correlation matrix\n(1,000 most expressed genes)", color="", size="",
                title=f"{bench}, {cell_type}") + theme_nxn() + theme(figure_size=(8, 5.5)))
    out = RESULTS / f"spectra_{bench}.png"; p.save(out, width=8, height=5.5, dpi=200, verbose=False); print("wrote", out)

if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--figure":
        figure(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None); sys.exit()
    benches = sys.argv[1:]
    files = sorted(f for f in list(RESULTS.glob("blood_*__*.json")) + list(RESULTS.glob("human_*__*.json"))
                   if not benches or f.name.split("__")[0] in benches)
    cache = {}
    for f in files: update_json(f, cache)
