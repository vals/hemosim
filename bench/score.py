"""Score a simulated dataset against held-out real cells (B) of the blood benchmark.

  python score.py <benchmark> <method> [<sim_dir>]

`method` "real_A" scores the fit half itself (real-vs-real floor). Any other method is
read from <benchmark>/sim_<method> unless a directory is given. Everything is computed
against B; the simulator never saw B.
"""
import json
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.decomposition import TruncatedSVD
from sklearn.neighbors import NearestNeighbors

from paths import BENCH, RESULTS, SEED
import hemosim_io as io
import importlib
M = importlib.import_module("03_metrics")
import spectrum as SPEC

CONTRASTS = [("sepsis", "control"), ("sepsis_ART", "sepsis")]


def sub(n, k, rng):
    return np.sort(rng.choice(n, k, replace=False)) if n > k else np.arange(n)


def pseudobulk(X, obs, keys):
    g = obs.groupby(keys, observed=True).indices
    return {k: np.asarray(X[ix].sum(0)).ravel() for k, ix in g.items()}


def lfc_table(X, obs, types):
    """log2 fold change of pooled relative expression per cell type and contrast."""
    pb = pseudobulk(X, obs, ["cell_type", "condition"]); out = {}
    for t in types:
        for a, b in CONTRASTS:
            if (t, a) in pb and (t, b) in pb:
                ra = (pb[(t, a)] + 0.5) / (pb[(t, a)].sum() + 1); rb = (pb[(t, b)] + 0.5) / (pb[(t, b)].sum() + 1)
                out[(t, a, b)] = np.log2(ra / rb)
    return out


def mouse_sd(X, obs, types, min_cells=20):
    """Between-mouse sd of log2 pseudobulk expression within condition, per cell type and gene."""
    pb = pseudobulk(X, obs, ["cell_type", "condition", "sample"])
    n = obs.groupby(["cell_type", "condition", "sample"], observed=True).size()
    out = {}
    for t in types:
        ss, df = 0, 0
        for c in obs.condition.unique():
            rows = [np.log2((v + 0.5) / (v.sum() + 1) * 1e6) for (tt, cc, s), v in pb.items() if tt == t and cc == c and n[(tt, cc, s)] >= min_cells]
            if len(rows) > 1:
                R = np.vstack(rows); ss = ss + ((R - R.mean(0)) ** 2).sum(0); df += len(rows) - 1
        if df: out[t] = np.sqrt(ss / df)
    return out


def score(bench, method, sim_dir=None):
    global CONTRASTS
    meta = BENCH / bench / "meta.json"
    if meta.exists(): CONTRASTS = [tuple(c) for c in json.loads(meta.read_text())["contrasts"]]
    rng = np.random.default_rng(SEED)
    A, oA, genes = io.read_dir(BENCH / bench / "A"); B, oB, _ = io.read_dir(BENCH / bench / "B")
    if method == "real_A": S, oS = A, oA
    elif method == "real_A_resampled":      # cells of A drawn with replacement within each mouse
        ix = np.concatenate([rng.choice(v, len(v)) for v in oA.groupby("sample").indices.values()]); S, oS = A[ix], oA.iloc[ix]
    else: S, oS, _ = io.read_dir(sim_dir or BENCH / bench / f"sim_{method}")
    grp = ix if method == "real_A_resampled" else None   # copies of one cell must stay in one CV fold
    A, B, S = (x.astype(np.float64).tocsr() for x in (A, B, S))
    res = dict(benchmark=bench, method=method, n_cells=int(S.shape[0]), n_genes=int(S.shape[1]))
    gB, gS, gA = M.gene_stats(B), M.gene_stats(S), M.gene_stats(A)
    top = np.sort(np.argsort(-(gA[0] + gB[0]))[:2000])

    # ---- whole dataset
    iS, iB = sub(S.shape[0], 8000, rng), sub(B.shape[0], 8000, rng)
    res["auc_expression"] = M.classifier_auc(M.lognorm(S[iS], top), M.lognorm(B[iB], top), n_pcs=30, groups1=None if grp is None else grp[iS])
    cols = ["lib", "n_genes", "top20_frac", "mito_frac", "ribo_frac"]
    cS, cB = M.cell_stats(S[iS], genes), M.cell_stats(B[iB], genes)
    res["auc_cell_summaries"] = M.classifier_auc(cS[cols].values, cB[cols].values, groups1=None if grp is None else grp[iS])
    res["rmse_zero_frac"] = M.rmse(gS[2], gB[2]); res["rmse_log2_var"] = M.rmse(np.log2(gS[1] + .01), np.log2(gB[1] + .01))
    res["rmse_log2_mean"] = M.rmse(np.log2(gS[0] + .01), np.log2(gB[0] + .01))
    res["median_genes_per_cell"] = float(cS.n_genes.median()); res["median_genes_per_cell_heldout"] = float(cB.n_genes.median())
    iA = sub(A.shape[0], 8000, rng)
    svd = TruncatedSVD(30, random_state=SEED).fit(M.lognorm(A[iA], top))
    nnA = NearestNeighbors(n_neighbors=1).fit(svd.transform(M.lognorm(A[iA], top)))
    dS = nnA.kneighbors(svd.transform(M.lognorm(S[iS], top)))[0].ravel(); dB = nnA.kneighbors(svd.transform(M.lognorm(B[iB], top)))[0].ravel()
    res["nn_distance_ratio"] = float(np.median(dS) / np.median(dB)) if method != "real_A" else float("nan")
    fr = lambda o: (o.groupby(["sample", "cell_type"]).size() / o.groupby("sample").size()).unstack(fill_value=0)
    fS, fB = fr(oS), fr(oB); fS = fS.reindex(index=fB.index, columns=fB.columns, fill_value=0)
    res["composition_mean_abs_diff"] = float(np.abs(fS.values - fB.values).mean())

    # ---- within cell type
    types = [t for t, n in oB.cell_type.value_counts().items() if n >= 300 and (oS.cell_type == t).sum() >= 300]
    per = []
    for t in types:
        ms = np.where((oS.cell_type == t).values)[0]; ms = ms[sub(len(ms), 4000, rng)]
        s, b, a = S[ms], B[(oB.cell_type == t).values], A[(oA.cell_type == t).values]
        b = b[sub(b.shape[0], 4000, rng)]; gt = None if grp is None else grp[ms]
        gs, gb, ga = M.gene_stats(s), M.gene_stats(b), M.gene_stats(a)
        tp = np.sort(np.argsort(-(ga[0] + gb[0]))[:2000]); tc = np.sort(np.argsort(-(ga[0] + gb[0]))[:1000])
        cs, cb = M.corr_structure(s, tc), M.corr_structure(b, tc)
        _, es, eb = SPEC.spectra_pair(s, b, tc, np.random.default_rng(SEED + 7))   # own rng keeps other subsamples unchanged; see spectrum.py
        per.append(dict(cell_type=t, n=int(s.shape[0]), auc_expression=M.classifier_auc(M.lognorm(s, tp), M.lognorm(b, tp), n_pcs=30, groups1=gt),
                        auc_cell_summaries=M.classifier_auc(M.cell_stats(s, genes)[cols].values, M.cell_stats(b, genes)[cols].values, groups1=gt),
                        corr_shared=float(np.corrcoef(cs[0], cb[0])[0, 1]), eig1=float(cs[1][0]), eig1_heldout=float(cb[1][0]),
                        spectrum_rmse=SPEC.spectrum_rmse(es, eb),
                        rmse_zero_frac=M.rmse(gs[2], gb[2]), rmse_log2_var=M.rmse(np.log2(gs[1] + .01), np.log2(gb[1] + .01))))
    per = pd.DataFrame(per); res["per_type"] = per.to_dict("records")
    for c in ["auc_expression", "auc_cell_summaries", "corr_shared", "rmse_zero_frac", "rmse_log2_var"]:
        res[f"within_type_{c}"] = float(per[c].mean())
    res["within_type_eig1_ratio"] = float((per.eig1 / per.eig1_heldout).mean())
    res["within_type_spectrum_rmse"] = float(per.spectrum_rmse.mean())

    # ---- treatment effects and between-mouse variation
    lS, lB = lfc_table(S, oS, types), lfc_table(B, oB, types)
    de = []
    for key in lB:
        if key not in lS: continue
        t, a, b = key
        mB = np.asarray(B[(oB.cell_type == t).values].mean(0)).ravel(); ok = mB >= 0.05
        strong = ok & (np.abs(lB[key]) >= 1)
        de.append(dict(cell_type=t, contrast=f"{a}_vs_{b}", n_genes=int(ok.sum()), lfc_corr=float(np.corrcoef(lS[key][ok], lB[key][ok])[0, 1]),
                       lfc_rmse=M.rmse(lS[key][ok], lB[key][ok]), lfc_slope=float(np.polyfit(lB[key][ok], lS[key][ok], 1)[0]),
                       strong_genes=int(strong.sum()), strong_sign_agree=float(np.mean(np.sign(lS[key][strong]) == np.sign(lB[key][strong]))) if strong.sum() else float("nan")))
    de = pd.DataFrame(de); res["de"] = de.to_dict("records")
    res["de_lfc_corr"] = float(de.lfc_corr.mean()); res["de_lfc_rmse"] = float(de.lfc_rmse.mean()); res["de_lfc_slope"] = float(de.lfc_slope.mean())
    sS, sB = mouse_sd(S, oS, types), mouse_sd(B, oB, types)
    ratios = []
    for t in sB:
        if t in sS:
            mB = np.asarray(B[(oB.cell_type == t).values].mean(0)).ravel(); ok = mB >= 0.2
            ratios.append(float(np.median(sS[t][ok] / np.maximum(sB[t][ok], 1e-9))))
    res["between_mouse_sd_ratio"] = float(np.mean(ratios)) if ratios else float("nan")
    (RESULTS / f"{bench}__{method}.json").write_text(json.dumps(res, indent=1))
    keys = ["auc_expression", "auc_cell_summaries", "within_type_auc_expression", "within_type_corr_shared", "within_type_eig1_ratio",
            "within_type_spectrum_rmse", "rmse_zero_frac", "rmse_log2_var", "de_lfc_corr", "de_lfc_rmse", "de_lfc_slope", "between_mouse_sd_ratio", "composition_mean_abs_diff", "nn_distance_ratio"]
    print(f"== {bench} / {method}: " + "  ".join(f"{k}={res[k]:.3f}" for k in keys))
    return res


if __name__ == "__main__":
    score(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
