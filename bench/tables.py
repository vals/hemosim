"""Markdown tables for Benchmark.md, straight from the result files (so no number is copied by hand)."""
import json
import numpy as np, pandas as pd
from paths import RESULTS

SIMS = {"hemosim": "**hemosim**", "scdesign2": "scDesign2", "zinbwave": "ZINB-WaVE", "scdesign3": "scDesign3", "sparsim_repaired": "SPARSim, repaired", "spsimseq": "SPsimSeq",
        "muscat": "muscat", "sparsim": "SPARSim, as shipped", "splat": "Splat", "symsim": "SymSim", "scmultisim": "scMultiSim", "sergio": "SERGIO"}
REFS = {"real_A": "real vs real", "real_A_resampled": "resampled real cells", "scvi_default": "scVI (not a simulator)", "resampler": "thinning resampler (not a simulator)"}
BENCH = {"human_h5n1": "human H5N1", "human_flu_abx": "human flu", "human_sle": "human SLE", "human_timecourse": "human time course", "blood_compact": "mouse compact",
         "blood_mid": "mouse mid", "blood_full": "mouse full", "human_h5n1_1k": "human H5N1, 1k genes", "human_h5n1_2k": "human H5N1, 2k genes", "blood_compact_1k": "mouse compact, 1k genes",
         "human_sle_small": "human SLE, subsample", "human_timecourse_small": "human time course, subsample", "blood_small": "mouse, subsample"}


def load(b, m):
    f = RESULTS / f"{b}__{m}.json"
    return json.loads(f.read_text()) if f.exists() else None


def pair(r): return "not run" if r is None else f"{r['auc_expression']:.3f} / {r['within_type_auc_expression']:.3f}"


def main_table():
    print("| Benchmark | hemosim | Best other simulator | Other simulators scored | scVI (reference) | Thinning resampler (reference) | Resampled real cells |\n| --- | --- | --- | --- | --- | --- | --- |")
    for b, name in BENCH.items():
        h = load(b, "hemosim")
        if h is None: continue
        others = {m: load(b, m) for m in SIMS if m != "hemosim"}; others = {m: r for m, r in others.items() if r is not None}
        best = min(others, key=lambda m: others[m]["auc_expression"] + others[m]["within_type_auc_expression"]) if others else None
        print(f"| {name} | **{pair(h)}** | {SIMS[best] + ' ' + pair(others[best]) if best else 'none run'} | {len(others)} | {pair(load(b, 'scvi_default'))} | {pair(load(b, 'resampler'))} | {pair(load(b, 'real_A_resampled'))} |")


def every_method(b):
    cols = [("auc_expression", "AUC, all cells"), ("within_type_auc_expression", "AUC, within cell type"), ("within_type_corr_shared", "Shared correlation"),
            ("within_type_spectrum_rmse", "Spectrum RMSE"), ("rmse_zero_frac", "Zero-fraction RMSE"), ("de_lfc_corr", "Treatment effect correlation"), ("nn_distance_ratio", "Nearest-neighbour distance ratio")]
    rows = []
    for m, name in {**{k: REFS[k] for k in ("real_A", "real_A_resampled")}, **SIMS, **{k: REFS[k] for k in ("scvi_default", "resampler")}}.items():
        r = load(b, m)
        if r is not None: rows.append((m, name, r))
    sims = sorted([x for x in rows if x[0] in SIMS], key=lambda x: x[2]["auc_expression"] + x[2]["within_type_auc_expression"])
    rows = [x for x in rows if x[0] in ("real_A", "real_A_resampled")] + sims + [x for x in rows if x[0] in ("scvi_default", "resampler")]
    print(f"\n{BENCH[b]}:\n\n| Method | " + " | ".join(c[1] for c in cols) + " |\n| --- |" + " --- |" * len(cols))
    for m, name, r in rows:
        f = lambda k: "n/a" if r.get(k) is None or (isinstance(r.get(k), float) and np.isnan(r.get(k))) else (f"{r[k]:.2f}" if k == "nn_distance_ratio" else f"{r[k]:.3f}")
        print(f"| {name} | " + " | ".join(f(c[0]) for c in cols) + " |")


def per_type():
    """Cell types where hemosim's within-type classifier AUC is lower (better) than each other method's."""
    rows = []
    for b in BENCH:
        h = load(b, "hemosim")
        if h is None: continue
        ht = {r["cell_type"]: r["auc_expression"] for r in h["per_type"] if r.get("auc_expression") is not None}
        for m in list(SIMS)[1:] + ["scvi_default"]:
            o = load(b, m)
            if o is None: continue
            ot = {r["cell_type"]: r["auc_expression"] for r in o["per_type"] if r.get("auc_expression") is not None}
            common = [t for t in ht if t in ot]
            rows.append(dict(benchmark=BENCH[b], method=m, types=len(common), hemosim_better=int(sum(ht[t] < ot[t] for t in common))))
    d = pd.DataFrame(rows); d.to_csv(RESULTS / "per_type_hemosim_vs_others.csv", index=False)
    s = d.groupby("method")[["types", "hemosim_better"]].sum()
    print("\nCell types (summed over benchmarks) in which hemosim has the lower within-type AUC:")
    for m, r in s.iterrows(): print(f"- {SIMS.get(m, REFS.get(m, m))}: {r.hemosim_better} of {r.types}")
    print(d[d.method == "scvi_default"].to_string(index=False))


def seeds():
    """Seed-to-seed spread on human H5N1 (simulation and fit seeds for hemosim, training seeds for scVI)."""
    import re as _re
    rows = []
    for f in sorted(RESULTS.glob("human_h5n1*__*.json")):
        r = json.loads(f.read_text()); m = r["method"]; base = _re.sub(r"_s\d+$", "", m)
        if base in ("hemosim", "scvi_default") and m != base: rows.append((r["benchmark"], base, r["auc_expression"], r["within_type_auc_expression"]))
    d = pd.DataFrame(rows, columns=["benchmark", "method", "all", "within"])
    print("\n| Benchmark | Measure | hemosim | scVI (reference) |\n| --- | --- | --- | --- |")
    for b in ["human_h5n1", "human_h5n1_1k"]:
        for k, lab in [("all", "AUC, all cells"), ("within", "AUC, within cell type")]:
            c = lambda m: (lambda x: f"{x.mean():.3f} ({x.min():.3f}–{x.max():.3f}), {len(x)} seeds" if len(x) else "not run")(d[(d.benchmark == b) & (d.method == m)][k])
            print(f"| {BENCH[b]} | {lab} | {c('hemosim')} | {c('scvi_default')} |")


def oversampling():
    f = RESULTS / "oversampling_grouped_folds.csv"
    if not f.exists(): return
    d = pd.read_csv(f); g = d.groupby(["cells_per_fit_cell", "folds", "method"]).auc_within_type.agg(["min", "max"])
    print("\n| Simulated cells per fit cell | hemosim | scVI (reference) | hemosim, siblings kept together | scVI, siblings kept together |\n| --- | --- | --- | --- | --- |")
    c = lambda k, fo, m: f"{g.loc[(k, fo, m), 'min']:.2f}–{g.loc[(k, fo, m), 'max']:.2f}" if (k, fo, m) in g.index else "n/a"
    for k in [1, 2, 4]: print(f"| {k} | {c(k, 'ungrouped', 'hemosim')} | {c(k, 'ungrouped', 'scVI')} | {c(k, 'grouped', 'hemosim')} | {c(k, 'grouped', 'scVI')} |")
    f = RESULTS / "oversampling_subset.csv"
    if f.exists(): print(pd.read_csv(f).round(3).to_string(index=False))


def experiment():
    for b in ["human_timecourse", "human_sle", "human_flu_abx", "human_h5n1", "blood_compact"]:
        f = RESULTS / f"experiment_check__{b}.json"
        if not f.exists(): continue
        r = json.loads(f.read_text()); t = pd.DataFrame(r["truth_recovery"]); a = pd.DataFrame(r["treated_arm_realism"])
        print(f"\n{BENCH[b]} ({r['contrast']}, {r['donors_per_arm']} donors per arm): planted effects corr {t['corr'].min():.3f}–{t['corr'].max():.3f}, slope {t.slope.min():.2f}–{t.slope.max():.2f}, "
              f"rmse {t.rmse_planted.min():.2f}–{t.rmse_planted.max():.2f}, null sd {t.null_sd.min():.2f}–{t.null_sd.max():.2f}, {len(t)} cell types")
        print(a.groupby("candidate", sort=False).auc.mean().round(3).to_string())


def effects():
    """Treatment effects of the replicate design against held-out cells (bench/de_effects.py), mean over contrasts and cell types."""
    names = {**SIMS, **REFS, "real_fit": "real fit cells", "real fit cells": "real fit cells"}
    cols = [("lfc_corr", "Fold-change correlation"), ("top_recall", "Top-100 recall"), ("t_corr", "DE statistic correlation"), ("sig_ratio", "Significant genes, ratio to held-out"),
            ("transfer_auc", "Classifier transfer AUC"), ("auc_treat", "AUC, treated cells")]
    for b in ["human_flu_abx", "human_h5n1", "human_sle", "human_timecourse", "blood_compact"]:
        f = RESULTS / f"de_effects__{b}.csv"
        if not f.exists(): continue
        d = pd.read_csv(f); g = d.groupby("method")[[c[0] for c in cols]].mean()
        order = [m for m in g.index if m not in SIMS and m not in ("scvi_default", "resampler")] + sorted([m for m in g.index if m in SIMS], key=lambda m: g.loc[m, "auc_treat"]) + [m for m in ("scvi_default", "resampler") if m in g.index]
        print(f"\n{BENCH[b]} ({d.contrast.nunique()} contrasts, {d.cell_type.nunique()} cell types):\n\n| Method | " + " | ".join(c[1] for c in cols) + " |\n| --- |" + " --- |" * len(cols))
        for m in order: print(f"| {names.get(m, m)} | " + " | ".join(f"{g.loc[m, c[0]]:.2f}" for c in cols) + " |")


def speed():
    f = RESULTS / "speed.tsv"
    if f.exists(): print("\n" + f.read_text())


if __name__ == "__main__":
    main_table()
    for b in ["blood_compact", "human_flu_abx", "human_h5n1", "blood_compact_1k", "human_h5n1_1k", "human_h5n1_2k"]: every_method(b)
    per_type(); seeds(); oversampling(); experiment(); effects(); speed()
