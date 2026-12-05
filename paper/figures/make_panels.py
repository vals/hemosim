"""Figure panels for the Brief Communication draft.

Every number is read from the project's result files; nothing is recomputed from counts.
Run with the project environment:
    ~/sparsim-data/.venv/bin/python manuscript/figures/make_panels.py
Panels are written as vector PDFs (fonts embedded) to manuscript/figures/panels/ and
assembled into Fig. 1 and Fig. 2 by manuscript/fig1.typ and fig2.typ.

Nature Methods figure rules followed: max width 180 mm, sans-serif (Helvetica) text 5-7 pt,
axis lines and ticks, units in parentheses, no gridlines, colour-blind-safe palette with
redundant shape coding.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from plotnine import *
from theme_nxn import theme_nxn, get_nxn_palette

ROOT = Path(__file__).resolve().parents[2]
HR = ROOT / "hemosim" / "results" if (ROOT / "hemosim").is_dir() else ROOT / "results"  # project folder or hemosim repo
OUT = Path(__file__).resolve().parent / "panels"
OUT.mkdir(exist_ok=True)

MM = 1 / 25.4
PAL = get_nxn_palette()  # charcoal, coral, teal, taupe, sage, peach, dark teal
CHARCOAL, CORAL, TEAL, TAUPE, SAGE = PAL[0], PAL[1], PAL[2], PAL[3], PAL[4]

# One colour per kind of method, used in every panel of both figures.
CLASS_COLOURS = {
    "hemosim": CORAL,
    "Copula or latent factors": TEAL,
    "Genes independent in a label": TAUPE,
    "Mechanistic, not fitted": CHARCOAL,
    "Not a simulator": SAGE,
}
CLASS_SHAPES = {
    "hemosim": "o",
    "Copula or latent factors": "s",
    "Genes independent in a label": "D",
    "Mechanistic, not fitted": "^",
    "Not a simulator": "v",
}
METHOD = {  # key in result files -> (label, class)
    "hemosim": ("hemosim", "hemosim"),
    "scdesign2": ("scDesign2", "Copula or latent factors"),
    "scdesign3": ("scDesign3", "Copula or latent factors"),
    "zinbwave": ("ZINB-WaVE", "Copula or latent factors"),
    "spsimseq": ("SPsimSeq", "Copula or latent factors"),
    "sparsim_repaired": ("SPARSim, repaired", "Genes independent in a label"),
    "sparsim": ("SPARSim, as shipped", "Genes independent in a label"),
    "splat": ("Splat", "Genes independent in a label"),
    "muscat": ("muscat", "Genes independent in a label"),
    "symsim": ("SymSim", "Mechanistic, not fitted"),
    "scmultisim": ("scMultiSim", "Mechanistic, not fitted"),
    "sergio": ("SERGIO", "Mechanistic, not fitted"),
    "scvi_default": ("scVI", "Not a simulator"),
    "resampler": ("Thinning resampler", "Not a simulator"),
}
SIMULATORS = [k for k, (_, c) in METHOD.items() if c != "Not a simulator"]
BENCH_LABEL = {
    "blood_compact": "Mouse sepsis",
    "blood_compact_1k": "Mouse sepsis, 1k genes",
    "blood_mid": "Mouse sepsis, 45k cells",
    "blood_full": "Mouse sepsis, all genes",
    "human_sle": "Human SLE",
    "human_timecourse": "Human vaccine time course",
    "human_flu_abx": "Human flu vaccine*",
    "human_h5n1": "Human H5N1 vaccine*",
    "human_h5n1_1k": "Human H5N1, 1k genes*",
    "human_h5n1_2k": "Human H5N1, 2k genes*",
}


def theme_pub(**kw):
    """theme_nxn sized for print: 6 pt text, 5.5 pt tick labels, thin lines, no grid."""
    return (
        theme_nxn(base_size=6, base_family="Helvetica")
        + theme(**{**dict(
            panel_grid_major=element_blank(),
            panel_grid_minor=element_blank(),
            axis_line=element_line(color=CHARCOAL, size=0.4),
            axis_ticks=element_line(color=CHARCOAL, size=0.4),
            axis_ticks_length=2,
            axis_text=element_text(size=5.5, color=CHARCOAL),
            axis_title=element_text(size=6, color=CHARCOAL),
            legend_text=element_text(size=5.5),
            legend_title=element_blank(),
            legend_key_size=6,
            legend_margin=0,
            strip_text=element_text(size=6, color=CHARCOAL, ha="left"),
            plot_margin=0.01,
        ), **kw})
    )


def save(p, name, w_mm, h_mm):
    p.save(OUT / f"{name}.pdf", width=w_mm * MM, height=h_mm * MM, units="in", verbose=False)
    p.save(OUT / f"{name}.png", width=w_mm * MM, height=h_mm * MM, units="in", dpi=450, verbose=False)


def label_class(df, col="method"):
    df = df[df[col].isin(METHOD)].copy()
    df["label"] = df[col].map(lambda m: METHOD[m][0])
    df["kind"] = pd.Categorical(df[col].map(lambda m: METHOD[m][1]), categories=list(CLASS_COLOURS))
    return df


scores = pd.read_csv(HR / "benchmark_scores.csv")
ranks = pd.read_csv(HR / "paper_metrics_ranks.csv")
B3 = ["blood_compact", "human_flu_abx", "human_h5n1"]
B3_LABEL = {"blood_compact": "Mouse sepsis", "human_flu_abx": "Human flu vaccine",
            "human_h5n1": "Human H5N1 vaccine"}
PAPERS = ["Splatter 2017", "SPARSim 2020", "muscat 2020 (countsimQC)", "ZINB-WaVE 2018", "SPsimSeq 2020",
          "scDesign2 2021", "scDesign3 2024", "SimBench 2021", "Crowell 2023"]
PAPER_SHORT = {"Splatter 2017": "Splatter", "SPARSim 2020": "SPARSim", "muscat 2020 (countsimQC)": "muscat",
               "ZINB-WaVE 2018": "ZINB-WaVE", "SPsimSeq 2020": "SPsimSeq", "scDesign2 2021": "scDesign2",
               "scDesign3 2024": "scDesign3", "SimBench 2021": "SimBench", "Crowell 2023": "Crowell"}
OWN = {"Splatter 2017": ["splat"], "SPARSim 2020": ["sparsim", "sparsim_repaired"],
       "muscat 2020 (countsimQC)": ["muscat"], "SPsimSeq 2020": ["spsimseq"], "scDesign2 2021": ["scdesign2"]}
PT = 1  # points per mm-ish; marker sizes below are plotnine sizes

# ================================================================= Fig. 1a
# SPARSim's shipped variability (edgeR tagwise dispersion) against a moment estimate, median
# over each group's 50 most expressed genes. results/variability_blowup.csv.
v = pd.read_csv(ROOT / "results" / "variability_blowup.csv")
GROUP = {
    "pbmc_B_one_sample": "Mouse B cells (1)", "pbmc_B_pooled": "Mouse B cells (12)",
    "pbmc_mono_pooled": "Mouse monocytes (12)", "heart_cells_endo_one_donor": "Heart endothelial cells (1)",
    "heart_cells_endo_pooled": "Heart endothelial cells (2)", "heart_nuclei_endo_pooled": "Heart endothelial nuclei (6)",
    "heart_nuclei_fib_one_donor": "Heart fibroblast nuclei (1)",
    "heart_nuclei_vcm_one_donor": "Heart cardiomyocyte nuclei (1)",
    "heart_nuclei_vcm_pooled": "Heart cardiomyocyte nuclei (6)",
}
v["group"] = v.group.map(GROUP)
v["ratio"] = v.top50_shipped / v.top50_moment
v["group"] = pd.Categorical(v.group, categories=v.sort_values("ratio").group)
vl = v.melt(id_vars=["group", "ratio"], value_vars=["top50_shipped", "top50_moment"],
            var_name="estimate", value_name="phi")
vl["estimate"] = vl.estimate.map({"top50_shipped": "As shipped", "top50_moment": "Repaired"})
p = (
    ggplot(vl, aes("phi", "group"))
    + geom_segment(v, aes(x="top50_moment", xend="top50_shipped", y="group", yend="group"),
                   color=TAUPE, size=0.35)
    + geom_point(aes(fill="estimate", shape="estimate"), size=1.9, stroke=0.2, color="white")
    + scale_fill_manual(values={"As shipped": CHARCOAL, "Repaired": TAUPE})
    + scale_shape_manual(values={"As shipped": "D", "Repaired": "o"})
    + scale_x_log10(limits=(0.01, 20000), breaks=[0.01, 1, 100, 10000],
                    labels=["10⁻²", "1", "10²", "10⁴"])
    + labs(x="Variability, top 50 genes (median)", y="")
    + theme_pub(legend_position=(0.99, 0.02), legend_justification=(1, 0),
                legend_background=element_rect(fill="white", alpha=0.8, color=None))
)
save(p, "suppfig1a_sparsim_variability", 88, 52)

# ================================================================= Fig. 1b
# SPARSim on the nine single-condition groups: per-gene zero-fraction error and classifier AUC
# against held-out cells, shipped and repaired, and resampled real cells. results/summary.csv.
sm = pd.read_csv(ROOT / "results" / "summary.csv")
sm = sm[(sm.variant == "single") & sm.source.isin(["S", "S_mom", "A_boot"])].copy()
SRC = {"S": "SPARSim, as shipped", "S_mom": "SPARSim, repaired", "A_boot": "Resampled real cells"}
sm["who"] = pd.Categorical(sm.source.map(SRC), categories=list(SRC.values()))
p = (
    ggplot(sm, aes("rmse_zero_frac", "auc_expression"))
    + geom_hline(yintercept=0.5, color=CHARCOAL, linetype="dashed", size=0.3)
    + geom_point(aes(fill="who", shape="who"), size=1.9, stroke=0.2, color="white")
    + scale_fill_manual(values={"SPARSim, as shipped": CHARCOAL, "SPARSim, repaired": TAUPE,
                                "Resampled real cells": SAGE})
    + scale_shape_manual(values={"SPARSim, as shipped": "D", "SPARSim, repaired": "o",
                                 "Resampled real cells": "^"})
    + scale_y_continuous(limits=(0.4, 1.0), breaks=[0.5, 0.75, 1.0])
    + scale_x_continuous(breaks=[0, 0.05, 0.1])
    + labs(x="Zero-fraction error per gene (RMSE)", y="Classifier AUC")
    + guides(fill=guide_legend(ncol=1), shape=guide_legend(ncol=1))
    + theme_pub(legend_position=(0.98, 0.25), legend_justification=(1, 0))
)
save(p, "suppfig1b_sparsim_marginals_vs_auc", 80, 52)

# ================================================================= Fig. 1a
# Marginal errors of every method on the three 4,000-gene benchmarks, as a multiple of the error of
# resampled real cells (real_A_resampled), against held-out cells. benchmark_scores.csv.
B3_SHORT = {"blood_compact": "Mouse", "human_flu_abx": "Flu", "human_h5n1": "H5N1"}
ref = scores[(scores.method == "real_A_resampled") & scores.benchmark.isin(B3)].set_index("benchmark")
mg = label_class(scores[scores.benchmark.isin(B3)])
for c in ["rmse_zero_frac", "rmse_log2_var"]:
    mg[c + "_x"] = mg[c] / mg.benchmark.map(ref[c])
mg_order = mg.groupby("label").within_type_auc_expression.mean().sort_values(ascending=False).index.tolist()
mgl = mg.melt(id_vars=["label", "kind", "benchmark"], value_vars=["rmse_zero_frac_x", "rmse_log2_var_x"],
              var_name="what", value_name="x")
mgl["what"] = pd.Categorical(mgl.what.map({"rmse_zero_frac_x": "Zero fraction per gene",
                                           "rmse_log2_var_x": "Variance per gene"}),
                             categories=["Zero fraction per gene", "Variance per gene"])
mgl["label"] = pd.Categorical(mgl.label, categories=mg_order)
rng_m = mgl.groupby(["label", "kind", "what"], observed=True).x.agg(["min", "max"]).reset_index()
p = (
    ggplot(mgl, aes("x", "label"))
    + geom_vline(xintercept=1, color=CHARCOAL, linetype="dashed", size=0.3)
    + geom_segment(rng_m, aes(x="min", xend="max", y="label", yend="label", color="kind"), size=0.4)
    + geom_point(aes(fill="kind", shape="kind"), size=1.6, stroke=0.15, color="white")
    + facet_wrap("what", ncol=2)
    + scale_fill_manual(values=CLASS_COLOURS, drop=False)
    + scale_color_manual(values=CLASS_COLOURS, drop=False, guide=None)
    + scale_shape_manual(values=CLASS_SHAPES, drop=False)
    + scale_x_log10(breaks=[1, 3, 10], labels=["1", "3", "10"])
    + labs(x="Error, multiple of resampled real cells", y="")
    + theme_pub(legend_position="none", panel_spacing_x=0.03)
)
save(p, "fig1a_marginal_errors", 66, 42)

# ================================================================= Fig. 1b
# Zero-fraction error (multiple of resampled real cells) against within-cell-type classifier AUC,
# every method, three benchmarks. benchmark_scores.csv.
p = (
    ggplot(mg, aes("rmse_zero_frac_x", "within_type_auc_expression"))
    + geom_hline(yintercept=0.5, color=CHARCOAL, linetype="dashed", size=0.3)
    + geom_vline(xintercept=1, color=CHARCOAL, linetype="dashed", size=0.3)
    + geom_point(aes(fill="kind", shape="kind"), size=1.8, stroke=0.15, color="white")
    + scale_fill_manual(values=CLASS_COLOURS, drop=False)
    + scale_shape_manual(values=CLASS_SHAPES, drop=False)
    + scale_x_log10(breaks=[1, 3, 10], labels=["1", "3", "10"])
    + scale_y_continuous(limits=(0.45, 1.02), breaks=[0.5, 0.75, 1.0], labels=["0.5", "0.75", "1"])
    + labs(x="Zero-fraction error, multiple\nof resampled real cells", y="AUC within cell type")
    + theme_pub(legend_position="none")
)
save(p, "fig1b_marginals_vs_auc", 46, 42)

# ================================================================= Fig. 1c
# Classifier AUC of every method on the three 4,000-gene benchmarks where the other simulators
# were run. benchmark_scores.csv.
d = label_class(scores[scores.benchmark.isin(B3)])
dl = d.melt(id_vars=["label", "kind", "benchmark"], value_vars=["auc_expression", "within_type_auc_expression"],
            var_name="scope", value_name="auc")
dl["scope"] = pd.Categorical(dl.scope.map({"auc_expression": "All cells",
                                           "within_type_auc_expression": "Within cell type"}),
                             categories=["All cells", "Within cell type"])
order = d.groupby("label").within_type_auc_expression.mean().sort_values(ascending=False).index.tolist()
dl["label"] = pd.Categorical(dl.label, categories=order)
rng = dl.groupby(["label", "kind", "scope"], observed=True).auc.agg(["min", "max"]).reset_index()
p = (
    ggplot(dl, aes("auc", "label"))
    + geom_vline(xintercept=0.5, color=CHARCOAL, linetype="dashed", size=0.3)
    + geom_segment(rng, aes(x="min", xend="max", y="label", yend="label", color="kind"), size=0.4)
    + geom_point(aes(fill="kind", shape="kind"), size=1.6, stroke=0.15, color="white")
    + facet_wrap("scope", ncol=2)
    + scale_fill_manual(values=CLASS_COLOURS, drop=False)
    + scale_color_manual(values=CLASS_COLOURS, drop=False, guide=None)
    + scale_shape_manual(values=CLASS_SHAPES, drop=False)
    + scale_x_continuous(limits=(0.45, 1.02), breaks=[0.5, 0.75, 1.0], labels=["0.5", "0.75", "1"])
    + labs(x="Classifier AUC against held-out cells", y="")
    + theme_pub(legend_position="none", panel_spacing_x=0.03)
)
save(p, "fig1c_auc_all_methods", 70, 42)

# ================================================================= Fig. 1d
# Rank of every method under each published paper's realism measures (each paper's own
# protocol: against the fit cells, or held-out cells for scDesign2, scDesign3 and SimBench), next
# to the rank under the held-out classifier. 11 methods including the two reference rows.
# paper_metrics_ranks.csv; classifier ranks from benchmark_scores.csv.
R_METHODS = ["resampler", "hemosim", "scvi_default", "scdesign2", "sparsim_repaired", "spsimseq",
             "sparsim", "muscat", "symsim", "splat", "scmultisim"]
rows = []
for b in B3:
    x = ranks[(ranks.benchmark == b) & (ranks.protocol == ranks.own_protocol) & ranks.method.isin(R_METHODS)]
    for _, r in x.iterrows():
        rows.append(dict(benchmark=b, method=r.method, col=PAPER_SHORT[r.paper], rank=r.rank_in_paper,
                         own=r.method in OWN.get(r.paper, [])))
    s = scores[(scores.benchmark == b) & scores.method.isin(R_METHODS)]
    for c, lab in [("auc_expression", "AUC, all"), ("within_type_auc_expression", "AUC, type")]:
        rk = s[c].rank(method="min")
        for m, k in zip(s.method, rk):
            rows.append(dict(benchmark=b, method=m, col=lab, rank=k, own=False))
hm = label_class(pd.DataFrame(rows))
COLS = ["AUC, all", "AUC, type"] + [PAPER_SHORT[p] for p in PAPERS if PAPER_SHORT[p] in set(hm.col)]
hm["col"] = pd.Categorical(hm.col, categories=COLS)
cl_order = hm[hm.col.isin(["AUC, all", "AUC, type"])].groupby("label")["rank"].mean().sort_values().index.tolist()
hm["label"] = pd.Categorical(hm.label, categories=cl_order[::-1])
# continuous layout so the mean-rank bars share the heatmap's rows exactly
POS = {c: (k + 1 if k < 2 else k + 1.3) for k, c in enumerate(COLS)}
STEP = 12.2
hm["x"] = hm.col.map(POS).astype(float) + hm.benchmark.map({b: k * STEP for k, b in enumerate(B3)})
REFS = ["Thinning resampler", "scVI"]   # reference rows, not simulators: drawn above a labelled gap
sims = [l for l in cl_order if l not in REFS]
YPOS = {l: k + 1.0 for k, l in enumerate(sims[::-1])}
YPOS.update({"scVI": len(sims) + 2.2, "Thinning resampler": len(sims) + 3.2})
YGAP = len(sims) + 0.85
YTOP = max(YPOS.values())
row_order = sorted(YPOS, key=YPOS.get)
hm["y"] = hm.label.astype(str).map(YPOS)
hm["txt"] = hm["rank"].astype(int).astype(str) + np.where(hm.own, "*", "")
hm["dark"] = hm["rank"] >= 7
# mean rank over the nine papers' measures and three benchmarks; classifier mean over both AUCs
X0 = 2 * STEP + max(POS.values()) + 1.4
BW = 0.62  # x units per rank
mb = hm.groupby("label", observed=True).apply(lambda d: pd.Series({
    "paper": d[~d.col.isin(["AUC, all", "AUC, type"])]["rank"].mean(),
    "clf": d[d.col.isin(["AUC, all", "AUC, type"])]["rank"].mean(),
    "kind": d.kind.iloc[0], "y": d.y.iloc[0]})).reset_index()
mb["xend"] = X0 + mb.paper.astype(float) * BW
mb["xclf"] = X0 + mb.clf.astype(float) * BW
mb["ref"] = mb.label.astype(str).isin(REFS)
mb["xtxt"] = np.maximum(mb.xend, mb.xclf) + 0.3
mb["val"] = mb.paper.astype(float).map(lambda v: f"{v:.1f}")
mb["kind"] = pd.Categorical(mb.kind, categories=list(CLASS_COLOURS))
xbreaks = sorted(hm.x.unique())
xlabels = [c for _ in B3 for c in COLS]
titles = pd.DataFrame({"x": [k * STEP + 0.55 for k in range(3)] + [X0],
                       "lab": [B3_LABEL[b] for b in B3] + ["Mean rank"]})
p = (
    ggplot()
    + geom_tile(hm, aes("x", "y", fill="rank"), color="white", size=0.4, width=1, height=1)
    + geom_text(hm, aes("x", "y", label="txt", color="dark"), size=5, family="Helvetica")
    + scale_fill_gradient(low="#EEF3F4", high=TEAL, limits=(1, 11), guide=None)
    + scale_color_manual(values={False: CHARCOAL, True: "white"}, guide=None)
    + geom_segment(mb[~mb.ref], aes(x=X0, xend="xend", y="y", yend="y"), color="#B9D2D8", size=3.2)
    + geom_segment(mb[mb.ref], aes(x=X0, xend="xend", y="y", yend="y"), color="#D9D4D3", size=3.2)
    + geom_point(mb, aes("xclf", "y"), shape="|", size=3.2, color=CHARCOAL, stroke=0.7)
    + geom_text(mb, aes("xtxt", "y", label="val"), ha="left", size=5, family="Helvetica",
                color=CHARCOAL)
    + geom_segment(aes(x=X0, xend=X0, y=0.5, yend=YGAP), color=CHARCOAL, size=0.4)
    + geom_segment(aes(x=X0, xend=X0, y=len(sims) + 1.7, yend=YTOP + 0.5), color=CHARCOAL, size=0.4)
    + annotate("text", x=0.55, y=len(sims) + 1.1, ha="left", va="center", size=5.5, family="Helvetica", fontstyle="italic",
               color=TAUPE, label="Above: reference methods, not simulators.   Below: simulators.")
    + geom_text(titles, aes("x", y=YTOP + 1.05, label="lab"), ha="left", size=6, family="Helvetica", color=CHARCOAL)
    + scale_x_continuous(breaks=xbreaks, labels=xlabels, limits=(0.4, X0 + 11 * BW + 1.6), expand=(0, 0))
    + scale_y_continuous(breaks=[YPOS[l] for l in row_order], labels=row_order, limits=(-1.6, YTOP + 1.5), expand=(0, 0))
    + coord_cartesian(ylim=(0.45, YTOP + 1.4))
    + labs(x="", y="")
    + theme_pub(axis_text_x=element_text(rotation=60, ha="right", size=5.5),
                axis_line=element_blank(), axis_ticks=element_blank())
)
save(p, "fig1d_rank_heatmap", 180, 58)

# ================================================================= Fig. 1e
# Mean rank among the nine simulators under the nine published papers' measures against
# within-cell-type classifier AUC. paper_metrics_ranks.csv, benchmark_scores.csv.
r = ranks[(ranks.protocol == ranks.own_protocol) & ranks.benchmark.isin(B3) & ranks.method.isin(SIMULATORS)].copy()
r["rk"] = r.groupby(["benchmark", "paper"]).mean_rank.rank(method="min")
mr = r.groupby(["benchmark", "method"]).rk.mean().reset_index()
mr = mr.merge(scores[["benchmark", "method", "within_type_auc_expression"]], on=["benchmark", "method"])
mr = label_class(mr)
lab = mr[mr.method.isin(["hemosim", "sparsim_repaired", "scdesign2"])].groupby("label").agg(
    rk=("rk", "max"), auc=("within_type_auc_expression", "mean"), kind=("kind", "first")).reset_index()
lab = lab.set_index("label")
lab.loc["hemosim", ["rk", "auc"]] = [2.6, 0.64]
lab.loc["scDesign2", ["rk", "auc"]] = [3.3, 0.88]
lab.loc["SPARSim, repaired", ["rk", "auc"]] = [1.0, 1.04]
lab = lab.reset_index()
p = (
    ggplot(mr, aes("rk", "within_type_auc_expression"))
    + geom_point(aes(fill="kind", shape="kind"), size=1.9, stroke=0.15, color="white")
    + geom_text(lab, aes("rk", "auc", label="label", color="kind"), size=5.5, ha="left")
    + scale_fill_manual(values=CLASS_COLOURS)
    + scale_color_manual(values=CLASS_COLOURS, guide=None)
    + scale_shape_manual(values=CLASS_SHAPES)
    + scale_x_continuous(limits=(1, 9.2), breaks=[1, 3, 5, 7, 9])
    + scale_y_continuous(limits=(0.5, 1.05), breaks=[0.5, 0.75, 1.0])
    + labs(x="Mean rank, published measures", y="AUC within cell type")
    + theme_pub(legend_position="none")
)
save(p, "fig1e_paper_rank_vs_auc", 58, 44)

# ================================================================= Fig. 1f
# Distance from held-out (or fit) cells under each paper's measures, as a multiple of what
# new real cells score (median over the paper's measures), geometric mean over the three
# benchmarks. paper_metrics_ranks.csv, times_floor.
TF = ["hemosim", "scdesign2", "sparsim_repaired", "sparsim", "splat"]
tf = ranks[(ranks.protocol == ranks.own_protocol) & ranks.benchmark.isin(B3) & ranks.method.isin(TF)]
tf = tf.groupby(["paper", "method"]).times_floor.apply(lambda x: float(np.exp(np.log(x).mean()))).reset_index()
tf = label_class(tf)
tf["col"] = pd.Categorical(tf.paper.map(PAPER_SHORT), categories=[PAPER_SHORT[p] for p in PAPERS])
tf["label"] = pd.Categorical(tf.label, categories=[METHOD[m][0] for m in TF])
p = (
    ggplot(tf, aes("col", "times_floor"))
    + geom_hline(yintercept=1, color=CHARCOAL, linetype="dashed", size=0.3)
    + geom_line(aes(group="label", color="label"), size=0.35, alpha=0.6)
    + geom_point(aes(fill="label", shape="label"), size=1.9, stroke=0.15, color="white")
    + scale_fill_manual(values={"hemosim": CORAL, "scDesign2": TEAL, "SPARSim, repaired": TAUPE,
                                "SPARSim, as shipped": CHARCOAL, "Splat": "#C4B8B7"})
    + scale_color_manual(values={"hemosim": CORAL, "scDesign2": TEAL, "SPARSim, repaired": TAUPE,
                                 "SPARSim, as shipped": CHARCOAL, "Splat": "#C4B8B7"}, guide=None)
    + scale_shape_manual(values={"hemosim": "o", "scDesign2": "s", "SPARSim, repaired": "D",
                                 "SPARSim, as shipped": "D", "Splat": "D"})
    + scale_y_log10(breaks=[0.5, 1, 3, 10, 30, 100], labels=["0.5", "1", "3", "10", "30", "100"])
    + guides(fill=guide_legend(nrow=2), shape=guide_legend(nrow=2))
    + labs(x="", y="Distance, multiple of new real cells")
    + theme_pub(axis_text_x=element_text(rotation=45, ha="right"), legend_position="top",
                legend_box_spacing=0.01, legend_key_size=5)
)
save(p, "fig1f_times_floor", 68, 44)

# ================================================================= Fig. 1g
# Spearman correlation between each paper's ranking of the 11 methods and the classifier's
# (within cell type). paper_metrics_agreement.csv.
ag = pd.read_csv(HR / "paper_metrics_agreement.csv")
ag = ag[(ag.protocol == "own") & ag.benchmark.isin(B3)].copy()
ag["col"] = pd.Categorical(ag.paper.map(PAPER_SHORT), categories=[PAPER_SHORT[p] for p in PAPERS])
SH3 = {"blood_compact": "Mouse", "human_flu_abx": "Flu", "human_h5n1": "H5N1"}
ag["bench"] = pd.Categorical(ag.benchmark.map(SH3), categories=[SH3[b] for b in B3])
p = (
    ggplot(ag, aes("col", "spearman_with_classifier"))
    + geom_point(aes(shape="bench"), fill=TEAL, color="white", size=1.9, stroke=0.15)
    + scale_shape_manual(values=["o", "s", "^"])
    + scale_y_continuous(limits=(0.7, 1.0), breaks=[0.7, 0.8, 0.9, 1.0])
    + guides(shape=guide_legend(nrow=1))
    + labs(x="", y="Rank correlation with classifier")
    + theme_pub(axis_text_x=element_text(rotation=45, ha="right"), legend_position="top",
                legend_box_spacing=0.01, legend_key_size=5)
)
save(p, "fig1g_agreement", 54, 44)

# ================================================================= Fig. 2b
# All ten benchmarks: hemosim, the best other simulator run there (per measure), scVI and the
# thinning resampler. benchmark_scores.csv.
TEN = list(BENCH_LABEL)
s10 = scores[scores.benchmark.isin(TEN)].copy()
rows = []
others = [k for k in SIMULATORS if k != "hemosim"]
for b in TEN:
    x = s10[s10.benchmark == b]
    for m in ["hemosim", "scvi_default", "resampler"]:
        rows.append(x[x.method == m].assign(who=METHOD[m][0]))
    o = x[x.method.isin(others)]
    if len(o):
        best = o.sort_values("auc_expression").head(1).assign(who="Best other simulator")
        best["within_type_auc_expression"] = o.within_type_auc_expression.min()
        rows.append(best)
t = pd.concat(rows)
t["bench"] = pd.Categorical(t.benchmark.map(BENCH_LABEL), categories=[BENCH_LABEL[b] for b in TEN][::-1])
tl = t.melt(id_vars=["bench", "who", "method"], value_vars=["auc_expression", "within_type_auc_expression"],
            var_name="scope", value_name="auc")
tl["scope"] = pd.Categorical(tl.scope.map({"auc_expression": "All cells",
                                           "within_type_auc_expression": "Within cell type"}),
                             categories=["All cells", "Within cell type"])
WHO_COL = {"hemosim": CORAL, "Best other simulator": TEAL, "scVI": SAGE, "Thinning resampler": SAGE}
WHO_SHAPE = {"hemosim": "o", "Best other simulator": "s", "scVI": "v", "Thinning resampler": "^"}
tl["who"] = pd.Categorical(tl.who, categories=list(WHO_COL))
p = (
    ggplot(tl, aes("auc", "bench"))
    + geom_vline(xintercept=0.5, color=CHARCOAL, linetype="dashed", size=0.3)
    + geom_point(aes(fill="who", shape="who"), size=1.8, stroke=0.15, color="white")
    + facet_wrap("scope", ncol=2)
    + scale_fill_manual(values=WHO_COL)
    + scale_shape_manual(values=WHO_SHAPE)
    + scale_x_continuous(limits=(0.45, 1.02), breaks=[0.5, 0.75, 1.0], labels=["0.5", "0.75", "1"])
    + guides(fill=guide_legend(nrow=2), shape=guide_legend(nrow=2))
    + labs(x="Classifier AUC against held-out cells", y="")
    + theme_pub(legend_position="top", panel_spacing_x=0.03, legend_box_spacing=0.01)
)
save(p, "fig2b_auc_ten_benchmarks", 76, 52)

# ================================================================= Fig. 2c
# Cell types in which hemosim has the lower within-type AUC than each other method, over the
# 13 benchmark rows of the per-type comparison. per_type_hemosim_vs_others.csv.
pt = pd.read_csv(HR / "per_type_hemosim_vs_others.csv")
pt = pt.groupby("method")[["types", "hemosim_better"]].sum().reset_index()
pt = label_class(pt[pt.types > 0])
pt["frac"] = pt.hemosim_better / pt.types
pt["txt"] = pt.hemosim_better.astype(str) + "/" + pt.types.astype(str)
pt["label"] = pd.Categorical(pt.label, categories=pt.sort_values(["frac", "types"]).label)
p = (
    ggplot(pt, aes("label", "frac"))
    + geom_col(aes(fill="kind"), width=0.7)
    + geom_text(aes(label="txt"), y=0.03, ha="left", size=5, color="white", family="Helvetica")
    + coord_flip()
    + scale_fill_manual(values=CLASS_COLOURS, guide=None)
    + scale_y_continuous(limits=(0, 1), breaks=[0, 0.5, 1], labels=["0", "50", "100"], expand=(0, 0))
    + labs(x="", y="hemosim harder\nto detect (%)")
    + theme_pub()
)
save(p, "fig2c_per_type", 44, 52)

# ================================================================= Fig. 2d
# Gene-gene correlation spectra, mouse sepsis B cells. hemosim/results/spectra/.
rows = []
for m in ["hemosim", "scdesign2", "sparsim_repaired", "splat", "scvi_default"]:
    s = pd.read_csv(HR / "spectra" / f"blood_compact__{m}.csv")
    s = s[(s.cell_type == "B cell") & (s["rank"] <= 50)]
    rows.append(s.assign(method=m, value=s.simulated))
    if m == "hemosim":
        rows.append(s.assign(method="heldout", value=s.heldout))
sp = pd.concat(rows)
sp_m = label_class(sp[sp.method != "heldout"])
sp_m["label"] = pd.Categorical(sp_m.label, categories=["hemosim", "scDesign2", "SPARSim, repaired", "Splat", "scVI"])
sp_h = sp[sp.method == "heldout"]
p = (
    ggplot(sp_m, aes("rank", "value"))
    + geom_line(sp_h, aes("rank", "value"), color=CHARCOAL, size=1.4, alpha=0.22)
    + geom_line(aes(group="label", color="kind", linetype="label"), size=0.4)
    + scale_color_manual(values=CLASS_COLOURS, guide=None)
    + scale_linetype_manual(values={"hemosim": "solid", "scDesign2": "solid",
                                    "SPARSim, repaired": "solid", "Splat": "dashed", "scVI": "dotted"})
    + annotate("text", x=50, y=6, label="grey: held-out cells", size=5, ha="right", color=CHARCOAL, alpha=0.7)
    + scale_y_log10()
    + labs(x="Eigenvalue rank", y="Gene–gene correlation eigenvalue")
    + guides(linetype=guide_legend(override_aes={"color": [CORAL, TEAL, TAUPE, TAUPE, SAGE]}))
    + theme_pub(legend_position=(0.98, 0.98), legend_justification=(1, 1), legend_key_size=5)
)
save(p, "fig2d_spectra", 60, 52)

# ================================================================= Fig. 2e
# Planted effects recovered in experiments with new donors: per cell type, correlation and slope
# of pseudobulk log2 fold change against truth.tsv. experiment_check__<benchmark>.json.
FIVE = ["human_flu_abx", "human_h5n1", "human_sle", "human_timecourse", "blood_compact"]
SHORT5 = {"human_flu_abx": "Flu", "human_h5n1": "H5N1", "human_sle": "SLE",
          "human_timecourse": "Time course", "blood_compact": "Mouse"}
rows = []
for b in FIVE:
    js = json.load(open(HR / f"experiment_check__{b}.json"))
    for x in js["truth_recovery"]:
        rows.append({"bench": SHORT5[b], "corr": x["corr"], "slope": x["slope"]})
tr = pd.DataFrame(rows)
tr["bench"] = pd.Categorical(tr.bench, categories=[SHORT5[b] for b in FIVE][::-1])
trl = tr.melt(id_vars="bench", var_name="what", value_name="value")
trl["what"] = trl.what.map({"corr": "Correlation", "slope": "Slope"})
p = (
    ggplot(trl, aes("value", "bench"))
    + geom_vline(xintercept=1, color=CHARCOAL, linetype="dashed", size=0.3)
    + geom_jitter(fill=CORAL, shape="o", size=1.4, stroke=0.1, color="white", height=0.15, width=0,
                  random_state=1)
    + facet_wrap("what", ncol=2, scales="free_x")
    + scale_x_continuous(breaks=lambda l: [0.9, 0.95, 1.0] if l[0] < 0.93 else [0.96, 1.0, 1.04])
    + labs(x="Simulated against planted log₂ fold change", y="")
    + theme_pub(panel_spacing_x=0.04)
)
save(p, "fig2e_truth_recovery", 64, 40)

# ================================================================= Fig. 2f
# New donors: within-cell-type AUC against held-out treated cells, mean over cell types.
# experiment_check__<benchmark>.json, treated_arm_realism.
CAND = {
    "replicate design, treated donors": "Reference's donors (replicate design)",
    "one simulated donor vs the real donors": "One simulated new donor vs real donors",
    "one real treated donor vs the other donors": "One real donor vs the other donors",
}
rows = []
for b in FIVE:
    js = json.load(open(HR / f"experiment_check__{b}.json"))
    x = pd.DataFrame(js["treated_arm_realism"])
    x = x[x.candidate.isin(CAND)].groupby("candidate").auc.mean().reset_index()
    rows.append(x.assign(bench=SHORT5[b]))
dn = pd.concat(rows)
dn["who"] = pd.Categorical(dn.candidate.map(CAND), categories=list(CAND.values()))
dn["bench"] = pd.Categorical(dn.bench, categories=[SHORT5[b] for b in FIVE][::-1])
p = (
    ggplot(dn, aes("auc", "bench"))
    + geom_vline(xintercept=0.5, color=CHARCOAL, linetype="dashed", size=0.3)
    + geom_point(aes(fill="who", shape="who"), size=1.9, stroke=0.15, color="white")
    + scale_fill_manual(values=dict(zip(CAND.values(), [PAL[5], CORAL, CHARCOAL])))
    + scale_shape_manual(values=dict(zip(CAND.values(), ["s", "o", "^"])))
    + scale_x_continuous(limits=(0.45, 1.02), breaks=[0.5, 0.75, 1.0], labels=["0.5", "0.75", "1"])
    + guides(fill=guide_legend(ncol=1), shape=guide_legend(ncol=1))
    + labs(x="AUC against held-out treated cells", y="")
    + theme_pub(legend_position="top", legend_box_spacing=0.01, legend_key_size=5)
)
save(p, "fig2f_new_donors", 62, 40)

# ================================================================= Fig. 2g
# Fit plus simulation time on human H5N1 (5,569 cells, 4,000 genes; scDesign3 on 2,000 genes).
# Copied from the speed table in hemosim/Benchmark.md (no machine-readable file for competitors).
speed = pd.DataFrame([
    ("hemosim", 2.0), ("splat", 52), ("muscat", 83), ("scvi_default", 171), ("sparsim", 180),
    ("scmultisim", 313), ("symsim", 519), ("spsimseq", 1696), ("scdesign2", 3150),
    ("scdesign3", 3701), ("zinbwave", 5253)], columns=["method", "seconds"])
speed = label_class(speed)
speed.loc[speed.method == "sparsim", "label"] = "SPARSim"
speed.loc[speed.method == "scdesign3", "label"] = "scDesign3 (2k genes)"
speed.loc[speed.method == "scvi_default", "label"] = "scVI (GPU)"
speed["label"] = pd.Categorical(speed.label, categories=speed.sort_values("seconds", ascending=False).label)
p = (
    ggplot(speed, aes("seconds", "label"))
    + geom_segment(aes(x=1, xend="seconds", yend="label", color="kind"), size=0.4)
    + geom_point(aes(fill="kind", shape="kind"), size=1.8, stroke=0.15, color="white")
    + scale_fill_manual(values=CLASS_COLOURS)
    + scale_color_manual(values=CLASS_COLOURS)
    + scale_shape_manual(values=CLASS_SHAPES)
    + scale_x_log10(limits=(1, 10000), breaks=[1, 10, 100, 1000, 10000],
                    labels=["1", "10", "10²", "10³", "10⁴"])
    + labs(x="Fit and simulate (s)", y="")
    + theme_pub(legend_position="none")
)
save(p, "fig2g_speed", 54, 40)

print("panels written to", OUT)
