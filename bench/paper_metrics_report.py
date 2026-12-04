"""Turn the per-measure distances from paper_metrics.py into one ranking of simulators per paper.

For each benchmark, paper and protocol:
  - each measure is averaged over cell types (weighted by size) where the paper works per population;
  - simulators are ranked on each measure (1 = closest to the reference), and the paper's score for a
    simulator is its mean rank over that paper's measures (what Splatter's Fig. 4 does; used for all papers
    here so that they can be put side by side);
  - "times the floor" is the measure divided by what new real cells score on it, median over measures.
Writes results/paper_metrics_ranks.csv, results/paper_metrics_summary.md and results/paper_metrics_ranks.png.
"""
import json
import numpy as np, pandas as pd
from plotnine import aes, element_text, facet_wrap, geom_text, geom_tile, ggplot, labs, scale_fill_gradient, theme
from theme_nxn import theme_nxn
from paths import RESULTS, ROOT

NAMES = {"hemosim": "hemosim", "resampler": "thinning resampler (not a simulator)", "scvi_default": "scVI (not a simulator)", "zinbwave": "ZINB-WaVE", "scdesign3": "scDesign3", "scdesign2": "scDesign2", "spsimseq": "SPsimSeq", "symsim": "SymSim", "scmultisim": "scMultiSim", "sergio": "SERGIO",
         "sparsim_repaired": "SPARSim, repaired", "sparsim": "SPARSim, as shipped", "muscat": "muscat", "splat": "Splat"}
REFS = ["new real cells", "resampled fit cells"]
BENCH = {"blood_compact": "mouse compact", "human_h5n1": "human H5N1", "human_flu_abx": "human flu",
         "blood_compact_1k": "mouse compact, 1k genes", "human_h5n1_1k": "human H5N1, 1k genes", "human_h5n1_2k": "human H5N1, 2k genes"}
# Left out of the ranking: a simulator that was run on only one of the three 4,000-gene benchmarks.
# ZINB-WaVE took 88 minutes and 28 GB on human H5N1 (5,569 fit cells); human flu has 17,158. Its 1,000-gene
# runs are complete and stay in.
INCOMPLETE = {("human_h5n1", "zinbwave")}
complete = lambda t: t[[(b, k) not in INCOMPLETE for b, k in zip(t.benchmark, t.method)]]
PAPER_ORDER = ["Splatter 2017", "SPARSim 2020", "muscat 2020 (countsimQC)", "ZINB-WaVE 2018", "SPsimSeq 2020", "scDesign2 2021", "scDesign3 2024", "SimBench 2021", "Crowell 2023"]

frames = [pd.read_csv(f) for f in sorted(RESULTS.glob("paper_metrics__*.csv"))]
d = pd.concat(frames, ignore_index=True)
d["w"] = d.n_group.astype(float)
m = (d.assign(wv=d.value * d.w).groupby(["benchmark", "protocol", "own_protocol", "paper", "measure", "method"], as_index=False)
       .agg(wv=("wv", "sum"), w=("w", "sum")))
m["value"] = m.wv / m.w
floor = m[m.method == "new real cells"].set_index(["benchmark", "protocol", "paper", "measure"]).value
m["floor"] = floor.reindex(pd.MultiIndex.from_frame(m[["benchmark", "protocol", "paper", "measure"]])).values
m["times_floor"] = m.value / np.maximum(m.floor, 1e-12)
sim = complete(m[m.method.isin(NAMES)]).copy()
sim["rank"] = sim.groupby(["benchmark", "protocol", "paper", "measure"]).value.rank(method="average")
score = (sim.groupby(["benchmark", "protocol", "own_protocol", "paper", "method"], as_index=False)
            .agg(mean_rank=("rank", "mean"), times_floor=("times_floor", "median"), n_measures=("rank", "size")))
score["rank_in_paper"] = score.groupby(["benchmark", "protocol", "paper"]).mean_rank.rank(method="min")
score["n_simulators"] = score.groupby(["benchmark", "protocol", "paper"]).method.transform("size")

# our own measure, for the same benchmarks: classifier AUC against held-out cells
rows = []
for b in score.benchmark.unique():
    for meth in NAMES:
        f = RESULTS / f"{b}__{meth}.json"
        if f.exists():
            r = json.loads(f.read_text())
            rows += [dict(benchmark=b, paper="this project: classifier AUC, all cells", method=meth, value=r["auc_expression"]),
                     dict(benchmark=b, paper="this project: classifier AUC, within cell type", method=meth, value=r["within_type_auc_expression"])]
ours = complete(pd.DataFrame(rows))
ours["rank_in_paper"] = ours.groupby(["benchmark", "paper"]).value.rank(method="min")
score.to_csv(RESULTS / "paper_metrics_ranks.csv", index=False)

own = score[score.protocol == score.own_protocol]
held = score[score.protocol == "heldout"]
out = ["# Rank of each simulator under each paper's own realism measure", "",
       "Rank 1 = closest to the reference by that paper's measures (mean rank over the paper's measures, then ranked). ",
       "`own` = compared the way the paper does (against the fit cells, or held-out cells for scDesign2, scDesign3 and SimBench); `held-out` = every paper's measures against held-out cells.", ""]
for b, bl in BENCH.items():
    if b not in set(score.benchmark): continue
    meths = [k for k in NAMES if k in set(score[score.benchmark == b].method)]
    for label, tab in [("own protocol", own), ("held-out cells", held)]:
        t = tab[tab.benchmark == b].pivot(index="method", columns="paper", values="rank_in_paper").reindex(index=meths, columns=PAPER_ORDER)
        o = ours[ours.benchmark == b].pivot(index="method", columns="paper", values="rank_in_paper").reindex(index=meths)
        t = pd.concat([t, o], axis=1); t.index = [NAMES[k] for k in t.index]
        out += [f"## {bl} — {label}", "", t.round(0).astype("Int64").to_markdown(), ""]
    tf = own[own.benchmark == b].pivot(index="method", columns="paper", values="times_floor").reindex(index=meths, columns=PAPER_ORDER)
    tf.index = [NAMES[k] for k in tf.index]
    out += [f"## {bl} — distance as a multiple of what new real cells score (median over the paper's measures, own protocol)", "", tf.round(1).to_markdown(), ""]
# how well does each paper's ranking agree with the held-out classifier's, and can it see the worst failure?
agree = []
for b in score.benchmark.unique():
    cl = ours[(ours.benchmark == b) & ours.paper.str.contains("within cell type")].set_index("method").value
    for label, tab in [("own", own), ("heldout", held)]:
        for paper, g in tab[tab.benchmark == b].groupby("paper"):
            g = g.set_index("method"); common = [k for k in g.index if k in cl.index]
            if len(common) >= 4:
                agree.append(dict(benchmark=b, protocol=label, paper=paper, n_simulators=len(common),
                                  spearman_with_classifier=float(pd.Series(g.loc[common, "mean_rank"]).corr(cl[common], method="spearman"))))
agree = pd.DataFrame(agree); agree.to_csv(RESULTS / "paper_metrics_agreement.csv", index=False)
if len(agree):
    a2 = agree[agree.n_simulators >= 6].pivot_table(index="paper", columns=["benchmark", "protocol"], values="spearman_with_classifier").reindex(PAPER_ORDER)
    a2.columns = [f"{BENCH.get(b, b)}, {p}" for b, p in a2.columns]
    out += ["## Agreement of each paper's ranking with the held-out classifier (Spearman correlation across simulators)", "", a2.round(2).to_markdown(), ""]
(RESULTS / "paper_metrics_summary.md").write_text("\n".join(out))
print("\n".join(out))

# figure: ranks under each paper's own protocol, the three 4,000-gene benchmarks
main = [b for b in ["blood_compact", "human_h5n1", "human_flu_abx"] if b in set(own.benchmark)]
if main:
    f = pd.concat([own[own.benchmark.isin(main)][["benchmark", "paper", "method", "rank_in_paper"]], ours[ours.benchmark.isin(main)][["benchmark", "paper", "method", "rank_in_paper"]]])
    f["paper"] = pd.Categorical(f.paper, sorted(ours.paper.unique()) + PAPER_ORDER, ordered=True)
    order = f[f.paper == "this project: classifier AUC, within cell type"].groupby("method").rank_in_paper.mean().sort_values().index.tolist()
    order += [k for k in NAMES if k not in order and k in set(f.method)]
    f["method"] = pd.Categorical(f.method.map(NAMES), [NAMES[k] for k in order][::-1], ordered=True)
    f["benchmark"] = pd.Categorical(f.benchmark.map(BENCH), [BENCH[b] for b in main], ordered=True)
    # outline the cell where a paper scores its own simulator (SimBench and Crowell propose none)
    OWN_METHOD = {"Splatter 2017": ["Splat"], "SPARSim 2020": ["SPARSim, as shipped", "SPARSim, repaired"],
                  "muscat 2020 (countsimQC)": ["muscat"], "ZINB-WaVE 2018": ["ZINB-WaVE"], "SPsimSeq 2020": ["SPsimSeq"],
                  "scDesign2 2021": ["scDesign2"], "scDesign3 2024": ["scDesign3"],
                  "this project: classifier AUC, all cells": ["hemosim"], "this project: classifier AUC, within cell type": ["hemosim"]}
    selfcells = f[[str(m) in OWN_METHOD.get(str(pp), []) for pp, m in zip(f.paper, f.method)]]
    p = (ggplot(f, aes("paper", "method", fill="rank_in_paper")) + geom_tile(color="white", size=1)
         + geom_text(data=selfcells, label="*", nudge_x=0.33, nudge_y=0.12, size=12, color="#222222")
         + geom_text(aes(label="rank_in_paper"), format_string="{:.0f}", size=9, color="#222222")
         + scale_fill_gradient(low="#F4F4F4", high="#E76F61", guide=None) + facet_wrap("benchmark", nrow=1)
         + labs(x="", y="", title="Rank of each simulator under each paper's own realism measure (1 = most realistic; * = the paper's own simulator)")
         + theme_nxn() + theme(figure_size=(17, 6), axis_text_x=element_text(rotation=45, ha="right", size=8)))
    p.save(ROOT / "results" / "paper_metrics_ranks.png", width=17, height=6, dpi=200, verbose=False)
    print("wrote paper_metrics_ranks.png")
