"""Collect benchmark scores into one table and one figure."""
import json
import pandas as pd
from plotnine import aes, element_text, facet_wrap, geom_point, geom_vline, ggplot, labs, scale_color_manual, theme
from theme_nxn import get_nxn_palette, theme_nxn
from paths import RESULTS, ROOT

PAL = get_nxn_palette()
NAMES = {"real_A": "real vs real (floor)", "real_A_resampled": "resampled real cells", "hemosim": "hemosim",
         "resampler": "thinning resampler (not a simulator)",
         "scdesign3": "scDesign3", "scvi_default": "scVI (not a simulator)", "scdesign3": "scDesign3", "zinbwave": "ZINB-WaVE", "muscat": "muscat",
         "scdesign2": "scDesign2", "spsimseq": "SPsimSeq", "symsim": "SymSim", "scmultisim": "scMultiSim", "sergio": "SERGIO", "sparsim_repaired": "SPARSim, repaired", "sparsim": "SPARSim, as shipped", "splat": "Splat"}
METRICS = {"auc_expression": "Classifier AUC,\nall cells", "within_type_auc_expression": "Classifier AUC,\nwithin cell type",
           "within_type_corr_shared": "Gene-gene correlation\nshared with held-out",
           "within_type_spectrum_rmse": "Correlation spectrum,\nlog2 RMSE (top 50)",
           "rmse_zero_frac": "Zero fraction\nper gene (RMSE)", "de_lfc_corr": "Treatment log fold change,\ncorrelation with held-out"}
if __name__ == "__main__":
    rows = []
    for f in sorted(list(RESULTS.glob("blood_*__*.json")) + list(RESULTS.glob("human_*__*.json"))):
        r = json.loads(f.read_text())
        rows.append({k: v for k, v in r.items() if not isinstance(v, (list, dict))})
    df = pd.DataFrame(rows)
    df = df[df.method.isin(NAMES)]
    df["name"] = df.method.map(NAMES)
    df.to_csv(RESULTS / "benchmark_scores.csv", index=False)
    cols = ["auc_expression", "auc_cell_summaries", "within_type_auc_expression", "within_type_corr_shared", "within_type_eig1_ratio", "within_type_spectrum_rmse",
            "rmse_zero_frac", "rmse_log2_var", "de_lfc_corr", "de_lfc_rmse", "between_mouse_sd_ratio", "nn_distance_ratio"]
    pd.set_option("display.width", 250)
    for b, d in df.groupby("benchmark"):
        d = d.set_index("name").reindex([n for n in NAMES.values() if n in set(d.name)])
        print(b); print(d[cols].round(3).to_string())
        (RESULTS / f"{b}_table.md").write_text(d[cols].round(3).to_markdown())

    c = df[df.benchmark == "blood_compact"].melt(id_vars="name", value_vars=list(METRICS), var_name="metric")
    c["metric"] = pd.Categorical(c.metric.map(METRICS), list(METRICS.values()), ordered=True)
    order = [n for n in NAMES.values() if n in set(c.name)]
    c["name"] = pd.Categorical(c.name, order[::-1], ordered=True)
    c["kind"] = c.name.astype(str).map(lambda n: "reference" if ("real" in n or "not a simulator" in n) else ("hemosim" if n == "hemosim" else "other simulator"))
    p = (ggplot(c, aes("value", "name", color="kind")) + geom_point(size=4)
         + facet_wrap("metric", nrow=1, scales="free_x")
         + scale_color_manual(values={"reference": "#B8B8B8", "hemosim": PAL[1], "other simulator": PAL[2]})
         + labs(x="", y="", color="") + theme_nxn()
         + theme(figure_size=(16, 5.5), legend_position="top", axis_text_x=element_text(size=8)))
    p.save(ROOT / "results" / "benchmark_compact.png", width=16, height=5.5, dpi=200, verbose=False)
    print("wrote benchmark_compact.png")
