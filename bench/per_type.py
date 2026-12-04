"""Per-cell-type classifier AUC of hemosim against scVI (default training), every benchmark,
plus a one-line-per-benchmark summary of every method."""
import json
import pandas as pd
from paths import RESULTS

rows = []
for f in sorted(RESULTS.glob("*__hemosim.json")):
    h = json.loads(f.read_text()); b = h["benchmark"]
    g = RESULTS / f"{b}__scvi_default.json"
    if not g.exists():
        continue
    s = {r["cell_type"]: r for r in json.loads(g.read_text())["per_type"]}
    for r in h["per_type"]:
        if r["cell_type"] in s:
            a, c = r["auc_expression"], s[r["cell_type"]]["auc_expression"]
            rows.append({"benchmark": b, "cell_type": r["cell_type"], "n": r["n"], "hemosim": a, "scvi": c, "hemosim_better": a < c})
d = pd.DataFrame(rows)
d.to_csv(RESULTS / "per_type_hemosim_vs_scvi_default.csv", index=False)
print(d.groupby("benchmark").agg(types=("hemosim_better", "size"), hemosim_better=("hemosim_better", "sum"),
                                 mean_gap=("hemosim", lambda x: (d.loc[x.index, "scvi"] - x).mean())).round(3).to_string())

allrows = []
for f in sorted(RESULTS.glob("*__*.json")):
    r = json.loads(f.read_text())
    if "auc_expression" in r:
        allrows.append({k: r.get(k) for k in ["benchmark", "method", "auc_expression", "within_type_auc_expression", "within_type_corr_shared",
                                              "rmse_zero_frac", "rmse_log2_var", "de_lfc_corr", "between_mouse_sd_ratio", "nn_distance_ratio"]})
a = pd.DataFrame(allrows)
a = a[~a.method.isin(["scvi", "scvi_early"])]
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
print(a.sort_values(["benchmark", "auc_expression"]).round(3).to_string(index=False))
