"""Seed-to-seed spread of hemosim and scVI on the closest comparison (human H5N1)."""
import json, re
import pandas as pd
from paths import RESULTS
rows = []
for f in sorted(RESULTS.glob("human_h5n1*__*.json")):
    r = json.loads(f.read_text()); m = r["method"]
    base = re.sub(r"_s\d+$", "", m)
    if base not in ("hemosim", "resampler", "scvi_default"): continue
    if m in ("hemosim", "resampler"): continue      # same seed as the _s1 run
    rows.append({"benchmark": r["benchmark"], "method": base, "run": m, "auc_all": r["auc_expression"], "auc_within_type": r["within_type_auc_expression"],
                 "corr_shared": r["within_type_corr_shared"], "nn_distance_ratio": r.get("nn_distance_ratio")})
d = pd.DataFrame(rows); d.to_csv(RESULTS / "seed_replicates_h5n1.csv", index=False)
print(d.groupby(["benchmark", "method"])[["auc_all", "auc_within_type", "corr_shared", "nn_distance_ratio"]].agg(["mean", "std", "min", "max", "size"]).round(3).T.to_string())
