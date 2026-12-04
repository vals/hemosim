"""Checks on the planted treatment-vs-control design.

1. Ground truth: is the planted log fold change recovered from the simulated counts?
2. Realism: do cells with planted sepsis effects (built from control cells only) look like
   real held-out sepsis cells? References: real fit-half sepsis cells, and simulated
   control-arm cells (no effect planted).
"""
import json
import numpy as np, pandas as pd
from paths import BENCH, RESULTS, SEED
import hemosim_io as io
import importlib
M = importlib.import_module("03_metrics")
rng = np.random.default_rng(SEED)
bench = "blood_full"; out = {}
A, oA, genes = io.read_dir(BENCH / bench / "A"); B, oB, _ = io.read_dir(BENCH / bench / "B")
gi = {g: i for i, g in enumerate(genes)}

def lfc(X, obs, t, a="treatment", b="control"):
    xa = np.asarray(X[((obs.cell_type == t) & (obs.condition == a)).values].sum(0)).ravel()
    xb = np.asarray(X[((obs.cell_type == t) & (obs.condition == b)).values].sum(0)).ravel()
    return np.log2((xa + 0.5) / (xa.sum() + 1)) - np.log2((xb + 0.5) / (xb.sum() + 1)), xa + xb

rows = []
for name in ["estimated", "shuffled"]:
    S, oS, _ = io.read_dir(BENCH / bench / f"sim_planted_{name}")
    truth = pd.read_csv(BENCH / bench / f"sim_planted_{name}" / "truth.tsv", sep="\t")
    for t in ["B cell", "T cell", "Macro", "NK cell"]:
        est, cnt = lfc(S, oS, t)
        tr = np.zeros(len(genes)); tt = truth[truth.cell_type == t]
        tr[[gi[g] for g in tt.gene]] = tt.log2fc_planted.values
        shift = -float(np.median(est[(tr == 0) & (cnt >= 200)]))    # compositional offset shared by all genes
        ok = cnt >= 200; de = ok & (tr != 0); null = ok & (tr == 0)
        rows.append(dict(effects=name, cell_type=t, genes_tested=int(ok.sum()), planted=int(de.sum()),
                         corr=float(np.corrcoef(est[de], tr[de])[0, 1]), slope=float(np.polyfit(tr[de], est[de] + shift, 1)[0]),
                         rmse_planted=float(np.sqrt(np.mean((est[de] + shift - tr[de]) ** 2))), null_sd=float(np.std(est[null] + shift)),
                         sign_agree_abs_gt_0p5=float(np.mean(np.sign((est + shift)[de & (np.abs(tr) > .5)]) == np.sign(tr[de & (np.abs(tr) > .5)])))))
truth_tab = pd.DataFrame(rows); out["truth_recovery"] = truth_tab.to_dict("records")
pd.set_option("display.width", 250); print(truth_tab.round(3).to_string(index=False))

S, oS, _ = io.read_dir(BENCH / bench / "sim_planted_estimated")
def sub(ix, k=3000): return ix[np.sort(rng.choice(len(ix), k, replace=False))] if len(ix) > k else ix
rows = []
for t in ["B cell", "T cell", "Macro"]:
    real = B[sub(np.where(((oB.cell_type == t) & (oB.condition == "sepsis")).values)[0])].astype(np.float64)
    cands = {"real sepsis, fit half": A[sub(np.where(((oA.cell_type == t) & (oA.condition == "sepsis")).values)[0])],
             "planted: treatment arm": S[sub(np.where(((oS.cell_type == t) & (oS.condition == "treatment")).values)[0])],
             "planted: control arm (no effect)": S[sub(np.where(((oS.cell_type == t) & (oS.condition == "control")).values)[0])],
             "real control, fit half": A[sub(np.where(((oA.cell_type == t) & (oA.condition == "control")).values)[0])],
             "real sepsis, one other mouse (SM1 vs SM2+SM3)": None}
    tot = np.asarray(real.sum(0)).ravel(); top = np.sort(np.argsort(-tot)[:2000])
    for k, X in cands.items():
        if X is None:      # how different are two real mice of the same condition from each other?
            x1 = B[sub(np.where(((oB.cell_type == t) & (oB["sample"] == "SM1")).values)[0])].astype(np.float64)
            x2 = B[sub(np.where(((oB.cell_type == t) & oB["sample"].isin(["SM2", "SM3"])).values)[0])].astype(np.float64)
            rows.append(dict(cell_type=t, source=k, n=x1.shape[0], auc_vs_real_sepsis=M.classifier_auc(M.lognorm(x1, top), M.lognorm(x2, top), n_pcs=30)))
            continue
        rows.append(dict(cell_type=t, source=k, n=X.shape[0], auc_vs_real_sepsis=M.classifier_auc(M.lognorm(X.astype(np.float64), top), M.lognorm(real, top), n_pcs=30)))
real_tab = pd.DataFrame(rows); out["planted_realism"] = real_tab.to_dict("records")
print(real_tab.pivot(index="source", columns="cell_type", values="auc_vs_real_sepsis").round(3).to_string())
(RESULTS / "planted_check.json").write_text(json.dumps(out, indent=1))
