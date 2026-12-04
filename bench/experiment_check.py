"""The experiment design (new donors, planted treatment) checked two ways.

1. Truth: are the planted log2 fold changes in the counts?  (random effects, no donor variation, so the only error is sampling)
2. Realism: do simulated treated cells of NEW donors look like real held-out treated cells?
   Classifier AUC within cell type against held-out treated cells, for
     real treated cells, fit half               the floor
     replicate design, treated donors           the reference's own donors, fitted
     experiment, treatment arm, state shift on  new donors + fitted treatment effect + treated state distribution
     experiment, treatment arm, state shift off new donors + fitted treatment effect on control states
     experiment, treatment arm, no donor effect the fitted condition mean, no donor-to-donor variation
     experiment, control arm                    no effect at all: what ignoring the treatment costs
     real control cells, fit half               the same, with real cells
   New donors cannot match the reference's own donors cell for cell, because real donors differ from each other. The
   yardstick for the experiment rows is therefore
     one real treated donor vs the other donors  fit-half treated cells of one donor against held-out treated cells of the others
     one simulated donor vs the real donors      the same for each simulated treated donor (state shift on)

usage: experiment_check.py <benchmark> [model name = hemosim]
"""
import importlib, json, os, subprocess, sys
import numpy as np, pandas as pd
from paths import BENCH, BIN, RESULTS, SEED
BIN = os.environ.get("HEMOSIM_BIN", BIN)
import hemosim_io as io
M = importlib.import_module("03_metrics")

bench = sys.argv[1]; model = BENCH / bench / f"model_{sys.argv[2] if len(sys.argv) > 2 else 'hemosim'}"
meta = json.loads((BENCH / bench / "meta.json").read_text()) if (BENCH / bench / "meta.json").exists() else {"contrasts": [["sepsis", "control"]], "control": "control"}
trt, ctrl = meta["contrasts"][0]
A, oA, genes = io.read_dir(BENCH / bench / "A"); B, oB, _ = io.read_dir(BENCH / bench / "B")
A, B = A.astype(np.float64).tocsr(), B.astype(np.float64).tocsr()
n_don = int(oA[oA.condition == trt]["sample"].nunique()); per = int(oA[oA.condition == trt].groupby("sample").size().median())


def sim(name, *flags):
    out = BENCH / bench / f"exp_{name}"
    subprocess.run([str(BIN), "simulate", "--model", str(model), "--out", str(out), "--design", "experiment", "--donors", str(n_don), "--cells-per-donor", str(per),
                    "--threads", "6", *flags], check=True, capture_output=True)
    S, oS, _ = io.read_dir(out); return S.astype(np.float64).tocsr(), oS, out


out = {"benchmark": bench, "contrast": f"{trt} vs {ctrl}", "donors_per_arm": n_don, "cells_per_donor": per}
# ---- 1. truth
S, oS, d = sim("random", "--effects", "random", "--de-prob", "0.1", "--de-lfc-sd", "1", "--donor-sd", "0", "--paired")
tr = pd.read_csv(d / "truth.tsv", sep="\t"); rows = []
types = [t for t, n in oB.cell_type.value_counts().items() if n >= 300]
for t in types:
    a = np.asarray(S[((oS.cell_type == t) & (oS.condition == "control")).values].sum(0)).ravel(); b = np.asarray(S[((oS.cell_type == t) & (oS.condition == "treatment")).values].sum(0)).ravel()
    if min(a.sum(), b.sum()) == 0: continue
    lfc = np.log2((b + 0.5) / b.sum()) - np.log2((a + 0.5) / a.sum()); tt = tr[tr.cell_type == t].set_index("gene").loc[list(genes)]
    ok = (a + b) >= 200; de = ok & (tt.log2fc_planted.values != 0); v = tt.log2fc_relative.values
    if de.sum() < 10: continue
    rows.append(dict(cell_type=t, genes_tested=int(ok.sum()), planted=int(de.sum()), corr=float(np.corrcoef(lfc[de], v[de])[0, 1]), slope=float(np.polyfit(v[de], lfc[de], 1)[0]),
                     rmse_planted=float(np.sqrt(np.mean((lfc[de] - v[de]) ** 2))), null_sd=float(lfc[ok & ~de].std())))
truth = pd.DataFrame(rows); out["truth_recovery"] = rows
pd.set_option("display.width", 250); print(truth.round(3).to_string(index=False))

# ---- 2. realism of the treated arm
rng = np.random.default_rng(SEED)
sub = lambda ix, k=3000: np.sort(rng.choice(ix, k, replace=False)) if len(ix) > k else ix
Son, oon, _ = sim("shift_on", "--treatment", trt); Soff, ooff, _ = sim("shift_off", "--treatment", trt, "--state-shift", "off")
Snd, ond, _ = sim("no_donor", "--treatment", trt, "--donor-sd", "0")
rep = BENCH / bench / "sim_hemosim"; Sr, oR = (None, None)
if rep.exists(): Sr, oR, _ = io.read_dir(rep); Sr = Sr.astype(np.float64).tocsr()
rows = []
for t in types:
    real = np.where(((oB.cell_type == t) & (oB.condition == trt)).values)[0]
    if len(real) < 200: continue
    real = B[sub(real)]
    pick = lambda X, o, c: X[sub(np.where(((o.cell_type == t) & (o.condition == c)).values)[0])]
    cands = {"real treated cells, fit half": pick(A, oA, trt), "experiment, treatment arm, state shift on": pick(Son, oon, "treatment"),
             "experiment, treatment arm, state shift off": pick(Soff, ooff, "treatment"), "experiment, treatment arm, no donor effect": pick(Snd, ond, "treatment"),
             "experiment, control arm": pick(Son, oon, "control"),
             "real control cells, fit half": pick(A, oA, ctrl)}
    if Sr is not None: cands["replicate design, treated donors"] = pick(Sr, oR, trt)
    tot = np.asarray(real.sum(0)).ravel() + np.asarray(cands["real treated cells, fit half"].sum(0)).ravel(); top = np.sort(np.argsort(-tot)[:2000])
    for name, X in cands.items():
        if X.shape[0] < 100: continue
        rows.append(dict(cell_type=t, candidate=name, n=X.shape[0], auc=float(M.classifier_auc(M.lognorm(X, top), M.lognorm(real, top), n_pcs=30))))
    # donor-against-donor yardstick
    a_real, a_sim = [], []
    for s_ in sorted(oA[oA.condition == trt]["sample"].unique()):
        one = np.where(((oA.cell_type == t) & (oA["sample"] == s_)).values)[0]; others = np.where(((oB.cell_type == t) & (oB.condition == trt) & (oB["sample"] != s_)).values)[0]
        if len(one) >= 100 and len(others) >= 200: a_real.append(M.classifier_auc(M.lognorm(A[sub(one)], top), M.lognorm(B[sub(others)], top), n_pcs=30))
    for s_ in sorted(oon[oon.condition == "treatment"]["sample"].unique()):
        one = np.where(((oon.cell_type == t) & (oon["sample"] == s_)).values)[0]
        if len(one) >= 100: a_sim.append(M.classifier_auc(M.lognorm(Son[sub(one)], top), M.lognorm(real, top), n_pcs=30))
    if a_real: rows.append(dict(cell_type=t, candidate="one real treated donor vs the other donors", n=len(a_real), auc=float(np.mean(a_real))))
    if a_sim: rows.append(dict(cell_type=t, candidate="one simulated donor vs the real donors", n=len(a_sim), auc=float(np.mean(a_sim))))
real_tab = pd.DataFrame(rows); out["treated_arm_realism"] = rows
order = ["real treated cells, fit half", "replicate design, treated donors", "experiment, treatment arm, state shift on", "experiment, treatment arm, state shift off", "experiment, treatment arm, no donor effect", "experiment, control arm", "real control cells, fit half",
         "one real treated donor vs the other donors", "one simulated donor vs the real donors"]
print(real_tab.pivot(index="candidate", columns="cell_type", values="auc").reindex(order).assign(mean=lambda d: d.mean(1)).round(3).to_string())
(RESULTS / f"experiment_check__{bench}.json").write_text(json.dumps(out, indent=1))
