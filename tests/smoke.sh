#!/bin/sh
# Smoke tests on a fitted model: the output is reproducible and independent of the thread count, and every
# control does what it says (depth, planted effects, donor variation, programme strength, overdispersion).
#   sh tests/smoke.sh <model_dir>        (set PYTHON to an interpreter that has numpy)
set -e
H=${HEMOSIM:-$HOME/sparsim-data/hemosim-build/hemosim}
M=$1; T=$(mktemp -d)
q() { "$@" 2>/dev/null; }
q $H simulate --model "$M" --out "$T/a" --threads 1 --seed 7
q $H simulate --model "$M" --out "$T/b" --threads 8 --seed 7
q $H simulate --model "$M" --out "$T/c" --threads 8 --seed 8
cmp -s "$T/a/data.npy" "$T/b/data.npy" && cmp -s "$T/a/indices.npy" "$T/b/indices.npy" && echo "PASS identical output for 1 and 8 threads"
cmp -s "$T/a/data.npy" "$T/c/data.npy" && echo "FAIL different seeds gave identical output" || echo "PASS different seeds differ"
q $H simulate --model "$M" --out "$T/half" --depth 0.5 --seed 7
E="--design experiment --donors 3 --cells-per-donor 2000 --seed 7"
q $H simulate --model "$M" --out "$T/null" $E --effects none
q $H simulate --model "$M" --out "$T/rand" $E --effects random --de-prob 0.2 --de-lfc-sd 1 --donor-sd 0 --paired
q $H simulate --model "$M" --out "$T/nod" $E --effects none --donor-sd 0 --paired
q $H simulate --model "$M" --out "$T/flat" $E --effects none --donor-sd 0 --paired --latent-scale 0 --dispersion-scale 0
${PYTHON:-python3} - "$T" "$M" <<'PY'
import sys, numpy as np
T, M = sys.argv[1:3]
def load(d):
    ip = np.load(f"{d}/indptr.npy").astype(np.int64); ix = np.load(f"{d}/indices.npy").astype(np.int64); x = np.load(f"{d}/data.npy").astype(np.int64)
    obs = [l.split("\t") for l in open(f"{d}/obs.tsv").read().splitlines()]
    return ip, ix, x, obs[0], obs[1:]
check = lambda ok, msg: print("PASS" if ok else "FAIL", msg)
G = len(open(f"{M}/var.tsv").read().splitlines()) - 1
n_ref = sum(int(l.split("\t")[1]) for l in open(f"{M}/types.tsv").read().splitlines()[1:])
a, h = load(f"{T}/a"), load(f"{T}/half")
check(len(a[0]) - 1 == n_ref, "replicate design returns one cell per reference cell by default")
r = h[2].sum() / a[2].sum(); check(abs(r - 0.5) < 0.02, f"total counts at depth 0.5 are {r:.3f} of those at depth 1")
lib = np.array([float(o[a[3].index('library_size')]) for o in a[4]]); obs_lib = np.add.reduceat(a[2], a[0][:-1])
check(abs(obs_lib.sum() / lib.sum() - 1) < 0.01, f"observed total counts are {obs_lib.sum() / lib.sum():.4f} of the libraries the model drew")

def pseudobulk(d):
    ip, ix, x, hd, obs = d; t = np.array([o[hd.index("cell_type")] for o in obs]); c = np.array([o[hd.index("condition")] for o in obs]); s = np.array([o[hd.index("sample")] for o in obs])
    cell = np.repeat(np.arange(len(ip) - 1), np.diff(ip)); top = max(set(t), key=lambda v: (t == v).sum())
    def pb(mask): return np.bincount(ix[mask[cell]], weights=x[mask[cell]], minlength=G)
    return top, pb((t == top) & (c == "control")), pb((t == top) & (c == "treatment")), {k: pb((t == top) & (s == k)) for k in sorted(set(s))}, sorted({(o[hd.index("sample")], o[hd.index("condition")]) for o in obs})
def truth(d, top):
    rows = [l.split("\t") for l in open(f"{d}/truth.tsv").read().splitlines()]; hd = rows[0]
    return np.array([float(r[hd.index("log2fc_planted")]) for r in rows[1:] if r[0] == top]), np.array([float(r[hd.index("log2fc_total")]) for r in rows[1:] if r[0] == top])
lfc = lambda a, b: np.log2((b + 0.5) / b.sum()) - np.log2((a + 0.5) / a.sum())

nl = load(f"{T}/null"); top, ca, cb, per, arms = pseudobulk(nl); pl, tt = truth(f"{T}/null", top)
check(len(nl[0]) - 1 == 12000 and len(arms) == 6, f"experiment design: {len(nl[0]) - 1} cells, donors {arms}")
check(np.all(pl == 0), "a null experiment plants no effects")
ok = (ca + cb) >= 400; sd_null = lfc(ca, cb)[ok].std()
rd = load(f"{T}/rand"); top, ca, cb, _, _ = pseudobulk(rd); pl, tt = truth(f"{T}/rand", top); ok = ((ca + cb) >= 400) & (pl != 0)
slope = np.polyfit(tt[ok], lfc(ca, cb)[ok], 1)[0]; cor = np.corrcoef(tt[ok], lfc(ca, cb)[ok])[0, 1]
check(abs(np.mean(pl != 0) - 0.2) < 0.02, f"random effects: {np.mean(pl != 0):.3f} of genes are affected (asked for 0.2)")
check(cor > 0.95 and abs(slope - 1) < 0.08, f"planted effects are in the counts: correlation {cor:.3f}, slope {slope:.3f} over {ok.sum()} affected genes of {top}")
nd = load(f"{T}/nod"); top, ca, cb, _, _ = pseudobulk(nd); ok = (ca + cb) >= 400; sd_nod = lfc(ca, cb)[ok].std()
check(sd_nod < 0.75 * sd_null, f"donor variation is a control: spread of null log2 fold changes {sd_null:.3f} with donor effects, {sd_nod:.3f} without")

def gene_cv2(d, top_only=True):
    ip, ix, x, hd, obs = d; t = np.array([o[hd.index("cell_type")] for o in obs]); top = max(set(t), key=lambda v: (t == v).sum()); rows = np.where(t == top)[0]
    lib = np.add.reduceat(x, ip[:-1]).astype(float); cell = np.repeat(np.arange(len(ip) - 1), np.diff(ip)); m = np.isin(cell, rows)
    f = x[m] / lib[cell[m]] * np.median(lib[rows]); s1 = np.bincount(ix[m], weights=f, minlength=G) / len(rows); s2 = np.bincount(ix[m], weights=f * f, minlength=G) / len(rows)
    g = s1 > 1.0; return np.median((s2[g] - s1[g] ** 2 - s1[g]) / s1[g] ** 2)       # variance beyond Poisson, in CV^2 units
e_full, e_flat = gene_cv2(nd), gene_cv2(load(f"{T}/flat"))
check(e_flat < 0.02 and e_full > 2 * max(e_flat, 0.005), f"programmes and overdispersion are controls: excess CV^2 of expressed genes {e_full:.3f} by default, {e_flat:.3f} with both switched off")
PY
rm -rf "$T"
