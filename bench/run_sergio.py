"""SERGIO (Dibaeinia & Sinha 2020) as a competitor. Run with the interpreter of ~/sparsim-data/.venv-sergio.

SERGIO simulates steady-state expression from a gene regulatory network; it is not fitted to a reference.
The closest thing to a fit that it offers is used here:
  - one SERGIO "cell type" (a random master-regulator profile on its human network) per real cell type,
    with as many cells as the real cell type has;
  - its own noise matching (scNoise.match, CMA-ES over outlier, library-size and dropout parameters) run
    per cell type against that cell type's real counts;
  - simulated genes are anonymous, so they are put on real genes of the same expression rank (as for Splat);
  - SERGIO has no notion of samples or conditions, so simulated cells of a cell type are given the real
    cells' sample and condition labels at random.
Its simulation is pure Python and quadratic in the number of steady-state iterations, so `scale_iter` is 1
(the package default is 10) to keep it feasible.

usage: run_sergio.py <benchmark> [max_cell_types max_cells_per_type]   (the two limits are for a quick test)
Writes r_sergio/{S.mtx, obs.csv, seconds.txt} in the same layout as the R simulators.
"""
import os, sys, time
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp

SEED = 20261201
bench = sys.argv[1]
lim_types = int(sys.argv[2]) if len(sys.argv) > 2 else None
lim_cells = int(sys.argv[3]) if len(sys.argv) > 3 else None
d = os.path.expanduser(f"~/sparsim-data/bench/{bench}")
A = sp.csc_matrix(scipy.io.mmread(os.path.join(d, "for_r", "A.mtx")))            # genes x cells
obs = pd.read_csv(os.path.join(d, "for_r", "obs.csv"), index_col=0)
genes = [l.rstrip("\n") for l in open(os.path.join(d, "for_r", "genes.txt"))]
types = list(obs.cell_type.value_counts().index)
if lim_types: types = types[:lim_types]
cells = {t: np.where((obs.cell_type == t).values)[0] for t in types}
if lim_cells: cells = {t: ix[:lim_cells] for t, ix in cells.items()}
sizes = np.array([len(cells[t]) for t in types])

import SERGIO as pkg
os.chdir(os.path.dirname(os.path.dirname(pkg.__file__)))      # the package reads its network files by relative path
from SERGIO import sergio
from SERGIO.GRN import grn_from_human
from SERGIO.MR import mrProfile
from SERGIO.Noise import scNoise

np.random.seed(SEED); t0 = time.time()
G = A.shape[0]
want = int(os.environ.get("SERGIO_GENES", int(3.0 * G)))
# SERGIO's network file has a few rows with an extra field, which current pandas refuses to parse with
# the three column names the package passes. Read only the first three fields for that one file.
_read_csv = pd.read_csv
def _tolerant(path, *args, **kw):
    if str(path).endswith("human.node"): kw["usecols"] = [0, 1, 2]
    return _read_csv(path, *args, **kw)
pd.read_csv = _tolerant
grn = grn_from_human(nGenes=want)
pd.read_csv = _read_csv
mr = mrProfile(MR_names=grn.get_mrs(), n_types=len(types)); mr.build_rnd()
grn.init(mr, update_half_resp=True)
sim = sergio(grn)
print(f"network: {len(sim.gNames_)} genes, {len(grn.get_mrs())} master regulators, {len(types)} cell types, cells {sizes.tolist()}", flush=True)
sim.simulate(nCells=sizes, noise_s=1, safety_iter=50, scale_iter=1)
clean = sim.getSimExpr().values                                                # genes x cells, cell types in order
bad = ~np.isfinite(clean)
print(f"clean simulation done in {time.time() - t0:.0f} s, shape {clean.shape}, non-finite values {int(bad.sum())} in {int(bad.any(1).sum())} genes", flush=True)
clean = np.nan_to_num(clean, nan=0.0, posinf=0.0, neginf=0.0)
fallbacks = 0

S = sp.lil_matrix(A.shape, dtype=np.int64); off = 0; new_obs = obs.copy()
for k, t in enumerate(types):
    ix = cells[t]; n = len(ix)
    real = np.asarray(A[:, ix].todense(), dtype=float); keep = np.where(real.sum(1) > 0)[0]
    syn = clean[:, off:off + n]; off += n
    gs = np.random.permutation(syn.shape[0])[:len(keep)]                       # as many simulated genes as the cell type expresses
    syn = syn[gs]
    noise = scNoise("splat")
    try:
        noise.match(real[keep][:len(gs)] if len(gs) < len(keep) else real[keep], syn.copy(), tol_param=0.01, tol_iter=100, sample=min(n, 400) if n > 400 else None)
        noisy = np.asarray(noise.noisy_expr)    # get_noisy_expr() tests an array for truth and fails on current numpy
    except Exception as e:                      # the optimiser found no valid point: use the package's starting values
        fallbacks += 1; print(f"{t}: noise matching failed ({type(e).__name__}); using the package's starting values", flush=True)
        noisy = np.asarray(noise._add_noise(syn.copy(), 0.01, 0.8, 1, 5, 1, 4, 65, True))
    out = np.zeros((len(keep), n), dtype=np.int64)
    ro = np.argsort(real[keep].sum(1))[-len(gs):]                              # real genes, by expression rank (top ones if fewer simulated genes)
    out[ro] = noisy[np.argsort(noisy.sum(1))]
    S[np.ix_(keep, ix)] = out
    # no samples or conditions in SERGIO: reuse the real cells' labels in random order
    perm = np.random.permutation(n)
    new_obs.iloc[ix, new_obs.columns.get_indexer(["sample", "condition"])] = obs.iloc[ix[perm]][["sample", "condition"]].values
    print(f"{t}: {n} cells, {len(gs)} of {len(keep)} genes, mean library real {real.sum(0).mean():.0f} simulated {out.sum(0).mean():.0f}, zeros real {np.mean(real[keep] == 0):.3f} simulated {np.mean(out == 0):.3f}", flush=True)

used = np.concatenate([cells[t] for t in types])
secs = time.time() - t0
out_dir = os.path.join(d, "r_sergio" if not lim_types else "r_sergio_test"); os.makedirs(out_dir, exist_ok=True)
scipy.io.mmwrite(os.path.join(out_dir, "S.mtx"), sp.csc_matrix(S)[:, used] if lim_types else sp.csc_matrix(S))
(new_obs.iloc[used] if lim_types else new_obs)[["cell_type", "sample", "condition"]].to_csv(os.path.join(out_dir, "obs.csv"))
open(os.path.join(out_dir, "seconds.txt"), "w").write(f"{secs:.2f}")
print(f"{bench} / sergio: {len(used)} cells, {secs:.1f} s (simulate + noise matching); noise matching fell back to defaults for {fallbacks} of {len(types)} cell types")
