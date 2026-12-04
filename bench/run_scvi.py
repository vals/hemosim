"""scVI as a simulator: train on the fit half, draw one posterior-predictive sample per cell."""
import os, sys, time
import anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp
import scvi, torch
from paths import BENCH, SEED
import hemosim_io as io
bench = sys.argv[1]
scvi.settings.seed = int(os.environ.get("SCVI_SEED", SEED))
A, obs, genes = io.read_dir(BENCH / bench / "A")
a = ad.AnnData(A.astype(np.float32), obs=obs.copy(), var=pd.DataFrame(index=genes))
t0 = time.time()
scvi.model.SCVI.setup_anndata(a, batch_key="sample", labels_key="cell_type")
model = scvi.model.SCVI(a, n_latent=30, n_layers=2, gene_likelihood="nb", dispersion="gene-cell" if False else "gene-label")
# argv: benchmark [max_epochs|default] [accelerator] [batch_size] [output name]
ep = sys.argv[2] if len(sys.argv) > 2 else "200"
out_name = sys.argv[5] if len(sys.argv) > 5 else "scvi"
model.train(max_epochs=None if ep == "default" else int(ep), early_stopping=True,
            accelerator=sys.argv[3] if len(sys.argv) > 3 else "cpu", batch_size=int(sys.argv[4]) if len(sys.argv) > 4 else 128)
print("epochs run:", model.history["elbo_train"].shape[0])
# sample in chunks and keep everything sparse, so memory stays small at any size
parts = []
reps = int(os.environ.get("SCVI_NSAMPLES", "1"))     # posterior-predictive samples per fit cell
for rep in range(reps):
    for lo in range(0, a.n_obs, 4000):
        P = model.posterior_predictive_sample(a, indices=np.arange(lo, min(a.n_obs, lo + 4000)), n_samples=1)
        parts.append(sp.csr_matrix(P.todense() if hasattr(P, "todense") else np.asarray(P)).astype(np.float32))
S = sp.vstack(parts).tocsr()
obs = pd.concat([obs] * reps)
secs = time.time() - t0
keep = np.asarray(S.sum(1)).ravel() > 0
io.write_dir(S[keep], obs[["cell_type", "sample", "condition"]][keep], genes, BENCH / bench / f"sim_{out_name}")
(BENCH / bench / f"sim_{out_name}" / "seconds.txt").write_text(f"{secs:.2f}")
print(f"{bench} / {out_name}: {S.shape[0]} cells, {secs:.1f} s (train + sample)")
