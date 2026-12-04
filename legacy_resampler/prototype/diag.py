import sys, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import ks_2samp
from sklearn.decomposition import PCA
import proto_thinning as T, proto_eb as E, proto_latent as PL, proto_round5 as R5
from proto_thinning import M, GROUPS, SEED
group = sys.argv[1]; d = GROUPS / group
genes = np.array((d / "genes.txt").read_text().split("\n")[:-1])
A, B = M.load(d / "A.mtx"), M.load(d / "B.mtx")
strata = np.zeros(A.shape[0], dtype=int); rng = np.random.default_rng(SEED)
lat = {0: PL.latent(A)}; nn = PL.neighbours(A, strata, 17, lat)
mu, rt = R5.pools(A, nn, strata); phi = R5.fit_phi(A, mu, rt, strata)
sims = {"A (real)": A, "thin m=8": T.simulate(A, nn, strata, rng, m=8)[0], "EB K=16": E.simulate(A, nn, mu, phi, strata, rng)}
gA, gB = M.gene_stats(A), M.gene_stats(B)
il = np.sort(np.argsort(-(gA[0] + gB[0]))[:2000])
LB = M.lognorm(B, il)
pd.set_option("display.width", 250)
for name, S in sims.items():
    LS = M.lognorm(S, il)
    p = PCA(30, random_state=SEED).fit(np.vstack([LS, LB]) - np.vstack([LS, LB]).mean(0))
    mu0 = np.vstack([LS, LB]).mean(0); zS, zB = p.transform(LS - mu0), p.transform(LB - mu0)
    ks = [ks_2samp(zS[:, k], zB[:, k]).statistic for k in range(30)]
    vr = zS.var(0) / zB.var(0); ms = (zS.mean(0) - zB.mean(0)) / zB.std(0)
    print(f"\n== {name}: PCs with largest KS vs B")
    o = np.argsort(ks)[::-1][:6]
    print(pd.DataFrame(dict(pc=o + 1, ks=np.array(ks)[o], var_ratio=vr[o], mean_shift_sd=ms[o])).round(3).to_string(index=False))
    cs, cb = M.cell_stats(S, genes), M.cell_stats(B, genes)
    print("  summaries KS:", {c: round(ks_2samp(cs[c], cb[c]).statistic, 3) for c in cs.columns}, " means S/B:", {c: (round(cs[c].mean(), 4), round(cb[c].mean(), 4)) for c in ["n_genes", "top20_frac", "ribo_frac", "mito_frac"]})
    # per-gene: mean of log-normalised expression, S vs B, by expression decile
    mS, mB = LS.mean(0), LB.mean(0); vS, vB = LS.var(0), LB.var(0)
    q = pd.qcut(mB, 5, labels=False, duplicates="drop")
    print("  lognorm mean diff / var ratio by expression quintile:", [(round(float((mS - mB)[q == k].mean()), 4), round(float(np.median(vS[q == k] / vB[q == k])), 3)) for k in range(5)])
    lib_g = np.asarray(S.sum(1)).ravel(); nz = np.asarray((S > 0).sum(1)).ravel()
    slope = np.polyfit(np.log(lib_g), np.log(nz), 1); slopeB = np.polyfit(np.log(np.asarray(B.sum(1)).ravel()), np.log(np.asarray((B > 0).sum(1)).ravel()), 1)
    print("  log n_genes ~ log depth slope/intercept:", np.round(slope, 3), " B:", np.round(slopeB, 3))
