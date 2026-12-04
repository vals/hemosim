import sys, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import ks_2samp
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
import proto_thinning as T, proto_latent as PL
from proto_thinning import M, GROUPS, SEED
group = sys.argv[1]; d = GROUPS / group
genes = np.array((d / "genes.txt").read_text().split("\n")[:-1])
A, B = M.load(d / "A.mtx"), M.load(d / "B.mtx")
strata = np.zeros(A.shape[0], dtype=int); rng = np.random.default_rng(SEED)
lat = {0: PL.latent(A)}; nn = PL.neighbours(A, strata, 17, lat)
S, _ = T.simulate(A, nn, strata, rng, m=8)
gA, gB = M.gene_stats(A), M.gene_stats(B)
il = np.sort(np.argsort(-(gA[0] + gB[0]))[:2000])
LS, LB, LA = M.lognorm(S, il), M.lognorm(B, il), M.lognorm(A, il)
mu0 = np.vstack([LS, LB]).mean(0); p = PCA(30, random_state=SEED).fit(np.vstack([LS, LB]) - mu0)
zS, zB, zA = (p.transform(x - mu0) for x in (LS, LB, LA))
ks = np.array([ks_2samp(zS[:, k], zB[:, k]).statistic for k in range(30)]); ksA = np.array([ks_2samp(zA[:, k], zB[:, k]).statistic for k in range(30)])
from scipy.stats import kurtosis
tab = pd.DataFrame(dict(pc=np.arange(1, 31), expl=p.explained_variance_ratio_, ks_sim=ks, ks_real=ksA, var_ratio=zS.var(0) / zB.var(0), var_ratio_real=zA.var(0) / zB.var(0),
                        kurt_sim=kurtosis(zS), kurt_B=kurtosis(zB), q999_sim=np.quantile(np.abs(zS), .995, axis=0), q999_B=np.quantile(np.abs(zB), .995, axis=0)))
pd.set_option("display.width", 250)
print(tab.sort_values("ks_sim", ascending=False).head(8).round(3).to_string(index=False))
print("genes loading on the most different PC:", [genes[il][i] for i in np.argsort(-np.abs(p.components_[tab.sort_values('ks_sim', ascending=False).pc.iloc[0] - 1]))[:15]])
cs, cb, ca = M.cell_stats(S, genes), M.cell_stats(B, genes), M.cell_stats(A, genes)
for c in ["n_genes", "top20_frac", "mito_frac", "ribo_frac"]:
    print(f"{c:11s} KS sim {ks_2samp(cs[c], cb[c]).statistic:.3f} real {ks_2samp(ca[c], cb[c]).statistic:.3f} | mean sim {cs[c].mean():.4f} B {cb[c].mean():.4f} | sd sim {cs[c].std():.4f} B {cb[c].std():.4f} | q99 sim {cs[c].quantile(.99):.4f} B {cb[c].quantile(.99):.4f}")
# outliers: latent distance of each fit cell to its 8th neighbour; how do sims of isolated anchors look?
f = lat[0]; dist = NearestNeighbors(n_neighbors=9).fit(f["that"]).kneighbors(f["that"])[0][:, -1]
print("8th-neighbour latent distance quantiles:", np.round(np.quantile(dist, [.1, .5, .9, .99, 1]), 2))
iso = dist > np.quantile(dist, .95)
print("top20_frac of isolated anchors: real", round(ca.top20_frac[iso].mean(), 4), "their sims", round(cs.top20_frac[iso].mean(), 4), "| rest: real", round(ca.top20_frac[~iso].mean(), 4), "sims", round(cs.top20_frac[~iso].mean(), 4))
