"""Score every simulator with the realism measure each simulator paper used itself.

One function per paper. Each takes simulated counts S and reference counts R (dense, cells x genes,
one cell population) and returns {measure name: distance}, where lower is always better (measures
that are "higher is better" in the paper, such as LISI, are returned as a shortfall from their ideal).
Definitions follow the papers as read in `Paper metrics.md`; where a paper only shows plots, the
distance is our choice and is marked `ours` in the note.

usage: paper_metrics.py <benchmark> [method ...]
Writes results/paper_metrics__<benchmark>.csv with one row per protocol x scope x paper x measure x method.
"""
import sys, warnings
import numpy as np, pandas as pd
from scipy import stats
from scipy.stats import gaussian_kde
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from paths import BENCH, RESULTS, SEED
import hemosim_io as io

warnings.filterwarnings("ignore")
METHODS = ["hemosim", "resampler", "scvi_default", "zinbwave", "scdesign3", "scdesign2", "spsimseq", "symsim", "scmultisim", "sergio", "sparsim_repaired", "sparsim", "muscat", "splat"]


# ---------------------------------------------------------------- transforms and summaries
def lib(X): return X.sum(1)
def cpm(X): return X / np.maximum(lib(X), 1)[:, None] * 1e6
def log2cpm1(X): return np.log2(cpm(X) + 1)                       # splatter
def lncpm1(X): return np.log1p(cpm(X))                            # Crowell 2023, SimBench code
def edger_logcpm(X, prior=2.0):                                   # edgeR::cpm(log = TRUE, prior.count = 2), no TMM
    L = lib(X); a = prior * L / L.mean()
    return np.log2((X + a[:, None]) / (L + 2 * a)[:, None] * 1e6)
def ks(a, b): return float(stats.ks_2samp(a, b).statistic)
def sub(n, k, rng): return np.sort(rng.choice(n, k, replace=False)) if n > k else np.arange(n)

def rank_matched_mad(sim, real):
    """splatter's "MAD": sort both, subtract, median absolute difference (quantile-matched if lengths differ)."""
    q = (np.arange(min(len(sim), len(real))) + 0.5) / min(len(sim), len(real))
    return float(np.median(np.abs(np.quantile(sim, q) - np.quantile(real, q))))

def by_rank_mad(y_sim, x_sim, y_real, x_real):
    """splatter's relationship measures: difference in y at the same rank of x."""
    q = (np.arange(min(len(y_sim), len(y_real))) + 0.5) / min(len(y_sim), len(y_real))
    pick = lambda y, x: y[np.argsort(x, kind="stable")][np.minimum((q * len(y)).astype(int), len(y) - 1)]
    return float(np.median(np.abs(pick(y_sim, x_sim) - pick(y_real, x_real))))

def corr_pairs(M, kind="pearson"):
    """Upper-triangle correlations between the columns of M."""
    if kind == "spearman": M = stats.rankdata(M, axis=0)
    with np.errstate(invalid="ignore", divide="ignore"): C = np.corrcoef(M, rowvar=False)
    return np.nan_to_num(C[np.triu_indices(C.shape[0], 1)])

def kendall_pairs(M):
    p = M.shape[1]; out = []
    for i in range(p):
        for j in range(i + 1, p):
            t = stats.kendalltau(M[:, i], M[:, j]).statistic
            out.append(0.0 if not np.isfinite(t) else t)
    return np.array(out)

def kde_T(a, b, rng, grid=256):
    """SimBench's statistic: integrated squared difference of two kernel density estimates (1-D or 2-D).
    Values are standardised by the pooled mean and sd first so that T is unit-free."""
    a, b = np.atleast_2d(np.asarray(a, float).T).T, np.atleast_2d(np.asarray(b, float).T).T
    a, b = a[sub(len(a), 10000, rng)], b[sub(len(b), 10000, rng)]
    pool = np.vstack([a, b]); mu, sd = pool.mean(0), pool.std(0) + 1e-12
    a, b = (a - mu) / sd, (b - mu) / sd
    try:
        if a.shape[1] == 1:
            g = np.linspace(-4, 4, grid * 2); d = gaussian_kde(a[:, 0])(g) - gaussian_kde(b[:, 0])(g)
            return float(np.sum(d * d) * (g[1] - g[0]))
        g = np.linspace(-4, 4, 64); G = np.vstack([m.ravel() for m in np.meshgrid(g, g)])
        d = gaussian_kde(a.T)(G) - gaussian_kde(b.T)(G)
        return float(np.sum(d * d) * (g[1] - g[0]) ** 2)
    except Exception:
        return float("nan")

def lisi(Z, labels, perplexity=30):
    """Local inverse Simpson's index (Korsunsky et al.): effective number of labels in each cell's neighbourhood."""
    n = len(Z); k = int(min(3 * perplexity, n - 1)); labels = np.asarray(labels)
    d, ix = NearestNeighbors(n_neighbors=k + 1).fit(Z).kneighbors(Z); d, ix = d[:, 1:] ** 2, ix[:, 1:]
    target = np.log(perplexity); out = np.zeros(n); codes = np.unique(labels, return_inverse=True)[1]; nl = codes.max() + 1
    for i in range(n):
        lo, hi, beta = 0.0, np.inf, 1.0
        for _ in range(50):
            p = np.exp(-(d[i] - d[i, 0]) * beta); s = p.sum(); p = p / s
            H = -np.sum(p * np.log(p + 1e-300))
            if abs(H - target) < 1e-5: break
            if H > target: lo = beta; beta = beta * 2 if hi == np.inf else (beta + hi) / 2
            else: hi = beta; beta = (beta + lo) / 2
        out[i] = 1.0 / np.sum(np.bincount(codes[ix[i]], weights=p, minlength=nl) ** 2)
    return out

def project_lisi(S, R, rng, n_pcs, transform=np.log1p, how="mean", max_cells=1500):
    """PCs learned on the reference, simulated cells projected into them, LISI of the real/simulated label.
    Returned as the shortfall from perfect mixing (2 - LISI)."""
    s, r = S[sub(len(S), max_cells, rng)], R[sub(len(R), max_cells, rng)]
    k = min(len(s), len(r)); s, r = s[:k], r[:k]
    tr = transform(r); mu = tr.mean(0); pca = PCA(min(n_pcs, k - 1, tr.shape[1] - 1), random_state=SEED).fit(tr - mu)
    Z = np.vstack([pca.transform(tr - mu), pca.transform(transform(s) - mu)])
    v = lisi(Z, np.r_[np.zeros(k), np.ones(k)])
    return 2.0 - float(np.median(v) if how == "median" else np.mean(v))


# ---------------------------------------------------------------- one function per paper
def splatter(S, R, rng):
    """Zappia 2017: seven quantities, median absolute rank-matched difference each."""
    ls, lr = log2cpm1(S), log2cpm1(R); ms, mr = S.mean(0), R.mean(0)
    return {"mean": rank_matched_mad(ls.mean(0), lr.mean(0)), "variance": rank_matched_mad(ls.var(0, ddof=1), lr.var(0, ddof=1)),
            "mean-variance": by_rank_mad(ls.var(0, ddof=1), ms, lr.var(0, ddof=1), mr),
            "library size": rank_matched_mad(lib(S), lib(R)),
            "zeros per gene": rank_matched_mad(100 * (S == 0).mean(0), 100 * (R == 0).mean(0)),
            "zeros per cell": rank_matched_mad(100 * (S == 0).mean(1), 100 * (R == 0).mean(1)),
            "mean-zeros": by_rank_mad(100 * (S == 0).mean(0), ms, 100 * (R == 0).mean(0), mr)}

def sparsim(S, R, rng):
    """Baruzzo 2020: intensity, variability and sparsity. The paper compares them by eye; the KS distance is ours.
    Global sparsity (percentage points) is the one number the paper tabulates."""
    n = lambda X: X / np.maximum(lib(X), 1)[:, None] * np.median(lib(X))
    ns, nr = n(S), n(R)
    return {"intensity (ours: KS)": ks(np.log1p(ns.mean(0)), np.log1p(nr.mean(0))),
            "variability (ours: KS)": ks(np.log1p(ns.var(0, ddof=1)), np.log1p(nr.var(0, ddof=1))),
            "sparsity by gene (ours: KS)": ks((S == 0).mean(0), (R == 0).mean(0)), "sparsity by cell (ours: KS)": ks((S == 0).mean(1), (R == 0).mean(1)),
            "global sparsity, |difference| in points": abs(100 * float((S == 0).mean()) - 100 * float((R == 0).mean()))}

def muscat_countsimqc(S, R, rng):
    """Crowell 2020 checked realism with a countsimQC report: these are its properties, with its KS statistic.
    Left out: edgeR/DESeq2 dispersions and TMM factors (R-only)."""
    es, er = edger_logcpm(S), edger_logcpm(R)
    gs, gr = sub(S.shape[1], 200, rng), sub(R.shape[1], 200, rng)
    cs, cr = sub(len(S), 200, rng), sub(len(R), 200, rng)
    keep = lambda M: M[:, M.std(0) > 0]
    return {"mean logCPM": ks(es.mean(0), er.mean(0)), "variance logCPM": ks(es.var(0, ddof=1), er.var(0, ddof=1)),
            "library size": ks(lib(S), lib(R)), "zeros per gene": ks((S == 0).mean(0), (R == 0).mean(0)), "zeros per cell": ks((S == 0).mean(1), (R == 0).mean(1)),
            "gene-gene Spearman": ks(corr_pairs(keep(es[:, gs]), "spearman"), corr_pairs(keep(er[:, gr]), "spearman")),
            "cell-cell Spearman": ks(corr_pairs(es[cs].T, "spearman"), corr_pairs(er[cr].T, "spearman"))}

def scdesign2(S, R, rng):
    """Sun 2021: MSE of gene-matched statistics and of gene-pair correlations, plus median iLISI in 2 PCs."""
    f = lambda X: (np.log10(1 + X.mean(0)), np.log10(1 + X.var(0, ddof=1)), X.std(0, ddof=1) / np.maximum(X.mean(0), 1e-12), (X == 0).mean(0))
    a, b = f(S), f(R); out = {n: float(np.mean((x - y) ** 2)) for n, x, y in zip(["gene mean", "gene variance", "gene CV", "gene zero proportion"], a, b)}
    ok = np.where((R == 0).mean(0) < 0.5)[0]; top = ok[np.argsort(-R[:, ok].mean(0))[:500]]
    if len(top) >= 10:
        out["gene-pair Pearson"] = float(np.mean((corr_pairs(S[:, top]) - corr_pairs(R[:, top])) ** 2))
        t = top[:120]; cs, cr = sub(len(S), 600, rng), sub(len(R), 600, rng)      # Kendall on fewer genes and cells, for time
        out["gene-pair Kendall"] = float(np.mean((kendall_pairs(S[cs][:, t]) - kendall_pairs(R[cr][:, t])) ** 2))
    out["miLISI shortfall (2 PCs)"] = project_lisi(S, R, rng, 2, how="median")
    return out

def scdesign3(S, R, rng):
    """Song 2024: eight KS distances, the correlation between gene-gene correlation matrices, and mean LISI.
    LISI is taken in the 50-PC space of the reference rather than on a UMAP of it."""
    ls, lr = np.log1p(S), np.log1p(R); top = np.argsort(-R.mean(0))[:100]
    gs, gr = corr_pairs(ls[:, top]), corr_pairs(lr[:, top])
    cs, cr = sub(len(S), 400, rng), sub(len(R), 400, rng); mu = lr.mean(0)
    pca = PCA(min(50, len(R) - 1, R.shape[1] - 1), random_state=SEED).fit(lr - mu)
    pd_ = lambda Z: np.sqrt(np.maximum(((Z[:, None, :] - Z[None, :, :]) ** 2).sum(-1), 0))[np.triu_indices(len(Z), 1)]
    return {"gene mean (log)": ks(ls.mean(0), lr.mean(0)), "gene variance (log)": ks(ls.var(0, ddof=1), lr.var(0, ddof=1)),
            "gene detection": ks((S > 0).mean(0), (R > 0).mean(0)), "gene-gene correlation, KS": ks(gs, gr),
            "1 - correlation of correlation matrices": 1.0 - float(np.corrcoef(gs, gr)[0, 1]),
            "log library size": ks(np.log(lib(S) + 1), np.log(lib(R) + 1)), "cell detection": ks((S > 0).mean(1), (R > 0).mean(1)),
            "cell-cell distance": ks(pd_(pca.transform(ls[cs] - mu)), pd_(pca.transform(lr[cr] - mu))),
            "cell-cell correlation": ks(corr_pairs(ls[cs].T), corr_pairs(lr[cr].T)),
            "mLISI shortfall (50 PCs)": project_lisi(S, R, rng, 50, how="mean")}

def zinbwave(S, R, rng):
    """Risso 2018 checked goodness of fit, not simulated data: fitted against observed mean count and zero
    probability per gene, shown as mean-difference plots. Here the simulated data stand in for the fitted
    values; the mean absolute difference is ours."""
    return {"mean count, log1p (ours: mean |difference|)": float(np.mean(np.abs(np.log1p(S.mean(0)) - np.log1p(R.mean(0))))),
            "zero probability (ours: mean |difference|)": float(np.mean(np.abs((S == 0).mean(0) - (R == 0).mean(0))))}

def spsimseq(S, R, rng):
    """Assefa 2020: distributions and "grid differences" over 1,000 bins of mean log-CPM. The paper plots them;
    the mean absolute grid difference and the KS distances are ours."""
    ls, lr = lncpm1(S) / np.log(2), lncpm1(R) / np.log(2)
    def grid(ys, yr):
        xs, xr = ls.mean(0), lr.mean(0); edges = np.linspace(min(xs.min(), xr.min()), max(xs.max(), xr.max()) + 1e-9, 1001)
        bs, br = np.digitize(xs, edges), np.digitize(xr, edges); d = []
        for k in np.intersect1d(bs, br): d.append(ys[bs == k].mean() - yr[br == k].mean())
        return float(np.mean(np.abs(d))) if d else float("nan")
    cv = lambda L: L.std(0, ddof=1) / np.maximum(L.mean(0), 1e-9)
    top = np.argsort(-R.mean(0))[:500]; cs, cr = sub(len(S), 300, rng), sub(len(R), 300, rng)
    return {"gene mean (ours: KS)": ks(ls.mean(0), lr.mean(0)), "gene variance (ours: KS)": ks(ls.var(0, ddof=1), lr.var(0, ddof=1)), "gene CV (ours: KS)": ks(cv(ls), cv(lr)),
            "mean-variance grid difference": grid(ls.var(0, ddof=1), lr.var(0, ddof=1)), "mean-zeros grid difference": grid((S == 0).mean(0), (R == 0).mean(0)),
            "gene-gene Pearson (ours: KS)": ks(corr_pairs(ls[:, top]), corr_pairs(lr[:, top])),
            "log library size (ours: KS)": ks(np.log(lib(S)), np.log(lib(R))), "zeros per cell (ours: KS)": ks((S == 0).mean(1), (R == 0).mean(1)),
            "cell-cell correlation (ours: KS)": ks(corr_pairs(ls[cs].T), corr_pairs(lr[cr].T))}

def simbench(S, R, rng):
    """Cao 2021: kernel-density two-sample statistic on 13 data properties. TMM factor and effective library
    size are left out (R-only); the remaining eleven are computed. Scaling to 0-1 across methods is done later."""
    ls, lr = lncpm1(S) / np.log(2), lncpm1(R) / np.log(2)
    hv = np.argsort(-lr.var(0))[:500]; cs, cr = sub(len(S), 500, rng), sub(len(R), 500, rng)
    z = lambda v: (v - v.mean()) / (v.std() + 1e-12)
    P = {"library size": (lib(S), lib(R)), "zeros per cell": ((S == 0).mean(1), (R == 0).mean(1)),
         "cell-cell correlation": (corr_pairs(ls[cs][:, hv].T, "spearman"), corr_pairs(lr[cr][:, hv].T, "spearman")),
         "gene mean": (ls.mean(0), lr.mean(0)), "gene variance": (ls.var(0), lr.var(0)), "scaled variance": (z(ls.var(0)), z(lr.var(0))),
         "zeros per gene": ((S == 0).mean(0), (R == 0).mean(0)),
         "gene-gene correlation": (corr_pairs(ls[cs][:, hv], "spearman"), corr_pairs(lr[cr][:, hv], "spearman")),
         "mean vs variance": (np.c_[ls.mean(0), ls.var(0)], np.c_[lr.mean(0), lr.var(0)]),
         "mean vs zeros": (np.c_[ls.mean(0), (S == 0).mean(0)], np.c_[lr.mean(0), (R == 0).mean(0)]),
         "library size vs zeros": (np.c_[np.log(lib(S)), (S == 0).mean(1)], np.c_[np.log(lib(R)), (R == 0).mean(1)])}
    return {k: kde_T(a, b, rng) for k, (a, b) in P.items()}

def crowell2023(S, R, rng):
    """Crowell 2023: KS distance on gene-, cell- and neighbourhood-level summaries. Local density factor, cell-specific
    mixing score, percent variance explained and silhouette are left out (R-only or need a grouping)."""
    ls, lr = lncpm1(S), lncpm1(R)
    gs, gr = sub(S.shape[1], 400, rng), sub(R.shape[1], 400, rng); cs, cr = sub(len(S), 200, rng), sub(len(R), 200, rng)
    cv = lambda L: L.std(0, ddof=1) / np.maximum(L.mean(0), 1e-9); keep = lambda M: M[:, M.std(0) > 0]
    def pcs(X):          # own PCA per dataset, as in the paper: log-normalised, 500 most variable genes, 50 PCs
        L = np.log1p(X / np.maximum(lib(X), 1)[:, None] * np.median(lib(X))); h = np.argsort(-L.var(0))[:500]
        return PCA(min(50, len(X) - 1, len(h) - 1), random_state=SEED).fit_transform(L[:, h] - L[:, h].mean(0))
    Zs, Zr = pcs(S), pcs(R)
    pd_ = lambda Z: np.sqrt(np.maximum(((Z[:, None, :] - Z[None, :, :]) ** 2).sum(-1), 0))[np.triu_indices(len(Z), 1)]
    def knn_occ(Z):
        k = max(2, int(0.05 * len(Z))); ix = NearestNeighbors(n_neighbors=k + 1).fit(Z).kneighbors(Z)[1][:, 1:]
        return np.bincount(ix.ravel(), minlength=len(Z)) / k
    return {"gene mean": ks(ls.mean(0), lr.mean(0)), "gene variance": ks(ls.var(0, ddof=1), lr.var(0, ddof=1)), "gene CV": ks(cv(ls), cv(lr)),
            "gene detection": ks((S > 0).mean(0), (R > 0).mean(0)),
            "gene-gene correlation": ks(corr_pairs(keep(ls[:, gs]), "spearman"), corr_pairs(keep(lr[:, gr]), "spearman")),
            "log library size": ks(np.log1p(lib(S)), np.log1p(lib(R))), "cell detection": ks((S > 0).mean(1), (R > 0).mean(1)),
            "cell-cell correlation": ks(corr_pairs(ls[cs].T, "spearman"), corr_pairs(lr[cr].T, "spearman")),
            "cell-cell distance": ks(pd_(Zs[cs]), pd_(Zr[cr])), "KNN occurrences": ks(knn_occ(Zs), knn_occ(Zr))}

# paper -> (function, the reference the paper itself compares against, the scope it works at)
PAPERS = {"Splatter 2017": (splatter, "fit", "type"), "SPARSim 2020": (sparsim, "fit", "type"), "muscat 2020 (countsimQC)": (muscat_countsimqc, "fit", "all"),
          "scDesign2 2021": (scdesign2, "heldout", "type"), "scDesign3 2024": (scdesign3, "heldout", "all"), "ZINB-WaVE 2018": (zinbwave, "fit", "all"),
          "SPsimSeq 2020": (spsimseq, "fit", "all"), "SimBench 2021": (simbench, "heldout", "type"), "Crowell 2023": (crowell2023, "fit", "all")}


def main():
    bench = sys.argv[1]; want = sys.argv[2:] or METHODS
    A, oA, genes = io.read_dir(BENCH / bench / "A"); B, oB, _ = io.read_dir(BENCH / bench / "B")
    sims = {"new real cells": {"fit": (B, oB), "heldout": (A, oA)}}        # the other half of the real data: what a perfect simulator would score
    rs = np.random.default_rng(SEED)
    ix = np.concatenate([rs.choice(v, len(v)) for v in oA.groupby("sample").indices.values()])
    sims["resampled fit cells"] = {"fit": (A[ix], oA.iloc[ix]), "heldout": (A[ix], oA.iloc[ix])}
    for m in want:
        d = BENCH / bench / f"sim_{m}"
        if d.exists():
            S, oS, _ = io.read_dir(d); sims[m] = {"fit": (S, oS), "heldout": (S, oS)}
    types = [t for t, n in oB.cell_type.value_counts().items() if n >= 300 and (oA.cell_type == t).sum() >= 300][:6]
    dense = lambda X, rows, rng, k: np.asarray(X[rows[sub(len(rows), k, rng)]].todense(), dtype=np.float64)
    rows = []
    for protocol, (Rm, oR) in {"fit": (A, oA), "heldout": (B, oB)}.items():
        for scope in ["all", "type"]:
            groups = [("all", None)] if scope == "all" else [(t, t) for t in types]
            for gname, t in groups:
                rng = np.random.default_rng(SEED)
                rr = np.arange(Rm.shape[0]) if t is None else np.where((oR.cell_type == t).values)[0]
                R = dense(Rm, rr, rng, 3000 if t is None else 2000)
                ok = R.sum(0) > 0
                for m, d in sims.items():
                    S_, oS = d[protocol]
                    sr = np.arange(S_.shape[0]) if t is None else np.where((oS.cell_type == t).values)[0]
                    if len(sr) < 50: continue
                    S = dense(S_, sr, np.random.default_rng(SEED + 1), 3000 if t is None else 2000)
                    for paper, (fn, own_protocol, own_scope) in PAPERS.items():
                        if scope != own_scope: continue
                        try: res = fn(S[:, ok], R[:, ok], np.random.default_rng(SEED + 2))
                        except Exception as e: print("failed", paper, m, gname, repr(e)[:100]); continue
                        for k, v in res.items():
                            rows.append(dict(benchmark=bench, protocol=protocol, own_protocol=own_protocol, scope=scope, group=gname, n_group=len(rr), paper=paper, measure=k, method=m, value=v))
                print(protocol, scope, gname, "done", flush=True)
    out = pd.DataFrame(rows); f = RESULTS / f"paper_metrics__{bench}.csv"
    if sys.argv[2:] and f.exists():          # a subset of methods was asked for: keep the other methods' rows
        old = pd.read_csv(f); out = pd.concat([old[~old.method.isin(set(out.method))], out], ignore_index=True)
    out.to_csv(f, index=False)
    print("wrote", RESULTS / f"paper_metrics__{bench}.csv", len(rows), "rows")


if __name__ == "__main__":
    main()
