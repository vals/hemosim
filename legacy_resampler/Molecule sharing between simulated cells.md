# Molecule sharing between simulated cells

Why hemosim's cells were detectable within cell types on small references, and the fix. Diagnosed on the tuning subsamples only (`bench/diagnose_small.py`, `diagnose_redundancy.py`, `diagnose_spectrum.py`). Results are in [[Benchmark]].

## The symptom

On small references the earlier hemosim was only level with scVI within cell types (classifier AUC about 0.67–0.72 for both). Raising the anchor's share or blending fewer cells helped, but both move simulated cells toward copies of real ones.

## What the classifier was seeing

Three observations on one cluster of the human SLE subsample:

- **Per gene, nothing was wrong.** Per-gene variances and zero fractions of simulated cells matched held-out cells.
- **The simulated set had too much variance in noise directions.** In a PCA of simulated plus held-out cells, simulated cells had 1.4–1.8 times the variance of held-out cells along components 9–30. The eigenvalues of the simulated set's own covariance in that range were 10–17% above those of real cells, while its total variance was slightly lower. A set of cells with a broader noise spectrum at the same total variance behaves like a set with fewer independent cells.
- **It did not come from the residual model.** Turning the gamma residual or the per-entry thinning off changed nothing. Blending 2 cells made it worse (ratio 2.2), blending 8 made it better (1.2).

So the simulated cells were redundant with each other. Each real cell is the anchor of one simulated cell and a neighbour in about three others. With independent thinning, all of them draw overlapping subsets of the same molecules, so they share sampling noise. Real cells never share sampling noise.

Counter-intuitively, the cells flagged most were those whose anchors had the closest neighbours, the "best" blends: they are the most evenly mixed and so share the most.

## The fix: split, don't resample

**Poisson splitting.** If a count is Poisson and each molecule is assigned to one of several parts at random, the parts are independent Poisson counts. So if simulated cells that use the same real cell take disjoint subsets of its molecules, their sampling noise is independent, while each cell's own distribution is exactly what binomial thinning gives.

- **Exclusive arcs.** Every molecule of the reference gets a fixed pseudo-random position on a circle (a hash of the seed and its index). A simulated cell that wants a fraction p of a source cell keeps the molecules in an arc of length p. Arcs of successive users are laid end to end, so they overlap only once the source cell is used up. This is one hash and one compare per molecule, the same cost as before.
- **Balanced reuse.** On its own that removed only part of the excess, because about 30% of all molecule requests fell on over-used cells: hubs of the neighbour graph, and shallow cells asked to supply deep ones. Blends are now planned in order, and each simulated cell prefers the neighbours that earlier cells have used least.

Effect on the two test clusters (classifier AUC, simulated against held-out):

| Version | Cluster 09 | Cluster 06 | Noise variance ratio, PCs 9–30 |
| --- | --- | --- | --- |
| independent thinning | 0.75 | 0.82 | 1.63 / 1.76 |
| exclusive arcs | 0.70 | 0.74 | 1.42 / 1.53 |
| exclusive arcs + balanced reuse | 0.65 | 0.61 | 1.00 / 1.11 |
| scVI | 0.74 | 0.73 | 1.05 / 1.18 |

## What it means

- **A thinning simulator has a molecule budget.** One simulated cell per reference cell at the reference's depth uses each real molecule about once. That is the size at which the output can be a set of independent cells. Ask for more and molecules must be reused; the simulated cells are then individually fine but not independent of each other. Measured on the tuning subsamples, the within-cell-type classifier AUC goes from 0.57–0.60 at one simulated cell per fit cell to 0.69–0.75 at two and 0.83–0.90 at four, where scVI (0.73–0.81) is better.
- **The budget cannot be engineered around inside thinning.** Using more reference cells per simulated cell did not help, and neither did changing which molecules repeat users get. The only way past it is fresh noise from a model of the expression state. Two such models were tried and both lost. Poisson draws from smoothed neighbourhood profiles scored 0.84–0.89 within cell types at one cell per fit cell. A calibrated negative-binomial generator around a variance-restored latent position scored 0.77–0.79 at one and 0.92–0.94 at four, against scVI's 0.68–0.74 and 0.73–0.81. Its cells are not copies (nearest-neighbour distance ratio 0.90–0.93) but a low-rank model of the state leaves too much of a real cell out, and several cells generated around one anchor are nearly the same cell. Mixing the two (real molecules up to the budget, fresh counts beyond it) was worse than plain thinning at two and four times the reference size (0.76–0.81 and 0.91–0.95), so adding model-generated counts to real ones hurts more than reusing molecules does. Past the budget the problem becomes the one scVI solves, and scVI solves it better.
- **This is a realism gain that is not copying.** The nearest-neighbour distance to the reference did not fall. It let the anchor share go back from 0.7 to 0.5.
- **Marginal checks cannot see this.** Every per-gene and per-cell statistic was already right. Only a test on the joint distribution of the simulated set found it.
- What remains shared between simulated cells built from the same real cell is that cell's own expression state, which is the point of anchoring on real cells.

The companion change, putting back the between-cell variation that blending averages away, is described in [[261201 - SPARSim simulator assessment/hemosim/README]].
