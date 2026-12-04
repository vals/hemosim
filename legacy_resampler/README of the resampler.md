# hemosim

A fast, reference-anchored simulator of blood scRNA-seq counts with treatment-versus-control designs. One C++17 binary, no third-party libraries, no R.

Benchmark results against other simulators are in [Benchmark](../Benchmark.md). Why it is built this way is in *Designing a better simulator*, a note in the SPARSim assessment that is not in this repository and the prototype notes in `prototype/`.

## What kind of simulator this is

hemosim is closer to a resampling scheme than to a generative model, and comparisons with other simulators should be read with that in mind.

- **What it is.** A smoothed bootstrap in count space: draw a real cell, blend it with a few neighbours, thin the molecules. In the DE-benchmarking literature the nearest relatives are *plasmode* datasets (real data with a known signal added) and thinning-based signal planting (seqgendiff). With the blend switched off it is plain resampling.
- **How it relates to SPARSim.** SPARSim has two layers: a biological one (each gene's level in a cell is drawn from a gamma, independently of other genes) and a technical one (molecules are sampled without replacement down to the cell's library size). hemosim keeps the technical layer, which the assessment in *Results*, a note in the SPARSim assessment that is not in this repository found accurate, and replaces the biological layer with real cells and their neighbours. So it is SPARSim with the model of biology swapped for data. Both plant treatment effects the same way, as per-gene multipliers with known values.
- **What it shares with a simulator.** It produces cells that are not copies of reference cells, at a chosen depth, in a chosen design, with planted fold changes whose true values are known.
- **What it cannot do that fitted or mechanistic simulators can.**
  - Make more independent cells than the reference has molecules for (about twice the reference size before it loses to scVI; see [Benchmark](../Benchmark.md)).
  - Give ground truth for anything it did not plant: there are no true per-gene means, dispersions, trajectories or regulatory networks behind the cells.
  - Produce states that are not in the reference: an unseen cell type, a condition whose effect is more than a planted mean shift, a different mean–variance relationship.
- **How to read the benchmark.** On a held-out classifier test, plain resampling of the fit cells scores a perfect 0.50, so a resampling-like method beating fitted models there is expected rather than remarkable. The informative comparison is realism together with distance from the reference: resampled real cells are at (0.50, 0), hemosim at about (0.53–0.63, 0.72–0.94), scVI at (0.60–0.70, 0.85–0.97), where the second number is 1 for genuinely new cells.
- **When to use which.** For realistic counts like an existing blood dataset, at about its size, with known planted effects: hemosim. For many more cells than the reference, or cells drawn from a model you can interrogate: scVI or a parametric simulator. For ground truth about mechanisms (networks, trajectories): SymSim, scMultiSim or SERGIO, accepting that their counts do not look like real data.

## How it works

hemosim does not fit a parametric distribution to expression. It builds every simulated cell out of real UMIs from a small neighbourhood of similar real cells.

**Fit** (once per reference dataset):

1. For each cell type, embed all its cells: analytic Pearson residuals of the 2,000 most expressed genes, randomized PCA, keep the components above the Marchenko–Pastur noise edge, and shrink each score by its reliability so that noise dimensions do not count toward distance.
2. Find each cell's 16 nearest neighbours in that space, searching within the cell's own sample when that sample has at least 50 cells of the type, otherwise within its condition.
3. Calibrate cell-specific variation per cell type and gene (see below).
4. If a condition column is given, estimate per-cell-type log fold changes against the control, between-sample variance, and composition shifts, all from pseudobulks.

**Simulate** (per cell):

1. Pick a real anchor cell. Blend it with 3 of its neighbours using random Dirichlet weights. Neighbours as close as two noisy copies of one state would be keep full weight; weight decays with the excess distance. The anchor's own share is capped at 50%. Neighbours that earlier simulated cells have used least are preferred, so use is spread evenly over the reference.
2. Keep each neighbour's UMIs with probability `weight × target depth / neighbour depth`. Below 1 this is binomial thinning, which is exact Poisson sampling at the new depth, so no parametric count model is involved.
   - **Each real molecule goes to at most one simulated cell** (`simulate --molecules exclusive`, the default). Every molecule of the reference has a fixed pseudo-random position on a circle; each simulated cell that uses a source cell keeps the molecules in its own arc, and arcs do not overlap until the source cell is used up. Two simulated cells built from the same real cell then share its expression state but not its molecules, so by Poisson splitting their sampling noise is independent. Each cell's own distribution is unchanged. See [Molecule sharing between simulated cells](Molecule%20sharing%20between%20simulated%20cells.md).
   - **The variation that blending removes is put back** (`fit --restore 0.5`). A blend sits closer to the centre of its neighbourhood than a real cell does. Its deviation from that centre, in the denoised latent space, is stretched by the factor that restores the neighbourhood's own covariance (as in a variance-corrected smoothed bootstrap), and the shift is applied as per-gene multipliers through the gene loadings, with depth held fixed.
3. Cell-specific variation that blending would average away is put back in two ways:
   - **Sparse genes** (detected in under 15% of the cell type) are thinned per entry: a source cell's UMIs of that gene are kept or dropped as a unit, which preserves the detection rate and the distribution of non-zero counts.
   - **Other genes** get a gamma multiplier whose dispersion is calibrated so the simulator's own expected zero fraction matches the real one (or its variance, for genes that are almost never zero).
4. Planted donor and treatment effects enter as per-gene multipliers on the keep probability, so the ground-truth fold change is exact.

## Build

```bash
make
```

The binary goes to `~/sparsim-data/hemosim-build/hemosim` (set `BUILD=` to change). It needs only a C++17 compiler.

## Input and output format

A directory holding a cells × genes CSR count matrix as three NumPy files, plus two text tables:

| File | Content |
| --- | --- |
| `indptr.npy`, `indices.npy`, `data.npy` | CSR arrays, raw integer UMI counts |
| `obs.tsv` | one row per cell, with header; needs cell type and sample columns |
| `var.tsv` | header line `gene`, then one gene name per line |

Instead of the `.npy` arrays, a reference directory may hold `matrix.mtx` (genes × cells, as in 10x output; add `--mtx-cells-by-genes` to `fit` for the transpose). `simulate --mtx` also writes a `matrix.mtx` copy of the output.

`hemosim_io.py` converts to and from `.h5ad`:

```bash
python hemosim_io.py to-dir counts.h5ad ref_dir
```

```bash
python hemosim_io.py to-h5ad sim_dir sim.h5ad
```

## Use

Fit a model. `--condition` and `--control` are only needed for treatment-effect tables.

```bash
hemosim fit --in ref_dir --out model_dir --cell-type cell_type --sample sample --condition condition --control control
```

Replicate the reference design (same samples and conditions, any number of cells):

```bash
hemosim simulate --model model_dir --out sim_dir --n-cells 1000000
```

Simulate a treatment-versus-control experiment with known ground truth. Both arms are built from control cells; the treatment arm gets planted effects.

```bash
hemosim simulate --model model_dir --out sim_dir --design planted --treatment sepsis --effects shuffled --donors 6 --cells-per-donor 1000
```

Both arms draw on the reference's control cells only, so the molecule budget is the control cells: keep `2 × donors × cells-per-donor` at or below about twice their number (see Limits). `simulate` prints how many times over the request uses the reference cells it draws on, and warns past twice.

Options for the planted design:

| Option | Meaning |
| --- | --- |
| `--effects estimated` | plant the fold changes estimated for `--treatment` in the reference |
| `--effects shuffled` | move each gene's cross-cell-type effect profile to another gene of similar expression: realistic sizes and sharing, new affected genes |
| `--effects file:TSV` | your own table with columns `cell_type`, `gene`, `log2fc` |
| `--effects none` | a null experiment |
| `--effect-scale`, `--min-log2fc` | scale effects; zero out effects below a size |
| `--donors`, `--cells-per-donor`, `--paired` | design size; paired uses the same donors in both arms |
| `--donor-sd` | scale of the fresh donor effect added to each virtual donor |

Outputs in `sim_dir`: the count matrix, `obs.tsv` (cell type, donor, condition, the real sample each donor was built from, anchor cell), `truth.tsv` (planted log2 fold change per cell type and gene) and `truth_composition.tsv`.

`--molecules independent` switches off exclusive allocation (every simulated cell thins its source cells independently, as in earlier versions). `--balance` sets how strongly less-used neighbours are preferred (0 = not at all).

`--depth` scales sequencing depth. Depth can go down freely; going up beyond what the neighbourhood holds switches to Poisson resampling, which adds noise.

For a given fitted model, output is reproducible for a given `--seed` regardless of thread count. Fitting the same reference twice gives models that differ in the last decimal places of the latent coordinates (sums are accumulated per thread), so keep the model directory if you need to regenerate a simulation exactly. `sh tests/smoke.sh <model_dir>` checks that, plus depth scaling and the planted design.

## Limits

- **It needs a reference with enough cells.** Rare cell types with a few dozen cells per sample are blended over neighbours that are not very similar, and are the least realistic part of the output.
- **Simulated cells are made of real cells' UMIs.** Each is a thinned blend of four real cells, with at most half from one. Do not treat the output as privacy-preserving. Two `fit` settings move simulated cells closer to the real ones and should not be used to chase a classifier score: `--m` (fewer cells per blend) and `--anchor-cap-far` (keep more of an isolated anchor; off at the default 0.5).
- **More simulated cells than reference cells.** Exclusive allocation holds while the simulation asks for no more molecules than the reference has (about one simulated cell per reference cell at depth 1). Beyond that, molecules are reused and simulated cells built from the same real cells share sampling noise. On a held-out classifier test hemosim is ahead of scVI up to about twice the reference size and behind it, within cell types, at four times. For many times more cells than the reference, use a bigger reference or a generative model. `simulate` reports the ratio and warns past twice.
- **Planted effects are mean shifts.** The fold changes are exact ground truth, but cells with planted effects are not indistinguishable from real treated cells. For that, use the replicate design on a reference that contains the treated condition (no ground truth then).
- **Virtual donors are built from real ones.** With more virtual donors than real control samples, donors that share a base sample are correlated.
- **Estimated effects inherit the reference's confounding.** With three mice per arm, fold changes include sample-level technical differences such as depth.
- Defaults (`--m`, `--kernel`, `--burst-threshold`, `--dispersion-scale`) were tuned on the held-out half of one mouse blood dataset. `--restore` and `--balance` were tuned on small subsamples of the mouse dataset and of two of the four human PBMC datasets; the other two human datasets were never used for tuning. See [Benchmark](../Benchmark.md).
