# hemosim

A generative simulator of blood scRNA-seq count data with treatment-versus-control designs. It is fitted to a reference dataset once, and then simulates as many cells as asked for, under a design you choose, with the ground truth written next to the counts. Written in C++, no R, one binary.

How realistic and how fast it is, against eleven other simulators: [Benchmark](Benchmark.md). A draft paper on hemosim and the benchmark is in [paper/](paper/) ([PDF](paper/main.pdf)). In short:

- **Realism.** On held-out cells from five blood datasets, a classifier separates its cells from real ones with AUC 0.56–0.64 over all cells and 0.62–0.74 within cell types. The best other simulator on each benchmark scores 0.68–0.92 and 0.67–0.97; most score above 0.95.
- **Speed.** Fitting 45,402 cells × 23,722 genes takes 8 seconds; simulating a million cells takes 23 seconds on 8 threads.
- **Truth.** Planted fold changes are recovered from the simulated counts with correlation 0.90–0.996 and slope 0.96–1.03.

## What kind of simulator this is

A simulator in the sense of Splat, SPARSim, muscat, scDesign2 or SymSim: a probability model of counts with parameters, from which every count is drawn. The model's parameters are estimated from a reference, as SPARSim, muscat and the scDesign family do. Nothing in the output is a reference cell's count or molecule.

What that buys, compared with resampling real cells or with posterior sampling from a neural network such as scVI:

- **Design controls.** Number of donors, cells per donor, paired or unpaired arms, sequencing depth, cell type composition, batches.
- **Planted effects with known truth.** Which genes change under treatment, in which cell types, by how much: fitted from the reference, moved to other genes, drawn at random, read from a file, or none. Every simulated experiment comes with a truth table.
- **Dials on the noise.** Donor-to-donor variation, cell-to-cell programme variation and gene-level overdispersion can each be scaled or switched off.
- **Any number of cells.** Cells are draws from a distribution, so a million cells from a 45,000-cell reference are a million different cells.

An earlier attempt in this folder produced cells by thinning and blending the molecules of real cells. That is a resampling scheme, not a simulator, and it is kept only for reference in `legacy_resampler/`.

## The model

Everything is per cell type $t$. A cell belongs to a donor $s$, who belongs to a condition.

**Mean expression.** The expected share of gene $g$ in a cell of donor $s$ is

$$b_{sg} \propto p_{g} \cdot c_{g}^{\text{cond}(s)} \cdot d_{sg}$$

- $p_g$: the cell type's baseline profile.
- $c_g^{\text{cond}}$: a multiplier per condition. This is the treatment effect on the mean. It is a gamma-Poisson posterior mean, shrunk toward 1 where a gene has few counts.
- $d_{sg}$: a donor multiplier, shrunk toward 1 only weakly (a prior worth 5 counts). Stronger shrinkage makes the cells a little harder to tell from real ones, but it makes the donors of a condition too alike relative to the difference between conditions, and tests on the simulated data then call too many genes (see [Benchmark](Benchmark.md)). The gene's between-donor variance $\tau^2_g$ is estimated from the reference donors with sampling noise removed and shrunk toward the trend over genes of similar expression.

**New donors.** Real donors do not differ gene by gene at random: the genes that are high in one donor are high together, and they are high in several cell types at once (sex, HLA and interferon genes, for example). A new donor's log multipliers are therefore a random combination of the reference donors' fitted log deviations from their condition, with the same weights in every cell type, rescaled per gene so that the variance across new donors is $\tau^2_g$. `--donor-effects independent` draws them independently per gene instead (log-normal with variance $\tau^2_g$), which is the usual simulator assumption and is easier for a classifier to spot (see [Benchmark](Benchmark.md)).

**Cell state.** Cells of one type are not all alike: they differ along gene programmes (activation, interferon response, cell cycle, differentiation). The model has $d$ latent axes $z$, with gene loadings $V$, acting in Pearson-residual space. For a cell with library size $L$ and $m_g = L\, b_{sg}$:

$$\mu_g = \max\!\Big(m_g + \big(a_g + \textstyle\sum_k z_k V_{kg}\big)\sqrt{m_g + m_g^2/\theta},\;\; 0.05\, m_g\Big), \quad \text{rescaled to sum to } L$$

- The axes come from a singular value decomposition of the Pearson residuals of the 2,000 most expressed genes. Only axes whose variance exceeds the Marchenko–Pastur noise edge are kept (up to 40).
- A fitted axis has more variance than the programme behind it, because it also carries sampling noise. The signal variance $S_k$ of each axis is recovered from its sample variance with the spiked-covariance formula, and simulated states are scaled to $S_k$.
- Loadings for every gene, not only the top 2,000, come from regressing its residuals on the latent scores.

**Distribution of states.** The state of a cell is $(z, \log L)$ jointly, so that library size and expression programme stay coupled. Its distribution within a donor is a kernel density estimate over the fitted latent positions of that donor's cells: draw a position, shrink it by $\sqrt{1-h^2}$ and add Gaussian noise of relative width $h$ (default 0.1), which keeps the variance. A new donor takes the state distribution of a reference donor.

- The bandwidth $h$ is a dial: toward 0 the states are the reference cells' fitted positions, toward 1 a single Gaussian.
- A small $h$ is enough because the fitted positions are already blurred. Each one is a cell's true state plus the estimation noise of a few thousand counts, and the rescaling to $S_k$ removes the excess variance but not the blur. So a simulated state is never a reference cell's true state, even at $h = 0$.
- On the tuning data, realism improved steadily from $h = 0.3$ down to $0.1$ and was flat below that, while simulated cells stayed as far from the reference cells as new real cells are (see [Benchmark](Benchmark.md)).
- A Gaussian mixture with a few broad components is available as `--state-model mixture`. It is fully parametric and less realistic.

**Counts.** Given $\mu_g$, the count is gamma-Poisson (negative binomial):

$$y_g \sim \text{Poisson}(\mu_g\, \gamma_g), \qquad \gamma_g \sim \text{Gamma}(\text{mean } 1,\; \text{CV}^2 = \phi_g)$$

$\phi_g$ is set per gene and cell type so that the model's expected fraction of zeros equals the observed one (by variance for genes that are almost never zero). There is no separate zero inflation.

The model file holds $p$, the multipliers, $\tau^2$, $a$, $V$, $S$, the latent positions and $\phi$. It holds no counts.

## What you can control

| Control | Option | Default |
| --- | --- | --- |
| Design | `--design replicate` (the reference's donors and conditions) or `experiment` (new control and treated donors) | replicate |
| Number of cells | `--n-cells` (replicate), `--donors`, `--cells-per-donor` (experiment) | as the reference; 3 × 2,000 per arm |
| Paired arms | `--paired`: the same donors in both arms | unpaired |
| Donor-to-donor variation | `--donor-sd`: scale on the fitted between-donor sd; 0 = identical donors | 1 |
| Structure of donor effects | `--donor-effects structured` (combinations of the reference donors' deviations, shared across cell types) or `independent` (per gene) | structured |
| Treatment effect | `--effects estimated` (the fitted effect of `--treatment`), `shuffled` (the fitted effect sizes on other genes of similar expression), `random` (`--de-prob`, `--de-lfc-sd`), `file:TSV`, `none` | estimated |
| Effect size | `--effect-scale`, `--min-log2fc` | 1, 0 |
| Change in cell states under treatment | `--state-shift on\|off`: treated cells take the treated donors' state distribution | on (with estimated effects) |
| Batches | `--batches`, `--batch-sd`: a per-gene factor per batch, crossed with condition | 1 batch |
| Cell type composition | `--composition TSV`, `--types A,B,...` | the base donor's |
| Sequencing depth | `--depth` | 1 |
| Programme variation | `--latent-scale`: 0 = every cell of a type and donor has the same expected profile | 1 |
| Overdispersion | `--dispersion-scale`: 0 = Poisson | 1 |
| Smoothing of the state density | `--bandwidth` | 0.1 |
| Reproducibility | `--seed`; the output does not depend on `--threads` | 1 |

What comes out of an experiment, besides the counts:

- `obs.tsv`: cell type, donor, condition, batch, the reference donor whose state distribution was used, the library size drawn for the cell.
- `truth.tsv`: for every cell type and gene, the control expression, the planted log2 fold change, the fold change relative to the cell's total (planting an effect on one gene moves the share of all others a little), the fold change of the population mean including any shift in cell states, and the dispersion.
- `batches.tsv`: the log2 factor of every gene in every batch.
- `--latent` adds `latent.npy`, the latent state of every cell.

Not offered: trajectories, spatial structure, other modalities, more than two arms in one experiment.

## Build

```bash
make
```

One binary, `~/sparsim-data/hemosim-build/hemosim` (set `BUILD` to change). C++17, no dependencies. The one dense matrix product uses BLAS where there is one (Accelerate on macOS; `BLAS="-DHEMOSIM_CBLAS -lopenblas"` elsewhere) and a plain loop otherwise.

```bash
make test
```

```bash
sh tests/smoke.sh <model_dir>
```

## Input and output format

A directory with

- `obs.tsv`: one row per cell, with a header. Columns for cell type (`cell_type`), sample or donor (`sample`) and, for treatment designs, condition.
- `var.tsv`: a header line, then one gene per line.
- counts as a cells × genes CSR matrix in `indptr.npy`, `indices.npy`, `data.npy`, or as `matrix.mtx` (genes × cells, as 10x writes it).

Counts must be raw UMI counts. Cell types must be assigned beforehand; the model is fitted within each type. Output has the same layout. `hemosim_io.py` converts to and from `.h5ad`:

```bash
python hemosim_io.py to-dir counts.h5ad ref_dir
```

```bash
python hemosim_io.py to-h5ad sim_dir sim.h5ad
```

## Use

Fit once:

```bash
hemosim fit --in ref_dir --out model_dir --condition condition --control healthy
```

A copy of the reference's design (same donors, same conditions, new cells):

```bash
hemosim simulate --model model_dir --out sim_dir
```

Ten times as many cells:

```bash
hemosim simulate --model model_dir --out sim_dir --n-cells 500000
```

An experiment with the reference's own treatment effect, 6 new donors per arm:

```bash
hemosim simulate --model model_dir --out sim_dir --design experiment --treatment SLE --donors 6 --cells-per-donor 3000
```

A differential expression benchmark with known truth: 10% of genes changed per cell type, paired design, two batches:

```bash
hemosim simulate --model model_dir --out sim_dir --design experiment --effects random --de-prob 0.1 --de-lfc-sd 1 --donors 4 --paired --batches 2
```

A null experiment (for false positive rates), at half the sequencing depth:

```bash
hemosim simulate --model model_dir --out sim_dir --design experiment --effects none --donors 8 --depth 0.5
```

## Limits

- **It needs a reference with cell type labels**, and it is only as good as they are: the model is fitted within each label.
- **New donors borrow a reference donor's distribution of cell states.** Their mean expression is new (drawn from the between-donor variance); their mix of states is not. With few reference donors, the directions in which new donors can differ are few as well: with three reference donors per condition there are only a handful.
- **Treatment acts on the mean, plus an optional shift in states.** A planted effect multiplies a gene's expected expression in every cell of the type. With `--effects estimated` the treated donors' state distribution is used as well. Effects that exist only in a subset of cells can be simulated only that way.
- **Small cell types get a simple model.** Below 30 cells there are no latent axes, only the profile, donor effects and overdispersion.
- **The classifier can still tell.** See [Benchmark](Benchmark.md) for how far the simulated cells are from held-out real cells.

## Files

- `src/`: `fit.hpp` (estimation), `model.hpp` (the model and how a cell is drawn), `sim.hpp` (designs, effects, output), `main.cpp` (command line).
- `prototype/`: the Python prototype the model was developed with, and checks (`check_truth.py`, `check_donors.py`, `compare_models.py`).
- `bench/`: the benchmark against other simulators.
- `legacy_resampler/`: the earlier thinning resampler, its notes and its benchmark.
