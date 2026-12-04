# hemosim benchmark

**Question.** Is hemosim more realistic than other simulators for blood scRNA-seq with treatment-versus-control structure, and how fast is it?

**Short answer.** On held-out cells from one mouse and four human blood datasets (nine benchmarks):

- At the benchmark size (one simulated cell per reference cell) hemosim is more realistic than every other simulator tested, on every benchmark and in every cell type scored (75 of 75 against scVI, the closest competitor).
- **That does not hold for any number of cells.** hemosim reuses real molecules, so it cannot make more independent cells than the reference has. At twice the reference size it is still ahead of scVI; at four times scVI is more realistic within cell types (see *More cells than the reference*).
- A classifier separates SPARSim, Splat, muscat, SPsimSeq, SymSim, scMultiSim and scDesign3 from real cells with AUC 0.90–1.00, ZINB-WaVE with 0.79–0.85, scDesign2 with 0.68–0.88, scVI with 0.60–0.70, and hemosim with 0.53–0.63. Within cell types: scVI 0.63–0.84, hemosim 0.57–0.60.
- It is not at the ceiling set by resampling real cells (AUC 0.50).
- It is 40 to more than 3,000 times faster than the competitors, and 100 to 200 times faster than scVI on a GPU: one million cells in 18.5 seconds.
- Qualifications: of the GRN-based simulators only scMultiSim was tested (not SERGIO), and hemosim builds its cells out of real cells' molecules, so its cells sit closer to the reference than new real cells do.
- Scored with the realism measures the simulator papers themselves use, hemosim has the best mean rank on each of three benchmarks, but those measures barely separate the better simulators; see *How simulator papers measure realism*, a note in the SPARSim assessment that is not in this repository.

How hemosim works and how to run it: [README](../README.md).

## Setup

**Protocol.** In every dataset, each sample × cell type stratum is split 50/50 into a fit half and a held-out half. Simulators see only the fit half and its labels (cell type, sample, condition) and simulate one cell per fit cell. Everything is scored against the held-out half.

**Datasets.**

| Benchmark | Source | Design | Fit cells | Genes |
| --- | --- | --- | --- | --- |
| mouse compact | OMIX002221 | control, sepsis, sepsis + artesunate; 9 mice | 6,300 | 4,000 |
| mouse compact, 1k genes | same | same | 6,300 | 1,000 |
| mouse mid | same | same | 45,402 | 4,000 |
| mouse full | same | same | 45,402 | 23,722 |
| human SLE | GSE306378 | SLE vs healthy, 3 + 3 donors | 29,982 | 4,000 |
| human time course | GSE212093 | 3 subjects at day 0, 4 hours, day 7 | 29,971 | 4,000 |
| human flu | GSE165905 | influenza vaccination under antibiotics, 3 donors, day 0 / 1 / 30 | 17,158 | 4,000 |
| human H5N1 | GSE165903 | H5N1 vaccination, 4 donors, day 0 / 21 / 42 | 5,569 | 4,000 |
| human H5N1, 1k genes | same | same | 5,569 | 1,000 |

The human deposits have no cell type annotation, so their labels are 12 k-means clusters on expression PCs; every method gets the same labels. The mouse labels are 11 annotated cell types. Gene sets are the most expressed genes of each dataset.

**What hemosim was tuned on.**

- Cells per blend, kernel width, sparse-gene threshold and dispersion scale: the held-out half of the mouse dataset.
- Variance restoration strength and balance of reuse (added last): subsamples (3,000–4,500 fit cells) of the mouse, human SLE and human time course datasets.
- Human flu and human H5N1 were never used for tuning or for diagnosis. They were scored once with the final settings and are the clean tests.

**References.** *Real vs real*: the fit half against the held-out half. *Resampled real*: fit cells drawn with replacement, the fair best case for anything fitted on the fit half.

**Metrics.**

- **Classifier AUC**: gradient boosting on 30 PCs of log-normalized expression, simulated against held-out cells, 5-fold cross-validated. 0.5 is indistinguishable. Reported over all cells, and as the mean within cell types that have at least 300 held-out cells.
- **Shared gene–gene correlation**: correlation between the simulated and held-out gene–gene correlation matrices (1,000 most expressed genes, per cell type).
- **Correlation spectrum**: per cell type, the eigenvalues of the gene–gene correlation matrix (Pearson residuals, 1,000 most expressed genes), with simulated and held-out cells subsampled to equal numbers. Score: RMSE of log2(simulated / held-out) over the top 50; 0 is a perfect match. It catches a spectrum that is too flat (SPARSim's failure) as well as one that is too peaked. The resampled-real reference is not meaningful here: repeated cells inflate the leading eigenvalues.
- **Treatment effect**: correlation of per-cell-type pseudobulk log fold changes with those in held-out cells.
- **Nearest-neighbour distance ratio**: distance from simulated cells to their nearest fit cell, relative to the same for held-out cells. 1 means as far from the fit cells as new real cells are; 0 means copies.

**Competitors.** Eleven simulators. Each got the finest labels it can be fitted on. scVI 1.5.2 (30 latent dimensions, sample as batch, one posterior-predictive sample per fit cell, scVI's default training schedule on the GPU); scDesign3 (NB marginals, Gaussian copula per cell type); SPARSim as shipped and with its variability estimate repaired (see *Results*, a note in the SPARSim assessment that is not in this repository); Splat, fitted per label; scDesign2 (Gaussian copula, count marginals) and SPsimSeq (semi-parametric marginals, Gaussian copula), each fitted per label; muscat, fitted per condition with the reference's cell type proportions; ZINB-WaVE (10 factors). SymSim and scMultiSim are not fitted to a reference in the same sense: SymSim's own `BestMatchParams` picks, per label, the parameter set whose summary statistics are closest to the label's counts; scMultiSim simulates one population per label from its example gene regulatory network, with capture efficiency set so that the mean library size matches. Both simulate anonymous genes, which are mapped to real genes by expression rank, as for Splat.

## hemosim against scVI, all benchmarks

Classifier AUC against held-out cells, all cells / within cell type. Lower is better.

| Benchmark | Resampled real | hemosim | scVI | Cell types where hemosim is better |
| --- | --- | --- | --- | --- |
| mouse mid | 0.50 / 0.51 | **0.526 / 0.591** | 0.610 / 0.807 | 9 of 9 |
| mouse full | 0.50 / 0.51 | **0.537 / 0.599** | 0.627 / 0.841 | 9 of 9 |
| mouse compact | 0.50 / 0.51 | **0.555 / 0.580** | 0.646 / 0.669 | 2 of 2 |
| mouse compact, 1k genes | 0.51 / 0.51 | **0.567 / 0.582** | 0.636 / 0.641 | 2 of 2 |
| human time course | 0.50 / 0.50 | **0.561 / 0.600** | 0.632 / 0.725 | 12 of 12 |
| human SLE | 0.50 / 0.50 | **0.545 / 0.592** | 0.605 / 0.695 | 11 of 11 |
| human flu | 0.50 / 0.50 | **0.590 / 0.574** | 0.668 / 0.694 | 12 of 12 |
| human H5N1 | 0.49 / 0.51 | **0.628 / 0.572** | 0.691 / 0.653 | 9 of 9 |
| human H5N1, 1k genes | 0.48 / 0.49 | **0.615 / 0.565** | 0.704 / 0.633 | 9 of 9 |

- **hemosim is ahead on both measures on every benchmark, and in all 75 scored cell types.** On the two clean human tests it is ahead by 0.06–0.08 over all cells and 0.08–0.12 within cell types. The gap is largest on the large mouse benchmarks, where it is ahead by 0.2–0.35 in most of the less common cell types.
- **Other measures agree.** hemosim matches held-out cells better than scVI on shared gene–gene correlation, per-gene variance and treatment fold changes on all nine benchmarks (the fold-change margins are small). On zero fractions it is ahead on six, level on two and behind on one (human time course).
- **scVI's training matters.** With a faster schedule I used first (150 epochs, batch size 512) scVI scored much worse (for example 0.845 / 0.880 on human flu and 0.998 / 0.991 on human H5N1). The table uses scVI's defaults, which are fairer to it. scVI's architecture was not tuned.

### Seed replicates on human H5N1

The smallest dataset, repeated with 5 hemosim simulation seeds and 4 scVI training seeds. Mean (range):

| Benchmark | Measure | hemosim | scVI |
| --- | --- | --- | --- |
| human H5N1 | AUC, all cells | 0.626 (0.623–0.628) | 0.698 (0.683–0.720) |
| human H5N1 | AUC, within cell type | 0.581 (0.572–0.590) | 0.660 (0.634–0.689) |
| human H5N1, 1k genes | AUC, all cells | 0.605 (0.599–0.615) | 0.700 (0.685–0.716) |
| human H5N1, 1k genes | AUC, within cell type | 0.574 (0.565–0.580) | 0.651 (0.633–0.670) |

Every hemosim seed is ahead of every scVI seed on all four rows.

### What changed from the earlier version

An earlier version of hemosim (independent thinning, anchor share up to 0.7) was only level with scVI within cell types on human H5N1 (0.659 against 0.660). Two changes, both found and tuned on the tuning subsamples only, moved it:

| Version | Human H5N1 | Human flu | Nearest-neighbour distance ratio (H5N1 / flu) |
| --- | --- | --- | --- |
| earlier defaults | 0.653 / 0.654 | 0.620 / 0.632 | 0.64 / 0.82 |
| final defaults | 0.628 / 0.572 | 0.590 / 0.574 | 0.72 / 0.83 |

- **Each real molecule goes to at most one simulated cell, and reference cells are reused evenly.** Simulated cells that drew on the same real cell used to share molecules, which made the simulated set slightly redundant, and the classifier picked that up. See [Molecule sharing between simulated cells](Molecule%20sharing%20between%20simulated%20cells.md).
- **The between-cell variation that blending removes is put back** along the fitted latent directions.
- The anchor share went back from 0.7 to 0.5, so the final version is both more realistic on the classifier test and further from the reference cells than the earlier one.

Scores under the earlier defaults are kept in `results/previous_defaults/`.

### More cells than the reference

Everything above is at one simulated cell per fit cell, where each real molecule is used about once. Asking for more reuses molecules. On the three tuning subsamples (3,000–4,500 fit cells), against scVI drawing the same number of posterior-predictive samples per fit cell:

| Simulated cells per fit cell | hemosim, all cells | scVI, all cells | hemosim, within cell type | scVI, within cell type |
| --- | --- | --- | --- | --- |
| 1 | 0.59–0.60 | 0.67–0.70 | **0.57–0.60** | 0.68–0.74 |
| 2 | 0.59–0.62 | 0.66–0.71 | **0.69–0.75** | 0.71–0.77 |
| 4 | 0.59–0.66 | 0.68–0.72 | 0.83–0.90 | **0.73–0.81** |

- Over all cells hemosim stays ahead at every size tested.
- Within cell types its advantage shrinks to 0.02–0.04 at twice the reference size and is reversed at four times: simulated cells built from the same real molecules are too alike.
- This is a property of thinning, not of how the molecules are shared out. Spreading each simulated cell over 8 or 16 reference cells did not help (0.83–0.93 at four times). Generating fresh counts instead of reusing molecules was tried twice and not kept. A quick version (Poisson draws from smoothed neighbourhood profiles) scored 0.84–0.89 at one cell per fit cell. A proper version (rate from the anchor's neighbourhood profile moved to a variance-restored latent position, negative-binomial dispersion calibrated per gene and cell type) scored 0.77–0.79 within cell types at one cell per fit cell and 0.92–0.94 at four, worse than scVI at both sizes and worse than thinning itself at four. Narrowing its smoothing from 16 neighbours to 6 or 3 brought it to 0.71–0.78 at one cell per fit cell, still behind scVI. A hybrid (real molecules for the share the reference can supply without reuse, fresh counts for the rest) scored 0.76–0.81 at twice the reference size and 0.91–0.95 at four times, worse than plain thinning at both.
- scVI also gets easier to detect as more samples are drawn per cell, but more slowly.

So for a dataset up to about twice the size of the reference, use hemosim. For many times more cells than the reference, hemosim's cells are individually realistic but the set is redundant, and scVI is the better choice within cell types. Numbers: `results/oversampling_tuning_subsamples.csv`. These were not run on the clean test sets.

## Every method

Mouse compact benchmark:

![](../results/benchmark_compact.png)

| Method | AUC, all cells | AUC, within cell type | Shared correlation | Zero-fraction RMSE | Treatment effect correlation | Nearest-neighbour distance ratio |
| --- | --- | --- | --- | --- | --- | --- |
| real vs real | 0.501 | 0.502 | 0.927 | 0.007 | 0.927 | n/a |
| resampled real | 0.502 | 0.507 | 0.905 | 0.009 | 0.907 | 0 |
| **hemosim** | 0.555 | 0.580 | 0.915 | 0.010 | 0.920 | 0.77 |
| scVI | 0.646 | 0.669 | 0.912 | 0.012 | 0.897 | 0.92 |
| scDesign2 | 0.884 | 0.884 | 0.848 | 0.010 | 0.886 | 1.21 |
| SPARSim, repaired | 0.989 | 0.995 | 0.457 | 0.018 | 0.901 | 1.00 |
| SPsimSeq | 0.989 | 0.993 | 0.570 | 0.034 | 0.814 | 1.35 |
| muscat | 0.998 | 0.998 | 0.429 | 0.014 | 0.919 | 1.04 |
| SPARSim, as shipped | 0.998 | 0.999 | 0.247 | 0.135 | 0.836 | 4.21 |
| Splat | 0.999 | 1.000 | 0.416 | 0.049 | 0.903 | 1.17 |
| SymSim | 1.000 | 1.000 | 0.453 | 0.078 | 0.873 | 1.14 |
| scMultiSim | 1.000 | 1.000 | 0.429 | 0.139 | 0.870 | 1.87 |

Human flu and human H5N1, classifier AUC all cells / within cell type, and shared correlation:

| Method | Human flu, AUC | Human flu, correlation | Human H5N1, AUC | Human H5N1, correlation |
| --- | --- | --- | --- | --- |
| resampled real | 0.501 / 0.501 | 0.697 | 0.486 / 0.505 | 0.486 |
| **hemosim** | 0.590 / 0.574 | 0.741 | 0.628 / 0.572 | 0.526 |
| scVI | 0.668 / 0.694 | 0.718 | 0.691 / 0.653 | 0.508 |
| scDesign2 | 0.684 / 0.869 | 0.654 | 0.729 / 0.913 | 0.468 |
| ZINB-WaVE | not run | | 0.848 / 0.683 | 0.525 |
| SPARSim, repaired | 0.970 / 0.974 | 0.340 | 0.976 / 0.955 | 0.214 |
| SPsimSeq | 0.986 / 0.983 | 0.491 | 0.976 / 0.964 | 0.330 |
| muscat | 0.992 / 0.992 | 0.228 | 0.996 / 0.989 | 0.103 |
| Splat | 0.999 / 1.000 | 0.243 | 0.999 / 0.998 | 0.156 |
| SymSim | 1.000 / 1.000 | 0.237 | 0.999 / 0.998 | 0.161 |
| scMultiSim | 1.000 / 1.000 | 0.225 | 1.000 / 1.000 | 0.146 |

On 1,000 genes, the largest scDesign3 can fit in memory here:

| Method | Mouse compact 1k, AUC | Mouse, correlation | Human H5N1 1k, AUC | Human, correlation |
| --- | --- | --- | --- | --- |
| **hemosim** | 0.567 / 0.582 | 0.906 | 0.615 / 0.565 | 0.520 |
| scVI | 0.636 / 0.641 | 0.897 | 0.704 / 0.633 | 0.499 |
| ZINB-WaVE | 0.786 / 0.780 | 0.896 | 0.807 / 0.670 | 0.519 |
| scDesign3 | 0.958 / 0.967 | 0.648 | 0.903 / 0.956 | 0.358 |

On 2,000 genes of human H5N1, the most scDesign3 can safely be given here (62 minutes, 26 GB):

| Method | AUC, all cells / within cell type | Shared correlation |
| --- | --- | --- |
| **hemosim** | 0.626 / 0.578 | 0.525 |
| scVI | 0.666 / 0.637 | 0.506 |
| scDesign3 | 0.920 / 0.974 | 0.361 |

- SPARSim, Splat and muscat have no gene–gene dependence inside a label and are separated from real cells almost perfectly, on human data as on mouse.
- SymSim and scMultiSim, which generate cells from a specified model rather than from a fit to the data, are separated perfectly (AUC 1.000) and miss even the zero fractions (error 0.08–0.14 against 0.01 for hemosim). They are built for studying methods under known ground truth, not for imitating a dataset.
- scDesign2 is the best of the simulators fitted per label: its copula recovers most of the gene–gene correlation on the mouse benchmark (0.85), and a classifier separates it with AUC 0.88 there, 0.73 / 0.91 on human H5N1 and 0.68 / 0.87 on human flu. Over all cells it is close to scVI on human flu; within cell types it is far behind. SPsimSeq, also copula-based, is separated almost perfectly (0.98–0.99). scDesign3's copula recovers more of the correlation but its cells are still easy to tell apart.
- ZINB-WaVE reproduces the gene–gene correlation about as well as hemosim and scVI, but its cells are still clearly separable over all cells (0.79–0.85). On 4,000 genes it was run on human H5N1 only (88 minutes on 4 cores, 28 GB); on the 4,000-gene mouse benchmark an earlier run was stopped after 48 minutes without finishing.
- Treatment fold changes are reproduced about equally well by every method that is given the condition labels, except muscat on the human data (0.19–0.24 against 0.33–0.53 for the others).
- muscat needs every cell type in every sample. On human H5N1 it could only keep 8–10 of the 12 clusters and 2–3 samples per condition, so its score there is on a reduced design.

## Correlation spectrum

RMSE of log2(simulated / held-out) over the top 50 eigenvalues of the within-cell-type gene–gene correlation matrix, mean over cell types (lower is better):

| Method | Mouse compact | Human flu | Human H5N1 |
| --- | --- | --- | --- |
| real vs real | 0.059 | 0.039 | 0.066 |
| **hemosim** | 0.079 | 0.091 | 0.140 |
| scVI | 0.078 | 0.117 | 0.097 |
| ZINB-WaVE | not run | not run | 0.106 |
| scDesign2 | 0.274 | 0.353 | 0.409 |
| SymSim | 0.356 | 0.395 | 0.319 |
| SPsimSeq | 0.386 | 0.330 | 0.329 |
| SPARSim, as shipped | 0.631 | not run | not run |
| scMultiSim | 0.638 | 0.555 | 0.391 |
| SPARSim, repaired | 0.727 | 0.575 | 0.387 |
| Splat | 0.758 | 0.619 | 0.457 |
| muscat | 0.859 | 0.600 | 0.540 |

![](../results/spectra_blood_compact.png)

- The real-vs-real floor is 0.04–0.07. Across all benchmarks, hemosim scores 0.08–0.14 and scVI 0.08–0.18; both follow the held-out spectrum closely.
- SPARSim (0.39–0.73), Splat, muscat and scMultiSim have spectra that drop to the noise level after the first few components: they lack the gene–gene structure within a label.
- scDesign3 is the worst method on both 1,000-gene benchmarks (0.93 on mouse compact 1k, 0.50 on human H5N1 1k).

## Planted treatment effects

A planted design builds both arms from control samples and multiplies the treatment arm's per-gene keep probabilities by the planted fold change. Checked on the mouse full benchmark with the final defaults, with 30,000 and 36,000 simulated cells drawn from 14,600 control cells. That is 2.1 and 2.5 times the control cells' molecule budget, so cells within these simulations share molecules; it does not affect whether the planted truth is recovered.

- **Ground truth is recovered.** Pseudobulk log fold changes of the simulated arms against the planted values: correlation 0.97–0.99, slope 0.98–1.02, RMSE 0.17–0.44 log2 units, about the size of the spread of the null genes. This holds for effects estimated from the reference and for effects shuffled onto new genes.
- **Planted cells are not real treated cells.** A classifier separates cells with planted sepsis effects from real held-out sepsis cells with AUC 0.997–0.999. Two real sepsis mice are also separable from each other (0.94–0.96), but the planted arm is further away than another mouse is.

So the planted mode is a DE benchmark with exact per-gene truth on realistic control cells. It is not a model of how treatment changes cells. For realistic treated cells use the replicate design, which is what the tables above measure.

## Speed

Apple M4 Pro, idle machine, final defaults.

| Task | Time |
| --- | --- |
| fit, 45,402 cells × 23,722 genes | 4.2 s, 1.5 GB peak |
| fit, human SLE, 29,982 cells × 4,000 genes | 2.8 s |
| simulate 100,000 cells × 23,722 genes, 1 thread | 10.8 s (9,300 cells/s) |
| simulate 1,000,000 cells × 23,722 genes, 8 threads | 18.5 s including writing 12 GB (54,000 cells/s), 3.3 GB peak |

Exclusive molecule allocation costs nothing in speed (timed side by side on a loaded machine: 20.7 s exclusive, 23.6 s independent). Note that a million cells from 45,402 reference cells is 22 times the reference size, far past the point where the simulated cells are independent of each other (see *More cells than the reference*); the timing shows throughput, not a recommended use.

Fit plus simulation, same input:

| Benchmark | hemosim | scVI (GPU) | Others |
| --- | --- | --- | --- |
| mouse compact, 6,300 cells | 1.1 s | 136 s | Splat 49 s, SPARSim 136 s, muscat 154 s, scMultiSim 295 s, SymSim 350 s, SPsimSeq 1,291 s (4 cores, 20 GB), scDesign2 2,019 s (4 cores) |
| mouse compact, 1k genes | 0.6 s | 134 s | scDesign3 867 s (one core, 18 GB), ZINB-WaVE 1,391 s (4 cores, 14 GB) |
| mouse mid, 45,402 cells | 4.7 s | 514 s | |
| mouse full, 45,402 cells × 23,722 genes | 5.3 s | 1,093 s | |
| human SLE, 29,982 cells | 3.4 s | 552 s | |
| human flu, 17,158 cells | 2.8 s | 507 s | Splat 109 s, muscat 278 s, SPARSim 348 s, SymSim 817 s, scMultiSim 835 s, scDesign2 3,531 s (4 cores), SPsimSeq 5,532 s (2 cores) |
| human H5N1, 5,569 cells | 1.3 s | 171 s | Splat 52 s, muscat 83 s, SPARSim 180 s, scMultiSim 313 s, SymSim 519 s, SPsimSeq 1,696 s, scDesign2 3,150 s, ZINB-WaVE 5,253 s (4 cores, 28 GB) |
| human H5N1, 1k genes | 0.8 s | 120 s | ZINB-WaVE 1,473 s, scDesign3 1,836 s |
| human H5N1, 2k genes | about 1 s | 129 s | scDesign3 3,701 s (one core, 26 GB) |

## What this does and does not show

- **It is made of real molecules.** Each simulated cell is a thinned blend of 4 real cells, with at most half from one. Its nearest-neighbour distance ratio is 0.72–0.94 (lowest on the smallest dataset), against 0.85–0.97 for scVI: its cells sit closer to real fit cells than held-out cells do. Resampled real cells, which are exact copies, score a perfect 0.50 on the classifier test, so that test alone cannot tell realism from copying; read it together with this ratio. The final changes improved the classifier score without lowering the ratio. The output is not privacy-preserving.
- **One simulated cell per reference cell is the natural size.** At that size each real molecule is used about once. Beyond about twice that, scVI is more realistic within cell types. The nine benchmarks are all at one simulated cell per fit cell.
- **Tuning.** The mouse comparisons are tilted toward hemosim, and so, to a lesser degree, are human SLE and human time course (subsamples of them were used to find and tune the last two changes). Human flu and human H5N1 are not.
- **Not at the ceiling.** Resampled real cells score 0.50; hemosim scores 0.53–0.63 overall and 0.57–0.60 within cell types.
- **Labels.** Human cell types here are unsupervised clusters, not curated annotations.
- **Missing comparisons.** scDesign3 was scored on 1,000 genes (one mouse and one human benchmark) and on 2,000 genes of human H5N1. Its memory grew from 17.8 GB at 1,000 genes to 26.1 GB at 2,000, so 4,000 genes would need 40–45 GB and over two hours, which I did not risk on this 64 GB machine. Its score did not improve with more genes (0.90 / 0.96 at 1,000, 0.92 / 0.97 at 2,000). ZINB-WaVE was scored on 1,000 genes on those two and on 4,000 genes on human H5N1. SPARSim, Splat and muscat were scored on one mouse and two human benchmarks. scDesign2, SPsimSeq, SymSim and scMultiSim were scored on the same three benchmarks, per label. SERGIO, the other GRN-based simulator, was not tried. The standard human dataset for this question (Kang et al. 2018, interferon-β-stimulated PBMC) was not available locally and is not included.
- **Between-sample variation** in hemosim's output is 1–19% higher than in held-out cells, less than the inflation that resampled real cells show (9–33%). It is the second layer of sampling noise any fitted simulator carries.

## Running the competitors safely

scDesign3's memory grows with the number of genes (3.5 GB at 100 genes, 8.5 GB at 400, 18.2 GB at 1,000 on 6,300 cells; 26.1 GB at 2,000 genes on 5,569 cells). The growth flattens above 1,000 genes, so 4,000 genes would need about 40–45 GB rather than the 68 GB a straight line through the first three points gives; still too close to this machine's 64 GB to run. An unguarded run with 10 workers exhausted this machine's 64 GB and caused two kernel watchdog panics on 1 December 2026. Use `bench/run_scdesign3_safe.sh` (or `bench/run_r_safe.sh` for any R simulator), which caps R's memory and kills the process tree if its memory, the system's free memory, or a time limit is crossed. The plain runner refuses to start scDesign3 without `R_MAX_VSIZE` set.

Scores: `results/benchmark_scores.csv`; per-method detail in `results/*__*.json`; per-cell-type comparison with scVI in `results/per_type_hemosim_vs_scvi_default.csv` (`bench/per_type.py`); seed replicates in `results/seed_replicates_h5n1.csv` (`bench/seed_replicates.py`); trial settings on the tuning subsamples in `results/tuning_trials/`; planted checks in `results/planted_check.json`.
