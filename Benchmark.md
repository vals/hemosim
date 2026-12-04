# hemosim benchmark

**Question.** Is hemosim more realistic than other simulators for blood scRNA-seq with treatment-versus-control structure, does it give the control a simulator is for, and how fast is it?

**Short answer.** hemosim is a generative simulator: a fitted probability model of counts, with a design you set and the truth written out (see [README](README.md)). On held-out cells from one mouse and four human blood datasets (ten benchmarks):

- **It is more realistic than every other simulator tested, on every benchmark.** A classifier separates its cells from held-out real cells with AUC 0.56–0.64 over all cells and 0.62–0.74 within cell types. The best other simulator on each benchmark (scDesign2, ZINB-WaVE or scDesign3) scores 0.68–0.92 and 0.67–0.97. SPARSim, Splat, muscat, SPsimSeq, SymSim and scMultiSim score 0.95–1.00.
- **On the two human datasets that were never used for tuning** it scores 0.560 / 0.649 (human flu) and 0.630 / 0.665 (human H5N1). The next best simulators there: scDesign2 0.684 / 0.869 and ZINB-WaVE 0.848 / 0.683.
- **Planted effects are in the data.** In simulated experiments with new donors, the pseudobulk fold changes match the truth table with correlation 0.90–0.996 and slope 0.96–1.03, on all five datasets.
- **It is fast.** Fitting 45,402 cells × 23,722 genes takes 8 seconds; one million cells take 23 seconds on 8 threads. That is 30 to more than 2,000 times faster than the other simulators on the same input.
- **Where it is weak.** In contrasts with a weak treatment effect, tests on its replicate simulations call 1.2–1.4 times as many significant genes as tests on held-out data. Simulations several times larger than the reference are easier to tell from real cells than reference-sized ones. A classifier can still tell its cells from real ones (resampled real cells score 0.50). Simulated new donors are no easier to tell from real donors than real donors are from each other in the human data, but they are in the mouse data.
- **Two reference lines that are not simulators.** scVI (posterior sampling from a neural network) scores 0.61–0.70 / 0.63–0.84; hemosim is ahead of it over all cells on all ten benchmarks and within cell types on eight. The thinning resampler that was the first hemosim scores 0.53–0.63 / 0.57–0.60, closer to real cells than anything else, because its cells are made of real molecules. Neither lets you set a design or plant an effect with known truth.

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
| human H5N1, 1k and 2k genes | same | same | 5,569 | 1,000 and 2,000 |

The human deposits have no cell type annotation, so their labels are 12 k-means clusters on expression PCs; every method gets the same labels. The mouse labels are 11 annotated cell types. Gene sets are the most expressed genes of each dataset.

**What hemosim was tuned on.**

- The model and its constants were developed on subsamples (3,000–4,500 fit cells) of the mouse, human SLE and human time course datasets, and checked on those three datasets in full.
- Human flu and human H5N1 were not used to choose anything about how single cells are modelled. They were scored three times, each time after a default had been changed on the tuning data alone; all three scores are given under *Choices and what they cost*.
- One problem was first seen on these two datasets: too many significant genes in weak contrasts. Its cause was then found, and the setting that reduces it chosen, on human time course. So for the count of significant genes, human flu and human H5N1 are not a blind test.

**References.** *Real vs real*: the fit half against the held-out half. *Resampled real*: fit cells drawn with replacement, the best case for anything fitted on the fit half.

**Metrics.**

- **Classifier AUC**: gradient boosting on 30 PCs of log-normalized expression, simulated against held-out cells, 5-fold cross-validated. 0.5 is indistinguishable. Reported over all cells, and as the mean within cell types that have at least 300 held-out cells.
- **Shared gene–gene correlation**: correlation between the simulated and held-out gene–gene correlation matrices (1,000 most expressed genes, per cell type).
- **Correlation spectrum**: per cell type, the eigenvalues of the gene–gene correlation matrix (Pearson residuals, 1,000 most expressed genes), with simulated and held-out cells subsampled to equal numbers. Score: RMSE of log2(simulated / held-out) over the top 50; 0 is a perfect match. The resampled-real reference is not meaningful here: repeated cells inflate the leading eigenvalues.
- **Treatment effect**: correlation of per-cell-type pseudobulk log fold changes with those in held-out cells.
- **Nearest-neighbour distance ratio**: distance from simulated cells to their nearest fit cell, relative to the same for held-out cells. 1 means as far from the fit cells as new real cells are; 0 means copies.

**Other simulators.** Each got the finest labels it can be fitted on. scDesign3 (NB marginals, Gaussian copula per cell type); SPARSim as shipped and with its variability estimate repaired (see *Results*, a note in the SPARSim assessment that is not in this repository); Splat, fitted per label; scDesign2 (Gaussian copula, count marginals) and SPsimSeq (semi-parametric marginals, Gaussian copula), each fitted per label; muscat, fitted per condition with the reference's cell type proportions; ZINB-WaVE (10 factors). SymSim and scMultiSim are not fitted to a reference in the same sense: SymSim's own `BestMatchParams` picks, per label, the parameter set whose summary statistics are closest to the label's counts; scMultiSim simulates one population per label from its example gene regulatory network, with capture efficiency set so that the mean library size matches. Both simulate anonymous genes, which are mapped to real genes by expression rank, as for Splat. SERGIO was run on one benchmark the same way. What each of them lets you control is in *Simulator controls*, a note in the SPARSim assessment that is not in this repository.

**Not simulators, shown for reference.** scVI 1.5.2 (30 latent dimensions, sample as batch, one posterior-predictive sample per fit cell, default training on the GPU), and the thinning resampler in `legacy_resampler/`.

## All benchmarks

Classifier AUC against held-out cells, all cells / within cell type. Lower is better; resampled real cells score 0.50 / 0.50.

| Benchmark | hemosim | Best other simulator | Other simulators scored | scVI (reference) | Thinning resampler (reference) |
| --- | --- | --- | --- | --- | --- |
| human flu | **0.560 / 0.649** | scDesign2 0.684 / 0.869 | 8 | 0.668 / 0.694 | 0.590 / 0.574 |
| human H5N1 | **0.630 / 0.665** | ZINB-WaVE 0.848 / 0.683 | 9 | 0.691 / 0.653 | 0.628 / 0.572 |
| human H5N1, 1k genes | **0.621 / 0.631** | ZINB-WaVE 0.807 / 0.670 | 2 | 0.704 / 0.633 | 0.615 / 0.565 |
| human H5N1, 2k genes | **0.642 / 0.645** | scDesign3 0.920 / 0.974 | 1 | 0.666 / 0.637 | 0.626 / 0.578 |
| human SLE | **0.563 / 0.666** | none run | 0 | 0.605 / 0.695 | 0.545 / 0.592 |
| human time course | **0.594 / 0.703** | none run | 0 | 0.632 / 0.725 | 0.561 / 0.600 |
| mouse compact | **0.597 / 0.622** | scDesign2 0.884 / 0.884 | 8 | 0.646 / 0.669 | 0.555 / 0.580 |
| mouse compact, 1k genes | **0.595 / 0.619** | ZINB-WaVE 0.786 / 0.780 | 5 | 0.636 / 0.641 | 0.567 / 0.582 |
| mouse mid | **0.598 / 0.739** | none run | 0 | 0.610 / 0.807 | 0.526 / 0.591 |
| mouse full | **0.606 / 0.739** | none run | 0 | 0.627 / 0.841 | 0.537 / 0.599 |

On the three tuning subsamples, where scDesign2 was also run:

| Subsample | hemosim | scDesign2 | scVI (reference) |
| --- | --- | --- | --- |
| human SLE, 2,969 fit cells | **0.659 / 0.708** | 0.747 / 0.938 | 0.675 / 0.711 |
| human time course, 4,411 fit cells | **0.651 / 0.682** | 0.800 / 0.927 | 0.697 / 0.739 |
| mouse, 4,476 fit cells | **0.745 / 0.699** | 0.807 / 0.907 | 0.668 / 0.678 |

- **hemosim is ahead of every other simulator on both measures on every benchmark where one was run.** The other simulators could not be run on the large benchmarks in reasonable time or memory; on those the comparison is with scVI only.
- **By cell type** (all 13 rows above together), hemosim has the lower AUC in 37 of 39 cell types against scDesign2, 22 of 23 against repaired SPARSim, 14 of 20 against ZINB-WaVE, and in all of them against scDesign3 (20), muscat (19), SPARSim as shipped (23), Splat (23), SPsimSeq (23), SymSim (25) and scMultiSim (25).
- **ZINB-WaVE is the closest within cell types** (0.683 against 0.665 on human H5N1), and far behind over all cells (0.848 against 0.630). It has no design controls beyond its covariates and took 88 minutes and 28 GB on that benchmark.
- **Against the scVI reference**, hemosim is ahead over all cells on all ten benchmarks and within cell types on eight; scVI is ahead within cell types on human H5N1 at 4,000 and 2,000 genes (0.653 against 0.665, 0.637 against 0.645). On the mouse subsample scVI is ahead on both (0.668 / 0.678 against 0.745 / 0.699). By cell type, over all 13 rows, hemosim is ahead in 67 of 100.

**How much a score moves with the random seed.** Human H5N1, the smallest benchmark, refitted and resimulated; mean and range.

| Benchmark | Measure | hemosim, 5 seeds | scVI (reference), 3 seeds |
| --- | --- | --- | --- |
| human H5N1 | AUC, all cells | 0.638 (0.630–0.650) | 0.700 (0.683–0.720) |
| human H5N1 | AUC, within cell type | 0.652 (0.642–0.665) | 0.663 (0.634–0.689) |
| human H5N1, 1k genes | AUC, all cells | 0.609 (0.599–0.620) | 0.698 (0.685–0.716) |
| human H5N1, 1k genes | AUC, within cell type | 0.626 (0.607–0.637) | 0.657 (0.633–0.670) |

- Scores move by about ±0.01 with the seed. Every gap to another simulator in the table above is several times that.
- The main table shows seed 1, which for hemosim within cell types on human H5N1 (0.665) is the worst of the five. Within cell types on human H5N1, hemosim and scVI are not distinguishable.

## Every method

Mouse compact:

![](results/benchmark_compact.png)

| Method | AUC, all cells | AUC, within cell type | Shared correlation | Spectrum RMSE | Zero-fraction RMSE | Treatment effect correlation | Nearest-neighbour distance ratio |
| --- | --- | --- | --- | --- | --- | --- | --- |
| real vs real | 0.501 | 0.502 | 0.927 | 0.059 | 0.007 | 0.927 | n/a |
| resampled real cells | 0.502 | 0.507 | 0.905 | 0.287 | 0.009 | 0.907 | 0.00 |
| **hemosim** | 0.597 | 0.622 | 0.907 | 0.072 | 0.009 | 0.900 | 0.86 |
| scDesign2 | 0.884 | 0.884 | 0.848 | 0.274 | 0.010 | 0.886 | 1.21 |
| SPsimSeq | 0.989 | 0.993 | 0.570 | 0.386 | 0.034 | 0.814 | 1.35 |
| SPARSim, repaired | 0.989 | 0.995 | 0.457 | 0.727 | 0.018 | 0.901 | 1.00 |
| muscat | 0.998 | 0.998 | 0.429 | 0.859 | 0.014 | 0.919 | 1.04 |
| SPARSim, as shipped | 0.998 | 0.999 | 0.247 | 0.631 | 0.135 | 0.836 | 4.21 |
| Splat | 0.999 | 1.000 | 0.416 | 0.758 | 0.049 | 0.903 | 1.17 |
| SymSim | 1.000 | 1.000 | 0.453 | 0.356 | 0.078 | 0.873 | 1.14 |
| scMultiSim | 1.000 | 1.000 | 0.429 | 0.638 | 0.139 | 0.870 | 1.87 |
| scVI (not a simulator) | 0.646 | 0.669 | 0.912 | 0.078 | 0.012 | 0.897 | 0.92 |
| thinning resampler (not a simulator) | 0.555 | 0.580 | 0.915 | 0.079 | 0.010 | 0.920 | 0.77 |

Human flu:

| Method | AUC, all cells | AUC, within cell type | Shared correlation | Spectrum RMSE | Zero-fraction RMSE | Treatment effect correlation | Nearest-neighbour distance ratio |
| --- | --- | --- | --- | --- | --- | --- | --- |
| real vs real | 0.495 | 0.499 | 0.762 | 0.039 | 0.005 | 0.584 | n/a |
| resampled real cells | 0.501 | 0.501 | 0.697 | 0.424 | 0.006 | 0.500 | 0.74 |
| **hemosim** | 0.560 | 0.649 | 0.723 | 0.064 | 0.007 | 0.496 | 0.92 |
| scDesign2 | 0.684 | 0.869 | 0.654 | 0.353 | 0.006 | 0.511 | 1.06 |
| SPARSim, repaired | 0.970 | 0.974 | 0.340 | 0.575 | 0.007 | 0.503 | 0.87 |
| SPsimSeq | 0.986 | 0.983 | 0.491 | 0.330 | 0.024 | 0.467 | 1.21 |
| SPARSim, as shipped | 0.990 | 0.986 | 0.279 | 0.512 | 0.011 | 0.503 | 0.94 |
| muscat | 0.992 | 0.992 | 0.228 | 0.600 | 0.017 | 0.238 | 0.99 |
| Splat | 0.999 | 1.000 | 0.243 | 0.619 | 0.070 | 0.529 | 1.01 |
| SymSim | 1.000 | 1.000 | 0.237 | 0.395 | 0.085 | 0.486 | 1.07 |
| scMultiSim | 1.000 | 1.000 | 0.225 | 0.555 | 0.088 | 0.478 | 2.07 |
| scVI (not a simulator) | 0.668 | 0.694 | 0.718 | 0.117 | 0.010 | 0.525 | 0.93 |
| thinning resampler (not a simulator) | 0.590 | 0.574 | 0.741 | 0.091 | 0.007 | 0.562 | 0.83 |

Human H5N1:

| Method | AUC, all cells | AUC, within cell type | Shared correlation | Spectrum RMSE | Zero-fraction RMSE | Treatment effect correlation | Nearest-neighbour distance ratio |
| --- | --- | --- | --- | --- | --- | --- | --- |
| real vs real | 0.490 | 0.504 | 0.561 | 0.066 | 0.008 | 0.402 | n/a |
| resampled real cells | 0.486 | 0.505 | 0.486 | 0.503 | 0.009 | 0.325 | 0.00 |
| **hemosim** | 0.630 | 0.665 | 0.508 | 0.084 | 0.011 | 0.336 | 0.78 |
| ZINB-WaVE | 0.848 | 0.683 | 0.525 | 0.106 | 0.010 | 0.332 | 0.89 |
| scDesign2 | 0.729 | 0.913 | 0.468 | 0.409 | 0.010 | 0.320 | 1.05 |
| SPARSim, repaired | 0.976 | 0.955 | 0.214 | 0.387 | 0.011 | 0.326 | 0.86 |
| SPsimSeq | 0.976 | 0.964 | 0.330 | 0.329 | 0.032 | 0.282 | 1.24 |
| SPARSim, as shipped | 0.988 | 0.975 | 0.189 | 0.373 | 0.017 | 0.324 | 0.89 |
| muscat | 0.996 | 0.989 | 0.103 | 0.540 | 0.045 | 0.194 | 0.90 |
| SymSim | 0.999 | 0.998 | 0.161 | 0.319 | 0.090 | 0.287 | 1.11 |
| Splat | 0.999 | 0.998 | 0.156 | 0.457 | 0.052 | 0.332 | 0.98 |
| scMultiSim | 1.000 | 1.000 | 0.146 | 0.391 | 0.097 | 0.292 | 1.96 |
| scVI (not a simulator) | 0.691 | 0.653 | 0.508 | 0.097 | 0.015 | 0.366 | 0.85 |
| thinning resampler (not a simulator) | 0.628 | 0.572 | 0.526 | 0.140 | 0.011 | 0.384 | 0.72 |

On 1,000 genes, the largest scDesign3 can fit in memory here (mouse compact, then human H5N1):

| Method | AUC, all cells | AUC, within cell type | Shared correlation | Spectrum RMSE | Zero-fraction RMSE | Treatment effect correlation | Nearest-neighbour distance ratio |
| --- | --- | --- | --- | --- | --- | --- | --- |
| **hemosim**, mouse | 0.595 | 0.619 | 0.891 | 0.100 | 0.011 | 0.923 | 0.90 |
| ZINB-WaVE, mouse | 0.786 | 0.780 | 0.896 | 0.268 | 0.010 | 0.907 | 0.97 |
| scDesign3, mouse | 0.958 | 0.967 | 0.648 | 0.928 | 0.015 | 0.926 | 1.33 |
| SymSim, mouse | 1.000 | 1.000 | 0.199 | 0.597 | 0.115 | 0.847 | 1.20 |
| SERGIO, mouse | 1.000 | 1.000 | 0.028 | 0.646 | 0.202 | -0.020 | 1.87 |
| scMultiSim, mouse | 1.000 | 1.000 | 0.417 | 0.559 | 0.114 | 0.863 | 1.22 |
| scVI (not a simulator), mouse | 0.636 | 0.641 | 0.897 | 0.095 | 0.013 | 0.907 | 0.92 |
| **hemosim**, human | 0.621 | 0.631 | 0.502 | 0.093 | 0.010 | 0.507 | 0.80 |
| ZINB-WaVE, human | 0.807 | 0.670 | 0.519 | 0.110 | 0.008 | 0.539 | 0.90 |
| scDesign3, human | 0.903 | 0.956 | 0.358 | 0.499 | 0.013 | 0.505 | 1.24 |
| scVI (not a simulator), human | 0.704 | 0.633 | 0.499 | 0.097 | 0.012 | 0.566 | 0.88 |

On 2,000 genes of human H5N1, the most scDesign3 can safely be given here (62 minutes, 26 GB): hemosim 0.642 / 0.645, scDesign3 0.920 / 0.974, scVI 0.666 / 0.637.

- **Simulators without gene–gene dependence inside a label** (SPARSim, Splat, muscat) are separated from real cells almost perfectly, on human data as on mouse.
- **SymSim, scMultiSim and SERGIO**, which generate cells from a specified model rather than from a fit to the data, are separated perfectly and miss even the zero fractions (error 0.08–0.20 against 0.01 for hemosim). They are built for studying methods under a known mechanism, not for imitating a dataset.
- **scDesign2 is the best of the simulators fitted per label.** Its copula recovers much of the gene–gene correlation, but within cell types a classifier separates it with 0.87–0.94. SPsimSeq and scDesign3, also copula-based, are separated almost perfectly.
- **hemosim matches the correlation structure about as well as the two references do**: shared correlation within 0.01–0.02 of scVI's on every benchmark, and a spectrum error of 0.06–0.17 against 0.08–0.18 for scVI and 0.04–0.07 for real against real.
- **Distance to the fit cells.** hemosim's cells are a little closer to the fit cells than new real cells are on the small datasets (ratio 0.78–0.92; scVI 0.85–0.93, ZINB-WaVE 0.89, repaired SPARSim 0.86–1.00) and as far as new real cells on the large ones (0.99–1.04). Any model fitted to a small sample carries that sample's noise in its parameters.
- **muscat** needs every cell type in every sample. On human H5N1 it could only keep 8–10 of the 12 clusters and 2–3 samples per condition, so its score there is on a reduced design.

## Correlation spectrum

![](results/spectra_blood_compact.png)

- The spectrum error is in the *Spectrum RMSE* column above. The real-vs-real floor is 0.04–0.07; hemosim scores 0.06–0.10 on the 4,000-gene compact and human benchmarks and 0.16–0.17 on mouse mid and full.
- SPARSim, Splat, muscat and scMultiSim have spectra that drop to the noise level after the first few components: they lack the gene–gene structure within a label.
- scDesign2 (0.27–0.41) and SPsimSeq (0.33–0.39) have too much or too little in the leading components. scDesign3 is the worst method on both 1,000-gene benchmarks.

## Treatment effects in the replicate design

The replicate design re-creates the reference's own donors and conditions. For every contrast and cell type, against held-out cells (`bench/de_effects.py`): correlation of pseudobulk fold changes; share of the held-out top 100 genes recovered; correlation of per-gene test statistics (Welch t on per-donor pseudobulks); number of genes with |t| > 4 relative to held-out; AUC of a treatment-vs-control classifier trained on simulated cells and tested on real cells; and the simulated-vs-real classifier AUC for treated cells. *Real fit cells* is the fit half scored the same way.

Human flu (2 contrasts, 12 cell types):

| Method | Fold-change correlation | Top-100 recall | Test statistic correlation | Significant genes, ratio to held-out | Transfer AUC | AUC, treated cells |
| --- | --- | --- | --- | --- | --- | --- |
| real fit cells | 0.59 | 0.50 | 0.24 | 1.00 | 0.92 | |
| **hemosim** | 0.51 | 0.42 | 0.18 | 1.49 | 0.92 | 0.66 |
| scDesign2 | 0.53 | 0.42 | 0.21 | 1.13 | 0.91 | 0.95 |
| SPARSim, repaired | 0.51 | 0.41 | 0.20 | 1.19 | 0.90 | 0.95 |
| SPsimSeq | 0.48 | 0.37 | 0.16 | 1.39 | 0.88 | 0.97 |
| SPARSim, as shipped | 0.51 | 0.41 | 0.20 | 1.21 | 0.85 | 0.97 |
| muscat | 0.26 | 0.22 | 0.08 | 13.71 | 0.70 | 0.99 |
| Splat | 0.54 | 0.35 | 0.21 | 1.13 | 0.87 | 1.00 |
| SymSim | 0.49 | 0.30 | 0.21 | 1.30 | 0.82 | 1.00 |
| scMultiSim | 0.48 | 0.31 | 0.21 | 1.13 | 0.69 | 1.00 |
| scVI (not a simulator) | 0.53 | 0.44 | 0.21 | 1.19 | 0.92 | 0.65 |
| thinning resampler (not a simulator) | 0.57 | 0.48 | 0.23 | 1.11 | 0.92 | 0.57 |

Human H5N1 (2 contrasts, 9 cell types):

| Method | Fold-change correlation | Top-100 recall | Test statistic correlation | Significant genes, ratio to held-out | Transfer AUC | AUC, treated cells |
| --- | --- | --- | --- | --- | --- | --- |
| real fit cells | 0.46 | 0.32 | 0.15 | 0.97 | 0.86 | |
| **hemosim** | 0.39 | 0.24 | 0.11 | 1.65 | 0.86 | 0.71 |
| ZINB-WaVE | 0.38 | 0.27 | 0.12 | 1.10 | 0.86 | 0.69 |
| SPARSim, repaired | 0.36 | 0.24 | 0.11 | 1.04 | 0.81 | 0.91 |
| SPARSim, as shipped | 0.36 | 0.24 | 0.11 | 0.96 | 0.78 | 0.94 |
| scDesign2 | 0.39 | 0.26 | 0.13 | 1.08 | 0.81 | 0.95 |
| SPsimSeq | 0.33 | 0.21 | 0.11 | 1.01 | 0.80 | 0.96 |
| Splat | 0.38 | 0.22 | 0.14 | 0.89 | 0.81 | 0.96 |
| muscat | 0.25 | 0.20 | 0.07 | 16.96 | 0.66 | 0.96 |
| SymSim | 0.33 | 0.20 | 0.13 | 1.08 | 0.76 | 0.99 |
| scMultiSim | 0.33 | 0.20 | 0.13 | 1.00 | 0.65 | 1.00 |
| scVI (not a simulator) | 0.41 | 0.27 | 0.12 | 0.97 | 0.86 | 0.65 |
| thinning resampler (not a simulator) | 0.44 | 0.29 | 0.11 | 1.30 | 0.86 | 0.58 |

The other three datasets, hemosim against real fit cells (scVI in brackets):

| Dataset | Fold-change correlation | Top-100 recall | Test statistic correlation | Significant genes, ratio to held-out | AUC, treated cells |
| --- | --- | --- | --- | --- | --- |
| human SLE | 0.80 vs 0.87 (0.82) | 0.66 vs 0.73 (0.69) | 0.59 vs 0.71 (0.61) | 0.87 vs 1.00 (0.94) | 0.65 (0.65) |
| human time course | 0.52 vs 0.59 (0.57) | 0.45 vs 0.50 (0.47) | 0.40 vs 0.45 (0.42) | 1.19 vs 0.97 (1.03) | 0.72 (0.68) |
| mouse compact | 0.88 vs 0.91 (0.89) | 0.65 vs 0.71 (0.69) | 0.73 vs 0.76 (0.72) | 0.75 vs 0.86 (0.75) | 0.64 (0.66) |

- **Which genes change, and by how much, is reproduced about as well as by the other fitted simulators**: fold-change correlation and top-100 recall are within 0.03 of scDesign2 and ZINB-WaVE, and a treatment classifier trained on hemosim's cells works on real cells as well as one trained on real cells.
- **hemosim's treated cells are by far the most realistic among the simulators** (0.64–0.72, against 0.69–1.00).
- **It calls too many genes when the effect is weak.** On the vaccination contrasts (human flu, human H5N1, day 7 of the time course), where held-out data has about 50–80 genes with |t| > 4 per cell type, hemosim's replicate simulation has 1.2–1.4 times as many in total. The table's ratio is the mean over cell types, which weighs cell types with few significant genes as much as the others, and comes to 1.5–1.7. The other fitted simulators have 1.0–1.1 times as many in total. Where the effect is strong (SLE, 4 hours after vaccination, sepsis) hemosim has 0.74–0.86 times as many, the real fit cells 0.86–1.00, scVI 0.75–0.93.

**Why, and what was done about it.** With three or four donors per condition, the condition effect is itself estimated from those donors. A model that shrinks each donor toward the condition mean, and keeps the condition effect whole, makes the donors of a condition too alike relative to the difference between conditions. On the human time course (day 7 against day 0, 450 significant genes in held-out data and 436 in the real fit half), the count in the simulation went 545, 620, 765 as the donor prior went 1, 5, 20 counts (means of three seeds). Drawing donor effects from their posterior instead of using the posterior mean did not change it; a gene-specific prior made it worse (1,130). The default is now 5 (`--donor-prior`): going to 1 costs up to 0.04 in within-cell-type classifier AUC on the smallest datasets, 5 costs 0.00–0.03.

**Is the spread between donors right?** Donor-to-donor standard deviation of log pseudobulk expression within a condition, as a ratio to the same in held-out cells, by the gene's pseudobulk count (`bench/donor_spread.py`; 1 is right):

| Dataset | Method | 5–20 counts | 20–100 | 100–1,000 | over 1,000 |
| --- | --- | --- | --- | --- | --- |
| human flu | real fit cells | 0.97 | 1.00 | 0.99 | 0.95 |
| | **hemosim** | 1.00 | 1.04 | 1.00 | 0.95 |
| | scDesign2 | 1.48 | 1.30 | 1.05 | 1.10 |
| | SPARSim, repaired | 1.29 | 1.21 | 1.06 | 0.94 |
| | scVI (not a simulator) | 0.95 | 1.03 | 0.96 | 0.95 |
| human H5N1 | real fit cells | 0.98 | 0.97 | 0.98 | 0.95 |
| | **hemosim** | 1.02 | 1.02 | 0.92 | 0.98 |
| | scDesign2 | 1.60 | 1.25 | 1.06 | 0.98 |
| | SPARSim, repaired | 1.35 | 1.19 | 1.04 | 0.99 |
| | scVI (not a simulator) | 1.04 | 1.01 | 0.94 | 0.98 |
| human SLE | real fit cells | 1.02 | 0.98 | 0.97 | 0.95 |
| | **hemosim** | 1.02 | 1.07 | 1.03 | 0.91 |
| human time course | real fit cells | 1.03 | 1.01 | 0.99 | 0.94 |
| | **hemosim** | 1.01 | 1.08 | 1.11 | 0.98 |
| mouse compact | real fit cells | 0.93 | 1.05 | 1.06 | 1.02 |
| | **hemosim** | 0.89 | 1.13 | 1.12 | 1.04 |
| | scDesign2 | 1.36 | 1.36 | 1.23 | 1.04 |

- With the final setting the donors of a condition are as far apart as real ones (0.89–1.13). scDesign2 and SPARSim, which fit each sample separately, spread weakly expressed genes too far.
- So the remaining excess of significant genes is not donors that are too alike. On human flu, the standard errors of the tests match held-out data in every expression bin, and the differences between condition means are a little larger (median 0.28 against 0.25 log2 at 20–100 counts, 0.21 against 0.17 at 100–1,000; `bench/sig_by_count.py`). My reading, not tested further: the fitted condition effect carries the sampling noise of the fit cells, and simulating adds a second layer of sampling noise on top.

## Simulated experiments

`--design experiment` makes new control and treated donors and plants an effect. Checked per dataset with `bench/experiment_check.py`, the first contrast of each, as many donors per arm as the reference has.

**The planted truth is in the counts.** Random effects on 10% of genes (log2 fold change sd 1), no donor variation, paired arms. Pseudobulk fold change of the simulated arms against `truth.tsv`, per cell type:

| Dataset | Cell types | Correlation with truth | Slope | RMSE of planted genes (log2) | Spread of unaffected genes (log2) |
| --- | --- | --- | --- | --- | --- |
| human flu | 12 | 0.966–0.996 | 0.96–1.03 | 0.09–0.26 | 0.09–0.24 |
| human H5N1 | 8 | 0.984–0.993 | 0.97–1.00 | 0.12–0.19 | 0.12–0.19 |
| human SLE | 10 | 0.986–0.996 | 0.98–1.01 | 0.08–0.16 | 0.10–0.16 |
| human time course | 11 | 0.897–0.989 | 0.97–1.01 | 0.14–0.47 | 0.15–0.25 |
| mouse compact | 2 | 0.987–0.989 | 0.99–1.00 | 0.15–0.17 | 0.16 |

The error on planted genes is the same size as the sampling spread of unaffected genes: the effects are exact, and what is left is counting noise.

**Are simulated treated cells of new donors like real treated cells?** Classifier AUC within cell type against held-out treated cells, mean over cell types, with `--effects estimated`:

| Candidate | Human flu | Human H5N1 | Human SLE | Human time course | Mouse compact |
| --- | --- | --- | --- | --- | --- |
| real treated cells, fit half | 0.50 | 0.51 | 0.50 | 0.51 | 0.51 |
| replicate design, the reference's treated donors | 0.66 | 0.64 | 0.67 | 0.75 | 0.65 |
| experiment, new donors, treated arm | 0.95 | 0.98 | 0.97 | 0.89 | 0.93 |
| same, treated cells keep the control state distribution (`--state-shift off`) | 0.97 | 0.98 | 0.98 | 0.93 | 0.99 |
| same, no donor variation (`--donor-sd 0`) | 0.83 | 0.79 | 0.85 | 0.79 | 0.81 |
| experiment, control arm (no effect at all) | 0.99 | 0.94 | 1.00 | 0.99 | 1.00 |
| real control cells, fit half | 0.97 | 0.82 | 1.00 | 0.99 | 1.00 |
| **one real treated donor against the other real donors** | 1.00 | too few cells | 0.99 | 0.96 | 0.90 |
| **one simulated new donor against the real donors** | 0.96 | 1.00 | 0.97 | 0.93 | 0.96 |

- **New donors are easy to tell from the reference's donors, and so are real donors from each other.** That is the yardstick: one real treated donor against the others scores 0.90–1.00. A simulated new donor scores 0.93–0.97 on the human datasets where the yardstick could be computed, at or below it. In the mouse data it scores 0.96 against 0.90: inbred mice differ less from each other than the simulated ones do from them.
- **The treatment effect is doing its job.** Without it (control arm) the cells are as far from real treated cells as real control cells are.
- **The shift in cell states matters** where treatment changes what the cells are doing: 0.89 against 0.93 on the 4-hour time point, 0.93 against 0.99 in sepsis.
- The yardstick rests on few cell types (one to nine per dataset), because it needs enough cells of one donor in a cell type.

**Donor effects have structure.** With independent per-gene donor effects (`--donor-effects independent`, what muscat and splatPop assume), one simulated donor scored 0.977 against the real donors on human time course, above the real-donor yardstick of 0.955. With combinations of the reference donors' deviations, shared across cell types (the default), 0.92–0.93.

## Simulation size

A generative simulator can be asked for any number of cells. On the three tuning subsamples, simulating one, two and four cells per fit cell and scoring against the same held-out cells:

Mean classifier AUC within cell type (`bench/oversample_grouped.py`):

| Simulated cells per fit cell | hemosim | scVI (reference) | Thinning resampler (reference) | hemosim, siblings kept together | scVI, siblings kept together |
| --- | --- | --- | --- | --- | --- |
| 1 | 0.68–0.71 | 0.68–0.74 | 0.57–0.60 | 0.66–0.68 | 0.68–0.74 |
| 2 | 0.77–0.80 | 0.71–0.77 | 0.69–0.75 | 0.71–0.76 | 0.70–0.76 |
| 4 | 0.82–0.88 | 0.73–0.81 | 0.83–0.90 | 0.78–0.84 | 0.72–0.80 |

*Siblings kept together*: simulated cells that come from the same fitted position (hemosim) or the same fit cell (scVI) are put in the same cross-validation fold, so the classifier cannot recognise a cell by its sibling.

- **The score rises with the size of the simulation for every method.** Part of that is the classifier having more simulated cells to learn from. A random quarter of the four-fold simulation, which has as many cells as the one-fold one, scores the same as the one-fold simulation: 0.695 against 0.709, 0.687 against 0.682, 0.707 against 0.700 (`bench/oversample_subset.py`). The individual cells of a large simulation are no less realistic.
- **Part of it is siblings.** Keeping siblings together takes 0.02–0.06 off hemosim's score at every size. With a narrow state density, cells drawn around the same fitted position resemble each other.
- **hemosim's score rises faster than scVI's**: at four cells per fit cell it is 0.78–0.84 against 0.72–0.80 with siblings kept together. The reference has a finite number of fitted positions, and a large simulation makes the density around them easier to learn. For simulations much larger than the reference, a wider `--bandwidth` trades single-cell realism for fewer near-duplicates; this trade was not tuned.
- The thinning resampler, which cannot make new cells at all, goes from clearly the best score at one cell per fit cell to level with hemosim, or worse, at four.

## Choices and what they cost

All made on the tuning data. Classifier AUC, all cells / within cell type.

| Choice | Human SLE | Human time course | Human flu (not tuned on) | Human H5N1 (not tuned on) |
| --- | --- | --- | --- | --- |
| state density bandwidth 0.3, donor prior 20 (first version) | 0.610 / 0.729 | 0.628 / 0.743 | 0.577 / 0.666 | 0.647 / 0.650 |
| bandwidth 0.1 | 0.564 / 0.664 | 0.600 / 0.698 | 0.570 / 0.642 | 0.658 / 0.654 |
| bandwidth 0.1, donor prior 5 (final) | 0.563 / 0.666 | 0.594 / 0.703 | 0.560 / 0.649 | 0.630 / 0.665 |

- **Bandwidth of the state density.** Narrower was better on the large tuning datasets down to 0.1 and flat below (human SLE within cell type: 0.729, 0.712, 0.694, 0.680, 0.664, 0.654, 0.658 for 0.3, 0.25, 0.2, 0.15, 0.1, 0.05, 0), and made no difference on the small subsamples. Simulated cells stayed as far from the fit cells as new real cells on the large datasets (ratio 0.98–1.00 at 0.1). `results/tuning_trials/bandwidth_sweep.txt`.
- **Donor prior.** See *Treatment effects in the replicate design*.
- **A Gaussian mixture instead of the kernel density** (`--state-model mixture`, fully parametric): 0.750 / 0.732 on the tuning subsamples where the kernel density scored 0.69 / 0.69.
- **More latent axes or more genes in the decomposition** (`--max-dims 80`, `--genes 4000`): no gain (human SLE 0.612 / 0.723 and 0.617 / 0.727 against 0.610 / 0.729 at the time).
- **Things that are not tuned to the classifier:** the planted-effect machinery, the between-donor variance, batches.

## Speed

Apple M4 Pro, final defaults, quiet machine (`bench/speed.sh`).

| Task | Time | Peak memory |
| --- | --- | --- |
| fit, 45,402 cells × 23,722 genes | 8.1 s | 1.6 GB |
| fit, human SLE, 29,982 cells × 4,000 genes | 3.5 s | 0.6 GB |
| simulate 100,000 cells × 23,722 genes, 1 thread | 10.0 s (10,000 cells/s) | 1.4 GB |
| simulate 1,000,000 cells × 23,722 genes, 8 threads | 22.9 s including writing 12 GB (44,000 cells/s) | 2.0 GB |
| experiment, 2 × 6 donors × 5,000 cells × 23,722 genes, 8 threads | 2.7 s | 0.9 GB |

Fit plus simulation, same input:

| Benchmark | hemosim | Other simulators | scVI on a GPU (reference) |
| --- | --- | --- | --- |
| mouse compact, 6,300 cells | 1.8 s | Splat 49 s, SPARSim 136 s, muscat 154 s, scMultiSim 295 s, SymSim 350 s, SPsimSeq 1,291 s (4 cores, 20 GB), scDesign2 2,019 s (4 cores) | 136 s |
| mouse compact, 1k genes | 0.8 s | scDesign3 867 s (one core, 18 GB), ZINB-WaVE 1,391 s (4 cores, 14 GB) | 134 s |
| mouse mid, 45,402 cells | 5.2 s | | 514 s |
| mouse full, 45,402 cells × 23,722 genes | 9.2 s | | 1,093 s |
| human SLE, 29,982 cells | 3.9 s | | 552 s |
| human time course, 29,971 cells | 4.3 s | | not timed |
| human flu, 17,158 cells | 3.1 s | Splat 109 s, muscat 278 s, SPARSim 348 s, SymSim 817 s, scMultiSim 835 s, scDesign2 3,531 s (4 cores), SPsimSeq 5,532 s (2 cores) | 507 s |
| human H5N1, 5,569 cells | 2.0 s | Splat 52 s, muscat 83 s, SPARSim 180 s, scMultiSim 313 s, SymSim 519 s, SPsimSeq 1,696 s, scDesign2 3,150 s, ZINB-WaVE 5,253 s (4 cores, 28 GB) | 171 s |
| human H5N1, 1k genes | 0.9 s | ZINB-WaVE 1,473 s, scDesign3 1,836 s | 120 s |
| human H5N1, 2k genes | 1.5 s | scDesign3 3,701 s (one core, 26 GB) | 129 s |

- Most of hemosim's time is the fit; simulation of a dataset the size of the reference takes 0.1–1.1 s.
- Counts are drawn exactly from the gamma-Poisson. Most genes in a cell are zero, and a 16-bit random number per gene settles those without any arithmetic; only the few hundred candidates per cell get a full draw.
- The output does not depend on the number of threads.

## What this does and does not show

- **Better than the other simulators, not indistinguishable from real cells.** Resampled real cells score 0.50; hemosim 0.56–0.64 / 0.62–0.74. The thinning resampler is closer (0.53–0.63 / 0.57–0.60) because it hands out real molecules, which is also why it is not a simulator.
- **Too many significant genes in weak contrasts** of the replicate design (1.2–1.4 times held-out in total). For a differential expression benchmark with known truth, use the experiment design, where effects are planted and donors are drawn from the fitted between-donor variance. Whether its null is calibrated against real null comparisons was not tested: the datasets have too few donors per condition to make one.
- **New donors borrow.** A new donor's mean expression is new; its distribution of cell states is a reference donor's, and the directions in which donors can differ are combinations of the few reference donors' deviations.
- **Tuning.** The mouse, human SLE and human time course comparisons are tilted toward hemosim. Human flu and human H5N1 are not, for the classifier test; see *Setup* for the one exception.
- **Labels.** Human cell types here are unsupervised clusters, not curated annotations. The model is fitted within each label, so it depends on them.
- **Missing comparisons.** The other simulators were scored on one mouse and two human benchmarks at 4,000 genes (scDesign2 also on the three tuning subsamples); none could be run on the 30,000–45,000-cell benchmarks. scDesign3 was scored on 1,000 genes (one mouse and one human benchmark) and on 2,000 genes of human H5N1; its memory grew from 17.8 GB at 1,000 genes to 26.1 GB at 2,000, so 4,000 genes would need 40–45 GB, which I did not risk on this 64 GB machine. ZINB-WaVE was scored on 1,000 genes on those two and on 4,000 genes on human H5N1 only. SERGIO was run on one 1,000-gene benchmark. splatPop was not run. The standard human dataset for this question (Kang et al. 2018, interferon-β-stimulated PBMC) was not available locally.
- **What hemosim does not simulate:** trajectories, spatial structure, other modalities, ambient RNA, doublets, more than two arms in one experiment.

## Under the papers' own measures

Each simulator paper argues for realism with its own measures. All of them are applied to these benchmarks in *How simulator papers measure realism*, a note in the SPARSim assessment that is not in this repository. Among the simulators, hemosim has the best mean rank over the nine papers on mouse compact (1.3) and human H5N1 (1.4) and is second to repaired SPARSim on human flu (2.0 against 1.8). ZINB-WaVE is not in that ranking, because it could be run at 4,000 genes on human H5N1 only. Those measures saturate for the better simulators and say little about which of them is more realistic; that is what the classifier is for.

## Running the other simulators safely

scDesign3's memory grows with the number of genes (3.5 GB at 100 genes, 8.5 GB at 400, 18.2 GB at 1,000 on 6,300 cells; 26.1 GB at 2,000 genes on 5,569 cells). An unguarded run with 10 workers exhausted this machine's 64 GB and caused two kernel watchdog panics on 1 December 2026. Use `bench/run_scdesign3_safe.sh` (or `bench/run_r_safe.sh` for any R simulator), which caps R's memory and kills the process tree if its memory, the system's free memory, or a time limit is crossed. The plain runner refuses to start scDesign3 without `R_MAX_VSIZE` set.

## Files

- Scores: `results/benchmark_scores.csv`; per-method detail in `results/<benchmark>__<method>.json`. The tables in this note are printed from those files by `bench/tables.py`.
- Everything for hemosim is run by `bench/run_hemosim_all.sh`; experiments by `bench/experiment_check.py` (`results/experiment_check__<benchmark>.json`); treatment effects by `bench/de_effects.py` (`results/de_effects__<benchmark>.csv`); donor spread by `bench/donor_spread.py`; speed by `bench/speed.sh` (`results/speed.tsv`).
- Scores under earlier defaults: `results/previous_defaults/bandwidth_0.3/` and `donor_prior_20/`. Trials on the tuning data: `results/tuning_trials/`.
- The thinning resampler's results are under the method name `resampler`; its own notes are in `legacy_resampler/`.
