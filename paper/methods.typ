// Online Methods. Included from main.typ after the end matter. Every number and setting here was
// read from the project's code and notes on 3 December 2026 (see README.md, "Where the Methods come from").

#let plum = rgb("#3E1F47")
#let mhead(body) = text(font: "Helvetica Neue", weight: "bold", size: 7.4pt, fill: plum, body)
#let msub(body) = text(weight: "bold", body)

#mhead[Datasets and benchmarks.] All data are raw unique molecular identifier (UMI) counts from 10x
Genomics experiments. The mouse benchmark is blood from nine mice in three conditions (sham control,
caecal ligation and puncture sepsis, and sepsis with artesunate; three mice each; OMIX002221) with 11
annotated cell types. The four human benchmarks are peripheral blood: systemic lupus erythematosus
against healthy donors (three and three; GSE306378), a vaccination time course (three subjects at day
0, 4 hours and day 7; GSE212093), influenza vaccination under antibiotics (three donors at days 0, 1
and 30; GSE165905) and H5N1 vaccination (four donors at days 0, 21 and 42; GSE165903). The human
deposits carry no cell type annotation. For these I kept cells with at least 500 UMIs, at most 60,000
cells per dataset, and defined 12 cell types by *k*-means clustering of components 2–30 of a truncated
singular value decomposition of log-normalized expression of the 3,000 most expressed genes (the first
component mostly reflects depth). Every method received the same labels.

Each dataset was restricted to its 4,000 most expressed genes, except where stated. The ten benchmarks
are: mouse compact (at most 700 fit cells per mouse, 6,300 fit cells, 4,000 genes) and its 1,000-gene
version; mouse mid (45,402 fit cells, 4,000 genes); mouse full (45,402 fit cells, all 23,722 detected
genes); human lupus (29,982 fit cells); human time course (29,971); human influenza (17,158); and human
H5N1 (5,569) with its 1,000- and 2,000-gene versions. The model and its constants were developed on
subsamples (3,000–4,500 fit cells) of the mouse, lupus and time course data and checked on those
datasets in full. The influenza and H5N1 data were not used to choose anything about how cells are
modelled; they were scored three times, each time after a default had been changed on the other data
alone. One problem, an excess of significant genes in weak contrasts, was first seen on them, and its
cause was then studied on the time course data.

#mhead[Held-out protocol.] In every dataset, each stratum of sample and cell type was split at random
into two halves. Simulators were given only the fit half and its labels (cell type, sample, condition)
and simulated one cell for each fit cell; everything was scored against the held-out half. Two
references calibrate each measure: the fit half itself (real against real), and fit cells drawn with
replacement within each sample (resampled real cells), the best case for anything fitted to the fit half.

#mhead[Classifier test.] Following the classifier two-sample test @c2st, a gradient-boosted tree
classifier (scikit-learn @sklearn `HistGradientBoostingClassifier`, 200 iterations) was trained to tell
simulated from held-out cells. Up to 8,000 cells were drawn from each set. Features were the log of
1 + counts per 10,000 for the 2,000 genes most expressed in the fit and held-out halves together,
reduced to 30 principal components fitted on the training folds only. The score is the area under the
receiver operating characteristic curve (AUC) of out-of-fold predictions under fivefold stratified
cross-validation, so 0.5 means indistinguishable. Copies of one cell (the resampled reference) were
kept in one fold. The within-cell-type AUC is the mean over cell types with at least 300 cells in both
sets, each subsampled to at most 4,000 cells, with genes chosen within the cell type. For the
per-cell-type comparison (Fig. 2c), each cell type in each benchmark was counted once for every other
method scored on that benchmark. On human H5N1, refitting and resimulating with five seeds moved
hemosim's AUC by about ±0.01.

#mhead[Correlation spectra.] Within each cell type, simulated and held-out cells were subsampled to the
same number (at most 4,000), because the noise part of a spectrum depends on the number of cells. For
the 1,000 most expressed genes I computed analytic Pearson residuals @pearson with
$theta = 100$, clipped at $plus.minus sqrt(n)$, and took the eigenvalues of their gene–gene correlation
matrix. The spectrum error is the root mean square of $log_2$ of the ratio of simulated to held-out
eigenvalues over the 50 largest.

#mhead[SPARSim assessment.] I used SPARSim 0.9.5 (commit `4e7712fb`) in R 4.4.2 with edgeR 4.4.2
@edger and scran 1.34.0. The nine groups were single cell types from mouse peripheral blood
mononuclear cells (GSE310923; one sample or pooled over 12) and from the adult human heart atlas
@heartatlas (cells and nuclei; one donor or pooled), each split at random into halves as above.
SPARSim was fitted on the fit half following its vignette: scran normalization, then
`SPARSim_estimate_parameter_from_data`, whose gene variability $phi_g$ is an edgeR tagwise dispersion
from an intercept-only model. The repaired estimate keeps SPARSim's intensities and library sizes and
replaces $phi_g$ by a method-of-moments negative binomial dispersion given the library sizes $L_j$.
With $p_g = sum_j y_(g j) \/ sum_(g j) y_(g j)$ and $mu_(g j) = L_j p_g$,

$ hat(phi)_g = (sum_j (y_(g j) - mu_(g j))^2 - sum_j mu_(g j)) / (sum_j mu_(g j)^2), $

set to 0 where negative. Supplementary Fig. 1a shows the median $phi_g$ over each group's 50 most expressed genes. The
zero-fraction error is the root mean square difference of per-gene zero fractions between simulated and
held-out cells. Seeds were fixed, including SPARSim's own `count_data_simulation_seed`, which
`set.seed` does not control.

#mhead[Other simulators.] Each simulator was fitted on the finest labels it supports: Splat
(splatter 1.30.0) @splatter, fitted per label; SPARSim, as shipped and repaired; muscat 1.20.0 @muscat,
fitted per condition with the reference's cell type proportions; scDesign2 0.1.0 @scdesign2 and SPsimSeq
1.16.0 @spsimseq, fitted per label; scDesign3 1.4.0 @scdesign3 (negative binomial marginals, Gaussian
copula per cell type); and ZINB-WaVE 1.28.0 @zinbwave with ten latent factors. SymSim @symsim and
scMultiSim 1.2.0 @scmultisim are not fitted to a reference in the same sense. SymSim's
`BestMatchParams` picked, per label, the parameter set whose summary statistics were closest to the
label's counts; scMultiSim simulated one population per label from its example gene regulatory network,
with capture efficiency set to match the mean library size. Their anonymous genes, and Splat's, were
mapped to real genes by expression rank. SERGIO @sergio was run the same way on one 1,000-gene
benchmark. Slow simulators could only be run on the smaller benchmarks: the other simulators on mouse
compact, human influenza and human H5N1 at 4,000 genes, scDesign3 at 1,000 and 2,000 genes (its memory
use reached 26 GB at 2,000 genes), and ZINB-WaVE at 1,000 genes and on human H5N1 at 4,000. muscat needs
every cell type in every sample and on human H5N1 kept 8–10 of the 12 clusters. As references that are
not simulators, scVI 1.5.2 @scvi (30 latent dimensions, two layers, negative binomial likelihood, sample
as batch, default training with early stopping on a GPU) gave one posterior predictive sample per fit
cell, and a resampler that thins and blends the molecules of real fit cells was scored as well.

#mhead[Published realism measures.] For each of nine papers (the Splatter, SPARSim, muscat, ZINB-WaVE,
SPsimSeq, scDesign2 and scDesign3 papers, and the SimBench @simbench and Crowell et al.
@crowell2023 benchmarks) I reimplemented the measures it uses to argue for realism, compared the way the
paper does: against the fit cells, or against held-out cells for scDesign2, scDesign3 and SimBench.
muscat's are those of its countsimQC report. Measures defined on one population were computed per cell
type and averaged by size. Where a paper shows only plots, I chose a distance: the Kolmogorov–Smirnov
distance for SPARSim's and SPsimSeq's distributions, and the mean absolute difference for ZINB-WaVE's
two quantities and SPsimSeq's grid differences. Measures that need R packages (edgeR and DESeq2
dispersions, TMM factors, and several of Crowell et al.'s neighbourhood scores) were left out. LISI was
computed in principal-component space rather than on a two-dimensional embedding, and SimBench's
kernel density statistic used Scott's bandwidth on standardized values. Methods were ranked on each
measure; a paper's verdict is the mean rank over its measures, ranked again (Fig. 1d). Fig. 1e ranks
the nine simulators only. Each measure was also divided by its value for the held-out real cells (new
real cells), and Fig. 1f shows the median of that ratio over a paper's measures, as a geometric mean
over the three benchmarks. Fig. 1g is the Spearman correlation, over the methods, between a paper's
mean rank and the within-cell-type classifier AUC.

#mhead[The hemosim model.] Briefly, everything is fitted within cell type $t$; a cell belongs to a donor $s$,
who belongs to a condition. The expected share of gene $g$ in a cell of donor $s$ is
$b_(s g) prop p_g c_g^("cond"(s)) d_(s g)$: a baseline profile, a condition multiplier and a donor
multiplier. Condition multipliers are gamma–Poisson posterior means of the ratio of observed to expected
counts with a prior worth 5 counts; donor multipliers are relative to the condition, with a prior also
worth 5 counts. A stronger donor prior made cells slightly harder to detect but made the donors of a
condition too alike, and tests on the simulated data then called too many genes. The between-donor
variance of each gene, $tau_g^2$, is estimated from the reference donors with the sampling noise removed.

#msub[Cell states.] For the 2,000 most expressed genes, Pearson residuals of the counts given $L b_(s g)$
($theta = 100$, clipped at $plus.minus sqrt(n)$) are decomposed by a randomized singular value
decomposition. Axes are kept while their variance exceeds 1.1 times the Marchenko–Pastur edge
$sigma^2 (1 + sqrt(gamma))^2$, with $gamma$ the ratio of genes to cells and $sigma^2$ the median residual
variance, up to 40 axes. Because a sample eigenvalue overstates the variance of the programme behind
it, each axis's signal variance $S_k$ is recovered with the spiked-covariance relation @baik2006, and
simulated states are scaled to it. Loadings $V$ for all genes come from regressing each gene's residuals
on the latent scores. Given state $z$ and library size $L$, with $m_g = L b_(s g)$,

$ mu_g = max(m_g + (a_g + sum_k z_k V_(k g)) sqrt(m_g + m_g^2 \/ theta), 0.05 m_g), $

rescaled to sum to $L$. A cell's state $(z, log L)$ is drawn from a kernel density over the fitted
positions of its donor's cells: a fitted position is shrunk by $sqrt(1 - h^2)$ and Gaussian noise of
relative width $h = 0.1$ is added, which keeps the variance. The bandwidth was chosen on the tuning data,
where realism improved from $h = 0.3$ to 0.1 and was flat below it. Cell types with fewer than 30 cells
get no latent axes.

#msub[Counts.] Given $mu_g$, the count is $"Poisson"(mu_g gamma_g)$ with $gamma_g$ gamma-distributed with
mean 1 and squared coefficient of variation $phi_g$, without zero inflation @zeroinfl. $phi_g$ is set
per gene and cell type so that the model's expected zero fraction, evaluated over 2,000 simulated cells,
equals the observed one (by the variance for genes that are almost never zero), and then multiplied by
0.7. The fitted model contains no counts.

#msub[Designs and planted effects.] The replicate design re-creates the reference's donors and
conditions. The experiment design creates new control and treated donors. A new donor's log multipliers
are a random combination of the reference donors' fitted log deviations from their condition, with the
same weights in every cell type, rescaled per gene so that their variance is $tau_g^2$; its distribution
of cell states is that of a reference donor. Treatment effects are either the fitted condition
multipliers, those multipliers moved to other genes of similar expression, random, read from a file,
or none, and are written to a truth table. For the truth recovery check (Fig. 2e), I simulated as many
donors per arm as the reference has, with random effects on 10% of genes ($log_2$ fold change with
standard deviation 1), paired arms and no donor variation, and compared per-cell-type pseudobulk $log_2$
fold changes of the simulated arms with the planted ones. For Fig. 2f, I simulated new donors with the
fitted treatment effect and computed the within-cell-type AUC against held-out treated cells. The
yardstick is the same AUC for one real treated donor against the other real donors, in cell types with
enough cells per donor.

#mhead[Speed.] hemosim is written in C++17 and was timed on an Apple M4 Pro. Fig. 2g gives the time to
fit and simulate human H5N1 for every method on the same machine, with scDesign2, SPsimSeq and
ZINB-WaVE on four cores and scDesign3 on one; scVI was trained on the machine's GPU.

#mhead[Statistics and reproducibility.] No statistical tests are reported; AUCs are descriptive. Seeds
were fixed for every split, simulation and classifier. hemosim's output does not depend on the number
of threads.
