// Brief Communication draft, laid out to read like a typeset article.
// Format follows Nature Methods' Brief Communication rules (checked 3 December 2026 at
// nature.com/nmeth/content): abstract ≤ 70 words, unreferenced; main text 1,200 words
// (up to 1,600 at the editor's discretion) including abstract, references and figure legends;
// no headings in the main text; at most 2 display items; about 20 references.
// The visual identity (aubergine and ochre, Charter and Helvetica Neue) is deliberately not
// Nature Methods'. No Methods section in this version.
//
// Build:  typst compile main.typ main.pdf   (figures and rebuild steps: see README.md)

#let plum = rgb("#3E1F47")
#let ochre = rgb("#B8862B")
#let ink = rgb("#1E1B1F")
#let mute = rgb("#6B6170")

// [to check] marker for every guess or placeholder in this draft
#let guess(body) = box(
  fill: ochre.lighten(78%), inset: (x: 2pt), outset: (y: 1.5pt), radius: 1.5pt,
  text(fill: ochre.darken(35%), size: 0.92em, [▸ #body]),
)

#set document(title: "hemosim: realistic simulation of single-cell RNA-seq experiments with known ground truth",
  author: "Valentine Svensson")
#set page(
  width: 210mm, height: 276mm,
  margin: (top: 22mm, bottom: 20mm, x: 16mm),
  header: context {
    if counter(page).get().first() > 1 {
      set text(font: "Helvetica Neue", size: 6.5pt, fill: mute)
      grid(columns: (1fr, 1fr),
        [#text(fill: plum, weight: "bold")[BRIEF COMMUNICATION] #h(4pt) Draft, not peer reviewed],
        align(right)[Svensson · hemosim])
      v(-3pt)
      line(length: 100%, stroke: 0.4pt + ochre)
    }
  },
  footer: context {
    set text(font: "Helvetica Neue", size: 6.5pt, fill: mute)
    grid(columns: (1fr, 1fr),
      [Draft of 4 December 2026],
      align(right, text(fill: plum, weight: "bold", counter(page).display())))
  },
)
#set text(font: "Charter", size: 8.6pt, fill: ink, lang: "en", region: "gb", hyphenate: true)
#set par(justify: true, leading: 0.56em, spacing: 0.56em, first-line-indent: (amount: 1em, all: false))
#show figure.caption: set text(font: "Helvetica Neue", size: 6.8pt)

// ------------------------------------------------------------------ title block
#block(width: 100%, inset: (bottom: 4mm))[
  #set par(first-line-indent: 0pt, justify: false)
  #box(fill: plum, inset: (x: 5pt, y: 3pt), radius: 1pt,
    text(font: "Helvetica Neue", size: 7pt, weight: "bold", fill: white, tracking: 0.08em)[BRIEF COMMUNICATION])
  #h(5pt) #text(font: "Helvetica Neue", size: 7pt, fill: mute)[Draft manuscript · not peer reviewed]
  #v(5mm)
  #text(font: "Helvetica Neue", size: 19pt, weight: "bold", fill: plum, hyphenate: false)[
    hemosim: realistic simulation of single-cell RNA-seq experiments with known ground truth
  ]
  #v(3mm)
  #text(font: "Helvetica Neue", size: 9.5pt, weight: "medium")[Valentine Svensson]
  #h(3pt) #guess[affiliation and contact to add]
  #v(1mm)
  #text(font: "Helvetica Neue", size: 6.5pt, fill: mute)[
    Submitted: #guess[date]
  ]
  #v(3mm)
  #line(length: 100%, stroke: 0.8pt + ochre)
  #v(2.5mm)
  // the abstract, set as a bold standfirst
  #set par(justify: true)
  #text(font: "Helvetica Neue", size: 9.2pt, weight: "bold", fill: ink)[
    Methods for single-cell RNA-seq analysis are benchmarked on simulated data, so conclusions
    depend on simulated cells resembling real ones. In five blood datasets, a classifier separated
    cells from ten published simulators from held-out real cells with area under the curve (AUC)
    0.67–1.00, which published realism measures did not reveal. I present hemosim, a fast simulator
    with a user-defined experimental design and known true effects, for which the AUC was 0.62–0.74.
  ]
  #v(2.5mm)
  #line(length: 100%, stroke: 0.4pt + ochre)
]

// ------------------------------------------------------------------ main text, two columns
#show: columns.with(2, gutter: 6mm)

// first words of the main text in bold plum, as typeset journals do
#text(weight: "bold", fill: plum)[Computational methods] for single-cell RNA-seq (scRNA-seq) data
are largely evaluated on simulated data, because a simulation is the only setting where the correct
answer is known. What such a benchmark says about real data depends on how much the simulated cells
behave like real cells. However, this is rarely tested directly. The usual evidence for realism is
that summaries of single genes or single cells, such as gene means, variances, zero fractions and
library sizes, look similar in simulated and real data. In five of eight papers describing simulators
or generative models of counts @splatter @sparsim @muscat @zinbwave @spsimseq @scdesign2 @scdesign3 @scvi,
the comparison is made with the same cells the simulator was fitted to. Both a simulator that copies
its input and one that draws every gene independently of the others can match such summaries.

A more direct test is whether simulated cells can be told apart from real ones. I fitted ten
published simulators to half of the cells in blood datasets with treatment-versus-control designs,
one from mouse and four from human. I then trained a classifier to separate the simulated cells from
the other half of the real cells @c2st (Methods). In this test, real cells resampled from the fitted
half score an area under the curve (AUC) of 0.50. Within cell types, eight of the ten simulators,
including the mechanistic simulators SymSim @symsim, scMultiSim @scmultisim and SERGIO @sergio, were
separated from real cells with AUC above 0.95 on every benchmark (Fig. 1c). The two with the lowest
AUC were ZINB-WaVE (0.67–0.78) and scDesign2 (0.87–0.94).

The summaries that simulators are usually judged by did not reflect these differences. For
scDesign2, ZINB-WaVE and SPARSim, the error in per-gene zero fractions was at most about twice that of
resampled real cells, even though the classifier separated all three (Fig. 1a,b). I also applied
the realism measures of nine published papers to every simulator (Fig. 1d). Their rankings
correlated with the classifier's (Spearman correlation 0.74–0.96; Fig. 1g), mostly because both
place the mechanistic simulators last. Among the better simulators the rankings disagreed. Under the
published measures SPARSim ranked first or second on all three benchmarks, with AUC of 0.96–0.99
within cell types (Fig. 1e,f). One difference these measures do not capture is the dependence between
genes: simulators that draw genes independently within a cell type lack the leading components of
the gene–gene correlation spectrum of real cells (Fig. 2d).

Here, I present hemosim (#link("https://github.com/vals/hemosim")[github.com/vals/hemosim]), a simulator that models this dependence while keeping an explicit count
model, control over the experimental design, and known true effects (Fig. 2a). Briefly, within each
cell type the expected expression of a gene is a baseline profile multiplied by condition and donor
effects. Cells vary around this expectation along a small number of programme axes. These are found
by a singular value decomposition of Pearson residuals @pearson, keeping the components above the
noise level expected for uncorrelated genes. A simulated cell draws its position along the axes
together with its library size from the distribution observed in the fitted cells. Its counts are
then drawn from a gamma–Poisson distribution without zero inflation @zeroinfl. The number of donors
and cells, sequencing depth, batch effects, cell type composition and treatment effects can be set
by the user, and hemosim saves the true effects together with the counts.

Across ten benchmarks, the classifier separated hemosim's cells from real cells with AUC 0.56–0.64
over all cells and 0.62–0.74 within cell types (Fig. 1c and Fig. 2b). This was lower than for every
other simulator, including on two human datasets that were not used when developing the model.
Compared with each other simulator, hemosim had the lower AUC in 70–100% of individual cell types
(Fig. 2c). Its correlation spectra followed those of held-out cells as closely as posterior samples
from scVI @scvi did (Fig. 2d), and over all cells its AUC was lower than scVI's on all ten
benchmarks.

To check that planted effects can be recovered, I simulated experiments with new donors and
effects on 10% of genes. Pseudobulk fold changes matched the planted ones with correlation
0.90–0.996 and slope 0.96–1.03 in every cell type (Fig. 2e). I also compared simulated donors with
real ones. In the three human datasets where this could be measured, a simulated new donor was
separated from the real donors with AUC 0.93–0.97, similar to one real donor against the others
(0.95–1.00). In inbred mice the simulated donor was easier to separate (0.96 against 0.90; Fig. 2f).
Fitting and simulating 5,569 cells took 2 s, which was 26 to 2,600 times less than the other
simulators (Fig. 2g). Simulating a million cells took 23 s on eight threads.

There are several limitations. hemosim's cells are still distinguishable from real cells, more so
when simulating many more cells than the reference contains. The model relies on cell type labels
and has only been tested on blood. hemosim can either re-create the
donors and conditions of the reference, with treatment effects estimated from it, or simulate a new
experiment with effects chosen by the user. When re-creating references with weak contrasts, tests
called 1.2–1.4 times as many significant genes as in held-out data, and with three or four donors per
condition I could not establish whether null simulations are calibrated. For benchmarks of
differential expression I therefore recommend the second option, simulating a new experiment with
planted effects, over re-creating the reference. Since the classifier
test detected differences that the published realism measures did not, I also suggest reporting it
when a new simulator is described.

// ------------------------------------------------------------------ figures (full width, top of page)
#let legend-title(body) = text(weight: "bold", fill: plum, body)

#place(top + center, scope: "parent", float: true, clearance: 5mm)[
  #figure(
    image("figures/fig1.pdf", width: 180mm),
    kind: image, supplement: none, numbering: none,
    caption: align(left)[
      #legend-title[Fig. 1 | Simulators reproduce marginal statistics but not real cells, and published measures cannot tell.]
      *a*, Per-gene error in zero fraction and in log variance against held-out cells, as a multiple of
      the error of resampled real cells, on the three 4,000-gene blood benchmarks; points are
      benchmarks, lines their range. *b*, Zero-fraction error against within-cell-type classifier AUC,
      same runs. *c*, Classifier
      AUC on the three 4,000-gene blood benchmarks; points are benchmarks, lines their range. *d*,
      Rank of each method under the classifier and under each paper's realism measures (each paper's
      own protocol); asterisks, the paper's own simulator; bars, mean rank over the nine papers and three benchmarks; ticks, mean classifier rank. The top two rows are references, not simulators. *e*, Mean rank among nine simulators under
      the nine papers' measures against within-cell-type AUC. *f*, Distance from real cells under each
      paper's measures as a multiple of that of new real cells, geometric mean over the three
      benchmarks. *g*, Spearman correlation of each paper's ranking with the classifier's. SPARSim is shown as shipped and with a
      repaired variability estimate (Methods and Supplementary Fig. 1); the text refers to the repaired version. Dashed lines, AUC 0.5 or a multiple of 1.
    ],
  ) <fig1>
]

#place(top + center, scope: "parent", float: true, clearance: 5mm)[
  #figure(
    image("figures/fig2.pdf", width: 180mm),
    kind: image, supplement: none, numbering: none,
    caption: align(left)[
      #legend-title[Fig. 2 | hemosim simulates realistic cells under a chosen design.] *a*, The
      model, fitted within each cell type. *b*, Classifier AUC on ten benchmarks for hemosim, the
      best other simulator (per measure), scVI posterior samples and a resampler that thins real
      cells' molecules. Asterisks, datasets not used in development. *c*, Cell types, summed over
      benchmarks, in which hemosim had the lower within-type AUC than each method. *d*, Eigenvalues
      of the gene–gene correlation matrix of Pearson residuals, mouse B cells; grey, held-out cells.
      *e*, Correlation and slope of simulated pseudobulk log#sub[2] fold changes against planted
      ones with new donors; one point per cell type. *f*, Within-cell-type AUC against held-out
      treated cells, mean over cell types. *g*, Time to fit and simulate human H5N1 (5,569 cells,
      4,000 genes; scDesign3, 2,000 genes); scVI on a GPU.
    ],
  ) <fig2>
]

// ------------------------------------------------------------------ end matter
#v(3mm)
#line(length: 100%, stroke: 0.4pt + ochre)
#set par(first-line-indent: 0pt)
#set text(font: "Helvetica Neue", size: 6.6pt)


#block(above: 2mm, below: 2mm, sticky: true)[
  #text(font: "Helvetica Neue", size: 9pt, weight: "bold", fill: plum)[Methods]
]
#[
  #set text(font: "Charter", size: 7.6pt)
  #set par(justify: true, first-line-indent: 0pt, spacing: 0.7em)
  #include "methods.typ"
]
#v(2mm)

#legend-title[Data availability.] Mouse sepsis: OMIX002221. Human: GSE306378 (lupus), GSE212093
(vaccination time course), GSE165905 (influenza vaccination), GSE165903 (H5N1 vaccination). Mouse
blood used for the SPARSim assessment: GSE310923. Human heart: ERP123138. #guess[check accessions and
add citations for the dataset papers]

#legend-title[Code availability.] hemosim, the benchmark scripts and their results: #link("https://github.com/vals/hemosim")[github.com/vals/hemosim] (MIT license).

#legend-title[Competing interests.] #guess[to add]

#v(2mm)
#set text(size: 6.3pt)
#bibliography("refs.yml", title: text(font: "Helvetica Neue", size: 7pt, fill: plum, weight: "bold")[References], style: "nature")

#colbreak()
#colbreak()
#place(top + left, scope: "parent", float: true)[
#text(font: "Helvetica Neue", size: 9pt, weight: "bold", fill: plum)[Supplementary information]
#v(2mm)
#figure(
  image("figures/suppfig1.pdf", width: 180mm),
  kind: image, supplement: none, numbering: none,
  caption: align(left)[
    #legend-title[Supplementary Fig. 1 | SPARSim's default variability estimate fails on 10x data.]
    *a*, SPARSim gene variability (squared coefficient of variation), median over the 50 most expressed
    genes, from the shipped edgeR-based estimator and a method-of-moments repair; nine groups of 10x
    cells or nuclei from mouse blood and human heart, samples or donors in brackets. *b*, Per-gene
    zero-fraction error and classifier AUC against held-out cells, same groups, with resampled real
    cells for reference. Dashed line, AUC 0.5.
  ],
)
]
