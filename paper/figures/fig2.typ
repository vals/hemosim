#import "common.typ": *
#show: fig-page

// ---- a: the model, drawn here so its text stays editable
#let stage(title, body, col: charcoal, w: 40mm) = box(
  width: w, height: 14mm, inset: 1.4mm, radius: 1mm,
  stroke: 0.5pt + col, fill: col.lighten(92%),
)[
  #text(size: 6.5pt, weight: "bold", fill: col, title)
  #v(-1.2mm)
  #set par(leading: 0.45em)
  #set text(size: 5.5pt)
  #body
]
#let arrow = box(height: 14mm, align(horizon, text(size: 9pt, fill: taupe, sym.arrow.r)))

#let schematic = box(width: 177.5mm)[
  #stack(dir: ltr, spacing: 1.2mm,
    stage([Reference], [
      UMI counts labelled by cell type, donor and condition.
            Fitted separately within each cell type.
    ], w: 27mm),
    arrow,
    stage([Mean expression], [
      Per gene: baseline × condition effect × donor effect.
            Donor variance without sampling noise.
    ], w: 33mm),
    arrow,
    stage([Cell state], [
      Programme axes: SVD of Pearson residuals, above the noise edge.
            Kernel density of (state, library size).
    ], col: coral, w: 36mm),
    arrow,
    stage([Design], [
      Reference or new donors; cells, depth, batches.
            Effects: estimated, shuffled, random, file, none.
    ], col: teal, w: 33mm),
    arrow,
    stage([Output], [
      Gamma–Poisson counts.
            Truth table of planted effects.
    ], w: 23mm),
  )
]

#box(width: 180mm)[
  #place(top + left, text(size: 8pt, weight: "bold", "a"))
  #pad(top: 1mm, left: 2.5mm, schematic)
]
#v(1.5mm)
#block(inset: (top: 0.8mm, bottom: 1mm), class-key)
#grid(
  columns: (76mm, 44mm, 60mm),
  panel("b", "fig2b_auc_ten_benchmarks", 76mm),
  panel("c", "fig2c_per_type", 44mm),
  panel("d", "fig2d_spectra", 60mm),
)
#v(1mm)
#grid(
  columns: (64mm, 62mm, 54mm),
  panel("e", "fig2e_truth_recovery", 64mm),
  panel("f", "fig2f_new_donors", 62mm),
  panel("g", "fig2g_speed", 54mm),
)
