// Shared figure styling: Nature Methods figure rules (max 180 mm wide, Helvetica 5-7 pt,
// panel labels 8 pt bold lowercase upright). Colours are the theme_nxn palette used by
// make_panels.py, one colour and one marker shape per kind of method.

#let charcoal = rgb("#242323")
#let coral = rgb("#ED746B")
#let teal = rgb("#0E6F82")
#let taupe = rgb("#8B7B7A")
#let sage = rgb("#7BA098")

#let fig-page(body) = {
  set page(width: 180mm, height: auto, margin: 0mm)
  set text(font: "Helvetica", size: 6pt, fill: charcoal)
  body
}

// a panel: lowercase bold label at the top left, then the vector PDF made by make_panels.py
#let panel(letter, file, w) = box(width: w)[
  #place(top + left, dx: 0mm, dy: 0mm, text(size: 8pt, weight: "bold", letter))
  #pad(top: 1mm, left: 2.5mm, image("panels/" + file + ".pdf", width: w - 2.5mm))
]

#let marker(shape, col) = {
  let s = 1.7mm
  if shape == "o" { circle(radius: s / 2, fill: col, stroke: none) }
  else if shape == "s" { square(size: s * 0.9, fill: col, stroke: none) }
  else if shape == "D" { rotate(45deg, square(size: s * 0.72, fill: col, stroke: none)) }
  else if shape == "^" { polygon(fill: col, stroke: none, (0mm, s), (s / 2, 0mm), (s, s)) }
  else if shape == "v" { polygon(fill: col, stroke: none, (0mm, 0mm), (s, 0mm), (s / 2, s)) }
}

#let key-item(shape, col, label) = box(inset: (right: 3mm))[
  #box(baseline: 0.4mm, marker(shape, col)) #h(0.8mm) #label
]

#let class-key = [
  #key-item("o", coral, [hemosim])
  #key-item("s", teal, [Simulator with copula or latent factors])
  #key-item("D", taupe, [Simulator with genes independent within a label])
  #key-item("^", charcoal, [Mechanistic simulator, not fitted to data])
  #key-item("v", sage, [Reference, not a simulator (scVI, thinning resampler)])
]
