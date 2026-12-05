#import "common.typ": *
#show: fig-page

#block(inset: (top: 0.8mm, bottom: 1mm), class-key)
#grid(
  columns: (66mm, 46mm, 68mm),
  panel("a", "fig1a_marginal_errors", 66mm),
  panel("b", "fig1b_marginals_vs_auc", 46mm),
  panel("c", "fig1c_auc_all_methods", 68mm),
)
#v(1mm)
#box[
  #panel("d", "fig1d_rank_heatmap", 180mm)
  #place(top + left, dx: 150.5mm, dy: 48mm, block(width: 29mm, text(size: 5.5pt)[
    #box(width: 4mm, height: 1.4mm, fill: rgb("#B9D2D8")) Published measures \
    #box(width: 4mm, align(center, box(width: 0.6mm, height: 2mm, fill: charcoal))) Classifier
  ]))
]
#v(1mm)
#grid(
  columns: (58mm, 68mm, 54mm),
  panel("e", "fig1e_paper_rank_vs_auc", 58mm),
  panel("f", "fig1f_times_floor", 68mm),
  panel("g", "fig1g_agreement", 54mm),
)
