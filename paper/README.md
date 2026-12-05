# Paper

A draft Brief Communication describing hemosim and the benchmark: [main.pdf](main.pdf). It is a draft, not yet submitted or peer reviewed; places still to be filled in are marked ▸.

Source is [Typst](https://typst.app): `main.typ` (with `methods.typ` and the references in `refs.yml`). The figures are assembled in `figures/fig1.typ`, `fig2.typ` and `suppfig1.typ` from the panels in `figures/panels/`, which `figures/make_panels.py` draws from the files in `../results/`. Supplementary Fig. 1 also needs two tables from the SPARSim assessment that are not in this repository, so its panels are included as drawn.

```bash
python paper/figures/make_panels.py
```

```bash
cd paper/figures && typst compile fig1.typ fig1.pdf && typst compile fig2.typ fig2.pdf && typst compile suppfig1.typ suppfig1.pdf
```

```bash
cd paper && typst compile main.typ main.pdf
```

`make_panels.py` uses plotnine and the `theme_nxn` plot theme.
