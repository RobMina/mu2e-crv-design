# module: whole-CRV module designs

New module designs for the whole CRV (number of layers, counter thickness and width, longest counter, aluminium per
gap, tilt, fibre diameter, rectangular or prism profile, veto rule k of N), laid out and placed in the Run 2
envelope and scored for CE-like cosmic veto inefficiency, deadtime and cost.

| Module | What it does | Needs crvfastsim |
|---|---|---|
| `board.py` | joins each evaluated design's knobs with its placed scores at every veto rule; feasibility (placed, light-yield margin >= 1), best design per rule, float32 against float64 | no |
| `tiling.py` | area of the top plane crossed by all layers, one layer short, two or more short, and the gap or overlap per layer at each sector boundary, for Run 2 or any design, on the stock positions or placed | yes (main) |
| `figures.py` | cross-sections to scale (rectangles or interlocked prisms), the board's feasible designs, inefficiency against the veto rule, full simulation against the fast model per test design | no |

## How to run

```bash
python -m crvdesign.studies.module.board join knobs.tsv allk.tsv board.tsv --run2-config <run2 row name>
python -m crvdesign.studies.module.board summary board.tsv --out board_summary.json
python -m crvdesign.studies.module.tiling tiling.json --design run2 \
    --design 'A={"n_layers": 6, "thickness": 30.0, "width": 42.38, "absorber": 9.79, "fiber_diameter": 1.548,
                 "max_length": 5984, "spare_layers": 1}' --placed
python -m crvdesign.studies.module.figures figs --design "Run 2=run2.json" --design A=a.json \
    --design "A prisms=a.json" --prism "A prisms" --board board.tsv --allk allk_summary.json --checks checks.json
```

`knobs.tsv` and `allk.tsv` are the tables the optimisation study exports (formats in the `board.py` docstring).
Each design's scores come from `crvfastsim.design.fom` with a placement (`placement.place`), one job per design and
rule; the optimisation loop that proposes the designs is Mu2eBO, whose study specs are not part of this repository.
The full-simulation checks (`checks.json`) come from Geant4 + Offline reconstruction runs, also not here.

## Checked against

- `tiling.py`: `crvdesign.plotting.tiling` (`geometry`, `top_boxes`, `layer_map`, `boundaries`; moved from
  mu2e-fastsim's `design.tiling_plot` at `3e35cb6`) and mu2e-fastsim's `design.module.Design`.
- `board.py`: the table format of the placed all-k scoring.
- `figures.py`: reproduces the study's cross-sections and stock-check figures from the same inputs.

Tests: `tests/test_module.py` (join, feasibility, best per rule and precision on a synthetic board; the area
counting; all figures on synthetic inputs; the `fastsim` test tiles Run 2).
