# granular: finer-segmented modules in the Run 2 envelope

A few Run 2 CRV modules are swapped for modules of the same envelope (length, 823 mm counter span, 107.8 mm stack,
position and mounting) but finer segmentation: narrower rectangular counters, triangular prisms, or more and
thinner layers with the coincidence requirement adjusted. Each design is scored for the CE-like cosmic veto
inefficiency, cost, light-yield margin after aging and deadtime.

| Module | What it does | Needs crvfastsim |
|---|---|---|
| `geometry.py` | cross-section of each replacement family: counters per layer and width, layer thickness, aluminium, the shift that keeps each layer on its stock layer's footprint | no |
| `figures.py` | family cross-sections; the per-module upper bound and greedy set; the CRV unfolded with the swapped modules; gain against modules swapped with the deadtime MC ratio; evaluated designs per family; pooled Pareto plot with a GP density; inefficiency against deadtime | no |

The GP surrogate of the Pareto plots is `crvdesign/plotting/gp.py` (needs scikit-learn: `pip install -e .[gp]`).

## How to run

```bash
python -m crvdesign.studies.granular.figures figs --rank rank_summary.json --boxes module_boxes.json \
    --curves curves.json --deadtime deadtime_mc.json --dt-name rect32=rect32 \
    --pareto pareto_rect.json pareto_tri.json pareto_layers.json pareto_split.json
```

The inputs are summary files; their formats are in the `figures.py` docstring. They come from:
- the swap model of mu2e-fastsim (`crvfastsim.design.swap`: module ranking, greedy order, gain curves, module
  boxes), which is in PR #369 and not on main yet;
- the per-design deadtime MC (`crvfastsim.deadtime.fastmc`, PR #372, with module swaps from PR #387);
- the evaluated designs of the optimisation studies (one row per design: knobs, inefficiency, cost, light-yield
  margin), exported from the optimiser's leaderboards.

The drivers that produce them (the swap scoring jobs, the optimisation studies, the deadtime jobs) wait for those
PRs; see `docs/granular.md`.

## Checked against

- `geometry.py`: the replacement rules of `crvfastsim.design.swap` on the PR #369 branch; the Run 2 module (16
  counters of 51.34 mm, 4 x 19.80 mm, 9.525 mm aluminium, 42 mm offset) is reproduced exactly.
- `figures.py`: the output formats of the PR #369 and PR #372 branches; reproduces the study's figures from the same
  summary files.

Tests: `tests/test_granular.py` (geometry of every family against the envelope; all figures on synthetic summaries;
the GP on synthetic studies, skipped without scikit-learn).
