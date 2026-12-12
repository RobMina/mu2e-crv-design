# Documentation

One page per study: the question, the method, how to reproduce it, and the results as summary statistics.

**All numbers in these pages are development numbers ("validation").** They come from study drivers run by hand
against a development build of the simulation, not from a released Mu2eBO campaign, and change when the studies are
rerun from one.

## Simulation version

The package is tested against mu2e-fastsim at commit
[`95dd749`](https://github.com/RobMina/mu2e-fastsim/commit/95dd7490a9f1b234bac9f432e61eb68538b1314b) (main), the
pin of the `fastsim` extra in `pyproject.toml`. The study numbers in these pages were produced at
[`02cdcde`](https://github.com/RobMina/mu2e-fastsim/commit/02cdcde198cb3bca21f9b6c1b38d5276818fa34a) unless a page
says otherwise. Changes since then that touch the below-plane material (`below`, none of the published studies'
numbers):

- With scattered replicas on, a notched design (`offset_ends="notch"`) has the cut-back shielding removed from the
  below-plane world too. Notch with the material on straight lines (`below_replicas` 0) is refused.
- The replicas are built on the device when one is present (`below.config(..., backend="auto")`), with their own
  random streams: a GPU run agrees with a CPU run statistically, not draw for draw.
- The below-plane world and replica caches are keyed differently, so caches made at `02cdcde` are rebuilt.

## Studies

| Page | Study package | Question |
|---|---|---|
| [history.md](history.md) | `crvdesign/studies/history` | does the fast model reproduce the earlier standalone layer-offset studies? |
| [offset.md](offset.md) | `crvdesign/studies/offset` | uniform layer offset: inefficiency, gaps and deadtime against the offset |
| [offset_patterns.md](offset_patterns.md) | `crvdesign/studies/offset_patterns` | per-layer offset patterns against the best uniform offset |
| [missed_cosmics.md](missed_cosmics.md) | `crvdesign/studies/missed_cosmics` | where un-vetoed cosmics come from: offset peaks, miss classes, sector flux, redraw variance |
| [granular.md](granular.md) | `crvdesign/studies/granular` | finer-segmented modules swapped into the Run 2 envelope |
| [module.md](module.md) | `crvdesign/studies/module` | whole-CRV module designs placed in the Run 2 envelope |

The optimiser's kit task `crv_design`: [kit.md](kit.md).

Code that has not moved yet, and why: [left_behind.md](left_behind.md).

## Install and test

```bash
pip install -e ".[test]"
```

The GP density of the granular study's Pareto plots needs scikit-learn: the extra `gp`.

```bash
python -m pytest -q
```

Tests marked `fastsim` skip unless mu2e-fastsim is importable (`pip install -e ".[fastsim]"`, or the mu2e-fastsim
container through `batch/pytest_fastsim.sbatch`, which runs the suite in float64 and in float32).
