# Documentation

One page per study: the question, the method, how to reproduce it, and the results as summary statistics.

**All numbers in these pages are development numbers ("validation").** They come from study drivers run by hand
against a development build of the simulation, not from a released Mu2eBO campaign, and change when the studies are
rerun from one.

## Simulation version

The studies were checked against mu2e-fastsim at commit
[`7d5e914`](https://github.com/RobMina/mu2e-fastsim/commit/7d5e914a45b4d4bde665917baf1fa19f3e43385f) (main), the
pin of the `fastsim` extra in `pyproject.toml`. A study that needs a later commit says so in its README.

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
