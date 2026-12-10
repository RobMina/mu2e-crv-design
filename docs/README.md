# Documentation

One page per study: the question, the method, how to reproduce it, and the results as summary statistics.

**All numbers in these pages are development numbers ("validation").** They come from study drivers run by hand
against a development build of the simulation, not from a released Mu2eBO campaign, and change when the studies are
rerun from one.

## Simulation version

The studies were checked against mu2e-fastsim at commit
[`3e35cb6`](https://github.com/RobMina/mu2e-fastsim/commit/3e35cb6319af1506801b7e82c0a1d32d18f9685d) (main), the
pin of the `fastsim` extra in `pyproject.toml`. A study that needs a later commit says so in its README.

## Studies

| Page | Study package |
|---|---|
| (added with each study) | `crvdesign/studies/<name>` |

## Install and test

```bash
pip install -e ".[test]"
```

```bash
python -m pytest -q
```

Tests marked `fastsim` skip unless mu2e-fastsim is importable (`pip install -e ".[fastsim]"`, or the mu2e-fastsim
container through `batch/pytest_fastsim.sbatch`, which runs the suite in float64 and in float32).
