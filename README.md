# mu2e-crv-design

Design optimization of the Mu2e Cosmic Ray Veto (CRV) with the GPU-accelerated fast simulation
[mu2e-fastsim](https://github.com/RobMina/mu2e-fastsim) and the Mu2e Bayesian optimization framework (Mu2eBO).

This repository is a **proof of concept**: it shows the kind of CRV design study that a fast simulation makes
affordable. It holds the optimization side only:

| Here (mu2e-crv-design) | In mu2e-fastsim |
|---|---|
| the Mu2eBO kit task that scores a CRV design point | the simulation and reconstruction of a given CRV design: parametric modules, optics, placement in the Run 2 envelope, cosmic-muon samples, veto and deadtime models |
| objectives and the cost model | validation of the fast simulation against Geant4 + Offline |
| Mu2eBO study definitions | |
| study drivers and analyses: layer offset, per-layer offset patterns, granular modules, module design, reproductions of earlier offset studies, characterization of missed cosmics | |
| result summaries | |

## Layout

```
crvdesign/plotting/   figures shared by the studies (Pareto/density plot)
crvdesign/studies/    one package per study family, each with a README.md
tests/                unit tests (GitHub CI); tests marked `fastsim` need mu2e-fastsim and skip without it
docs/                 one page per study: method, reproduction, summary statistics
batch/                Slurm drivers; site settings from environment variables (batch/site.env.example)
```

Install with `pip install -e ".[test]"`; add the `fastsim` extra for the simulation side (docs/README.md).

## Status

Being set up. The kit task has moved here from mu2e-fastsim (docs/kit.md); the remaining study code moves from
mu2e-fastsim and from local analysis scripts in steps (docs/left_behind.md). Results stay development numbers until the studies run from a released Mu2eBO.

## Rules for this repository

- Public: no Mu2e-internal inputs, data files or document contents; results only as summary statistics.
- Float32 and float64 are both supported and tested wherever the simulation offers both.
- Changes go through pull requests with green CI.

Parts of this repository were written with AI assistance (Claude Code) and reviewed by the author.

License: Apache-2.0 (`LICENSE`).
