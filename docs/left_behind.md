# Code not moved yet

The studies' code was copied from development work areas into this repository. What stayed behind falls in four
groups. Each moves, or is replaced, when its reason goes away. The study drivers that needed only mu2e-fastsim main
have moved: the history reproduction scan, the gap-free plane scan, the chain-end distances, and `batch/study.sbatch`
for scan jobs.

## Simulation validation: belongs with mu2e-fastsim

| Code | Study | Why |
|---|---|---|
| Below-plane scattering validation and benchmarks | (missed_cosmics, module) | checks of the simulation (PR #388) against Geant4 and its speed, not design studies |
| Deadtime-model figures (fast MC against the stock simulation, windows, speed) | (deadtime) | checks of the deadtime model (PRs #372, #378) |
| Slurm drivers of the swap model (ranking, greedy set, gain curves, scoring jobs) | granular | run `python -m crvfastsim.design.swap` (PR #369), which holds the ranking and greedy set; site-specific job lists; `batch/study.sbatch` runs the same commands |

## Needs private data or the full Mu2e simulation

| Code | Study | Why |
|---|---|---|
| Geant4 replay drivers and joins: miss classification inputs, replicas, recounts, no-counter line replay | missed_cosmics | full Mu2e simulation and private samples (the classifier moved, with its input format) |
| Peak census, scan layout and per-offset tallies of un-vetoed CE-like muons | missed_cosmics | private sample files and run folders |
| Per-muon scoring and selection of the collaboration's CE-like cosmic sample, weights, live time, background rates | missed_cosmics, module | Mu2e-internal sample |
| Redraw run drivers and direction studies | missed_cosmics, module | run on the internal sample (the variance arithmetic moved) |
| Flux maps joined to the Geant4 sample, CE-population driver | missed_cosmics | private |
| Rescoring of the design front on the internal sample, all-k summary, redraw figures | module | Mu2e-internal sample (the generic all-k figure moved) |
| Geant4 + Offline stock checks, per-FEB digitisation-phase diagnosis | module | private work areas and samples (the check figure moved) |
| Event displays | missed_cosmics, offset_peaks | Offline displays with private paths |
| Statistics sizing and CE-weight studies | missed_cosmics | private samples |
| Curves digitised from collaboration documents and their extractor | history | Mu2e-internal documents |

## Optimiser side (Mu2eBO)

| Code | Why |
|---|---|
| Engine and launch scripts of the offset, offset-pattern, granular and module campaigns, including the uniform-offset scan points and the per-design deadtime chains of the granular study | need the optimiser's study specs, which are not public; they move when the studies run from a released Mu2eBO |
| The design scorer `fom.py` (inefficiency and cost terms) | part of the simulation; the kit task that calls it moved ([kit.md](kit.md)) |
| Leaderboard exporters (to `pareto_<family>.json`, `knobs.tsv` / `allk.tsv`) | tied to the optimiser's output; the formats this repository reads are documented in the readers |

## Superseded or deck-only

| Code | Replaced by |
|---|---|
| Earlier paired-difference analysis of the offset scan | the finder-arm table (`offset/tables.py`) |
| One-off arm comparison with hard-coded run paths | `offset_patterns/scans.py` |
| Old evaluation collector and module drawings of the pattern study | `offset_patterns/scans.collect` |
| Optics-closure inputs of the thin-counter check | a simulation-validation question for mu2e-fastsim |
| Slide figures drawn from the deck's own number files (module, corners, room, slope window), slide text, number files | the figures in each study's `figures.py`, drawn from tables |
