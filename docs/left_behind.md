# Code not moved yet

The studies' code was copied from development work areas into this repository. What stayed behind falls in four
groups. Each moves, or is replaced, when its reason goes away.

## Ready to move: its mu2e-fastsim pull request is merged

These PRs are all on mu2e-fastsim main (the `fastsim` pin); the code moves here in the next steps.

| Code | Study | Uses (mu2e-fastsim main) |
|---|---|---|
| Scan wrapper of the history reproductions (`main()` around the design scan, with the counters edits) | history | `crvfastsim.design.scan`, PR #376 |
| Gap-free top-plane scan driver | offset | PR #376 (its transform `plane_layers` moved) |
| Producing the offset scan points | offset, offset_patterns | PR #376 (the readers of their outputs moved) |
| Placement and gap census per layer-shift pattern | offset_patterns | `Design.layer_shifts`, PR #376 |
| Distance of crossings to counter and chain ends on layer-shift designs | offset_patterns | PR #376 |
| Producing the per-design deadtime jobs | offset, granular | `crvfastsim.deadtime.fastmc`, PR #372; module swaps in it, PR #387 |
| Swap model: ranking, greedy set, gain curves, module boxes, scoring jobs | granular | `crvfastsim.design.swap`, PR #369 (material model PRs #381, #383) |
| Below-plane scattering validation and benchmarks | (missed_cosmics, module) | PR #388 |
| Deadtime-model figures (fast MC against the stock simulation, windows, speed) | (deadtime) | PRs #372, #378; a simulation-validation question that belongs with mu2e-fastsim |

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
| Engine and launch scripts of the offset, offset-pattern, granular and module campaigns | need the optimiser's study specs, which are not public; they move when the studies run from a released Mu2eBO |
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
