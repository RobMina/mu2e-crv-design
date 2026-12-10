# missed_cosmics: why cosmic muons get through the CRV

Where the un-vetoed cosmic muons come from: the peaks of the inefficiency against the layer offset (a geometric
toy), the classes of muons that a full simulation misses while the fast model scores them, the sectors and angles of
the muons that reach the CRV, and how much of the statistical error comes from one realisation of the overburden.

| Module | What it does | Needs crvfastsim |
|---|---|---|
| `toy.py` | dead lines (coating + gap) of one top-sector module, shifted by L x offset per layer; fraction of lines dark in >= 2 of 4 layers against offset and slope; the offsets where dead lines of layers k apart line up | no |
| `classify.py` | per missed event: path / light / timing / other, from the Geant4 steps, the reconstructed pulses and the fast model's crossings; PE ratio and path share on vetoed control events; line through a CE-like proxy volume | no |
| `flux.py` | per (muon, sector) crossing of straight lines with the counter boxes, entry point and angles to the sector axes; per-sector histograms per live second, rates, expected un-vetoed muons per sector and per number of sectors crossed | `run2_boxes` only |
| `redraws.py` | variance of a per-muon miss probability over K overburden redraws, split into between-muon and within-muon parts; error with K draws and the K needed for a target | no |

## How to run

```bash
# toy curve, from a histogram of the sample's projected slopes dz/dy
python -m crvdesign.studies.missed_cosmics.toy toy_curve.json --slopes slope_weights.json --lit-min 2.5
# sector crossings of the lines (origin, direction, p, livetime_s and optionally pm per muon)
python -m crvdesign.studies.missed_cosmics.flux crossings "$CRVDESIGN_WORK/lines_ce.npz" cross_ce.npz
python -m crvdesign.studies.missed_cosmics.flux crossings "$CRVDESIGN_WORK/lines_incl.npz" cross_incl.npz
python -m crvdesign.studies.missed_cosmics.flux summary flux_out ce=cross_ce.npz incl=cross_incl.npz --pmiss ce
# classes of the misses of one or more designs (event records made next to the full simulation)
python -m crvdesign.studies.missed_cosmics.classify classes.json "$CRVDESIGN_WORK/events_run2.json"
```

The lines are the muons at the fast model's starting plane after the fast overburden transport
(`crvfastsim.transport`); per-muon `pm` is the design scoring's saved miss probability. The event records for
`classify.py` (Geant4 steps, reconstructed pulses, the fast model's crossings on the same line) are produced with the
full Mu2e simulation, which is not part of this repository; the record format is in the module docstring.
`redraws.var_parts` takes the [muons, draws] array of miss probabilities of the redraw runs (NaN where the muon
ranged out).

## Checked against

- `flux.run2_boxes`: mu2e-fastsim main `3e35cb6` (`geometry.find_counters`, `geometry.from_offline_config`,
  `design.module.RUN2_COUNTERS`).
- `toy.py`: reproduces the geometric toy of the offset-peak study exactly (same curves to the last digit).
- The rest has no mu2e-fastsim dependency; `flux` reads the transport's line format of main `3e35cb6`.

Inputs and outputs accept float32 or float64 arrays and compute in float64.

Tests: `tests/test_missed_cosmics.py` (the toy against hand-computed dead widths and coverage, the classes on
synthetic events, crossings and angles on synthetic counter boxes in float32 and float64, population sums, the
variance split on synthetic draws; the `fastsim` test builds the Run 2 boxes).
