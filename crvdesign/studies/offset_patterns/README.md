# offset_patterns: per-layer offset patterns

Instead of one uniform offset, each layer gets its own shift along the offset direction: V, inverted V, zigzags and
skewed chevrons. Each pattern family is scanned along its scale. The questions are whether any pattern beats the
best uniform offset, and how wide each family's minimum is.

| Module | What it does | Needs crvfastsim |
|---|---|---|
| `patterns.py` | the families and their scale; Run 2 counter dimensions; analytic joint-alignment angles, counter-edge separation, added footprint | no |
| `scans.py` | collects the scan jobs per family; paired differences against Run 2 and against the best uniform offset (per-muon P(miss)); width of each family's minimum (within 25 % of it) | no |
| `figures.py` | joint-alignment chart (analytic); ranking of every point against the best uniform offset | no |

## How to run

```bash
python -m crvdesign.studies.offset_patterns.figures figs                       # analytic alignment chart
# scan jobs (simulation scan tool with Design.layer_shifts), then where the outputs are:
python -m crvdesign.studies.offset_patterns.scans "$CRVDESIGN_WORK/offset_patterns/scan" scans.json
python -m crvdesign.studies.offset_patterns.figures figs --scans scans.json
```

The scan points need `Design.layer_shifts` and the scan tool, both in mu2e-fastsim PR #376. The labels are
`<family><scale>`, e.g. `U9`, `Z16`, `SV12.84`, plus `run2`. The placement and gap-census driver for the patterns
needs the same PR and moves here when it merges. Measured cost: 8 scan jobs, about 81 core-h for 30 designs on
885k muons.

## Checked against

- `patterns.py`, `figures.py`: no simulation code.
- `scans.py`: the output format of `crvfastsim.design.scan` on the PR #376 branch at `0c98935`.

Tests: `tests/test_offset_patterns.py`. Synthetic scan jobs: one uniform family, one zigzag family whose points all
open new gaps, and a float32 twin. Also covered: the width interpolation and both figures.
