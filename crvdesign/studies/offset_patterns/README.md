# offset_patterns: per-layer offset patterns

Instead of one uniform offset, each layer gets its own shift along the offset direction: V, inverted V, zigzags and
skewed chevrons. Each pattern family is scanned along its scale. The questions are whether any pattern beats the
best uniform offset, and how wide each family's minimum is.

| Module | What it does | Needs crvfastsim |
|---|---|---|
| `patterns.py` | the families and their scale; Run 2 counter dimensions; analytic joint-alignment angles, counter-edge separation, added footprint | no |
| `scans.py` | collects the scan jobs per family; paired differences against Run 2 and against the best uniform offset (per-muon P(miss)); width of each family's minimum (within 25 % of it) | no |
| `figures.py` | joint-alignment chart (analytic); ranking of every point against the best uniform offset | no |
| `ends.py` | per muon, the distance of its crossings to the nearest counter end and to the sector's chain end, per design (geometry only, no scoring) | yes |

## How to run

```bash
python -m crvdesign.studies.offset_patterns.figures figs                       # analytic alignment chart
# one scan job per family (batch/study.sbatch crvdesign.scan --designs <family>.json --save-p-miss ...), then:
python -m crvdesign.studies.offset_patterns.scans "$CRVDESIGN_WORK/offset_patterns/scan" scans.json
python -m crvdesign.studies.offset_patterns.figures figs --scans scans.json
# distances to counter and chain ends for chosen points (the kit job's arguments, as the scan's):
python -m crvdesign.studies.offset_patterns.ends --designs uniform.json,chevrons.json --labels run2,U9,C20 \
    --out "$CRVDESIGN_WORK/offset_patterns/ends" --muons "$CRVDESIGN_SAMPLE" --lookup-dir "$CRVFS_LOOKUP_DIR" ...
```

The scan points need `Design.layer_shifts` (mu2e-fastsim) and the scan tool (`crvdesign.scan`). The labels are
`<family><scale>`, e.g. `U9`, `Z16`, `SV12.84`, plus `run2`. Each point's placement and gap census are in its scan
row (`gap_census`), so they need no driver of their own. `ends.py` captures the crossings after the designed stack and
stops before the light, for straight lines only (no `--below-gdml`). Measured cost: 8 scan jobs, about 81 core-h for 30 designs on
885k muons.

## Checked against

- `patterns.py`, `figures.py`: no simulation code.
- `scans.py`: the output format of `crvfastsim.design.scan` on the PR #376 branch at `0c98935` (now `crvdesign.scan`).
- `ends.py`: the crossings of mu2e-fastsim `below.stack_reach` (main `02cdcde`); its first form ran on the PR #376
  branch, where the scoring cut the stack with `veto.stack_range`.

Tests: `tests/test_offset_patterns.py`. Synthetic scan jobs: one uniform family, one zigzag family whose points all
open new gaps, and a float32 twin. Also covered: the width interpolation and both figures.
