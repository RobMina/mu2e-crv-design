# offset: uniform layer offset scan

The layer offset (`crs.layerOffset`, 42 mm in Run 2) is the shift across the counters of each layer from the next.
The study changes it on the Run 2 modules alone and re-tiles the chains of modules, so that no gap is new or wider
than in Run 2. It places the result in the Run 2 envelope and scores each offset for the veto inefficiency for
CE-like cosmic muons, with several finder variants on the same crossings, and for deadtime.

| Module | What it does | Needs crvfastsim |
|---|---|---|
| `room.py` | per offset and chain-end mode (clip, notch, strict): placement, gap census against Run 2, counters added, clip and notch depths, end-wall moves | yes (main) |
| `tables.py` | scan point folders → scan table (per mode and offset; float32 - float64) and finder-arm table (paired differences against 42 mm on the same muons) | no |
| `plane.py` | the top sectors re-laid as one gap-free plane per layer (`plane_layers`), and the plane-vs-placed table | `plane_from_counters` only |
| `plane_scan.py` | the scan tool with the scored build replaced by the plane (one point per job) | yes |
| `deadtime.py` | merge of the per-design deadtime jobs: ratio to nominal with the error from the spread of the jobs | no |
| `figures.py` | inefficiency against offset per mode, top sectors against the rest, finder arms, deadtime | no |

Shared statistics (`mean_err`, `paired`, `sector_groups`) are in `crvdesign/stats.py`.

## How to run

```bash
python -m crvdesign.studies.offset.room room.json --offsets 0 60 5 --modes clip notch
# one scan job per offset (simulation scan tool, see below), then where the outputs are:
python -m crvdesign.studies.offset.tables "$CRVDESIGN_WORK/offset/scan" --scan-tsv offset_scan.tsv --arms-tsv offset_arms.tsv
# one plane job per offset: python -m crvdesign.studies.offset.plane_scan o042/plane_stats.json <scan arguments>
python -m crvdesign.studies.offset.plane "$CRVDESIGN_WORK/offset/plane" "$CRVDESIGN_WORK/offset/scan" offset_plane.tsv
python -m crvdesign.studies.offset.deadtime "$CRVDESIGN_WORK/offset/deadtime" offset_deadtime.tsv
python -m crvdesign.studies.offset.figures figs --scan offset_scan.tsv --arms offset_arms.tsv \
    --plane offset_plane.tsv --deadtime offset_deadtime.tsv
```

Scan points (run by the optimiser's engine, `docs/left_behind.md`; by hand: `batch/study.sbatch crvdesign.scan`): `python -m crvdesign.scan` with `--finder-slope-test stock --finder-arms slope:T3=-6:6 off
--save-p-miss`, one folder per point named `o<NNN>` (clip, float64), `f32_o<NNN>`, `notch_o<NNN>`. The scan tool
is `crvdesign.scan` (moved from mu2e-fastsim); the plane driver that wraps it is `plane_scan.py`. The deadtime jobs run
`python -m crvfastsim.deadtime.fastmc --design-only` (PR #372, on main). This package reads their outputs.
Measured cost: about 0.5 core-h per scan point, 0.45 core-h per plane point, 0.44 core-h per deadtime job
(CPU-only batch nodes).

## Checked against

- `room.py`: mu2e-fastsim main `3e35cb6` (`placement.place` with `offset_ends`, `gaps.compare`, `layout.offset_plan`).
- `tables.py`, `plane.py`: the output format of `crvfastsim.design.scan` on the PR #376 branch at `0c98935`.
- `deadtime.py`: the output format of `crvfastsim.deadtime.fastmc` on the PR #372 branch at `f27fc4e`.

Tests: `tests/test_offset.py` (synthetic scan folders in float32 and float64, the plane on a synthetic top sector, the
deadtime merge, the figures; the `fastsim` test places the nominal design).
