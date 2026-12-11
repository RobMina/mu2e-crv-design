# history: reproductions of the earlier layer-offset studies

The 42 mm layer offset of the CRV comes from offset scans made in 2015-2020 with standalone simulations: cosmic muons
through one sector, light yield quoted in PE/cm, inefficiency per muon crossing all four layers. This package redoes
those scans with the fast CRV model, with the geometry and the light yield changed the way each earlier study had
them. **Code only**: the earlier studies' curves and parameter sets are collaboration documents and stay out of this
repository; their parameters go in through the command-line options below.

| Module | What it does | Needs crvfastsim |
|---|---|---|
| `counters.py` | edits of the counters text every build reads (module gap, di-counter gaps, counter width, sign of the offset); `keep_sectors` drops every sector but the studied one (a "standalone" sector, no rescue by another) | `edited_text` only |
| `denominators.py` | the earlier normalisation: per muon crossing every layer footprint of the sector (gaps included); mean P(miss), its error, paired differences, upstream/downstream split | no |
| `toy_sample.py` | cos^n-zenith toy muons on the top sector, the stand-in for the earlier generators (float32 or float64) | start plane only |
| `vertical_geometry.py` | vertical lines through the top sector, pure geometry: fraction failing 3 of 4 layers against the offset, coating dead or live | yes |
| `ly_calib.py` | the model's PE per cm at 1 m from the read-out end at pe_scale 1; the pe_scale that reproduces a quoted yield Y is Y / pe_per_cm | yes, + lookup tables |
| `scan.py` | the reproduction scan: the scan tool on the edited counters text, a sector standing alone (`--only-sectors`), the per-crossing denominators | yes |
| `split.py` | upstream / downstream split of a scan job from its per-muon files | no |
| `collect.py` | one results file of curves (inefficiency against offset) from the jobs' summary files | no |

## How to run

```bash
pip install -e ".[fastsim]"
python -m crvdesign.studies.history.toy_sample toy.npz --n 1000000 --cos-power 2 --flux-weight --max-zenith 78.5
python -m crvdesign.studies.history.ly_calib --lookup-dir "$CRVFS_LOOKUP_DIR" --bar-width 50 --out calib.json
python -m crvdesign.studies.history.vertical_geometry vertical.json --config run2_file \
    --config wide_gap:bar_width=50,gap_small=1,gap_large=2,gap_modules=5
python -m crvdesign.studies.history.split "$CRVDESIGN_WORK/history/<job>" --sector T4
python -m crvdesign.studies.history.collect "$CRVDESIGN_WORK/history" repro_results.json
```

The offset scans themselves run `scan.py`: the paired scan tool (`crvdesign.scan`) on the edited counters text,
with the denominators written per point, e.g.

```bash
python -m crvdesign.studies.history.scan --gap-modules 5.0 --only-sectors T4 --bar-width 50 --denominators -- \
    --out "$CRVDESIGN_WORK/history/<job>" --muons toy.npz --lookup-dir "$CRVFS_LOOKUP_DIR" --dtype float64 ... \
    --designs offsets.json --refs a000 --save-p-miss
``` `split.py` and `collect.py` work on its outputs.

## Checked against

- `counters`, `denominators`, `toy_sample`, `vertical_geometry`, `ly_calib`: mu2e-fastsim main `3e35cb6` (the symbols
  used: `module.build`, `Design.layer_offset`, `fom.Context`, `fom.sector_pe`, `veto.sector_crossings`,
  `module.readout_sides`, `geometry.find_counters`, `transport.msc_plane`).
- The reproduction run (docs/history.md) used the PR #376 branch at `0c98935`.

Tests: `tests/test_history.py` (float32 and float64; the `fastsim` tests build the real Run 2 top sector).
