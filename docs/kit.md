# The kit task `crv_design`

`crvdesign.kit.task` is the mu2e-fastsim kit (fastsimkit) task that scores one CRV design point for the optimiser:
the design applied to every Run 2 sector, the figures of merit on a pinned cosmic-muon sample, `metrics.json` out. It
moved here from mu2e-fastsim (`crv/crvfastsim/design/kit_task.py`, `kit_uva.py`), together with the paired scan
driver (`crvdesign.scan`) and the tiling figure (`crvdesign.plotting.tiling`). The simulation it calls (modules,
optics, placement, the design scorer `fom`, the knob parsers `knobs`) stays in crvfastsim.

## Registration

`pyproject.toml` declares the entry point

```toml
[project.entry-points."mu2efastsim.kit_tasks"]
crv_design = "crvdesign.kit.task"
```

With this package installed next to mu2e-fastsim, the kit (`mu2efastsim.endpoints.plugins`) takes `crv_design` from
here and ignores the in-tree copy mu2e-fastsim still carries; nothing else changes for the optimiser (same task name,
parameters, metrics and routes). The in-tree copy is deleted in a later mu2e-fastsim pull request.

## Routes

**Slurm over SSH** (`crvdesign.kit.uva`): one CPU job per point, run in the project image from two retained read-only
code snapshots, both checked by the job before it starts:

| Snapshot | Site setting | Ref (default) |
|---|---|---|
| mu2e-fastsim (manifest `code`) | `FASTSIMKIT_CRV_DESIGN_CODE` | `FASTSIMKIT_CRV_DESIGN_CODE_REF` (`crvdesign.FASTSIM_COMMIT`), or `FASTSIMKIT_CRV_DESIGN_BRANCH` |
| this package (manifest `code_extra.crvdesign`) | `FASTSIMKIT_CRVDESIGN_CODE` | `FASTSIMKIT_CRVDESIGN_CODE_REF` (`main`), or `FASTSIMKIT_CRVDESIGN_BRANCH` |

`crvdesign.FASTSIM_COMMIT` is the commit the `fastsim` extra pins (a test keeps them equal), so by default a job runs
the simulation this package was tested against.

**Mounted storage** (EAF): the job runs the shared checkouts in place, `$M2FS_CODE` (mu2e-fastsim) and the checkout
named by `FASTSIMKIT_EAF_CRVDESIGN_CODE` (this package). Each must be a clean git tree; both commits go into
`out/code.txt` (keys `commit`, `crvdesign_commit`) and from there into the result's metadata. Without
`FASTSIMKIT_EAF_CRVDESIGN_CODE` the EAF route refuses the task. The setting is read when the kit starts.

## Tests

`tests/test_kit.py` (registration, parameter domain, the Slurm and EAF bodies on a fake site, and the bodies
compared with the in-tree copy's while it exists) and `tests/test_scan.py` are marked `fastsim`.
