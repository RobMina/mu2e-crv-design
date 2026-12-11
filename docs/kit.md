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

With this package installed next to mu2e-fastsim, the kit (`mu2efastsim.endpoints.plugins`) registers `crv_design`
from here: the same task name, parameters, metrics and routes as the copy mu2e-fastsim carried until its #423. Without
this package, the kit has no `crv_design` task.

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

`tests/test_kit.py` (registration, parameter domain, the Slurm and EAF bodies on a fake site), `tests/test_kit_params.py`
(the kit params and metrics of the design features), `tests/test_scan.py` and `tests/test_tiling.py` are marked
`fastsim`. Before the in-tree copy was deleted, the moved task's Slurm and EAF bodies were checked to equal the in-tree
ones but for the code they run (mu2e-crv-design #12).
