"""The reproduction scans: the paired scan tool (:mod:`crvdesign.scan`) with the geometry changed the way an earlier
layer-offset study had it.

    python -m crvdesign.studies.history.scan [options] -- <scan arguments>

--counters      the counters file the edits start from (default: the Run 2 file, module.RUN2_COUNTERS)
--gap-modules   crs.gapBetweenModules [mm] (Run 2 file: 3.66; as built 3.0; the earlier studies 1-5)
--gap-large     crs.gapLarge [mm], the gap between di-counters (Run 2: 0.2)
--gap-small     crs.gapSmall [mm], the gap inside a di-counter (Run 2: 0.0)
--bar-width     counter width [mm] written into the text (default: the file's; 50 for the 5 cm counters of the earliest
                studies). Design.width scales the tables instead; this changes the stock module, as those studies did.
--flip-offset   negate every sector's crs.offsetDirection: a negative layer offset (Design.layer_offset takes 0-500 mm)
--only-sectors  comma-separated sector names (or prefixes ending in '*', e.g. 'T*'): every other sector's counters and
                absorbers are dropped from the scored build, so a single sector standing alone (no rescue by another)
                is scored; the gap census is skipped
--denominators  after the scan, write layers_<label>.npz per point (:func:`..denominators.layer_footprints`) and
                summary.json: per point, the inefficiency per muon crossing every layer footprint of the sector
                (:func:`..denominators.per_crossing`), paired against the first --refs point
--summary-designs  with --denominators: the full points file of a resumed job (its earlier points' P(miss) files are
                in --out; the scan itself runs only the points of its --designs)

Everything else (muons, thresholds, finder arms, paired references, float32 / float64) is the scan tool's own; the
scan must save per-muon P(miss) (--save-p-miss) for --denominators. Unplaced only (no --place-policy): module.build on
the stock sector positions, as the standalone studies; layer offsets of either sign. Writes the edited keys into
<out>/repro.json next to scan.json. Measured cost: see the study README.
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import os
import sys
from contextlib import contextmanager

import numpy as np

from .counters import edited_text, keep_sectors
from .denominators import layer_footprints, per_crossing


def _parser():
    p = argparse.ArgumentParser(prog="python -m crvdesign.studies.history.scan",
                                usage="%(prog)s [options] -- <scan arguments>")
    p.add_argument("--counters", default="")
    p.add_argument("--gap-modules", type=float, default=None)
    p.add_argument("--gap-large", type=float, default=None)
    p.add_argument("--gap-small", type=float, default=None)
    p.add_argument("--bar-width", type=float, default=None)
    p.add_argument("--only-sectors", default="")
    p.add_argument("--flip-offset", action="store_true")
    p.add_argument("--denominators", action="store_true")
    p.add_argument("--summary-designs", default="")
    return p


def _option(argv, name):
    return argv[argv.index(name) + 1] if name in argv else None


def _refs(argv):
    if "--refs" not in argv:
        return []
    rest = argv[argv.index("--refs") + 1:]
    return rest[:next((k for k, w in enumerate(rest) if w.startswith("--")), len(rest))]


@contextmanager
def edited_geometry(text, only_sectors, info, keep):
    """Within the block, the kit's setup scores on `text` and the scored builds keep only `only_sectors`."""
    from crvdesign.kit import task as KT
    from crvfastsim.design import fom as FOM
    from crvfastsim.design import module as M
    setup0, build0, census0 = KT.setup, M.build, FOM.gap_census

    def setup(args):
        ctx, cfg, muons = setup0(args)
        if cfg.placement is not None:
            raise SystemExit("history scan: unplaced only (no --place-policy)")
        ctx = dataclasses.replace(ctx, counters=text)
        if only_sectors:   # slope windows and coincidence groups of dropped sectors would name absent sectors
            kept = set(keep_sectors(build0(M.Design(), text, None), only_sectors)[1])
            cfg = dataclasses.replace(cfg, slope_windows=tuple(w for w in cfg.slope_windows if w[0] in kept),
                                      coincidence_groups=tuple(g for g in cfg.coincidence_groups if g[0] in kept))
        keep.update(ctx=ctx, muons=muons)
        return ctx, cfg, muons

    def build(design=M.Design(), counters=M.RUN2_COUNTERS, sector_yields=None):
        dg = build0(design, counters, sector_yields)
        if only_sectors and sector_yields is not None:      # the scored build (the census build has no yields)
            dg, info["kept"] = keep_sectors(dg, only_sectors)
            info["builds"] += 1
        return dg

    KT.setup, M.build = setup, build
    if only_sectors:      # the gap census compares against the whole stock CRV: not meaningful for a sector subset
        FOM.gap_census = lambda *a, **k: dict(skipped="history scan --only-sectors")
    try:
        yield
    finally:
        KT.setup, M.build, FOM.gap_census = setup0, build0, census0


def denominators(out, designs_path, refs, text, keep):
    """layers_<label>.npz per point and summary.json (per muon crossing every layer footprint)."""
    from crvdesign.kit import task as KT
    from crvfastsim.design import module as M
    yields = {n: sc.yield_per_mev for n, sc in keep["ctx"].sectors.items()}
    with open(designs_path) as f:
        pts = json.load(f)
    rows, ref_pm = [], {}
    for pt in sorted(pts, key=lambda q: q["label"] not in refs[:1]):     # the reference first
        dg = M.build(M.Design(**KT.design_dict(pt["design"])), text, yields)
        lf = layer_footprints(dg, keep["muons"]["origin"], keep["muons"]["direction"])
        np.savez_compressed(os.path.join(out, f"layers_{pt['label']}.npz"), **lf)
        pm = dict(np.load(os.path.join(out, f"p_miss_{pt['label']}.npz")))
        if pt["label"] in refs[:1]:
            ref_pm = pm
        rows.append(dict(label=pt["label"], design=pt["design"],
                         **per_crossing(lf, pm, ref_pm, n_layers=int(np.max(dg.n_layers)))))
    with open(os.path.join(out, "summary.json"), "w") as f:
        json.dump(dict(ref=refs[:1], rows=sorted(rows, key=lambda r: r["label"]),
                       note="inefficiency per muon crossing every layer footprint of the sector"), f, indent=1)


def main(argv=None):
    from crvdesign import scan as S
    from crvfastsim.design import module as M
    argv = sys.argv[1:] if argv is None else list(argv)
    if "--" not in argv:
        raise SystemExit(__doc__)
    i = argv.index("--")
    a, scan_argv = _parser().parse_args(argv[:i]), argv[i + 1:]
    out = _option(scan_argv, "--out")
    if out is None:
        raise SystemExit("history scan: the scan arguments need --out")
    if a.denominators and "--save-p-miss" not in scan_argv:
        raise SystemExit("history scan: --denominators needs the scan's --save-p-miss")
    text, edits = edited_text(a.counters or M.RUN2_COUNTERS, a.gap_modules, a.gap_large, a.bar_width, a.flip_offset,
                              a.gap_small)
    info, keep = dict(edits=edits, only_sectors=a.only_sectors, kept=None, builds=0), {}
    print(f"history scan: {json.dumps(info)}", flush=True)
    with edited_geometry(text, a.only_sectors, info, keep):
        rc = S.main(scan_argv)
        if a.denominators and rc == 0:
            denominators(out, a.summary_designs or _option(scan_argv, "--designs"), _refs(scan_argv), text, keep)
            info["denominators"] = True
    with open(os.path.join(out, "repro.json"), "w") as f:
        json.dump(info, f, indent=1)
    return rc


if __name__ == "__main__":
    sys.exit(main())
