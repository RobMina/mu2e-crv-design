"""Light-yield calibration for the reproductions: the fast model's mean PE per counter end per cm of path, for a
vertical muon crossing at a given distance (default 1 m) from that end, at pe_scale = 1, in one sector of the Run 2
counters (optionally with the counter width and gaps edited, :mod:`.counters`).

    python -m crvdesign.studies.history.ly_calib --lookup-dir DIR [--sector T4] \
        [--bar-width 50 --gap-modules 5 --gap-large 2 --gap-small 1] [--p 3000] [--dtype float64] [--out calib.json]

The earlier studies quote light yield as PE/cm at 1 m (both SiPMs of an end). Expected PE is linear in pe_scale, so the
pe_scale reproducing a quoted yield Y [PE/cm] is Y / pe_per_cm. Lines run along -y through the middle of every counter's
width, at the given distance from each end; only full-thickness crossings are kept; the near end (the brighter) is the
one at that distance. Needs crvfastsim and the optical lookup tables (--lookup-dir).
"""
from __future__ import annotations

import argparse
import dataclasses
import json

import numpy as np

from .counters import edited_text, keep_sectors


def pe_per_cm(lookup_dir, sector="T4", bar_width=None, gap_modules=None, gap_large=None, gap_small=None, p=3000.0,
              dist=1000.0, dtype=np.float64):
    from crvfastsim.design import fom as FOM
    from crvfastsim.design import module as M
    from crvfastsim.design import optics as O
    from crvfastsim.design import veto as V
    text, edits = edited_text(M.RUN2_COUNTERS, gap_modules, gap_large, bar_width, False, gap_small)
    ctx = dataclasses.replace(FOM.Context(lookup_dir=lookup_dir), counters=text)
    yields = {n: s.yield_per_mev for n, s in ctx.sectors.items()}
    dg, _ = keep_sectors(M.build(M.Design(), text, yields), sector)
    s = list(dg.sector_names).index(sector)
    b = np.flatnonzero(dg.sector == s)
    ax = dg.axes[s]                      # rows: thickness, width, length directions (world)
    c, h = dg.center[b], dg.halflen[b]
    out = {}
    for side, sgn in (("minus", -1.0), ("plus", 1.0)):
        # a point `dist` inside the chosen end, at the middle of the counter's width, above the stack
        pt = c + (sgn * (h[:, 2] - dist))[:, None] * ax[2]
        o = pt + np.array([0.0, 400.0, 0.0])
        d = np.tile([0.0, -1.0, 0.0], (len(o), 1))
        idx, pos = V.sector_crossings(dg, o, d)
        path = np.linalg.norm(pos[:, 3:] - pos[:, :3], axis=1)
        own = idx[:, 1] == b[idx[:, 0]]
        full = own & (np.abs(path - 2 * h[idx[:, 0], 0]) < 1e-3)
        pe = FOM.sector_pe(dg, ctx, idx[full], pos[full], np.full(len(o), p), O.OpticsConfig(pe_scale=1.0), dtype)
        pe = np.asarray(pe, np.float64)
        near, far = pe.max(axis=1), pe.min(axis=1)
        per_cm = near / (path[full] / 10.0)
        out[side] = dict(n=int(full.sum()), pe_near=float(near.mean()), pe_far=float(far.mean()),
                         pe_per_cm=float(per_cm.mean()), pe_per_cm_sd=float(per_cm.std()),
                         path_mm=float(path[full].mean()))
    return dict(sector=sector, edits=edits, p=p, dist_mm=dist, dtype=np.dtype(dtype).name,
                readout=M.readout_sides(ctx.sectors[sector].reflector), counter_length_mm=float(2 * h[0, 2]),
                sides=out, pe_per_cm=float(np.mean([v["pe_per_cm"] for v in out.values()])))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--lookup-dir", required=True)
    ap.add_argument("--sector", default="T4")
    ap.add_argument("--bar-width", type=float, default=None)
    ap.add_argument("--gap-modules", type=float, default=None)
    ap.add_argument("--gap-large", type=float, default=None)
    ap.add_argument("--gap-small", type=float, default=None)
    ap.add_argument("--p", type=float, default=3000.0)
    ap.add_argument("--dist", type=float, default=1000.0, help="distance from the read-out end [mm]")
    ap.add_argument("--dtype", choices=("float32", "float64"), default="float64")
    ap.add_argument("--out", default="")
    a = ap.parse_args(argv)
    res = pe_per_cm(a.lookup_dir, a.sector, a.bar_width, a.gap_modules, a.gap_large, a.gap_small, a.p, a.dist,
                    np.dtype(a.dtype))
    print(json.dumps(res, indent=1))
    if a.out:
        with open(a.out, "w") as f:
            json.dump(res, f, indent=1)


if __name__ == "__main__":
    main()
