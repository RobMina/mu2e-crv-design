"""Per-muon distance of the CRV crossings to the nearest counter end and to the sector's across-counter end (the chain
end), for each design: geometry only, no scoring.

    python -m crvdesign.studies.offset_patterns.ends --designs POINTS.json[,MORE.json] --labels L1,L2,... \
        <the kit job's arguments (crvdesign.kit.task parser): --out, --muons, --lookup-dir, placement, ...>

Counter ends include the length joints and sector ends along the counters. Writes <out>/ends_<label>.npz with, per
muon [n]: d_len, d_side (mm, inf where the muon crosses no counter), n_cross, n_near_len, n_near_side (crossings within
NEAR mm), sec_len, sec_side (sector index of the nearest crossing, -1 none), stopped; and names (sector names); and
counters_<label>.txt, the placed counters text the geometry is built on (for a stock reference). The crossings are
captured where the scoring first uses them, after the designed stack (below.stack_reach), and scoring stops there:
straight lines only (no --below-gdml), all muons in one block. Measured cost: see the study README.
"""
from __future__ import annotations

import dataclasses
import json
import os
import sys
import time
from contextlib import contextmanager

import numpy as np

NEAR = 100.0


class _Stop(Exception):
    pass


def distances(dg, idx, pos, n, near=NEAR):
    """Per muon: the smallest distance of its crossings (rows idx [m, 2] = (muon, bar), pos [m, 6] = entry and exit in
    bar coordinates) to a counter end along the length (d_len) and to its (sector, layer)'s across-counter extent
    (d_side); the sector of that crossing; the crossings within `near`; the crossing count."""
    it, b = idx[:, 0].astype(np.int64), idx[:, 1].astype(np.int64)
    pos = np.asarray(pos, np.float64)
    s, lay = dg.sector[b].astype(np.int64), dg.layer[b].astype(np.int64)
    hl = np.asarray(dg.halflen, np.float64)[b]
    d_len = hl[:, 2] - np.maximum(np.abs(pos[:, 2]), np.abs(pos[:, 5]))
    # across-counter coordinate in the sector frame, and the extent of each (sector, layer)
    axes = np.asarray(dg.axes, np.float64)
    w_all = np.einsum("ij,ij->i", np.asarray(dg.center, np.float64), axes[dg.sector][:, 1, :])
    key_all = dg.sector.astype(np.int64) * 64 + dg.layer.astype(np.int64)
    nk = int(key_all.max()) + 1
    lo, hi = np.full(nk, np.inf), np.full(nk, -np.inf)
    np.minimum.at(lo, key_all, w_all - dg.halflen[:, 1])
    np.maximum.at(hi, key_all, w_all + dg.halflen[:, 1])
    key = s * 64 + lay
    xin, xout = w_all[b] + pos[:, 1], w_all[b] + pos[:, 4]
    d_side = np.minimum(np.minimum(xin, xout) - lo[key], hi[key] - np.maximum(xin, xout))
    out = {}
    for nm, d in (("len", d_len), ("side", d_side)):
        dm = np.full(n, np.inf)
        np.minimum.at(dm, it, d)
        o = np.lexsort((d, it))                     # per muon, the crossing with the smallest distance first
        first = np.ones(len(o), bool)
        first[1:] = it[o][1:] != it[o][:-1]
        sec = np.full(n, -1, np.int16)
        sec[it[o][first]] = s[o][first]
        out[f"d_{nm}"] = dm.astype(np.float32)
        out[f"sec_{nm}"] = sec
        out[f"n_near_{nm}"] = np.bincount(it, weights=(d <= near), minlength=n).astype(np.int16)
    out["n_cross"] = np.bincount(it, minlength=n).astype(np.int16)
    return out


@contextmanager
def captured_crossings(cap):
    """Within the block, the first stack_reach of a scoring records the geometry, the reached crossings and the stopped
    muons in `cap` and stops the scoring (_Stop); layout.build records the counters text it builds on."""
    from crvfastsim.design import below as BL
    from crvfastsim.design import layout as L
    reach0, build0 = BL.stack_reach, L.build

    def build(design, text, *a, **k):
        cap["counters_text"] = text            # the placed layout the scored geometry is built on
        return build0(design, text, *a, **k)

    def stack_reach(dg, tv, idx, pos, *a, **k):
        if not tv.straight:
            raise SystemExit("ends: straight lines only (no below-plane material)")
        rc = reach0(dg, tv, idx, pos, *a, **k)
        cap.update(dg=dg, idx=np.asarray(idx)[rc.uniq], pos=np.asarray(rc.pos), stopped=np.asarray(rc.stopped, bool))
        raise _Stop

    BL.stack_reach, L.build = stack_reach, build
    try:
        yield
    finally:
        BL.stack_reach, L.build = reach0, build0


def main(argv=None):
    from crvdesign.kit import task as KT
    from crvfastsim.design import fom
    from crvfastsim.design import module as M
    p = KT.parser("python -m crvdesign.studies.offset_patterns.ends")
    p.add_argument("--designs", required=True, help="points files (comma-separated), [{label, design}]")
    p.add_argument("--labels", required=True, help="comma-separated labels of the points to measure")
    a = p.parse_args(sys.argv[1:] if argv is None else argv)
    pts = {}
    for f in a.designs.split(","):
        with open(f) as fh:
            pts.update({pt["label"]: pt["design"] for pt in json.load(fh)})
    labels = a.labels.split(",")
    missing = [lab for lab in labels if lab not in pts]
    if missing:
        raise SystemExit(f"ends: labels not in the points files: {missing}")
    designs = {lab: M.Design(**KT.design_dict(pts[lab])) for lab in labels}
    ctx, cfg, muons = KT.setup(a)
    if cfg.below is not None:
        raise SystemExit("ends: straight lines only (no --below-gdml)")
    cfg = dataclasses.replace(cfg, block_muons=0)                 # every muon in one capture
    n = len(muons["p"])
    os.makedirs(a.out, exist_ok=True)
    for lab in labels:
        t0 = time.perf_counter()
        cap = {}
        with captured_crossings(cap):
            try:
                fom.evaluate(designs[lab], muons, ctx, cfg, None, np.float64)
            except _Stop:
                pass
        if "dg" not in cap:
            raise SystemExit(f"ends: {lab}: no crossings captured")
        dg = cap["dg"]
        out = distances(dg, cap["idx"], cap["pos"], n)
        out["stopped"] = cap["stopped"]
        out["names"] = np.array(dg.sector_names)
        np.savez_compressed(os.path.join(a.out, f"ends_{lab}.npz"), **out)
        if cap.get("counters_text"):
            with open(os.path.join(a.out, f"counters_{lab}.txt"), "w") as f:
                f.write(cap["counters_text"])
        cov = out["n_cross"] > 0
        print(json.dumps(dict(label=lab, n=n, covered=int(cov.sum()), rows=len(cap["idx"]),
                              near_len=float((out["d_len"][cov] <= NEAR).mean()) if cov.any() else None,
                              near_side=float((out["d_side"][cov] <= NEAR).mean()) if cov.any() else None,
                              wall_s=time.perf_counter() - t0)), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
