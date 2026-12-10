"""Room for a layer offset in the Run 2 envelope: placement and gap census per offset and chain-end mode.

A layer offset widens every module (a parallelogram) and shifts each layer's counters. The simulation re-tiles each
chain of modules so that no gap is new or wider than in Run 2, places the design in the Run 2 envelope, and treats a
chain end without room as "strict" (refuse), "clip" (cut the end counters back) or "notch" (cut the shielding).
This driver records, per offset and mode, whether the design places, the gap census against Run 2 (violations and
their kinds), the counters the re-tiling adds, the clip and notch depths, and the end-wall moves. Geometry only, a
few seconds per point on one core (needs crvfastsim; the Offline counters file is found through MU2E_SEARCH_PATH or
fetched from the public Offline repository).

    python -m crvdesign.studies.offset.room OUT.json [--offsets 0 60 5] [--modes clip notch]
"""
from __future__ import annotations

import argparse
import json

import numpy as np


def room_scan(offsets, modes=("clip", "notch")):
    from crvfastsim.design import gaps as GP
    from crvfastsim.design import layout as L
    from crvfastsim.design import module as M
    from crvfastsim.design import placement as P
    c0 = GP.stock_config()
    dg0 = M.build(M.Design())
    room = {}
    for mode in modes:
        cfg = P.PlacementConfig(tie_walls=True, stagger_mm=(0.0,), offset_ends=mode)
        room[mode] = []
        for off in offsets:
            design = M.Design(layer_offset=float(off))
            v = P.place(design, cfg=cfg)[0]
            dg = L.build(design, v.text, None, v.layout)
            r = GP.compare(dg, dg0, c0)
            plans = L.offset_plan(c0, design, v.layout)
            notch = (v.offset_ends or {}).get("notch") or {}
            shifts = v.placement.shifts if v.placement is not None else {}
            room[mode].append(dict(
                offset=float(off), feasible=bool(v.feasible), census_ok=bool(r["ok"]), n_violations=r["n_violations"],
                kinds=sorted({x["kind"] for x in r["violations"]}),
                extra_counters=int(sum(p["extra_counters"] for p in plans)),
                clip_mm=round(max([p.get("clip_mm", 0.0) for p in plans] + [0.0]), 2),
                notch_mm=round(max(list(notch.values()) + [0.0]), 2),
                chains={"-".join([p["sectors"][0], p["sectors"][-1]]): dict(
                    extra=p["extra_counters"], shift_mm=p["shift_mm"], clip_mm=p.get("clip_mm", 0.0)) for p in plans},
                shift_U=round(float(shifts.get("U", 0.0)), 2), shift_D=round(float(shifts.get("D1", 0.0)), 2)))
            x = room[mode][-1]
            print(f"{mode} {off:5.1f}: feasible {x['feasible']} census {x['census_ok']} ({x['n_violations']}) "
                  f"{x['kinds']} clip {x['clip_mm']} notch {x['notch_mm']}", flush=True)
    return room


def max_clean_offset(points):
    """The largest offset up to which every point places with a clean gap census (None if the first does not)."""
    best = None
    for p in sorted(points, key=lambda p: p["offset"]):
        if not (p["feasible"] and p["census_ok"]):
            break
        best = p["offset"]
    return best


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("out")
    ap.add_argument("--offsets", type=float, nargs=3, default=(0.0, 60.0, 5.0), metavar=("FIRST", "LAST", "STEP"))
    ap.add_argument("--modes", nargs="+", default=["clip", "notch"], choices=["strict", "clip", "notch"])
    a = ap.parse_args(argv)
    lo, hi, st = a.offsets
    offsets = sorted(set(np.round(np.arange(lo, hi + st / 100, st), 6).tolist()) | ({42.0} if lo <= 42 <= hi else set()))
    room = room_scan(offsets, a.modes)
    room["max_clean_offset"] = {m: max_clean_offset(room[m]) for m in a.modes}
    with open(a.out, "w") as f:
        json.dump(room, f, indent=1)


if __name__ == "__main__":
    main()
