"""Top-sector tiling of designs: the area of the top plane by the number of layers a vertical track crosses.

    python -m crvdesign.studies.module.tiling OUT.json [--design NAME=JSON ...] [--placed] [--grid 5]

A design is a JSON object of ``crvfastsim.design.module.Design`` keys, or a file holding one; without --design the
nominal Run 2 geometry is used. With --placed the design is laid out and placed in the Run 2 envelope
(``layout``/``placement``), otherwise tiled on the stock module positions. Per design: area [m2] crossed by all
layers, one layer short, and two or more short (inside the top-sector outline), and the gap or overlap per layer
at every boundary between sectors along z. Uses ``crvfastsim.design.tiling_plot`` of mu2e-fastsim main.
"""
from __future__ import annotations

import argparse
import json
import os

import numpy as np

GRID_MM = 5.0


def area_by_layers(count, n_layers, grid_mm=GRID_MM):
    """Areas [m2] of a layers-crossed map (cells of grid_mm): full depth, one short, two or more short (inside)."""
    count = np.asarray(count)
    cell = grid_mm * grid_mm / 1e6
    return dict(full=float((count == n_layers).sum() * cell), one_short=float((count == n_layers - 1).sum() * cell),
                two_short=float(((count <= n_layers - 2) & (count > 0)).sum() * cell))


def design_tiling(design=None, placed=False, grid_mm=GRID_MM, counters=None):
    """Areas and boundaries of one design (dict of Design keys; None = Run 2)."""
    from crvfastsim.design import module as M
    from crvfastsim.design import tiling_plot as TP
    dg, v = TP.geometry(M.Design(**(design or {})), placed, counters=counters)
    rows, nl = TP.top_boxes(dg)
    count, _, _ = TP.layer_map(rows, nl, grid_mm)
    res = dict(n_layers=nl, area_m2=area_by_layers(count, nl, grid_mm), boundaries=TP.boundaries(rows, nl))
    if v is not None:
        res["feasible"] = bool(v.feasible)
    return res


def parse_design(spec):
    """NAME=JSON-or-file -> (name, dict)."""
    name, _, text = spec.partition("=")
    if not text:
        return name, {}
    if os.path.exists(text):
        with open(text) as f:
            return name, json.load(f)
    return name, json.loads(text)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("out")
    ap.add_argument("--design", action="append", default=[], metavar="NAME=JSON")
    ap.add_argument("--placed", action="store_true")
    ap.add_argument("--grid", type=float, default=GRID_MM)
    a = ap.parse_args(argv)
    designs = dict(parse_design(s) for s in a.design) or {"run2": {}}
    res = {name: design_tiling(d, a.placed, a.grid) for name, d in designs.items()}
    with open(a.out, "w") as f:
        json.dump(res, f, indent=1)
    for name, r in res.items():
        print(name, {k: round(v, 2) for k, v in r["area_m2"].items()})


if __name__ == "__main__":
    main()
