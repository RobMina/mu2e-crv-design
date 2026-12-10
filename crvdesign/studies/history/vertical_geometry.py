"""Vertical lines through the top sector, pure geometry (no light model), on the fast model's geometry builder.

A vertical line at position z along the counters' width axis hits a layer when it lands on scintillator. With a
coating thickness `coat` > 0 the reflective coating on each side of a counter counts as dead (the lower bound of the
efficiency); with coat = 0 it counts as scintillator (the upper bound). With the 3-of-4 rule a line fails when fewer
than 3 layers are hit. Inefficiency = the failing fraction of z over two module pitches in the middle of T4 (the
layers repeat with the module pitch, so this is the average over a 2-module region).

    python -m crvdesign.studies.history.vertical_geometry OUT.json [--config NAME:key=value,...]... \
        [--offsets 0 130 0.5] [--coat 0.25]

Each --config is a set of counters-text edits (keys: gap_modules, gap_large, gap_small, bar_width;
:func:`.counters.edit_counters`); without one, the Run 2 counters file is used as is. Needs crvfastsim (seconds).
"""
from __future__ import annotations

import argparse
import json

import numpy as np

from .counters import EDIT_KEYS, edited_text, keep_sectors

STEP = 0.005   # mm sampling of z


def vertical_ineff(dg, coat, z, n_layers=4, required=3):
    """Fraction of the vertical lines at positions z hitting fewer than `required` of the layers 0..n_layers-1
    (counter z extent: centre z +- (half width - coat); top-sector frame: the width axis is world z)."""
    z = np.asarray(z, np.float64)
    hits = np.zeros(len(z), np.int64)
    for lay in range(n_layers):
        b = dg.layer == lay
        c = np.asarray(dg.center[b, 2], np.float64)
        hw = np.abs(np.asarray(dg.halflen[b, 1], np.float64)) - coat
        lo, hi = np.sort(c - hw), np.sort(c + hw)
        # on scintillator if more intervals have started than ended (the intervals of one layer do not overlap)
        hits += (np.searchsorted(lo, z, "right") - np.searchsorted(hi, z, "left")) > 0
    return float(np.mean(hits < required))


def module_window(dg):
    """(pitch, z samples over two module pitches around the middle of the sector) from layer 0's module centres."""
    mods = np.unique(dg.module)
    m0 = dg.layer == 0
    zc = np.sort([dg.center[m0 & (dg.module == m), 2].mean() for m in mods])
    pitch = float(np.median(np.diff(zc)))
    mid = 0.5 * (zc[len(zc) // 2 - 1] + zc[len(zc) // 2])
    return pitch, np.arange(mid - pitch, mid + pitch, STEP)


def parse_config(spec):
    """'name:key=value,key=value' -> (name, {key: float})."""
    name, _, body = spec.partition(":")
    kw = {}
    for item in filter(None, body.split(",")):
        k, _, v = item.partition("=")
        if k not in EDIT_KEYS:
            raise ValueError(f"unknown edit {k!r}; one of {sorted(EDIT_KEYS)}")
        kw[k] = float(v)
    return name, kw


def scan(configs, offsets, coat=0.25, sector="T4"):
    from crvfastsim.design import module as M
    res = {}
    for name, kw in configs.items():
        text, edits = edited_text(M.RUN2_COUNTERS, **kw)
        rows = []
        for off in offsets:
            dg, _ = keep_sectors(M.build(M.Design(layer_offset=float(off)), text, None), sector)
            pitch, z = module_window(dg)
            rows.append(dict(offset=float(off), coat0=vertical_ineff(dg, 0.0, z), coat=vertical_ineff(dg, coat, z)))
        res[name] = dict(edits=edits, pitch_mm=pitch, coat_mm=coat, rows=rows)
        print(name, edits, f"pitch {pitch:.2f}", flush=True)
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("out")
    ap.add_argument("--config", action="append", default=[], help="NAME:key=value,... (repeatable)")
    ap.add_argument("--offsets", type=float, nargs=3, default=(0.0, 130.0, 0.5), metavar=("FIRST", "LAST", "STEP"))
    ap.add_argument("--coat", type=float, default=0.25, help="coating thickness per side [mm]")
    ap.add_argument("--sector", default="T4")
    a = ap.parse_args(argv)
    configs = dict(parse_config(c) for c in a.config) or {"run2_file": {}}
    lo, hi, st = a.offsets
    offsets = np.round(np.arange(lo, hi + st / 100, st), 6)
    with open(a.out, "w") as f:
        json.dump(scan(configs, offsets, a.coat, a.sector), f, indent=0)


if __name__ == "__main__":
    main()
