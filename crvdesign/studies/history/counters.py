"""Geometry edits for the reproductions of the earlier layer-offset studies.

The earlier studies used counters, gaps and module spacings that differ from today's Run 2 counters file. Rather than
add parameters to the simulation, the reproductions edit the counters text every build reads (the same
``crs.*`` keys Offline uses) and, for the studies of a single sector standing alone, drop every other sector from the
built geometry.

- :func:`edit_counters` / :func:`edited_text`: replace ``crs.gapBetweenModules``, ``crs.gapLarge``, ``crs.gapSmall``,
  ``crs.scintillatorBarWidth``; optionally negate every ``crs.offsetDirection*`` vector (a negative layer offset,
  since ``Design.layer_offset`` takes non-negative values).
- :func:`keep_sectors`: a built ``DesignGeometry`` with only the chosen sectors, per-sector arrays compacted.
"""
from __future__ import annotations

import dataclasses
import re

import numpy as np

EDIT_KEYS = {"gap_modules": "crs.gapBetweenModules", "gap_large": "crs.gapLarge", "gap_small": "crs.gapSmall",
             "bar_width": "crs.scintillatorBarWidth"}
_OFFSET_DIR = re.compile(r"^(\s*vector<double>\s+crs\.offsetDirection\w+\s*=\s*\{)([^}]*)(\}.*)$", re.M)


def _flip(m):
    vals = ", ".join(f"{-float(v):g}" if float(v) else "0" for v in m.group(2).split(","))
    return m.group(1) + vals + m.group(3)


def edit_counters(text, gap_modules=None, gap_large=None, bar_width=None, flip_offset=False, gap_small=None):
    """Return (edited text, edits). Each given value replaces its key, which must occur exactly once; edits maps the
    key to {old, new} (and ``crs.offsetDirection*`` to {flipped: number of vectors} when flip_offset)."""
    edits = {}
    if flip_offset:
        text, n = _OFFSET_DIR.subn(_flip, text)
        if n == 0:
            raise ValueError("flip_offset: no crs.offsetDirection* vector in the counters text")
        edits["crs.offsetDirection*"] = dict(flipped=n)
    for arg, val in (("gap_modules", gap_modules), ("gap_large", gap_large), ("gap_small", gap_small),
                     ("bar_width", bar_width)):
        if val is None:
            continue
        key = EDIT_KEYS[arg]
        pat = re.compile(rf"^(\s*double\s+{re.escape(key)}\s*=\s*)([-+0-9.eE]+)(\s*;.*)$", re.M)
        found = pat.findall(text)
        if len(found) != 1:
            raise ValueError(f"{key} found {len(found)} times in the counters text")
        old = float(found[0][1])
        text = pat.sub(lambda m: f"{m.group(1)}{float(val)!r}{m.group(3)}", text)
        edits[key] = dict(old=old, new=float(val))
    return text, edits


def edited_text(path, gap_modules=None, gap_large=None, bar_width=None, flip_offset=False, gap_small=None):
    """:func:`edit_counters` on a counters file; an Offline-relative path is resolved by crvfastsim."""
    from crvfastsim import geometry as G
    with open(G.find_counters(path)) as f:
        text = f.read()
    return edit_counters(text, gap_modules, gap_large, bar_width, flip_offset, gap_small)


def match_sectors(names, spec):
    """Sector names matching spec: comma-separated names, or prefixes ending in '*' (e.g. 'T*')."""
    want = set()
    for w in spec.split(","):
        w = w.strip()
        if w:
            want |= {n for n in names if (n.startswith(w[:-1]) if w.endswith("*") else n == w)}
    return [n for n in names if n in want]


def keep_sectors(dg, spec):
    """(dg with only the sectors matching spec, kept names).

    Counters and absorbers of the other sectors are dropped and the per-sector arrays compacted (sector indices
    renumbered), so every per-sector loop of the scoring sees the kept sectors only. Sectors without counters are
    dropped too. Raises ValueError when nothing matches.
    """
    names = list(dg.sector_names)
    want = set(match_sectors(names, spec))
    ks = [i for i, n in enumerate(names) if n in want and np.any(dg.sector == i)]
    if not ks:
        raise ValueError(f"sector spec {spec!r} matches none of {names}")
    new = np.full(len(names), -1, np.int64)
    new[ks] = np.arange(len(ks))
    keep, akeep = new[dg.sector] >= 0, new[dg.abs_sector] >= 0
    rep = {k: getattr(dg, k)[keep] for k in ("module", "layer", "counter", "segment", "center", "halflen")}
    rep["sector"] = new[dg.sector[keep]]
    if dg.orient is not None:
        rep["orient"] = dg.orient[keep]
    rep.update(abs_sector=new[dg.abs_sector[akeep]], abs_center=dg.abs_center[akeep],
               abs_halflen=dg.abs_halflen[akeep], sector_names=[names[i] for i in ks],
               **{k: np.asarray(getattr(dg, k))[ks] for k in ("axes", "n_layers", "fiber_diameter", "stock_fiber",
                                                             "module_pitch")})
    return dataclasses.replace(dg, **rep), [names[i] for i in ks]
