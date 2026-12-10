"""Denominators of the earlier studies: inefficiency per muon crossing every layer of a sector.

The earlier offset studies normalise per muon whose line crosses all layers of the region (a crossing through a gap
between counters still counts), where the fast model's scan normalises per generated muon. These functions rebuild
that denominator from the muon lines and a built ``DesignGeometry`` and re-average the per-muon miss probabilities.

- :func:`layer_footprints`: per muon and sector, a bit per layer whose footprint (the box over the layer's counters,
  gaps included) the line crosses, and the world z where it crosses the first layer's mid-plane.
- :func:`per_crossing`: mean P(miss) over the muons crossing every layer footprint, with its standard error and the
  paired difference to a reference design on the same muons.
- :func:`split_regions`: the same, split at a z position along the sector (e.g. upstream and downstream modules).

Pure numpy: the geometry argument only needs the ``DesignGeometry`` fields used here. Muon arrays may be float32 or
float64; the line-box intersections are computed in float64.
"""
from __future__ import annotations

import numpy as np


def box_hits(o, d, lo, hi):
    """Slab test of lines (origin o [n, 3], direction d [n, 3]) against one axis-aligned box [lo, hi]: (entry
    parameter clipped at 0, hit mask). Same convention as the simulation's own box test (directions of 0 count as
    1e-30, a box behind the origin is missed)."""
    inv = 1.0 / np.where(d == 0, 1e-30, d)
    t1, t2 = (lo - o) * inv, (hi - o) * inv
    t_in = np.maximum(np.minimum(t1, t2).max(1), 0)
    t_out = np.maximum(t1, t2).min(1)
    return t_in, t_out > t_in


def layer_footprints(dg, origin, direction):
    """Per muon and sector with counters: bits (uint8, bit l = l-th layer of the sector, in layer order) of the layers
    whose footprint the line crosses, and the world z (float32) where it crosses the first layer's mid-plane (NaN if
    it does not). Returns dict(bits [n, nsec], z_first [n, nsec], sectors [nsec] names)."""
    origin, direction = np.asarray(origin, np.float64), np.asarray(direction, np.float64)
    n = len(origin)
    secs = [s for s in range(len(dg.sector_names)) if np.any(dg.sector == s)]
    bits = np.zeros((n, len(secs)), np.uint8)
    first = np.full((n, len(secs)), np.nan, np.float32)
    for j, s in enumerate(secs):
        bars = np.flatnonzero(dg.sector == s)
        A = np.asarray(dg.axes[s], np.float64)          # rows: thickness, width, length directions (world)
        o, d = origin @ A.T, direction @ A.T
        c, h = np.asarray(dg.center[bars], np.float64) @ A.T, np.asarray(dg.halflen[bars], np.float64)
        layers = sorted(set(np.asarray(dg.layer[bars]).tolist()))
        if len(layers) > 8:
            raise ValueError(f"sector {dg.sector_names[s]}: {len(layers)} layers do not fit the uint8 bits")
        for li, lay in enumerate(layers):
            m = dg.layer[bars] == lay
            lo, hi = (c[m] - h[m]).min(0), (c[m] + h[m]).max(0)
            _, hit = box_hits(o, d, lo, hi)
            bits[hit, j] |= np.uint8(1 << li)
            if li == 0:
                mid = 0.5 * (lo[0] + hi[0])
                t = (mid - o[:, 0]) / np.where(d[:, 0] == 0, 1e-30, d[:, 0])
                first[hit, j] = (origin[hit, 2] + t[hit] * direction[hit, 2]).astype(np.float32)
    return dict(bits=bits, z_first=first, sectors=np.asarray([dg.sector_names[s] for s in secs]))


def _mean_err(q, g):
    n = int(g.sum())
    return dict(n=n, ineff=float(q[g].mean()) if n else float("nan"),
                err=float(q[g].std(ddof=1) / np.sqrt(n)) if n > 1 else float("nan"))


def per_crossing(lf, pm, ref_pm=None, n_layers=4):
    """Per sector (and 'any': a muon crossing every layer of at least one sector): for every P(miss) label in pm
    (dict label -> [n] array) the mean over the muons crossing every layer footprint, its standard error, and, when
    ref_pm has the label, the paired difference d (and d_err) to the reference on the same muons. NaN P(miss) (a muon
    stopped before the sector) is left out."""
    full = np.uint8((1 << n_layers) - 1)
    masks = {str(nm): lf["bits"][:, j] == full for j, nm in enumerate(lf["sectors"])}
    masks["any"] = np.any(lf["bits"] == full, axis=1)
    ref_pm = ref_pm or {}
    out = {}
    for nm, m in masks.items():
        row = {}
        for lab, q in pm.items():
            q = np.asarray(q, np.float64)
            g = m & np.isfinite(q)
            r = _mean_err(q, g)
            if lab in ref_pm:
                qr = np.asarray(ref_pm[lab], np.float64)
                g2 = g & np.isfinite(qr)
                d = q[g2] - qr[g2]
                if len(d) > 1:
                    r.update(d=float(d.mean()), d_err=float(d.std(ddof=1) / np.sqrt(len(d))))
            row[lab] = r
        out[nm] = row
    return dict(sectors=out)


def split_regions(lf, pm, sector, z_split, n_layers=4):
    """Inefficiency per muon crossing every layer of `sector`, split at world z = z_split of the first-layer crossing:
    {'US': z < z_split, 'DS': z >= z_split, 'all'} -> {label: {n, ineff, err}}."""
    j = list(np.asarray(lf["sectors"]).tolist()).index(sector)
    full = lf["bits"][:, j] == np.uint8((1 << n_layers) - 1)
    z = lf["z_first"][:, j]
    regions = dict(US=full & (z < z_split), DS=full & (z >= z_split), all=full)
    out = {}
    for reg, m in regions.items():
        out[reg] = {}
        for lab, q in pm.items():
            q = np.asarray(q, np.float64)
            out[reg][lab] = _mean_err(q, m & np.isfinite(q))
    return out
