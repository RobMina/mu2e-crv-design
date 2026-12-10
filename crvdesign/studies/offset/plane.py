"""The top sectors as one gap-free plane per layer: how much of the offset dependence comes from the gaps between
modules and sectors.

:func:`plane_layers` replaces, layer by layer, the counters of the top sectors (stock T1-T5 and their fillers) of a
placed geometry by counters laid edge to edge from that layer's low end along the width axis, with only the stock
gaps between counters (``crs.gapSmall`` inside a di-counter, ``crs.gapLarge`` between di-counters), until the layer
covers at least its placed extent. Each new counter copies sector, module, segment, depth, position along the length
and half lengths from the nearest placed counter; counters are renumbered per (sector, layer) along the width. Every
other sector and the absorbers are left as placed. The scan runs this on the scored build only (the gap census still
sees the placed geometry); that driver wraps ``crvfastsim.design.scan`` and moves here with mu2e-fastsim PR #376.

:func:`plane_table` compares the plane scan with the placed scan on the same muons (numpy only):

    python -m crvdesign.studies.offset.plane PLANE_DIR PLACED_DIR OUT.tsv

PLANE_DIR and PLACED_DIR hold one folder ``o<NNN>`` per offset with scan.json and p_miss_*.npz; the plane folders also
hold plane_stats.json ({"builds": [the stats of plane_layers]}).
"""
from __future__ import annotations

import dataclasses
import glob
import json
import os
import sys

import numpy as np

from crvdesign.stats import mean_err, paired

FILLER = "F"      # filler sector name suffix: <parent>F (crvfastsim.design.layout.FILLER)


def top_sectors(names, filler=FILLER):
    """Boolean per sector: a top sector (name T...) or the filler of one."""
    names = list(names)
    stock = [n for n in names if not (n.endswith(filler) and n[:-len(filler)] in names)]
    parent = [n[:-len(filler)] if (n.endswith(filler) and n[:-len(filler)] in stock) else n for n in names]
    return np.array([p.startswith("T") for p in parent])


def plane_layers(dg, top, gap_small, gap_large):
    """(geometry with the top sectors re-laid as one gap-free plane per layer, stats). `top`: bool per sector."""
    names = list(dg.sector_names)
    top = np.asarray(top, bool)
    is_t = top[dg.sector]
    s0 = int(np.flatnonzero(top)[0])
    wax, tax = np.asarray(dg.axes[s0][1], np.float64), np.asarray(dg.axes[s0][0], np.float64)
    for s in np.flatnonzero(top):                       # one plane needs the same width and thickness lines
        if abs(abs(dg.axes[s][1] @ wax) - 1) > 1e-9 or abs(abs(dg.axes[s][0] @ tax) - 1) > 1e-9:
            raise ValueError(f"plane: sector {names[s]} is not parallel to {names[s0]}")
    keys = ["sector", "module", "layer", "counter", "segment", "center", "halflen"] + \
        (["orient"] if dg.orient is not None else [])
    keep = {k: [getattr(dg, k)[~is_t]] for k in keys}
    st = dict(gap_small=float(gap_small), gap_large=float(gap_large), layers=[])
    for lay in np.unique(dg.layer[is_t]):
        b = np.flatnonzero(is_t & (dg.layer == lay))
        u = np.asarray(dg.center[b], np.float64) @ wax
        hw = np.abs(np.asarray(dg.halflen[b, 1], np.float64))
        if np.ptp(hw) > 1e-6:
            raise ValueError(f"plane: layer {lay} counters of several widths")
        w = 2 * float(np.median(hw))
        lo, hi = float((u - hw).min()), float((u + hw).max())
        i = np.arange(int(np.ceil((hi - lo) / w)) + 4)
        low = lo + i * w + ((i + 1) // 2) * gap_small + (i // 2) * gap_large   # di-counters: small gap inside, large between
        n = int(np.argmax(low + w >= hi - 1e-9)) + 1
        un = low[:n] + w / 2
        near = b[np.abs(u[None, :] - un[:, None]).argmin(1)]
        cen = np.asarray(dg.center[near], np.float64) + (un - np.asarray(dg.center[near], np.float64) @ wax)[:, None] \
            * wax[None, :]
        new = {k: getattr(dg, k)[near].copy() for k in keys}
        new["center"] = cen.astype(dg.center.dtype)
        for s in np.unique(new["sector"]):              # counter index along the width, in the placed sense
            m = new["sector"] == s
            ob = b[dg.sector[b] == s]
            sense = 1.0
            if len(ob) > 1 and np.ptp(dg.counter[ob]) > 0:
                c = np.corrcoef(dg.counter[ob], np.asarray(dg.center[ob], np.float64) @ wax)[0, 1]
                sense = float(np.sign(c)) if np.isfinite(c) and c != 0 else 1.0
            new["counter"][m] = np.argsort(np.argsort(sense * un[m]))
        for k in keys:
            keep[k].append(new[k])
        d = np.asarray(dg.center[b], np.float64) @ tax
        gaps = np.diff(np.sort(u)) - w
        st["layers"].append(dict(layer=int(lay), placed=len(b), plane=n, placed_lo=lo, placed_hi=hi,
                                 plane_hi=float(un[-1] + w / 2), depth_spread=float(np.ptp(d)),
                                 placed_gaps_over_0p25=int((gaps > 0.25).sum()),
                                 placed_gap_max=float(gaps.max()) if len(gaps) else 0.0,
                                 plane_gaps=sorted({round(float(x), 6) for x in np.diff(un) - w})))
    cat = {k: np.concatenate(v) for k, v in keep.items()}
    order = np.lexsort((cat["counter"], cat["layer"], cat["segment"], cat["module"], cat["sector"]))
    cat = {k: v[order] for k, v in cat.items()}
    st.update(n_bars_placed=int(len(dg.sector)), n_bars_plane=int(len(cat["sector"])), non_top_bars=int((~is_t).sum()),
              top_sectors=[names[s] for s in np.flatnonzero(top)])
    return dataclasses.replace(dg, **cat), st


def plane_from_counters(dg, counters_text):
    """:func:`plane_layers` with the gaps from a counters text and the top sectors from dg's names (crvfastsim)."""
    from crvfastsim import geometry as G
    c = G.parse_simpleconfig(counters_text)
    return plane_layers(dg, top_sectors(dg.sector_names), float(c["crs.gapSmall"]), float(c["crs.gapLarge"]))


def _point(folder):
    with open(os.path.join(folder, "scan.json")) as f:
        s = json.load(f)
    if not s.get("complete", True) or not s.get("rows"):
        raise ValueError(f"{folder}: incomplete scan")
    with np.load(glob.glob(os.path.join(folder, "p_miss_*.npz"))[0]) as z:
        return s["rows"][0], {k: z[k] for k in z.files}


def plane_table(plane_dir, placed_dir):
    """Rows: offset; the plane's inefficiency and error (stock finder), its top-sector (T) part and the rest; the
    placed layout's T part; the paired plane - placed difference (stock finder and no slope cuts); top-sector
    counters placed and in the plane; the plane's counter gaps; and the largest change of the non-top part (it
    should not move)."""
    rows = []
    for f in sorted(glob.glob(os.path.join(plane_dir, "o[0-9]*"))):
        lab = os.path.basename(f)
        r, pm = _point(f)
        r0, pm0 = _point(os.path.join(placed_dir, lab))
        with open(os.path.join(f, "plane_stats.json")) as fh:
            st = json.load(fh)["builds"]
        if len(st) != 1:
            raise ValueError(f"{lab}: {len(st)} scored builds")
        lays = st[0]["layers"]
        ie, ee, _ = mean_err(pm["design"])
        t = sum(v for k, v in r["inefficiency_sector"].items() if k[:1] == "T")
        t0 = sum(v for k, v in r0["inefficiency_sector"].items() if k[:1] == "T")
        d, de, _ = paired(pm["design"], pm0["design"])
        row = dict(offset=float(lab[1:]), inefficiency=ie, inefficiency_err=ee, ineff_T=t, ineff_rest=ie - t,
                   placed_ineff_T=t0, d_placed=d, d_placed_err=de)
        if "design|off" in pm and "design|off" in pm0:
            row["d_placed_off"], row["d_placed_off_err"], _ = paired(pm["design|off"], pm0["design|off"])
        row.update(top_bars_placed=sum(ly["placed"] for ly in lays), top_bars_plane=sum(ly["plane"] for ly in lays),
                   plane_gaps_mm="/".join(f"{x:g}" for x in sorted({g for ly in lays for g in ly["plane_gaps"]})),
                   depth_spread_mm=max(ly["depth_spread"] for ly in lays),
                   rest_vs_placed=abs((ie - t) - (r0["inefficiency"] - t0)))
        rows.append(row)
    return sorted(rows, key=lambda r: r["offset"])


def main(argv=None):
    from .tables import write_tsv
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 3:
        raise SystemExit(__doc__)
    rows = plane_table(argv[0], argv[1])
    write_tsv(rows, argv[2])
    print(json.dumps(dict(points=len(rows), rest_vs_placed_max=max((r["rest_vs_placed"] for r in rows), default=None))))


if __name__ == "__main__":
    main()
