"""Collect the per-layer pattern scans: per family and point, the inefficiency at each threshold and finder arm,
the paired difference against Run 2 and against the best uniform offset, and the width of each family's minimum.

    python -m crvdesign.studies.offset_patterns.scans ROOT OUT.json [--width-fraction 1.25]

ROOT holds one folder per scan job with the scan tool's ``scan.json`` (rows with label, design {layer_shifts or
layer_offset}, inefficiency, inefficiency_sector, inefficiency_pe {key: ...}, paired {"run2": {key: {d_ineff,
d_ineff_err}}}, gap_census) and ``p_miss_<label>.npz`` per row (per-muon P(miss) per key; every job on the same
muons). Keys are ``<threshold>`` or ``<threshold>|<arm>`` (thresholds: design, 8, 12 PE; arms: the line slope test
"" (default), Offline's finder "stock", no slope cuts "off", ...). float32 jobs are kept apart.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from crvdesign.stats import paired

from .patterns import FAMILIES, family_of, scale_of

THRESHOLDS = ("design", "8", "12")
ARMS = ("", "stock", "off", "line+slope:T3=-6:6")
WIDTH_FRACTION = 1.25      # a minimum's width: the scale range within 25 % of the family minimum


def key(thr, arm=""):
    return thr if not arm else f"{thr}|{arm}"


def _shifts(design):
    if design.get("layer_shifts"):
        return [float(x) for x in design["layer_shifts"]]
    lo = float(design.get("layer_offset") or 42.0)
    return [0.0, lo, 2 * lo, 3 * lo]


def collect(root):
    """dict(families {family: [records sorted by scale]}, float32 {label: record}); each record keeps the path of
    its p_miss file under 'p_miss' until :func:`finish` drops it."""
    fam = {k: {} for k in FAMILIES}
    f32 = {}
    for path in sorted(Path(root).glob("*/scan.json")):
        sj = json.loads(path.read_text())
        for row in sj["rows"]:
            lab = row["label"]
            sh = _shifts(row["design"])
            f = family_of(lab)
            vals = {"design": dict(ineff=row["inefficiency"], err=row["inefficiency_err"],
                                   sector=row["inefficiency_sector"])}
            for k, v in (row.get("inefficiency_pe") or {}).items():
                vals[k] = dict(ineff=v["inefficiency"], err=v["inefficiency_err"], sector=v["inefficiency_sector"])
            pr = (row.get("paired") or {}).get("run2") or {}
            for k, v in vals.items():
                v["t3"] = v["sector"].get("T3", 0.0)
                if k in pr:
                    v["d_run2"], v["d_run2_err"] = pr[k]["d_ineff"], pr[k]["d_ineff_err"]
            gc = row.get("gap_census") or {}
            rec = dict(label=lab, shifts=sh, scale=scale_of(f, sh) if f else None, values=vals,
                       n_violations=gc.get("n_violations"), extension_counters=gc.get("extension_counters"),
                       uncovered=row.get("uncovered_fraction"), p_miss=str(path.parent / f"p_miss_{lab}.npz"))
            if sj.get("dtype") == "float32":
                f32[lab] = rec
            elif f:
                fam[f][lab] = rec
    return dict(families={k: sorted(v.values(), key=lambda r: r["scale"]) for k, v in fam.items() if v}, float32=f32)


def paired_best(out, ref_key="design"):
    """Paired difference of every point against the best uniform offset that opens no new gap (lowest `ref_key`
    inefficiency, Run 2 excluded), from the saved per-muon P(miss) files. Sets out['best_uniform']."""
    uni = [r for r in out["families"].get("U", []) if not r["n_violations"] and r["label"] != "run2"]
    uni = [r for r in uni if Path(r["p_miss"]).exists()]
    if not uni:
        return None
    best = min(uni, key=lambda r: r["values"][ref_key]["ineff"])
    out["best_uniform"] = best["label"]
    with np.load(best["p_miss"]) as z:
        ref = {k: z[k] for k in z.files}
    for rec in [r for rows in out["families"].values() for r in rows] + list(out["float32"].values()):
        if not Path(rec["p_miss"]).exists():
            continue
        with np.load(rec["p_miss"]) as z:
            for k, v in rec["values"].items():
                if k in z.files and k in ref:
                    v["d_best"], v["d_best_err"], _ = paired(z[k], ref[k])
    return best["label"]


def width(x, y, frac=WIDTH_FRACTION):
    """The scale range around the minimum of y(x) within frac x min, linear between points; an edge where the scan
    ends inside the band is flagged open."""
    x, y = np.asarray(x, np.float64), np.asarray(y, np.float64)
    i = int(np.argmin(y))
    cut = frac * y[i]
    lo, lo_open = x[0], True
    for j in range(i, 0, -1):
        if y[j - 1] > cut:
            lo, lo_open = x[j - 1] + (cut - y[j - 1]) * (x[j] - x[j - 1]) / (y[j] - y[j - 1]), False
            break
    hi, hi_open = x[-1], True
    for j in range(i, len(x) - 1):
        if y[j + 1] > cut:
            hi, hi_open = x[j] + (cut - y[j]) * (x[j + 1] - x[j]) / (y[j + 1] - y[j]), False
            break
    return dict(best=float(x[i]), min=float(y[i]), lo=float(lo), hi=float(hi), width=float(hi - lo),
                lo_open=lo_open, hi_open=hi_open)


def widths(families, frac=WIDTH_FRACTION):
    """Per family, threshold and arm: the minimum and its width over all points, without T3, and over the points
    that open no new gap."""
    out = {}
    for f, rows in families.items():
        if len(rows) < 2:
            continue
        x = [r["scale"] for r in rows]
        for thr in THRESHOLDS:
            for arm in ARMS:
                k = key(thr, arm)
                if not all(k in r["values"] for r in rows):
                    continue
                y = [r["values"][k]["ineff"] for r in rows]
                y3 = [r["values"][k]["ineff"] - r["values"][k]["t3"] for r in rows]
                w = dict(all=width(x, y, frac), no_t3=width(x, y3, frac))
                ok = [i for i, r in enumerate(rows) if not r["n_violations"]]
                if len(ok) >= 2:
                    w["no_new_gaps"] = width([x[i] for i in ok], [y[i] for i in ok], frac)
                out.setdefault(f, {})[k] = w
    return out


def finish(out, frac=WIDTH_FRACTION):
    """Paired differences against the best uniform offset, widths, and the p_miss paths dropped."""
    paired_best(out)
    for rec in [r for rows in out["families"].values() for r in rows] + list(out["float32"].values()):
        rec.pop("p_miss", None)
    out["widths"] = widths(out["families"], frac)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("root")
    ap.add_argument("out")
    ap.add_argument("--width-fraction", type=float, default=WIDTH_FRACTION)
    a = ap.parse_args(argv)
    out = finish(collect(a.root), a.width_fraction)
    Path(a.out).write_text(json.dumps(out, indent=1))
    print(f"{sum(len(v) for v in out['families'].values())} points in {len(out['families'])} families, "
          f"{len(out['float32'])} float32; best uniform {out.get('best_uniform')}")


if __name__ == "__main__":
    main()
