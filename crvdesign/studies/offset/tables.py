"""Tables of the uniform layer-offset scan from the scan tool's outputs (numpy only; runs where the outputs are).

    python -m crvdesign.studies.offset.tables OUTDIR --scan-tsv offset_scan.tsv --arms-tsv offset_arms.tsv [--ref 42]

OUTDIR holds one folder per scan point, named ``[<mode>_]o<offset>`` (``o042``: chain-end mode "clip", float64;
``notch_o045``: mode "notch"; ``f32_o042``: the float32 twin of ``o042``), each with the scan tool's ``scan.json``
(one row) and ``p_miss_<label>.npz`` (per-muon P(miss) per finder arm, all points on the same muons).

- scan table: one row per mode and offset (stock finder), plus mode ``t3wide`` from the widened-T3 arm of the clip
  points; inefficiency and error, the per-sector-group split, the gap census and placement record, and for the clip
  points the float32 - float64 difference.
- arms table: one row per offset and finder arm on the clip points, with the paired difference against the
  reference offset (default 42 mm, Run 2) on the same muons.
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import re

import numpy as np

from crvdesign.stats import mean_err, paired, sector_groups

# finder arms: name -> P(miss) label in the scan's p_miss files ("design" is the stock finder with Offline's slope
# test; the others are scored on the same crossings)
ARMS = {"stock": "design", "widened_t3": "design|slope:T3=-6:6", "corrected": "design|corrected", "off": "design|off",
        "widened_t3_nospread": "design|slope:T3=-6:6+nospread"}
WIDE_ARM = "widened_t3"
_FOLDER = re.compile(r"^(?:(?P<mode>[A-Za-z0-9]+)_)?o(?P<off>-?\d+(?:\.\d+)?)$")
PLACEMENT_KEYS = ("deadtime_ratio", "cost", "offset_clip_max_mm", "offset_notch_max_mm", "placement_shield_modified")


def parse_folder(name):
    """'o042' -> ('clip', 42.0); 'notch_o045' -> ('notch', 45.0); 'f32_o042' -> ('f32', 42.0); else None."""
    m = _FOLDER.match(name)
    return None if m is None else (m.group("mode") or "clip", float(m.group("off")))


def load_points(outdir):
    """{(mode, offset): dict(row, pm {label: per-muon array}, dtype)} of the complete point folders."""
    pts = {}
    for sj in sorted(glob.glob(os.path.join(outdir, "*", "scan.json"))):
        folder = os.path.dirname(sj)
        key = parse_folder(os.path.basename(folder))
        if key is None:
            continue
        with open(sj) as f:
            s = json.load(f)
        if not s.get("complete", True) or not s.get("rows"):
            raise ValueError(f"{folder}: incomplete scan")
        files = sorted(glob.glob(os.path.join(folder, "p_miss_*.npz")))
        if len(files) != 1:
            raise ValueError(f"{folder}: {len(files)} p_miss files")
        with np.load(files[0]) as z:
            pm = {k: z[k] for k in z.files}
        pts[key] = dict(row=s["rows"][0], pm=pm, dtype=s.get("dtype", "float64"))
    return pts


def _arm_sectors(row, label):
    if label == "design":
        return row["inefficiency_sector"]
    return row["inefficiency_pe"][label]["inefficiency_sector"]


def scan_rows(pts):
    """Rows of the scan table (dicts), sorted by mode then offset."""
    rows = []
    for (mode, off), p in sorted(pts.items()):
        if mode == "f32":
            continue
        r = p["row"]
        gc, pl = r.get("gap_census") or {}, r.get("placement") or {}
        base = dict(offset=off, n_bars=r.get("n_bars"), gap_census_ok=int(bool(gc.get("ok", True))),
                    gap_census_n_violations=gc.get("n_violations"),
                    offset_extension_counters=gc.get("extension_counters"),
                    placement_feasible=int(bool(pl.get("feasible", True))), wall_s=r.get("wall_s"),
                    uncovered_fraction=r.get("uncovered_fraction"),
                    **{k: r.get(k, pl.get(k)) for k in PLACEMENT_KEYS})
        arms = [(mode, "design")]
        if mode == "clip" and ARMS[WIDE_ARM] in p["pm"]:
            arms.append(("t3wide", ARMS[WIDE_ARM]))
        for m, lab in arms:
            ie, ee, n = mean_err(p["pm"][lab])
            row = dict(base, mode=m, inefficiency=ie, inefficiency_err=ee, n_muons=n,
                       **{f"ineff_{g}": v for g, v in sector_groups(_arm_sectors(r, lab)).items()})
            f = pts.get(("f32", off))
            if f is not None and m == "clip":
                row["inefficiency_f32"], row["inefficiency_err_f32"], _ = mean_err(f["pm"]["design"])
                row["f32_minus_f64"] = row["inefficiency_f32"] - ie
            rows.append(row)
    return sorted(rows, key=lambda r: (r["mode"], r["offset"]))


def arm_rows(pts, ref_offset=42.0, mode="clip", arms=ARMS):
    """Rows of the finder-arm table on one mode's points, paired against ref_offset on the same muons."""
    ref = pts.get((mode, float(ref_offset)))
    rows = []
    for (m, off), p in sorted(pts.items()):
        if m != mode:
            continue
        r = p["row"]
        for arm, lab in arms.items():
            if lab not in p["pm"]:
                continue
            ie, ee, _ = mean_err(p["pm"][lab])
            sec = _arm_sectors(r, lab)
            g = sector_groups(sec)
            row = dict(offset=off, arm=arm, inefficiency=ie, inefficiency_err=ee, T=g["T"],
                       T3=sec.get("T3", 0.0) + sec.get("T3F", 0.0), T4=sec.get("T4", 0.0) + sec.get("T4F", 0.0),
                       wall_s=r.get("wall_s"))
            if ref is not None and lab in ref["pm"]:
                row["d_ref"], row["d_ref_err"], _ = paired(p["pm"][lab], ref["pm"][lab])
            rows.append(row)
    return rows


def write_tsv(rows, path):
    cols = []
    for r in rows:
        cols += [k for k in r if k not in cols]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.6e}" if isinstance(v, float) else ("" if v is None else v)) for k, v in r.items()})
    return path


def read_tsv(path, text_cols=("mode", "arm")):
    """A table written by write_tsv as {column: array} (text columns as str arrays, the rest float, '' -> NaN)."""
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        return {}
    num = lambda v: float(v) if v not in ("", "nan", "None") else np.nan   # noqa: E731
    return {k: np.array([r[k] for r in rows]) if k in text_cols else np.array([num(r[k]) for r in rows])
            for k in rows[0]}


def summary(pts):
    """Checks: the float32 - float64 differences, the wall time range, the mean P(miss) against the scan's own."""
    return dict(points=len(pts),
                max_abs_vs_row=max(abs(mean_err(p["pm"]["design"])[0] - p["row"]["inefficiency"])
                                   for p in pts.values()),
                f32_minus_f64={f"{off:g}": mean_err(p["pm"]["design"])[0]
                               - mean_err(pts[("clip", off)]["pm"]["design"])[0]
                               for (m, off), p in pts.items() if m == "f32" and ("clip", off) in pts},
                wall_s=[min(p["row"].get("wall_s", np.nan) for p in pts.values()),
                        max(p["row"].get("wall_s", np.nan) for p in pts.values())])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("outdir")
    ap.add_argument("--scan-tsv", required=True)
    ap.add_argument("--arms-tsv", required=True)
    ap.add_argument("--ref", type=float, default=42.0, help="reference offset of the paired differences [mm]")
    a = ap.parse_args(argv)
    pts = load_points(a.outdir)
    write_tsv(scan_rows(pts), a.scan_tsv)
    write_tsv(arm_rows(pts, a.ref), a.arms_tsv)
    print(json.dumps(summary(pts), indent=1))


if __name__ == "__main__":
    main()
