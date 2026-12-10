"""Figures of the per-layer pattern study (no simulation):

    python -m crvdesign.studies.offset_patterns.figures OUTDIR [--scans scans.json] [--rank-max 4e-5]
        [--pattern NAME=s0,s1,s2,s3 ...]

- patterns_alignment.png   per pattern and layer pair, the track angle at which both layers' module joints line up,
                           with the counter-edge separation and the added footprint (analytic; the default patterns
                           are each family at a representative scale, or the --pattern list)
- patterns_ranking.png     paired inefficiency difference of each scanned point against the best uniform offset
                           (design thresholds, 8 and 12 PE), points that open new gaps drawn open, float32 crosses
                           (from scans.json of :mod:`.scans`)
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from matplotlib.figure import Figure

from .patterns import FAMILIES, edge_separation, pair_angles, shifts, span

INK, MUTED, GRID, BAD, EDGE, WARN, NOMINAL = "#0b0b0b", "#52514e", "#e4e3df", "#a8323c", "#3a6fa5", "#d9822b", "#f2c200"
QUARTER = 51.34 / 4
DEFAULT_PATTERNS = {"Run 2 (uniform 42 mm)": shifts("U", 42.0), "uniform 9 mm": shifts("U", 9.0),
                    "V, o = 28 mm": shifts("V", 28.0), "inverted V, o = 21 mm": shifts("IV", 21.0),
                    "chevron, a = w/4": shifts("C", QUARTER), "skewed V, a = w/4": shifts("SV", QUARTER),
                    "zigzag (0, o, 0, o), o = 42": shifts("ZZ", 42.0), "zigzag (0, 2a, a, 3a), a = w/4": shifts("Z", QUARTER)}


def fig_alignment(patterns, out, near_deg=15.0):
    keys = list(patterns)
    fig = Figure(figsize=(12.5, 0.6 * len(keys) + 1.8))
    ax = fig.subplots()
    ax.axvspan(-near_deg, near_deg, color=GRID, alpha=0.7, lw=0)
    for row, k in enumerate(reversed(keys)):
        sh = patterns[k]
        groups = {}
        for (i, j), a in pair_angles(sh):
            groups.setdefault(round(a, 1), []).append(j - i)
        for a, dj in groups.items():
            ax.scatter(a, row, s=170 / min(dj), color=BAD if abs(a) < near_deg else EDGE, ec="white", lw=0.6, zorder=3)
            if len(dj) > 1:
                ax.text(a + 2.2, row + 0.12, f"x{len(dj)}", fontsize=9, color=MUTED, va="bottom")
        ax.text(78, row, f"edges {edge_separation(sh):4.1f} mm   span {span(sh):5.1f} mm", va="center", fontsize=10,
                color=MUTED)
    ax.set_yticks(range(len(keys)), list(reversed(keys)))
    ax.set_xlim(-75, 75)
    ax.set_ylim(-0.6, len(keys) - 0.4)
    ax.set_xlabel("track angle from the module normal across the counters [deg]")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    fig.subplots_adjust(left=0.26, right=0.78, top=0.97, bottom=0.12)
    return _save(fig, out / "patterns_alignment.png")


def _point_name(family, rec):
    if rec["label"] == "run2":
        return "Run 2 (uniform 42 mm)"
    return f"{FAMILIES[family][0]}, {rec['scale']:g} mm"


def fig_ranking(sc, out, rank_max=4e-5):
    if "best_uniform" not in sc:
        return None
    pts = [(f, r) for f, rows in sc["families"].items() for r in rows
           if r["label"] != sc["best_uniform"] and r["values"]["design"].get("d_best", 1.0) < rank_max]
    if not pts:
        return None
    pts.sort(key=lambda fr: fr[1]["values"]["design"]["d_best"], reverse=True)
    fig = Figure(figsize=(8.6, 0.3 * len(pts) + 1.6))
    ax = fig.subplots()
    marks = (("design", "o", 0.0, INK, "design thresholds"), ("8", "^", -0.22, "#4f81bd", "8 PE"),
             ("12", "s", 0.22, BAD, "12 PE"))
    for i, (f, r) in enumerate(pts):
        bad = bool(r["n_violations"])
        for k, mk, dy, col, _ in marks:
            v = r["values"].get(k)
            if v and "d_best" in v:
                ax.errorbar(v["d_best"] * 1e5, i + dy, xerr=v["d_best_err"] * 1e5, fmt=mk, ms=5, lw=0.8, capsize=0,
                            color=col, mfc="white" if bad else col)
        if r["label"] == "run2":
            ax.axhspan(i - 0.45, i + 0.45, color=NOMINAL, alpha=0.25, lw=0)
        f32 = sc.get("float32", {}).get(r["label"])
        if f32 and "d_best" in f32["values"]["design"]:
            ax.plot(f32["values"]["design"]["d_best"] * 1e5, i, "x", color=WARN, ms=8, mew=1.5)
    ax.axvline(0, color="k", lw=0.8)
    ax.set_yticks(range(len(pts)), [_point_name(f, r) + ("  (new gaps)" if r["n_violations"] else "") for f, r in pts],
                  fontsize=9)
    ax.set_xlabel(f"minus best uniform offset ({sc['best_uniform']})  [$10^{{-5}}$]")
    ax.grid(axis="x", lw=0.3, alpha=0.5)
    for _, mk, _, col, lab in marks:
        ax.plot([], [], mk, color=col, label=lab)
    ax.plot([], [], "o", color=INK, mfc="white", label="opens new gaps")
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    return _save(fig, out / "patterns_ranking.png")


def _save(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    print("wrote", path)
    return path


def _parse_pattern(spec):
    name, _, vals = spec.partition("=")
    sh = tuple(float(v) for v in vals.split(","))
    if len(sh) < 2:
        raise ValueError(f"pattern {spec!r}: give the shifts of every layer")
    return name, sh


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("outdir")
    ap.add_argument("--scans")
    ap.add_argument("--rank-max", type=float, default=4e-5)
    ap.add_argument("--pattern", action="append", default=[], help="NAME=s0,s1,s2,s3 (repeatable)")
    a = ap.parse_args(argv)
    out = Path(a.outdir)
    fig_alignment(dict(_parse_pattern(p) for p in a.pattern) or DEFAULT_PATTERNS, out)
    if a.scans:
        fig_ranking(json.loads(Path(a.scans).read_text()), out, a.rank_max)


if __name__ == "__main__":
    main()
