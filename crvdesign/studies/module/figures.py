"""Figures of the whole-CRV module designs (no simulation):

    python -m crvdesign.studies.module.figures OUTDIR [--design NAME=KNOBS.json ...] [--prism NAME]
        [--board BOARD.tsv] [--allk ALLK_SUMMARY.json] [--checks CHECKS.json]

- module_cross_sections.png  cross-sections of the designs to scale (rectangular counters, or interlocked prisms for
                             the names given with --prism); the first design is framed as the reference
- module_board.png           feasible designs of the board: inefficiency against deadtime, best per rule marked
- module_allk.png            inefficiency against the veto rule k, all muons and the muons whose line crosses
                             counters; the share through no counter dashed (--allk)
- module_checks.png          misses of the full simulation against the fast model per test design (--checks)

KNOBS.json: n_layers, thickness, width, absorber, fiber_diameter [mm]. ALLK_SUMMARY.json:
{"series": {name: {"rows": [{k, ineff, err, covered, covered_err}], "uncovered_frac"}}}. CHECKS.json:
{"panels": [{"title", "rows": [[label, full-simulation misses, fast-model expected misses, (optional second
fast-model value)]], "extra_label"?}]}.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Polygon, Rectangle

from .board import best_by_k, feasible, read_board

INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
SCINT, ALU, FIBRE = "#9cc3ea", "#b9b7b1", "#1baf7a"
FULL, FAST, NOMINAL = "#85837e", "#2a78d6", "#f2c200"
SERIES = ("*", "D", "s", "o", "^", "v")
TRI_FIBRE_H = 12.75      # mm above the prism base: fibre position of the triangle optical tables


def _clean(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_axisbelow(True)


def _save(fig, path):
    fig.savefig(path, dpi=150, bbox_inches="tight")
    return Path(path)


def stack_height(k):
    n = int(k["n_layers"])
    return n * float(k["thickness"]) + (n - 1) * float(k["absorber"])


def rect_layer(ax, y, t, cw, d, window, offset):
    """Rectangular counters of width cw from -offset, two fibres each, clipped to [0, window]."""
    x = -offset
    while x < window:
        xa, xb = max(x, 0), min(x + cw, window)
        if xb > xa:
            ax.add_patch(Rectangle((xa, y), xb - xa, t, fc=SCINT, ec="#4a78a8", lw=0.8))
            for fx in (x + cw / 3, x + 2 * cw / 3):
                if 0 < fx < window:
                    ax.add_patch(Circle((fx, y + t / 2), max(d, 1.2) * 0.8, fc=FIBRE, ec="none"))
        x += cw


def prism_layer(ax, y, t, base, d, window, fibre_h=TRI_FIBRE_H):
    """Interlocked prisms of base `base`: apex up and down alternate every base / 2; one fibre each."""
    i, x = 0, -base / 2
    while x < window + base:
        up = i % 2 == 0
        ys = [y, y, y + t] if up else [y + t, y + t, y]
        poly = np.clip(np.array(list(zip([x, x + base, x + base / 2], ys))), [0, -1e9], [window, 1e9])
        ax.add_patch(Polygon(poly, closed=True, fc=SCINT, ec="#4a78a8", lw=0.8))
        fx, fy = x + base / 2, (y + fibre_h) if up else (y + t - fibre_h)
        if 0 < fx < window:
            ax.add_patch(Circle((fx, fy), max(d, 1.2) * 0.8, fc=FIBRE, ec="none"))
        x += base / 2
        i += 1


def fig_cross_sections(designs, out, window=152.0):
    """designs: [(label, knobs, "rect" or "tri")]; the first is framed as the reference."""
    ymax = max(stack_height(k) for _, k, _ in designs) + 12
    fig = Figure(figsize=(3.1 * len(designs) + 2.0, 4.9))
    axs = np.atleast_1d(fig.subplots(1, len(designs)))
    for i, (ax, (name, k, kind)) in enumerate(zip(axs, designs)):
        n, t, cw = int(k["n_layers"]), float(k["thickness"]), float(k["width"])
        a, d = float(k["absorber"]), float(k["fiber_diameter"])
        y = 0.0
        for layer in range(n):
            if kind == "rect":
                rect_layer(ax, y, t, cw, d, window, (layer % 2) * cw / 2)
            else:
                prism_layer(ax, y, t, cw, d, window)
            y += t
            if layer < n - 1 and a > 0:
                ax.add_patch(Rectangle((0, y), window, a, fc=ALU, ec="#8a8780", lw=0.6))
                y += a
        ax.set_xlim(-6, window + 6)
        ax.set_ylim(-8, ymax)
        ax.set_aspect("equal", anchor="S")
        ax.axis("off")
        ax.set_title(name, fontsize=13, color=INK, fontweight="bold" if i == 0 else None)
        if i == 0:
            ax.add_patch(Rectangle((-5, -6), window + 10, y + 12, fill=False, ec=NOMINAL, lw=2.5))
    handles = [Rectangle((0, 0), 1, 1, fc=SCINT, ec="#4a78a8"), Rectangle((0, 0), 1, 1, fc=ALU, ec="#8a8780"),
               Line2D([], [], marker="o", ls="", color=FIBRE, ms=8)]
    fig.legend(handles, ["scintillator", "aluminium", "WLS fibre (x1.6)"], loc="lower center", ncol=3, frameon=False)
    return _save(fig, out)


def fig_board(rows, out, reference=None):
    """Feasible designs: float64 inefficiency against deadtime, coloured by k; the best per k circled."""
    ok = [r for r in rows if feasible(r)]
    fig = Figure(figsize=(9.0, 5.0))
    ax = fig.subplots()
    ks = sorted({r["k"] for r in ok})
    for i, k in enumerate(ks):
        sel = [r for r in ok if r["k"] == k]
        ax.scatter([r["ineff_f64"] for r in sel], [r["deadtime_f64"] for r in sel], s=22, marker="oDs^vP"[i % 6],
                   alpha=0.7, label=f"k = {int(k)} ({len(sel)})")
    for r in best_by_k(rows).values():
        ax.scatter([r["ineff_f64"]], [r["deadtime_f64"]], s=160, facecolors="none", edgecolors=INK, lw=1.4)
    if reference:
        ax.scatter([reference[0]], [reference[1]], marker="*", s=420, c="#FFD400", edgecolors="black", zorder=5,
                   label="reference")
    ax.set_xscale("log")
    ax.set_xlabel("CE-like cosmic veto inefficiency")
    ax.set_ylabel("dead fraction (rate model)")
    ax.grid(color=GRID, which="both")
    ax.legend(frameon=False, fontsize=9)
    _clean(ax)
    return _save(fig, out)


def fig_allk(summary, out):
    series = summary["series"]
    fig = Figure(figsize=(7.6, 7.4))
    axs = fig.subplots(2, 1, sharex=True)
    for i, ax in enumerate(axs):
        ax.set_yscale("log")
        for j, (name, s) in enumerate(series.items()):
            rr = s["rows"]
            xs = [r["k"] for r in rr]
            ys = [r["ineff"] if i == 0 else r["covered"] for r in rr]
            es = [r["err"] if i == 0 else r["covered_err"] for r in rr]
            mk = SERIES[j % 6]
            l_ = ax.errorbar(xs, ys, yerr=es, marker=mk, ms=11 if mk == "*" else 7, mec="black", mew=0.6, lw=1.6,
                             capsize=3, label=name)
            if i == 0 and s.get("uncovered_frac") is not None:
                ax.axhline(s["uncovered_frac"], color=l_[0].get_color(), ls="--", lw=1.1)
        ax.set_ylabel("CE-like veto inefficiency" if i == 0 else "lines on the counters only")
        ax.grid(color=GRID)
        _clean(ax)
    axs[1].set_xlabel("layers required on the path, k")
    axs[0].legend(frameon=False, fontsize=10, title="dashed: no counter on the line", title_fontsize=9)
    return _save(fig, out)


def poisson_band(n):
    """(low, high) of a +-1 sigma band around n observed events: n -+ sqrt(n), zero-safe."""
    return (0.0 if n == 0 else n - math.sqrt(n), n + math.sqrt(max(n, 1)))


def fig_checks(panels, out):
    fig = Figure(figsize=(6.5 * len(panels), 4.6))
    axs = np.atleast_1d(fig.subplots(1, len(panels)))
    for ax, p in zip(axs, panels):
        rows = p["rows"]
        xs = np.arange(len(rows))
        full = np.array([r[1] for r in rows], float)
        band = np.array([poisson_band(n) for n in full])
        ax.errorbar(xs - 0.12, full, yerr=[full - band[:, 0], band[:, 1] - full], fmt="o", ms=8, color=FULL,
                    capsize=3, label="full simulation")
        ax.plot(xs + 0.12, [r[2] for r in rows], "s", ms=8, color=FAST, label=p.get("model_label", "fast model"))
        if any(len(r) > 3 for r in rows):
            ax.plot(xs + 0.12, [r[3] if len(r) > 3 else np.nan for r in rows], "s", ms=8, mfc="none", mec=FAST,
                    mew=1.6, label=p.get("extra_label", "fast model, variant"))
        ax.set_xticks(xs, [r[0] for r in rows])
        ax.set_ylim(0, max(band[:, 1].max(), max(r[2] for r in rows)) * 1.15)
        ax.set_ylabel("vetoes missed")
        ax.set_title(p.get("title", ""), loc="left", fontsize=12)
        ax.grid(axis="y", color=GRID)
        ax.legend(frameon=False, fontsize=9, loc="upper left")
        _clean(ax)
    return _save(fig, out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("outdir")
    ap.add_argument("--design", action="append", default=[], metavar="NAME=KNOBS.json")
    ap.add_argument("--prism", action="append", default=[], metavar="NAME")
    ap.add_argument("--board")
    ap.add_argument("--allk")
    ap.add_argument("--checks")
    a = ap.parse_args(argv)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    made = []
    if a.design:
        designs = []
        for spec in a.design:
            name, _, path = spec.partition("=")
            with open(path) as f:
                designs.append((name, json.load(f), "tri" if name in a.prism else "rect"))
        made.append(fig_cross_sections(designs, out / "module_cross_sections.png"))
    if a.board:
        made.append(fig_board(read_board(a.board), out / "module_board.png"))
    if a.allk:
        with open(a.allk) as f:
            made.append(fig_allk(json.load(f), out / "module_allk.png"))
    if a.checks:
        with open(a.checks) as f:
            made.append(fig_checks(json.load(f)["panels"], out / "module_checks.png"))
    for p in made:
        print("wrote", p)


if __name__ == "__main__":
    main()
