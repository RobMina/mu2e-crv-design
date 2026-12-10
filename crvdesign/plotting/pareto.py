"""Pareto plot in the style of the Mu2eBO stopping-target optimization figure.

Layers, back to front:
  1. predicted design density: a 2-D histogram (viridis, log colour) of the surrogate's predicted objectives over
     many sampled designs (e.g. 1e5-1e6 points drawn uniformly in the knob space and scored with the fitted GP
     posterior mean, or one posterior draw per point); may be empty;
  2. evaluated designs: grey dots with a dark edge (the designs the loop actually simulated);
  3. the non-dominated evaluated designs joined by a thin step line (optional);
  4. stars: nominal design (gold), best design within budget (green), best design overall (red);
  5. a dashed budget line with its label (optional).

Usage:

    from crvdesign.plotting import pareto_density
    pareto_density(
        out="offset_pareto.png",
        predicted=(x_pred, y_pred),            # arrays, same length
        evaluated=(x_eval, y_eval),
        stars={"nominal": (x0, y0), "budget": (x1, y1), "best": (x2, y2)},
        labels={"nominal": "Run 2 design", "budget": "Best design within deadtime budget",
                "best": "Lowest inefficiency (over budget)"},
        xlabel="Veto inefficiency", ylabel="Deadtime", xlog=True, ylog=False,
        budget=("y", 0.10, "deadtime budget"),
        minimize=(True, True),
    )

``python -m crvdesign.plotting.pareto [out.png]`` draws a demo with synthetic numbers.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from matplotlib.colors import LogNorm
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

STAR_COLORS = {"nominal": "#FFD400", "budget": "#2DB84B", "best": "#E8231F"}
DEFAULT_LABELS = {"nominal": "Nominal design", "budget": "Best design within budget", "best": "Best design (over budget)"}


def _edges(v, n, log):
    """`n` bins spanning the 0.05-99.95 percentile range of the finite (and, for a log axis, positive) values."""
    v = np.asarray(v, np.float64)
    v = v[np.isfinite(v) & ((v > 0) if log else True)]
    lo, hi = np.percentile(v, [0.05, 99.95])
    if not hi > lo:                       # a single value: open a small window around it
        lo, hi = (lo / 2, lo * 2) if log else (lo - 0.5 * (abs(lo) or 1.0), lo + 0.5 * (abs(lo) or 1.0))
    return np.geomspace(lo, hi, n + 1) if log else np.linspace(lo, hi, n + 1)


def pareto_front(x, y, minimize=(True, True)):
    """Indices of the non-dominated points, sorted by x (then y).

    A point is dropped when another point is at least as good in both objectives and better in one; of exact
    duplicates the first in input order is kept. Points with a NaN in x or y are never kept. Any float dtype.
    """
    x = np.asarray(x, np.float64) * (1 if minimize[0] else -1)
    y = np.asarray(y, np.float64) * (1 if minimize[1] else -1)
    if x.shape != y.shape:
        raise ValueError(f"x and y differ in shape: {x.shape} vs {y.shape}")
    y = np.where(np.isnan(x), np.nan, y)
    order = np.lexsort((y, x))            # by x, ties by y, full ties in input order
    ys = y[order]
    best_before = np.fmin.accumulate(np.concatenate(([np.inf], ys[:-1]))) if ys.size else ys
    return order[ys < best_before].astype(int)


def pareto_density(out, predicted, evaluated, *, stars=None, labels=None, xlabel="", ylabel="", xlog=False,
                   ylog=False, budget=None, minimize=(True, True), bins=300, front=True, xlim=None, ylim=None,
                   figsize=(9.0, 5.0), dpi=200, title=None, legend_loc="upper left"):
    """Draw the density-shaded Pareto plot and save it to `out` (format from the suffix). Returns the output path.

    `budget` is (axis, value, text) with axis "x" or "y", plus an optional 4th item: the label position along the
    line (axes fraction, horizontal line only).
    """
    labels = {**DEFAULT_LABELS, **(labels or {})}
    fig = Figure(figsize=figsize)
    ax = fig.subplots()
    xp, yp = (np.asarray(a, np.float64) for a in predicted)
    ok = np.isfinite(xp) & np.isfinite(yp)
    if xlog:
        ok &= xp > 0
    if ylog:
        ok &= yp > 0
    xp, yp = xp[ok], yp[ok]
    handles = []
    if xp.size:
        H, xe, ye = np.histogram2d(xp, yp, bins=[_edges(xp, bins, xlog), _edges(yp, bins, ylog)])
        H = np.ma.masked_equal(H, 0)
        ax.pcolormesh(xe, ye, H.T, cmap="viridis", norm=LogNorm(vmin=1, vmax=max(H.max(), 2)), rasterized=True)
        handles.append(Patch(facecolor="#2DB37A", label="GP-predicted design density"))
    xe_, ye_ = (np.asarray(a, np.float64) for a in evaluated)
    ax.scatter(xe_, ye_, s=26, c="#D9D9D9", edgecolors="#333333", linewidths=0.6, zorder=3)
    handles.append(Line2D([], [], marker="o", ls="", mfc="#D9D9D9", mec="#333333", label="Evaluated designs"))
    if front and xe_.size:
        idx = pareto_front(xe_, ye_, minimize)
        ax.step(xe_[idx], ye_[idx], where="post", color="#333333", lw=0.9, alpha=0.7, zorder=3)
        handles.append(Line2D([], [], color="#333333", lw=0.9, label="Pareto front of evaluated designs"))
    for key, (sx, sy) in (stars or {}).items():
        ax.scatter([sx], [sy], marker="*", s=420, c=STAR_COLORS.get(key, "#888888"), edgecolors="black",
                   linewidths=1.0, zorder=5)
        handles.append(Line2D([], [], marker="*", ls="", ms=17, mfc=STAR_COLORS.get(key, "#888888"), mec="black",
                              label=labels.get(key, key)))
    if budget:
        axis, value, text, *pos = budget
        if axis == "y":
            ax.axhline(value, color="#FF5A1F", ls="--", lw=1.6, zorder=4)
            ax.annotate(text, xy=(pos[0] if pos else 0.12, value), xycoords=("axes fraction", "data"), xytext=(0, 5),
                        textcoords="offset points", color="#FF5A1F", fontsize=12,
                        bbox=dict(fc="white", ec="none", alpha=0.75, pad=1))
        elif axis == "x":
            ax.axvline(value, color="#FF5A1F", ls="--", lw=1.6, zorder=4)
            ax.annotate(text, xy=(value, 0.9), xycoords=("data", "axes fraction"), xytext=(5, 0),
                        textcoords="offset points", color="#FF5A1F", fontsize=12, rotation=90)
        else:
            raise ValueError(f"budget axis must be 'x' or 'y', not {axis!r}")
    if xlog:
        ax.set_xscale("log")
    if ylog:
        ax.set_yscale("log")
    if xlim:
        ax.set_xlim(*xlim)
    if ylim:
        ax.set_ylim(*ylim)
    ax.set_xlabel(xlabel, fontsize=15)
    ax.set_ylabel(ylabel, fontsize=15)
    ax.tick_params(labelsize=12)
    if title:
        ax.set_title(title, fontsize=14)
    ax.legend(handles=handles, loc=legend_loc, fontsize=11, framealpha=0.95)
    fig.tight_layout()
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=dpi)
    return out


def _demo(out):
    """Synthetic numbers only (no simulation)."""
    rng = np.random.default_rng(1)
    n = 200_000
    u = rng.uniform(size=n)
    xpred = 10 ** (-3.5 + 1.5 * u + 0.25 * rng.normal(size=n))
    ypred = 0.02 + 0.15 * (1 - u) ** 2 + 0.02 * rng.normal(size=n)
    k = rng.choice(n, 120, replace=False)
    return pareto_density(out, (xpred, ypred), (xpred[k], ypred[k]),
                          stars={"nominal": (2e-3, 0.08), "budget": (6e-4, 0.095), "best": (3e-4, 0.16)},
                          legend_loc="upper right", xlabel="Veto inefficiency (synthetic demo)",
                          ylabel="Deadtime (synthetic demo)", xlog=True, budget=("y", 0.10, "deadtime budget"))


if __name__ == "__main__":
    print(_demo(sys.argv[1] if len(sys.argv) > 1 else "pareto_demo.png"))
