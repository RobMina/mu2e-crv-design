"""Figures of the layer-offset scan from its tables (no simulation):

    python -m crvdesign.studies.offset.figures OUTDIR --scan offset_scan.tsv [--arms offset_arms.tsv]
        [--plane offset_plane.tsv] [--deadtime offset_deadtime.tsv] [--nominal 42]

- offset_ineff_<mode>.png  inefficiency against the offset per mode of the scan table (clip, notch, t3wide), points
                           whose gap census is not clean marked x, the nominal offset marked
- offset_sectors.png       top sectors against everything else (stock finder; widened T3 window and the gap-free
                           plane when given)
- offset_finder.png        the finder arms on the same crossings
- offset_deadtime.png      deadtime / nominal against the offset, and inefficiency against deadtime
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import FuncFormatter

from .tables import read_tsv

FAST, GOOD, WARN, MUTED, NOMINAL, GRID = "#1f6fb4", "#2a9d55", "#d1862c", "#6b6b6b", "#b8322c", "#e5e5e5"
ARM_STYLE = {"stock": ("stock finder", FAST, "o-"), "widened_t3": ("widened T3 window", GOOD, "s-"),
             "corrected": ("pattern-corrected slopes", WARN, "^-"), "off": ("no slope cuts", MUTED, "D-"),
             "widened_t3_nospread": ("widened T3, no spread cut", "#7a4fb0", "v-")}


def _clean(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def _plain_log(ax):
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))


def _mode(t, mode):
    m = t["mode"] == mode
    return {k: v[m] for k, v in t.items()} if m.any() else None


def _census_ok(s):
    return (s["gap_census_ok"] == 1) & (s["placement_feasible"] == 1)


def fig_ineff(scan, out, nominal=42.0):
    paths = []
    for mode in sorted(set(scan["mode"].tolist())):
        s = _mode(scan, mode)
        fig = Figure(figsize=(10.5, 5.0))
        ax = fig.subplots()
        c = GOOD if mode == "t3wide" else FAST
        ok = _census_ok(s)
        ax.plot(s["offset"], 1e4 * s["inefficiency"], "-", color=c, lw=0.8, alpha=0.5, zorder=1)
        for m, mk, lab in ((ok, "o", "gap census clean"), (~ok, "x", "wider gaps than nominal")):
            if m.any():
                ax.errorbar(s["offset"][m], 1e4 * s["inefficiency"][m], 1e4 * s["inefficiency_err"][m], fmt=mk,
                            color=c, ms=5, capsize=2, label=f"{mode}, {lab}")
        ax.axvline(nominal, color=NOMINAL, lw=1.5, zorder=0)
        i0 = np.argmin(abs(s["offset"] - nominal))
        if abs(s["offset"][i0] - nominal) < 1e-6:
            ax.axhline(1e4 * s["inefficiency"][i0], color=NOMINAL, lw=1.2, ls="--", zorder=0)
        ax.set_yscale("log")
        _plain_log(ax)
        ax.set_xlabel("layer offset [mm]")
        ax.set_ylabel(r"inefficiency [$10^{-4}$]")
        ax.grid(axis="y", color=GRID, which="both")
        _clean(ax)
        ax.legend(frameon=False, fontsize=10)
        fig.tight_layout()
        paths.append(_save(fig, out / f"offset_ineff_{mode}.png"))
    return paths


def fig_sectors(scan, out, plane=None, nominal=42.0):
    s = _mode(scan, "clip")
    if s is None or "ineff_T" not in s:
        return None
    top, rest = s["ineff_T"], s["inefficiency"] - s["ineff_T"]
    fig = Figure(figsize=(8.6, 6.0))
    ax = fig.subplots()
    ax.plot(s["offset"], 1e4 * top, "o-", color=FAST, ms=5, label="top sectors, stock finder")
    w = _mode(scan, "t3wide")
    if w is not None and "ineff_T" in w:
        ax.plot(w["offset"], 1e4 * w["ineff_T"], "-", color=GOOD, lw=1.6, label="top sectors, widened T3 window")
    if plane is not None:
        ax.plot(plane["offset"], 1e4 * plane["ineff_T"], "^-", color=WARN, ms=4, lw=1.4,
                label="top sectors, one gap-free plane")
    ax.plot(s["offset"], 1e4 * rest, "s-", color=MUTED, ms=4, label="all other sectors and uncovered")
    ax.axvline(nominal, color=NOMINAL, lw=1.5, zorder=0)
    ax.set_ylim(0, None)
    ax.set_xlabel("layer offset [mm]")
    ax.set_ylabel(r"inefficiency [$10^{-4}$]")
    ax.grid(axis="y", color=GRID)
    _clean(ax)
    ax.legend(frameon=False, fontsize=11)
    fig.tight_layout()
    return _save(fig, out / "offset_sectors.png")


def fig_finder(arms, out, nominal=42.0):
    fig = Figure(figsize=(10.5, 5.0))
    ax = fig.subplots()
    for arm in dict.fromkeys(arms["arm"].tolist()):
        lab, c, fmt = ARM_STYLE.get(arm, (arm, "#333333", "o-"))
        m = arms["arm"] == arm
        o = np.argsort(arms["offset"][m])
        ax.errorbar(arms["offset"][m][o], 1e4 * arms["inefficiency"][m][o], 1e4 * arms["inefficiency_err"][m][o],
                    fmt=fmt, color=c, ms=4, lw=1.2, capsize=2, label=lab)
    ax.axvline(nominal, color=NOMINAL, lw=1.5, zorder=0)
    ax.set_yscale("log")
    _plain_log(ax)
    ax.set_xlabel("layer offset [mm]")
    ax.set_ylabel(r"inefficiency [$10^{-4}$]")
    ax.grid(axis="y", color=GRID, which="both")
    _clean(ax)
    ax.legend(frameon=False, fontsize=9, ncol=3)
    fig.tight_layout()
    return _save(fig, out / "offset_finder.png")


def fig_deadtime(dead, scan, out, nominal=42.0):
    s = _mode(scan, "clip")
    if s is None:
        return None
    o = np.argsort(dead["offset"])
    d = {k: v[o] for k, v in dead.items()}
    nom = np.isclose(d["offset"], nominal)
    fig = Figure(figsize=(15.0, 6.2))
    a1, a2 = fig.subplots(1, 2, gridspec_kw=dict(width_ratios=(1.15, 1)))
    m = ~nom
    a1.axhline(1.0, color=NOMINAL, lw=1.2, ls="--", zorder=0)
    a1.axvline(nominal, color=NOMINAL, lw=1.5, zorder=0)
    a1.errorbar(d["offset"][m], d["ratio"][m], d["ratio_err"][m], fmt="o-", color=FAST, ms=5, capsize=2, lw=1)
    a1.set_xlabel("layer offset [mm]")
    a1.set_ylabel("deadtime / nominal")
    a1.grid(axis="y", color=GRID)
    _clean(a1)
    near = np.array([np.argmin(abs(s["offset"] - x)) for x in d["offset"]])
    ie, ee, ok = s["inefficiency"][near], s["inefficiency_err"][near], _census_ok(s)[near]
    for mm, mk, lab in ((ok & m, "o", "gap census clean"), (~ok & m, "x", "wider gaps than nominal")):
        if mm.any():
            a2.errorbar(1e4 * ie[mm], d["ratio"][mm], d["ratio_err"][mm], 1e4 * ee[mm], fmt=mk, color=FAST, ms=6,
                        capsize=2, lw=1, label=lab)
    if nom.any():
        a2.plot(1e4 * ie[nom], [1.0] * int(nom.sum()), "*", color=NOMINAL, ms=16, zorder=3,
                label=f"nominal ({nominal:g} mm)")
    a2.axhline(1.0, color=NOMINAL, lw=1.2, ls="--", zorder=0)
    a2.set_xscale("log")
    a2.set_xlabel(r"inefficiency [$10^{-4}$]")
    a2.set_ylabel("deadtime / nominal")
    a2.grid(color=GRID)
    _clean(a2)
    a2.legend(frameon=False, fontsize=12, loc="lower right")
    fig.tight_layout()
    return _save(fig, out / "offset_deadtime.png")


def _save(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    print("wrote", path)
    return path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("outdir")
    ap.add_argument("--scan", required=True)
    ap.add_argument("--arms")
    ap.add_argument("--plane")
    ap.add_argument("--deadtime")
    ap.add_argument("--nominal", type=float, default=42.0)
    a = ap.parse_args(argv)
    out = Path(a.outdir)
    scan = read_tsv(a.scan)
    fig_ineff(scan, out, a.nominal)
    fig_sectors(scan, out, read_tsv(a.plane, text_cols=("plane_gaps_mm",)) if a.plane else None, a.nominal)
    if a.arms:
        fig_finder(read_tsv(a.arms), out, a.nominal)
    if a.deadtime:
        fig_deadtime(read_tsv(a.deadtime, text_cols=("design",)), scan, out, a.nominal)


if __name__ == "__main__":
    main()
