"""Figures of the granular-module study from its summary files (no simulation):

    python -m crvdesign.studies.granular.figures OUTDIR [--rank rank_summary.json] [--boxes module_boxes.json]
        [--curves curves.json] [--deadtime deadtime_mc.json] [--pareto pareto_rect.json pareto_tri.json ...]

- granular_cross_sections.png   each family's representative against the Run 2 module, to scale (always)
- granular_ranking.png          per-module upper bound (a perfect module) with its error and the part from muons
                                crossing fewer than k of its layers; the greedy set's bound against its size (--rank)
- granular_swap_map.png         the CRV unfolded, the first modules of the greedy order marked (--rank, --boxes)
- granular_gain.png             gain against the number of modules swapped per family, deadtime ratio from the
                                per-design deadtime MC where given (--rank, --curves [--deadtime])
- granular_families.png         evaluated designs of each family against cost, light-yield margin marked (--pareto)
- granular_pareto_cost.png      pooled Pareto plot against cost with the GP density (--pareto, needs scikit-learn)
- granular_deadtime_mc.png      inefficiency against the deadtime MC ratio (--deadtime with --pareto or --curves)

Input formats:
- rank_summary.json: {"inefficiency", "modules": [{module, gain, gain_err, pmiss_gap_edge, pmiss_sum}],
  "greedy": [{module, gain, gain_err}]} (the swap model's ranking, mu2e-fastsim PR #369);
- module_boxes.json: [{module, sector, lo: [x, y, z], hi: [x, y, z]}] (mm, Mu2e coordinates);
- curves.json: [{label, n_swapped, inefficiency, delta_inefficiency, delta_inefficiency_err, dtype}];
- deadtime_mc.json: {"designs": {name: {ratio, ratio_err, indicative?}}, "split_alias": {config: name}};
- pareto_<family>[_dt].json: {"knobs": [{name, min, max, type}], "rows": [{config, inefficiency, cost, ly_margin,
  <knobs>...}]} (evaluated designs of one optimisation study; the file stem after "pareto_" names the family).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Polygon, Rectangle

from .geometry import FAMILIES, STACK, family_geometry

INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
SCINT, ALU, FIBRE = "#9cc3ea", "#b9b7b1", "#1baf7a"
NOMINAL = "#f2c200"
FAMILY_LABEL = {"rect": "(a) narrower counters", "tri": "(b) prisms", "layers": "(c) more layers",
                "split": "(c) split layers"}
FAMILY_COLOR = {"rect": "#2a78d6", "tri": "#1baf7a", "layers": "#d9822b", "split": "#a8323c"}
# unfolded CRV panels: (title, sector letters, horizontal axis, vertical axis)
MAP_PANELS = [("top (T, E), from above", ("T", "E"), 2, 0), ("beam-right wall (R, C)", ("R", "C"), 2, 1),
              ("beam-left wall (L)", ("L",), 2, 1), ("upstream (U)", ("U",), 0, 1), ("downstream (D)", ("D",), 0, 1)]


def _clean(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_axisbelow(True)


def _save(fig, path):
    fig.savefig(path, dpi=150, bbox_inches="tight")
    return Path(path)


def _load(path):
    with open(path) as f:
        return json.load(f)


# ------------------------------------------------------------------------------------------ cross-sections

def draw_module(ax, g, x_lo, x_hi):
    """Draw one module_geometry between x_lo and x_hi (mm) on ax."""
    for (y, t, cnt) in g["layers"]:
        for (x0, w, o) in cnt:
            if x0 + w < x_lo or x0 > x_hi:
                continue
            if o == 0:
                xa, xb = max(x0, x_lo), min(x0 + w, x_hi)
                ax.add_patch(Rectangle((xa, y), xb - xa, t, fc=SCINT, ec="#4a78a8", lw=0.7))
                for fx in (x0 + w / 3, x0 + 2 * w / 3):
                    if x_lo < fx < x_hi:
                        ax.add_patch(Circle((fx, y + t / 2), 1.0, fc=FIBRE, ec="none"))
            else:
                ys = [y, y, y + t] if o > 0 else [y + t, y + t, y]
                pts = np.clip(np.array([[x0, ys[0]], [x0 + w, ys[1]], [x0 + w / 2, ys[2]]]), [x_lo, -1e9], [x_hi, 1e9])
                ax.add_patch(Polygon(pts, closed=True, fc=SCINT, ec="#4a78a8", lw=0.7))
                if x_lo < x0 + w / 2 < x_hi:
                    ax.add_patch(Circle((x0 + w / 2, y + t / 3 if o > 0 else y + 2 * t / 3), 1.0, fc=FIBRE, ec="none"))
    for (y, a, x0, span) in g["absorbers"]:
        xa, xb = max(x0, x_lo), min(x0 + span, x_hi)
        if xb > xa:
            ax.add_patch(Rectangle((xa, y), xb - xa, a, fc=ALU, ec="#8a8780", lw=0.5))


def fig_cross_sections(out, keys=None, x_lo=-130.0, x_hi=150.0):
    keys = list(keys or FAMILIES)
    ncol = 3
    nrow = -(-len(keys) // ncol)
    fig = Figure(figsize=(13.5, 2.8 * nrow + 0.4))
    axs = np.atleast_1d(fig.subplots(nrow, ncol)).ravel()
    for ax, key in zip(axs, keys):
        g = family_geometry(key)
        draw_module(ax, g, x_lo, x_hi)
        ax.axvline(0.0, color=MUTED, lw=0.8, ls=":")
        ax.set_xlim(x_lo - 4, x_hi + 4)
        ax.set_ylim(-6, STACK + 6)
        ax.set_aspect("equal", anchor="S")
        ax.axis("off")
        prof = FAMILIES[key][1]
        sub = f"{g['n']} per layer, {g['w']:.1f} mm wide" if prof == "rect" else f"{g['n']} prisms per layer"
        ax.set_title(f"{FAMILIES[key][0]}\n{sub}", fontsize=11, color=INK, fontweight="bold" if key == "run2" else None)
    for ax in axs[len(keys):]:
        ax.axis("off")
    handles = [Rectangle((0, 0), 1, 1, fc=SCINT, ec="#4a78a8"), Rectangle((0, 0), 1, 1, fc=ALU, ec="#8a8780"),
               Line2D([], [], marker="o", ls="", color=FIBRE, ms=7)]
    fig.legend(handles, ["scintillator", "aluminium", "WLS fibre"], loc="lower center", ncol=3, frameon=False)
    return _save(fig, out)


# ------------------------------------------------------------------------------------------------ ranking

def fig_ranking(rank, out, n_show=15):
    I0 = rank["inefficiency"]
    mods = rank["modules"][:n_show]
    fig = Figure(figsize=(13.5, 5.0))
    ax, bx = fig.subplots(1, 2, gridspec_kw=dict(width_ratios=[1.35, 1], wspace=0.28))
    x = np.arange(len(mods))
    tot = np.array([m["gain"] for m in mods]) / I0
    err = np.array([m["gain_err"] for m in mods]) / I0
    edge = np.array([m["pmiss_gap_edge"] / max(m["pmiss_sum"], 1e-12) for m in mods]) * tot
    ax.bar(x, tot - edge, color=FAMILY_COLOR["rect"], width=0.72, label="muons through k or more layers")
    ax.bar(x, edge, bottom=tot - edge, color=SCINT, width=0.72, label="muons through fewer than k layers")
    ax.errorbar(x, tot, yerr=err, fmt="none", ecolor=INK, elinewidth=1.1, capsize=2.5)
    ax.set_xticks(x, [m["module"] for m in mods], rotation=60, ha="right")
    ax.set_ylabel("perfect-module gain / Run 2 inefficiency")
    ax.set_ylim(0, None)
    ax.grid(axis="y", color=GRID)
    ax.legend(frameon=False, loc="upper right")
    ax.set_title("Upper bound per module", loc="left")
    _clean(ax)
    g = rank["greedy"][:n_show]
    n = np.arange(1, len(g) + 1)
    gy = np.array([q["gain"] for q in g]) / I0
    ge = np.array([q["gain_err"] for q in g]) / I0
    bx.fill_between(n, gy - ge, gy + ge, color=SCINT, lw=0)
    bx.plot(n, gy, "o-", color=FAMILY_COLOR["rect"], ms=5, lw=1.8)
    bx.set_xlabel("modules in the greedy set")
    bx.set_ylabel("upper bound on the gain (fraction)")
    bx.set_ylim(0, None)
    bx.grid(color=GRID)
    bx.set_title("Greedy set of perfect modules", loc="left")
    _clean(bx)
    return _save(fig, out)


def fig_swap_map(boxes, order, out):
    """boxes: module_boxes rows; order: module names in greedy order (marked 1, 2, ...)."""
    rank = {m: i + 1 for i, m in enumerate(order)}
    fig = Figure(figsize=(13.5, 7.4))
    gs = fig.add_gridspec(3, 2, width_ratios=[3.3, 1], hspace=0.55, wspace=0.12)
    axes = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[2, 0]),
            fig.add_subplot(gs[0:2, 1]), fig.add_subplot(gs[2, 1])]
    for ax, (title, letters, i, j) in zip(axes, MAP_PANELS):
        sel = sorted((b for b in boxes if b["sector"].rstrip("0123456789") in letters), key=lambda b: b["module"] in rank)
        ax.set_title(title, fontsize=11, loc="left")
        ax.set_xlabel(f"{'xyz'[i]} [m]")
        ax.set_ylabel(f"{'xyz'[j]} [m]")
        _clean(ax)
        if not sel:
            continue
        sec_lo, sec_hi = {}, {}
        for b in sel:
            lo, hi = np.array(b["lo"]) / 1000, np.array(b["hi"]) / 1000
            hit = b["module"] in rank
            ax.add_patch(Rectangle((lo[i], lo[j]), hi[i] - lo[i], hi[j] - lo[j], fc=FAMILY_COLOR["split"] if hit
                                   else "#eceae6", ec=INK if hit else "#a8a6a0", lw=1.3 if hit else 0.5,
                                   zorder=3 if hit else 1))
            if hit:
                ax.text((lo[i] + hi[i]) / 2, (lo[j] + hi[j]) / 2, str(rank[b["module"]]), ha="center", va="center",
                        color="white", fontsize=10, fontweight="bold", zorder=4)
            s = b["sector"]
            sec_lo[s] = np.minimum(sec_lo.get(s, lo), lo)
            sec_hi[s] = np.maximum(sec_hi.get(s, hi), hi)
        for s in sec_lo:
            ax.text((sec_lo[s][i] + sec_hi[s][i]) / 2, sec_hi[s][j] + 0.12, s, ha="center", va="bottom", fontsize=9,
                    color=MUTED, zorder=5)
        lo = np.min(list(sec_lo.values()), axis=0)
        hi = np.max(list(sec_hi.values()), axis=0)
        ax.set_xlim(lo[i] - 0.3, hi[i] + 0.3)
        ax.set_ylim(lo[j] - 0.2, hi[j] + 0.7)
        ax.set_aspect("equal")
    return _save(fig, out)


# ------------------------------------------------------------------------------------------------- gains

def curve_points(curves, label, dtype="float64"):
    """(n_swapped, gain, gain error) of one curve, sorted; gain = -delta_inefficiency (absolute)."""
    c = sorted((p for p in curves if p["label"] == label and p.get("dtype", "float64") == dtype),
               key=lambda p: p["n_swapped"])
    return (np.array([p["n_swapped"] for p in c]), -np.array([p["delta_inefficiency"] for p in c], float),
            np.array([p["delta_inefficiency_err"] for p in c], float))


def fig_gain(rank, curves, out, deadtime=None, dt_names=None, n_max=10):
    """Gain / Run 2 inefficiency per curve against modules swapped, the perfect-module bound shaded; right: the
    deadtime MC ratio per curve (dt_names: curve label -> deadtime design prefix, '<prefix>_n<N>')."""
    I0 = rank["inefficiency"]
    dt = (deadtime or {}).get("designs", {})
    dt_names = dt_names or {}
    fig = Figure(figsize=(13.5, 5.0))
    ax, bx = fig.subplots(1, 2, gridspec_kw=dict(width_ratios=[1.5, 1], wspace=0.25))
    g = rank["greedy"][:n_max]
    n = np.arange(1, len(g) + 1)
    ax.fill_between(n, 0, np.array([q["gain"] for q in g]) / I0, color="#f1efe9", lw=0,
                    label="reachable (perfect modules)")
    labels = list(dict.fromkeys(p["label"] for p in curves))
    for i, lab in enumerate(labels):
        x, y, e = curve_points(curves, lab)
        if not len(x):
            continue
        l_ = ax.errorbar(x, y / I0, yerr=e / I0, marker="os^vD"[i % 5], ms=5, lw=1.4, capsize=2, label=lab)
        key = dt_names.get(lab)
        m = [(k, dt[f"{key}_n{k}"]) for k in x if key and f"{key}_n{k}" in dt]
        if m:
            bx.errorbar([q[0] for q in m], [q[1]["ratio"] for q in m], yerr=[q[1]["ratio_err"] for q in m],
                        color=l_[0].get_color(), marker="os^vD"[i % 5], ms=5, lw=1.4, capsize=2,
                        alpha=0.55 if any(q[1].get("indicative") for q in m) else 1.0)
    ax.axhline(0, color=INK, lw=0.8)
    ax.set_xlabel("modules swapped (greedy order)")
    ax.set_ylabel("gain (share of the Run 2 inefficiency)")
    ax.grid(color=GRID)
    ax.legend(frameon=False, fontsize=9, loc="upper left", ncol=2)
    _clean(ax)
    bx.axhline(1, color=NOMINAL, lw=2, ls="--")
    bx.set_xlabel("modules swapped (greedy order)")
    bx.set_ylabel("deadtime / Run 2 (beam-background MC)")
    bx.grid(color=GRID)
    _clean(bx)
    return _save(fig, out)


# ------------------------------------------------------------------------------------------------ Pareto

def load_studies(paths):
    """{family: {knobs, rows}} from pareto_<family>[_dt].json files; a study and its deadtime twin pool their rows."""
    out = {}
    for p in map(Path, paths):
        fam = p.stem.removeprefix("pareto_").removesuffix("_dt")
        d = _load(p)
        st = out.setdefault(fam, dict(knobs=d["knobs"], rows=[]))
        st["rows"] += [dict(r, study=fam) for r in d["rows"]]
    return out


def pick_stars(rows, yobj, cap, ly_min=1.0):
    """(lowest inefficiency with ly_margin >= ly_min, the same with yobj <= cap or None)."""
    ok = [r for r in rows if r["ly_margin"] >= ly_min]
    if not ok:
        return None, None
    best = min(ok, key=lambda r: r["inefficiency"])
    inb = [r for r in ok if r[yobj] <= cap]
    return best, (min(inb, key=lambda r: r["inefficiency"]) if inb else None)


def fig_families(studies, out, nominal_ineff, yobj="cost", ylabel="cost of the CRV / Run 2"):
    fig = Figure(figsize=(9.0, 5.0))
    ax = fig.subplots()
    for fam, st in studies.items():
        c = FAMILY_COLOR.get(fam, MUTED)
        good = [q for q in st["rows"] if q["ly_margin"] >= 1.0]
        bad = [q for q in st["rows"] if q["ly_margin"] < 1.0]
        ax.scatter([q["inefficiency"] for q in bad], [q[yobj] for q in bad], s=30, facecolors="none", edgecolors=c)
        ax.scatter([q["inefficiency"] for q in good], [q[yobj] for q in good], s=30, color=c, edgecolors=INK,
                   linewidths=0.5, label=f"{FAMILY_LABEL.get(fam, fam)} ({len(st['rows'])})")
    ax.scatter([nominal_ineff], [1.0], marker="*", s=420, c="#FFD400", edgecolors="black", zorder=5,
               label="Run 2 design")
    ax.scatter([], [], s=30, facecolors="none", edgecolors=MUTED, label="open: light-yield margin < 1")
    ax.set_xscale("log")
    ax.set_xlabel("CE-like cosmic veto inefficiency")
    ax.set_ylabel(ylabel)
    ax.grid(color=GRID, which="both")
    ax.legend(frameon=False, fontsize=9, loc="upper right")
    _clean(ax)
    return _save(fig, out)


def fig_pareto(studies, out, nominal_ineff, yobj="cost", ylabel="cost of the CRV / Run 2", cap=1.05,
               cap_label="cost <= Run 2 + 5 %", n_sample=40_000, xlim=None):
    """Pooled Pareto plot: one GP per objective and family, the predictions pooled into the density."""
    from crvdesign.plotting.gp import gp_predict
    from crvdesign.plotting.pareto import pareto_density
    xp, yp, ev = [], [], []
    for st in studies.values():
        pred, _ = gp_predict(st["knobs"], st["rows"], ("inefficiency", yobj), n_sample=n_sample)
        xp.append(pred["inefficiency"])
        yp.append(pred[yobj])
        ev += st["rows"]
    best, inb = pick_stars(ev, yobj, cap)
    stars, labels = {"nominal": (nominal_ineff, 1.0)}, {"nominal": "Run 2 design"}
    if inb:
        stars["budget"] = (inb["inefficiency"], inb[yobj])
        labels["budget"] = f"Lowest with light-yield margin >= 1, {cap_label}: {FAMILY_LABEL.get(inb['study'], '')}"
    if best:
        stars["best"] = (best["inefficiency"], best[yobj])
        labels["best"] = f"Lowest with light-yield margin >= 1: {FAMILY_LABEL.get(best['study'], '')}"
    return pareto_density(out, (np.concatenate(xp), np.concatenate(yp)),
                          ([e["inefficiency"] for e in ev], [e[yobj] for e in ev]), stars=stars, labels=labels,
                          xlabel="CE-like cosmic veto inefficiency", ylabel=ylabel, xlog=True,
                          budget=("y", 1.0, "Run 2 cost"), legend_loc="upper right", xlim=xlim)


def fig_deadtime(deadtime, out, nominal_ineff, studies=None, curves=None, dt_names=None):
    """Inefficiency against the deadtime MC ratio: designs of the split-layer study (via split_alias) and curves."""
    dt, alias = deadtime["designs"], deadtime.get("split_alias", {})
    fig = Figure(figsize=(9.6, 5.4))
    ax = fig.subplots()
    rows = (studies or {}).get("split", {}).get("rows", [])
    pts = [(q, dt[alias[q["config"]]]) for q in rows if alias.get(q["config"]) in dt]
    for good in (True, False):
        sel = [(q, d) for q, d in pts if (q["ly_margin"] >= 1.0) == good]
        if sel:
            ax.errorbar([q["inefficiency"] for q, _ in sel], [d["ratio"] for _, d in sel],
                        yerr=[d["ratio_err"] for _, d in sel], fmt="o", ms=6, capsize=2, color=FAMILY_COLOR["split"],
                        mfc=FAMILY_COLOR["split"] if good else "none",
                        label=f"{FAMILY_LABEL['split']}" + ("" if good else ", light-yield margin < 1"))
    for lab, key in (dt_names or {}).items():
        c = [(p, dt[f"{key}_n{p['n_swapped']}"]) for p in (curves or [])
             if p["label"] == lab and p.get("dtype", "float64") == "float64" and f"{key}_n{p['n_swapped']}" in dt]
        if c:
            ax.errorbar([p["inefficiency"] for p, _ in c], [d["ratio"] for _, d in c],
                        yerr=[d["ratio_err"] for _, d in c], fmt="s", ms=6, capsize=2, mfc="white",
                        alpha=0.55 if any(d.get("indicative") for _, d in c) else 1.0, label=lab)
    ax.scatter([nominal_ineff], [1.0], marker="*", s=420, c="#FFD400", edgecolors="black", zorder=5,
               label="Run 2 design")
    ax.axhline(1.0, color=NOMINAL, lw=1.5, ls="--")
    ax.set_xscale("log")
    ax.set_xlabel("CE-like cosmic veto inefficiency")
    ax.set_ylabel("deadtime / Run 2 (beam-background MC)")
    ax.grid(color=GRID, which="both")
    ax.legend(frameon=False, fontsize=9, loc="upper right")
    _clean(ax)
    return _save(fig, out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("outdir")
    ap.add_argument("--rank")
    ap.add_argument("--boxes")
    ap.add_argument("--curves")
    ap.add_argument("--deadtime")
    ap.add_argument("--pareto", nargs="*", default=[])
    ap.add_argument("--dt-name", action="append", default=[], metavar="CURVE=DESIGN",
                    help="curve label -> deadtime-MC design prefix (designs named <prefix>_n<N>)")
    ap.add_argument("--map-top", type=int, default=10)
    ap.add_argument("--gp-samples", type=int, default=40_000)
    a = ap.parse_args(argv)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    made = [fig_cross_sections(out / "granular_cross_sections.png")]
    rank = _load(a.rank) if a.rank else None
    curves = _load(a.curves) if a.curves else None
    dtmc = _load(a.deadtime) if a.deadtime else None
    dt_names = dict(s.split("=", 1) for s in a.dt_name)
    studies = load_studies(a.pareto) if a.pareto else None
    if rank:
        made.append(fig_ranking(rank, out / "granular_ranking.png"))
        if a.boxes:
            made.append(fig_swap_map(_load(a.boxes), [q["module"] for q in rank["greedy"][:a.map_top]],
                                     out / "granular_swap_map.png"))
        if curves:
            made.append(fig_gain(rank, curves, out / "granular_gain.png", dtmc, dt_names))
        if studies:
            made.append(fig_families(studies, out / "granular_families.png", rank["inefficiency"]))
            made.append(fig_pareto(studies, out / "granular_pareto_cost.png", rank["inefficiency"],
                                   n_sample=a.gp_samples))
        if dtmc and (studies or curves):
            made.append(fig_deadtime(dtmc, out / "granular_deadtime_mc.png", rank["inefficiency"], studies, curves,
                                     dt_names))
    for p in made:
        print("wrote", p)


if __name__ == "__main__":
    main()
