"""The board of evaluated whole-CRV designs: each design's knobs joined with its placed scores at every veto rule k.

    python -m crvdesign.studies.module.board join KNOBS.tsv ALLK.tsv BOARD.tsv [--run2-config NAME]
    python -m crvdesign.studies.module.board summary BOARD.tsv [--out SUMMARY.json]

KNOBS.tsv: one row per design (``config`` and the knob columns of KNOBS). ALLK.tsv: one row per design and rule
(``config``, ``k``, ``placement_feasible``, ``shield_modified``, ``ly_margin``, ``cost``, ``ineff_float64``,
``ineff_float32``, ``deadtime_model_float64``). Both are tab-separated tables exported from the optimisation study.
The Run 2 reference row gets the stock knobs.
"""
from __future__ import annotations

import argparse
import csv
import json
import math

KNOBS = ("n_layers", "spare_layers", "thickness", "width", "max_length", "absorber", "tilt_deg", "fiber_diameter")
# Run 2 (Offline counters file v10): 4 layers of 19.80 x 51.34 mm counters, 9.53 mm aluminium, 1.4 mm fibre,
# 3 of 4 layers, the longest counter 6900 mm.
RUN2_KNOBS = {"n_layers": 4, "spare_layers": 1, "thickness": 19.80, "width": 51.34, "max_length": 6900,
              "absorber": 9.53, "tilt_deg": 0.0, "fiber_diameter": 1.4}
ALLK = {"placed": "placement_feasible", "shield_modified": "shield_modified", "ly_margin": "ly_margin",
        "cost": "cost", "ineff_f64": "ineff_float64", "ineff_f32": "ineff_float32",
        "deadtime_f64": "deadtime_model_float64"}
NUMERIC = (*KNOBS, "k", *ALLK)


def _read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return math.nan


def join(knobs_tsv, allk_tsv, run2_config=None):
    """Board rows: config, k, knobs, and the placed scores (numbers; NaN where missing)."""
    kn = {r["config"]: r for r in _read(knobs_tsv)}
    out = []
    for r in _read(allk_tsv):
        k = RUN2_KNOBS if r["config"] == run2_config else kn.get(r["config"], {})
        row = {"config": r["config"], "k": _num(r["k"])}
        row.update({q: _num(k.get(q)) for q in KNOBS})
        row.update({q: _num(r.get(src)) for q, src in ALLK.items()})
        out.append(row)
    return out


def write_board(rows, path):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["config", *NUMERIC], delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({q: ("" if isinstance(r[q], float) and math.isnan(r[q]) else r[q]) for q in w.fieldnames})


def read_board(path):
    return [{q: (v if q == "config" else _num(v)) for q, v in r.items()} for r in _read(path)]


def feasible(r, ly_min=1.0):
    """Placed in the Run 2 envelope, light-yield margin kept, both objectives scored."""
    return r["placed"] == 1 and r["ly_margin"] >= ly_min and r["ineff_f64"] > 0 and r["deadtime_f64"] > 0


def best_by_k(rows, ly_min=1.0):
    """{k: the feasible row of lowest float64 inefficiency at that rule}."""
    out = {}
    for r in rows:
        if feasible(r, ly_min) and (r["k"] not in out or r["ineff_f64"] < out[r["k"]]["ineff_f64"]):
            out[r["k"]] = r
    return dict(sorted(out.items()))


def precision(rows):
    """float32 against float64 over the rows scored in both: n, largest |f32 - f64| / f64, mean (f32 - f64) / f64."""
    d = [(r["ineff_f32"] - r["ineff_f64"]) / r["ineff_f64"] for r in rows
         if r["ineff_f64"] > 0 and math.isfinite(r["ineff_f32"])]
    return dict(n=len(d), max_abs_rel=max((abs(x) for x in d), default=math.nan),
                mean_rel=sum(d) / len(d) if d else math.nan)


def summary(rows, ly_min=1.0):
    designs = {r["config"] for r in rows}
    return dict(designs=len(designs), rows=len(rows), feasible_rows=sum(feasible(r, ly_min) for r in rows),
                best_by_k={str(int(k)): {q: r[q] for q in ("config", "n_layers", "ineff_f64", "deadtime_f64", "cost")}
                           for k, r in best_by_k(rows, ly_min).items()},
                precision=precision(rows))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    j = sub.add_parser("join")
    j.add_argument("knobs")
    j.add_argument("allk")
    j.add_argument("out")
    j.add_argument("--run2-config")
    s = sub.add_parser("summary")
    s.add_argument("board")
    s.add_argument("--out")
    s.add_argument("--ly-min", type=float, default=1.0)
    a = ap.parse_args(argv)
    if a.cmd == "join":
        rows = join(a.knobs, a.allk, a.run2_config)
        write_board(rows, a.out)
        print(f"wrote {a.out}: {len(rows)} rows")
        return
    res = summary(read_board(a.board), a.ly_min)
    text = json.dumps(res, indent=1)
    if a.out:
        with open(a.out, "w") as f:
            f.write(text)
    print(text)


if __name__ == "__main__":
    main()
