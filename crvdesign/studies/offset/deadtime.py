"""Merge the per-design deadtime jobs of the offset scan (numpy only).

    python -m crvdesign.studies.offset.deadtime RUN_DIR OUT.tsv [--rung qualB] [--nominal-offset 42]

RUN_DIR holds designs.json ({name: "nominal" | {"layer_offset": mm}}) and out/j*.json, one per job of the
per-design beam-background deadtime MC (``python -m crvfastsim.deadtime.fastmc --design-only``, mu2e-fastsim PR #372):
every job scores every design on the same microbunches, with {"bunches": n, "designs": {name: {"ladder": {rung:
{"total", "err_bunch"}}, "coverage", "coinc_per_bunch": {...}}}}.

Per design: the rung's total averaged over jobs (weights = bunches), its error with the bunch as unit and from the
spread of the jobs, the ratio to the nominal design (error from the spread of the per-job ratios: the designs share
their bunches), the coverage and the coincidences per bunch.
"""
from __future__ import annotations

import argparse
import glob
import json
import os

import numpy as np

COLUMNS = ("design", "offset", "total", "total_err", "total_err_jobs", "ratio", "ratio_err", "coverage",
           "coinc_per_bunch")


def merge(reports, specs, rung="qualB", nominal="nominal", nominal_offset=42.0):
    """Rows (dicts with COLUMNS) per design from the job reports and the design specs."""
    if not reports:
        raise ValueError("no job reports")
    nb = np.array([r["bunches"] for r in reports], np.float64)
    w = nb / nb.sum()
    nom = np.array([r["designs"][nominal]["ladder"][rung]["total"] for r in reports], np.float64)
    rows = []
    for n in reports[0]["designs"]:
        tot = np.array([r["designs"][n]["ladder"][rung]["total"] for r in reports], np.float64)
        eb = np.array([r["designs"][n]["ladder"][rung]["err_bunch"] for r in reports], np.float64)
        rat = tot / np.where(nom > 0, nom, np.nan)
        cov = [r["designs"][n].get("coverage") for r in reports]
        cov = [c for c in cov if c is not None]
        spec = specs[n]
        nrat = int(np.isfinite(rat).sum())
        rows.append(dict(
            design=n, offset=nominal_offset if spec == "nominal" else float(spec["layer_offset"]),
            total=float(w @ tot), total_err=float(np.sqrt(np.sum((w * eb) ** 2))),
            total_err_jobs=float(tot.std(ddof=1) / np.sqrt(len(tot))) if len(tot) > 1 else float("nan"),
            ratio=float(np.nansum(w * tot) / np.nansum(w * nom)),
            ratio_err=float(np.nanstd(rat, ddof=1) / np.sqrt(nrat)) if nrat > 1 else float("nan"),
            coverage=float(np.mean(cov)) if cov else float("nan"),
            coinc_per_bunch=float(sum(wi * sum(r["designs"][n]["coinc_per_bunch"].values())
                                      for wi, r in zip(w, reports)))))
    return rows


def load_run(run_dir):
    reports = []
    for f in sorted(glob.glob(os.path.join(run_dir, "out", "j*.json"))):
        with open(f) as fh:
            reports.append(json.load(fh))
    with open(os.path.join(run_dir, "designs.json")) as fh:
        specs = json.load(fh)
    return reports, specs


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("run_dir")
    ap.add_argument("out")
    ap.add_argument("--rung", default="qualB", help="deadtime ladder rung")
    ap.add_argument("--nominal-offset", type=float, default=42.0)
    a = ap.parse_args(argv)
    reports, specs = load_run(a.run_dir)
    rows = merge(reports, specs, a.rung, nominal_offset=a.nominal_offset)
    from .tables import write_tsv
    write_tsv(rows, a.out)
    print(f"jobs {len(reports)} bunches {int(sum(r['bunches'] for r in reports))} designs {len(rows)} -> {a.out}")


if __name__ == "__main__":
    main()
