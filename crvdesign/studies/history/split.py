"""Upstream / downstream split of a reproduction scan job from its saved per-muon files.

    python -m crvdesign.studies.history.split JOB_DIR [--sector T4] [--z-split 8483] [--sign 1]

Some earlier studies normalise separately for the upstream modules of the top sector (above the detector solenoid)
and for the rest. In the Run 2 counters file the first 4 modules of sector T4 lie at z < 8483 mm (module pitch
827.66 mm from z = 5172 mm). Per point the job directory holds p_miss_<label>.npz (the scan's per-muon P(miss) per
threshold label) and layers_<label>.npz (:func:`..denominators.layer_footprints`); the label is a letter followed by
the layer offset in mm. Writes JOB_DIR/split.json: per point, per region (US, DS, all), per P(miss) label
{n, ineff, err}.
"""
from __future__ import annotations

import argparse
import glob
import json
import os

import numpy as np

from .denominators import split_regions


def split_job(job, sector="T4", z_split=8483.0, sign=1.0):
    rows = []
    for path in sorted(glob.glob(os.path.join(job, "layers_*.npz"))):
        label = os.path.basename(path)[len("layers_"):-len(".npz")]
        with np.load(path) as L, np.load(os.path.join(job, f"p_miss_{label}.npz")) as P:
            lf = {k: L[k] for k in L.files}
            pm = {k: P[k] for k in P.files}
        rows.append(dict(label=label, offset=sign * float(label[1:]), **split_regions(lf, pm, sector, z_split)))
    return dict(sector=sector, z_split=z_split, rows=sorted(rows, key=lambda r: r["offset"]))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("job")
    ap.add_argument("--sector", default="T4")
    ap.add_argument("--z-split", type=float, default=8483.0, help="world z [mm] between upstream and downstream")
    ap.add_argument("--sign", type=float, default=1.0, help="-1 for a job with negated offsets")
    a = ap.parse_args(argv)
    res = split_job(a.job, a.sector, a.z_split, a.sign)
    with open(os.path.join(a.job, "split.json"), "w") as f:
        json.dump(res, f, indent=0)
    print(f"{a.job}: {len(res['rows'])} points")


if __name__ == "__main__":
    main()
