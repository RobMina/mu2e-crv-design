"""Gaussian-process surrogate of evaluated designs, for the density cloud of :func:`crvdesign.plotting.pareto_density`.

One GP per objective (constant x Matern 5/2 + white noise, one length scale per knob) is fitted on the evaluated
designs, knobs scaled to [0, 1] over their box; designs drawn uniformly in the box (integer knobs drawn as integers)
are predicted. Objectives that span decades (inefficiency, deadtime ratios) are fitted in log10.

Needs scikit-learn (``pip install -e .[gp]``).
"""
from __future__ import annotations

import numpy as np

LOG_OBJECTIVES = ("inefficiency", "deadtime_rate_ratio")


def usable_rows(rows, objectives):
    """Rows whose every objective is finite and > 0."""
    return [r for r in rows if all(np.isfinite(float(r[o])) and float(r[o]) > 0 for o in objectives)]


def sample_box(knobs, n, rng):
    """n designs drawn uniformly in the knob box; knobs: [{name, min, max, type ("int" or "float")}]."""
    lo = np.array([k["min"] for k in knobs], np.float64)
    hi = np.array([k["max"] for k in knobs], np.float64)
    S = lo + rng.uniform(size=(n, len(knobs))) * (hi - lo)
    for i, k in enumerate(knobs):
        if k.get("type") == "int":
            S[:, i] = rng.integers(int(lo[i]), int(hi[i]) + 1, n)
    return S


def gp_predict(knobs, rows, objectives, *, n_sample=40_000, seed=7, log_objectives=LOG_OBJECTIVES, restarts=2):
    """({objective: predictions at n_sample designs drawn in the box}, rows used). rows: dicts with every knob name
    and objective."""
    from sklearn.gaussian_process import GaussianProcessRegressor
    from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel

    rows = usable_rows(rows, objectives)
    if len(rows) < 2:
        raise ValueError(f"need >= 2 usable rows, got {len(rows)}")
    lo = np.array([k["min"] for k in knobs], np.float64)
    span = np.array([k["max"] for k in knobs], np.float64) - lo
    span[span == 0] = 1.0
    X = (np.array([[float(r[k["name"]]) for k in knobs] for r in rows]) - lo) / span
    rng = np.random.default_rng(seed)
    Ss = (sample_box(knobs, n_sample, rng) - lo) / span
    out = {}
    for o in objectives:
        logy = o in log_objectives
        y = np.array([float(r[o]) for r in rows])
        y = np.log10(y) if logy else y
        kern = ConstantKernel(1.0) * Matern(length_scale=np.full(len(knobs), 0.5), nu=2.5) + WhiteKernel(1e-2)
        gp = GaussianProcessRegressor(kernel=kern, normalize_y=True, n_restarts_optimizer=restarts, random_state=seed)
        gp.fit(X, y)
        p = gp.predict(Ss)
        out[o] = 10 ** p if logy else p
    return out, len(rows)
