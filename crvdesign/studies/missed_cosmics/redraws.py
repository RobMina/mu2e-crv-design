"""Overburden redraws: how much of the statistical error on an inefficiency comes from the muons themselves and how
much from one realisation of their path through the overburden.

Every muon i is carried through the overburden K times with new seeds (draw k) and scored: X_ik = P(miss) (NaN where
the muon ranged out above the CRV in that draw). Over the muons with >= 2 live draws:
  total   = variance of single draws,
  between = mean_i [(sum_k X_ik)^2 - sum_k X_ik^2] / (n_i (n_i - 1)) - mean^2   (pairs of distinct draws of the same
            muon: unbiased for Var_i E[X | i]),
  within  = total - between.
With N muons and K draws per muon the error on the population mean is sqrt((between + within / K) / N): more draws
of the same muons only remove the within part, and sqrt(between / N) is the floor.
"""
from __future__ import annotations

import numpy as np


def var_parts(X):
    """X [n, K] with NaN: dict(mean, total, between, within, rho = between / total, n_muons)."""
    X = np.asarray(X, np.float64)
    f = np.isfinite(X)
    ni = f.sum(1)
    use = ni >= 2
    if not use.any():
        raise ValueError("no muon with two live draws")
    Xu, nu = np.where(f, X, 0.0)[use], ni[use]
    s1, s2 = Xu.sum(1), (Xu ** 2).sum(1)
    mean = float(s1.sum() / nu.sum())
    total = float(s2.sum() / nu.sum() - mean ** 2)
    between = float(((s1 ** 2 - s2) / (nu * (nu - 1))).mean() - mean ** 2)
    within = total - between
    return dict(mean=mean, total=total, between=between, within=within,
                rho=between / total if total > 0 else float("nan"), n_muons=int(use.sum()))


def sigma(parts, K, n=None):
    """Error on the population mean with K draws per muon (n muons; default the muons of `parts`)."""
    n = parts["n_muons"] if n is None else n
    return float(np.sqrt(max(parts["between"] + parts["within"] / K, 0.0) / n))


def draws_needed(parts, target, n=None):
    """The smallest K with sigma(K) <= target, or None when the floor sqrt(between / n) is above it."""
    n = parts["n_muons"] if n is None else n
    room = target ** 2 * n - parts["between"]
    if room <= 0:
        return None
    return max(1, int(np.ceil(parts["within"] / room)))
