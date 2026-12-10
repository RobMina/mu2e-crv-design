"""Small statistics shared by the studies: means of per-muon miss probabilities and paired differences.

Per-muon arrays may be float32 or float64; every reduction runs in float64. NaN marks a muon that does not count
(e.g. stopped before the CRV) and is left out.
"""
from __future__ import annotations

import numpy as np

SECTOR_GROUPS = ("T", "R", "L", "E", "U", "D", "C")


def mean_err(q):
    """(mean, standard error, n) over the finite entries of q; NaN mean below 1 entry, NaN error below 2."""
    q = np.asarray(q)
    q = q[np.isfinite(q)].astype(np.float64)
    n = len(q)
    mean = float(q.mean()) if n else float("nan")
    err = float(q.std(ddof=1) / np.sqrt(n)) if n > 1 else float("nan")
    return mean, err, n


def paired(a, b):
    """(mean of a - b, its standard error, n) over the entries finite in both: the paired difference of two designs
    scored on the same muons."""
    a, b = np.asarray(a), np.asarray(b)
    if a.shape != b.shape:
        raise ValueError(f"paired arrays differ in shape: {a.shape} vs {b.shape}")
    m = np.isfinite(a) & np.isfinite(b)
    return mean_err(a[m].astype(np.float64) - b[m].astype(np.float64))


def sector_groups(by_sector, groups=SECTOR_GROUPS):
    """Per-sector values summed by the sector name's first letter (T1..T5 and fillers -> T, ...)."""
    return {g: float(sum(v for k, v in by_sector.items() if k[:1] == g)) for g in groups}
