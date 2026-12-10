"""crvdesign.plotting.pareto: the non-dominated set and the density plot."""
from __future__ import annotations

import numpy as np
import pytest

from crvdesign.plotting.pareto import _demo, _edges, pareto_density, pareto_front


def _brute_front(x, y):
    """Reference: points no other point dominates (<= in both, < in one), with the first of exact duplicates kept."""
    keep = []
    for i in range(len(x)):
        dominated = False
        for j in range(len(x)):
            if j == i:
                continue
            le = x[j] <= x[i] and y[j] <= y[i]
            lt = x[j] < x[i] or y[j] < y[i]
            same_earlier = x[j] == x[i] and y[j] == y[i] and j < i
            if (le and lt) or same_earlier:
                dominated = True
                break
        if not dominated:
            keep.append(i)
    return sorted(keep, key=lambda i: (x[i], y[i], i))


def test_front_small_example(fdtype):
    x = np.array([3.0, 1.0, 2.0, 4.0, 2.5], fdtype)
    y = np.array([1.0, 5.0, 2.0, 0.5, 3.0], fdtype)
    assert pareto_front(x, y).tolist() == [1, 2, 0, 3]


def test_front_matches_brute_force(fdtype):
    rng = np.random.default_rng(7)
    for _ in range(20):
        x = rng.integers(0, 15, 40).astype(fdtype)    # integers: ties in x and in y
        y = rng.integers(0, 15, 40).astype(fdtype)
        assert pareto_front(x, y).tolist() == _brute_front(x.tolist(), y.tolist())


@pytest.mark.parametrize("minimize", [(True, False), (False, True), (False, False)])
def test_front_maximize_is_mirror(minimize, fdtype):
    rng = np.random.default_rng(3)
    x, y = rng.normal(size=(2, 200)).astype(fdtype)
    sx, sy = (1 if minimize[0] else -1), (1 if minimize[1] else -1)
    a = pareto_front(x, y, minimize)
    b = pareto_front(sx * x, sy * y)
    assert sorted(a.tolist()) == sorted(b.tolist())


def test_front_ties_and_nan():
    x = np.array([1.0, 1.0, 2.0, np.nan, 3.0])
    y = np.array([2.0, 1.0, 0.5, 0.1, np.nan])
    # x tie: (1, 1) dominates (1, 2); NaN in either coordinate is never on the front
    assert pareto_front(x, y).tolist() == [1, 2]
    assert pareto_front([1.0, 1.0], [1.0, 1.0]).tolist() == [0]
    assert pareto_front([], []).tolist() == []
    with pytest.raises(ValueError):
        pareto_front([1.0, 2.0], [1.0])


def test_edges_log_and_degenerate():
    e = _edges(np.array([1e-4, 1e-3, 1e-2, -1.0, np.nan]), 10, log=True)
    assert e.size == 11 and np.all(np.diff(e) > 0) and e[0] > 0
    e = _edges(np.full(5, 3.0), 4, log=False)
    assert np.all(np.diff(e) > 0) and e[0] < 3.0 < e[-1]


def test_pareto_density_writes_png(tmp_path, fdtype):
    rng = np.random.default_rng(1)
    xp = (10 ** rng.uniform(-4, -2, 5000)).astype(fdtype)
    yp = rng.uniform(0.0, 0.2, 5000).astype(fdtype)
    out = pareto_density(tmp_path / "sub" / "p.png", (xp, yp), (xp[:30], yp[:30]), xlog=True,
                         stars={"nominal": (1e-3, 0.1), "custom": (2e-3, 0.05)}, labels={"custom": "Another"},
                         budget=("y", 0.1, "budget", 0.5), bins=50, dpi=50)
    assert out.exists() and out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
    # no predicted density, a vertical budget line, no front
    out2 = pareto_density(tmp_path / "q.png", ([], []), ([1.0, 2.0], [2.0, 1.0]), budget=("x", 1.5, "cap"),
                          front=False, dpi=50)
    assert out2.exists()
    with pytest.raises(ValueError):
        pareto_density(tmp_path / "r.png", ([], []), ([1.0], [1.0]), budget=("z", 1.0, "bad"), dpi=50)


def test_demo(tmp_path):
    assert _demo(tmp_path / "demo.png").exists()
