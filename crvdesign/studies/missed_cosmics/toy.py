"""Geometric toy of the offset peaks: which straight lines see a light-free (dark) line in >= 2 of the 4 layers of a
top-sector module.

Counters of one module (Run 2 counters file: width 51.34, thickness 19.80, gapSmall 0, gapLarge 0.2,
gapBetweenModules 3.66, gapBetweenLayers 9.525 mm) carry a light-free reflective coating (0.26 mm per side, as in the
optical tables); layer L is shifted by -L x offset along z. A layer is dark for a line when the line stays inside one
dead interval (coating + gap + coating) over the whole scintillator thickness, or, with ``lit_min`` > 0, when its path
through light-giving scintillator is shorter than lit_min. A 3-of-4 sector misses the line when >= 2 layers are dark.
Everything is periodic in z with the module pitch; :func:`curve` weights the miss fraction with the sample's projected
slopes dz/dy.

    python -m crvdesign.studies.missed_cosmics.toy OUT.json --slopes SLOPES.json [--lit-min 2.5] [--step 0.25]

SLOPES.json: a histogram of the sample's projected slopes, {"edges": [...], "counts": [...]} and optionally "scale"
(multiplies the counts, e.g. the share of muons that cross a top sector over the sample size; default 1 / sum).

The peaks sit where k x offset equals the distance between dark lines of layers k apart (one counter: 51.34 mm inside
a di-counter, 51.54 mm across a di-counter gap; 55.0 mm across a module joint): :func:`alignment_offsets`.
"""
from __future__ import annotations

import argparse
import json

import numpy as np

W, T, GAP_L = 51.34, 19.80, 9.525
GAP_SMALL, GAP_LARGE, GAP_MODULE = 0.0, 0.2, 3.66
PY = T + GAP_L                 # layer pitch in y
COAT = 0.26
N_COUNTERS = 16


def module(plane=False):
    """(counter centres along z in one module, period). plane: the module joint replaced by a di-counter gap."""
    c = [0.0]
    for k in range(1, N_COUNTERS):
        c.append(c[-1] + W + (GAP_LARGE if k % 2 == 0 else GAP_SMALL))
    period = c[-1] + W + (GAP_LARGE if plane else GAP_MODULE)
    return np.array(c), period


def dead(plane=False):
    """Dead intervals (lo, hi, kind) of one module period; kind 0 inside a di-counter, 1 di-counter gap, 2 joint."""
    c, P = module(plane)
    nxt = np.append(c[1:], c[0] + P)
    out = []
    for k, (a, b) in enumerate(zip(c, nxt)):
        kind = 2 if (k == N_COUNTERS - 1 and not plane) else (0 if k % 2 == 0 else 1)
        out.append((a + W / 2 - COAT, b - W / 2 + COAT, kind))
    return out, P


def cover2(ints, P, n_layers=4):
    """Measure of [0, P) covered by intervals of >= 2 different layers. ints: list of (lo, hi, layer)."""
    ev = []
    for lo, hi, L in ints:
        if hi <= lo:
            continue
        lo0 = lo % P
        segs = [(lo0, lo0 + hi - lo)]
        if segs[0][1] > P:
            segs = [(lo0, P), (0.0, segs[0][1] - P)]
        for a, b in segs:
            ev += [(a, 1, L), (b, -1, L)]
    ev.sort(key=lambda e: (e[0], e[1]))
    cnt = [0] * n_layers
    tot, last = 0.0, 0.0
    for x, d, L in ev:
        if sum(1 for n in cnt if n > 0) >= 2:
            tot += x - last
        cnt[L] += d
        last = x
    return tot


def p_miss(o, s, plane=False, lit_min=0.0):
    """Fraction of z positions over one module period where a line of projected slope s = dz/dy is dark in >= 2
    layers at offset o [mm]."""
    D, P = dead(plane)
    m = abs(s) * T / 2
    e = abs(s) * lit_min            # z extent of the allowed light-giving part
    ints = []
    for L in range(4):
        for lo, hi, _ in D:
            if hi - lo < 2 * m - e:
                continue
            # line z at layer centre y_L: z0 + s*y_L; dark if [zc - m, zc + m] lies in (lo, hi) up to e
            ints.append((lo - L * o + m - e - s * L * PY, hi - L * o - m + e - s * L * PY, L))
    return cover2(ints, P) / P


def curve(offsets, slopes, weights, plane=False, lit_min=0.0):
    """Slope-weighted miss fraction per offset (weights need not be normalised; zero weights are skipped)."""
    w = np.asarray(weights, np.float64)
    return np.array([sum(wi * p_miss(o, s, plane, lit_min) for s, wi in zip(slopes, w) if wi > 0) for o in offsets])


def alignment_offsets(max_offset=60.0, layer_gaps=(1, 2, 3), pitches=None):
    """Offsets where vertical dark lines of two layers k apart line up: n x pitch / k for the dark-line pitches
    (counter inside a di-counter, across a di-counter gap, across a module joint). Returns sorted (offset, k, n, kind)."""
    pitches = pitches or {"counter": W + GAP_SMALL, "di-counter gap": W + GAP_LARGE, "module joint": W + GAP_MODULE}
    out = []
    for kind, p in pitches.items():
        for k in layer_gaps:
            n = 1
            while n * p / k <= max_offset + 1e-9:
                out.append((n * p / k, k, n, kind))
                n += 1
    return sorted(out)


def slope_weights(hist):
    """(bin centres, weights) of a slope histogram {"edges", "counts", optional "scale"}."""
    e = np.asarray(hist["edges"], np.float64)
    c = np.asarray(hist["counts"], np.float64)
    return 0.5 * (e[1:] + e[:-1]), c * hist.get("scale", 1.0 / c.sum())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("out")
    ap.add_argument("--slopes", required=True)
    ap.add_argument("--lit-min", type=float, default=2.5, help="mm of light-giving path below which a layer is dark")
    ap.add_argument("--max-offset", type=float, default=60.0)
    ap.add_argument("--step", type=float, default=0.25)
    a = ap.parse_args(argv)
    with open(a.slopes) as f:
        mid, w = slope_weights(json.load(f))
    offs = np.round(np.arange(0.0, a.max_offset + a.step / 2, a.step), 6)
    out = dict(offsets=offs.tolist(), lit_min=a.lit_min,
               placed=curve(offs, mid, w, lit_min=a.lit_min).tolist(),
               plane=curve(offs, mid, w, plane=True, lit_min=a.lit_min).tolist(),
               placed_strict=curve(offs, mid, w).tolist(),
               alignments=[dict(offset=o, layers_apart=k, pitches=n, kind=kind)
                           for o, k, n, kind in alignment_offsets(a.max_offset)])
    with open(a.out, "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
