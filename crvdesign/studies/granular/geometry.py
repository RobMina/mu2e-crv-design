"""Cross-section geometry of the replacement module families, in the envelope of a Run 2 module.

A replacement keeps the stock module's length, counter span (16 x 51.34 + 7 x 0.2 = 822.84 mm), stack height
(4 x 19.80 + 3 x 9.525 = 107.775 mm), position and mounting; only the segmentation changes:
- rect: n rectangular counters per layer, gaps as in Run 2 (0 inside a di-counter, 0.2 mm between di-counters),
  width chosen to fill the span;
- triangle: interlocked prisms of base w (apex up and down alternate every w / 2);
- uniform stack: n layers of equal thickness (default: the stock scintillator depth shared out), aluminium between
  them filling the stack height;
- split stack: each stock layer split in n / 4 thinner layers, the aluminium only between the groups.
Every layer keeps the footprint of the stock layer it replaces: layer j is shifted by j x 42 x 3 / (n - 1) mm (uniform)
or by the offset of its stock layer (split).

These are the rules of the module-swap model of mu2e-fastsim (``crvfastsim.design.swap``, PR #369), written out
here in plain Python for the figures; nothing here needs crvfastsim.
"""
from __future__ import annotations

import math

STOCK = dict(n_layers=4, thickness=19.80, width=51.34, counters=16, absorber=9.525, offset=42.0, g_large=0.2,
             g_small=0.0)
SPAN = 16 * 51.34 + 7 * 0.2                         # counters of one layer [mm]
STACK = 4 * 19.80 + 3 * 9.525                       # counters + aluminium [mm]

# Representatives drawn in the cross-section figure:
# key: (label, profile, n_layers, stack, counters per layer or prism base [mm], thickness [mm] or None)
FAMILIES = {
    "run2": ("Run 2 module\n4 x 19.8 mm", "rect", 4, "uniform", 16, None),
    "rect32": ("(a) narrower\n4 x 19.8 mm", "rect", 4, "uniform", 32, None),
    "split8": ("(c) split layers\n8 x 9.9 mm in pairs", "rect", 8, "split", 16, None),
    "rect6": ("(c) more layers\n6 x 13.2 mm", "rect", 6, "uniform", 16, None),
    "tri20": ("(b) prisms 20 x 40 mm\n4 layers", "triangle", 4, "uniform", 40.0, 20.0),
    "tri30": ("(b) prisms 30 x 42.4 mm\n3 layers", "triangle", 3, "uniform", 42.38, 30.0),
}


def counter_offsets(n, w, profile="rect", g_small=STOCK["g_small"], g_large=STOCK["g_large"]):
    """(low edges of the n counters of one layer, layer span). Rectangles pair into di-counters (g_small inside,
    g_large between); prisms step by w / 2."""
    if profile == "triangle":
        return [i * w / 2 for i in range(n)], (n + 1) * w / 2
    cg = [(i // 2) * (w + g_large) + ((i + 1) // 2) * (w + g_small) for i in range(n)]
    return cg, n * w + (n // 2 - 1) * g_large + (n // 2) * g_small


def layer_shifts(n_layers, stack="uniform"):
    """Shift of each layer along the counter-width direction [mm], so that it covers its stock layer's footprint."""
    s = STOCK
    if stack == "split":
        m = n_layers // s["n_layers"]
        return [(j // m) * s["offset"] for j in range(n_layers)]
    return [j * s["offset"] * (s["n_layers"] - 1) / max(n_layers - 1, 1) for j in range(n_layers)]


def module_geometry(profile, n_layers, stack, counters_or_base, thickness=None):
    """Layers and absorbers of one replacement module.

    Returns dict(t, w, n, off, height, layers=[(y0, t, [(x0, w, orient)])], absorbers=[(y0, a, x0, span)]); orient
    0 for a rectangle, +1 / -1 for a prism with its apex up / down."""
    s = STOCK
    if stack == "split":
        if n_layers % s["n_layers"]:
            raise ValueError("a split stack needs a multiple of 4 layers")
        m = n_layers // s["n_layers"]
        t = thickness or s["thickness"] / m
        gaps = [(s["absorber"], True) if (j + 1) % m == 0 else (0.0, False) for j in range(n_layers - 1)]
    elif stack == "uniform":
        t = thickness or s["n_layers"] * s["thickness"] / n_layers
        a = (STACK - n_layers * t) / (n_layers - 1) if n_layers > 1 else 0.0
        if a < 0:
            raise ValueError("layers thicker than the stack")
        gaps = [(a, True)] * (n_layers - 1)
    else:
        raise ValueError(f"unknown stack {stack!r}")
    if profile == "triangle":
        w = float(counters_or_base)
        n = int(math.floor(2 * SPAN / w - 1 + 1e-9))
        cg, span = counter_offsets(n, w, profile)
        pad = (SPAN - span) / 2
        cg = [c + pad for c in cg]
    elif profile == "rect":
        n = int(counters_or_base)
        gsum = counter_offsets(n, 1.0, "rect")[1] - n
        w = (SPAN - gsum) / n
        cg, span = counter_offsets(n, w, "rect")
    else:
        raise ValueError(f"unknown profile {profile!r}")
    shifts = layer_shifts(n_layers, stack)
    layers, absorbers, y = [], [], 0.0
    for j in range(n_layers):
        shift = -shifts[j]        # the stock offset runs towards -x in the module frame
        o = [(1 if i % 2 == 0 else -1) for i in range(n)] if profile == "triangle" else [0] * n
        layers.append((y, t, [(shift + c, w, oo) for c, oo in zip(cg, o)]))
        if j < n_layers - 1:
            a, is_abs = gaps[j]
            if is_abs and a > 0:
                absorbers.append((y + t, a, shift + cg[0], span))
            y += t + a
    return dict(t=t, w=w, n=n, off=shifts[-1] / max(n_layers - 1, 1), layers=layers, absorbers=absorbers,
                height=y + t)


def family_geometry(key):
    """module_geometry of one of the FAMILIES representatives."""
    _, prof, nl, stk, cw, t = FAMILIES[key]
    return module_geometry(prof, nl, stk, cw, t)
