"""Per-layer offset patterns: the shift of each layer along the offset direction, in families with one scale.

A pattern is the shift (mm) of layers 0..3 from layer 0, ``Design.layer_shifts`` in the simulation (mu2e-fastsim PR
#376; a uniform offset o is (0, o, 2o, 3o)). Families draw one pattern at a scale (mm):

    U   uniform              (0, o, 2o, 3o)        Run 2: o = 42
    C   chevron              (0, 2a, 3a, a)
    SV  skewed V             (0, -2a, -3a, -a)
    Z   interleaved zigzag   (0, 2a, a, 3a)
    ZZ  zigzag               (0, o, 0, o)
    V   V                    (0, o, o, 0)
    IV  inverted V           (0, -o, -o, 0)

Analytic properties (straight tracks, the Run 2 counter dimensions):
- :func:`pair_angles`: per layer pair, the track angle at which both layers' module joints line up;
- :func:`edge_separation`: the smallest distance between counter edges of two layers at normal incidence;
- :func:`span`: the module footprint added across the counters.
"""
from __future__ import annotations

import math
from dataclasses import dataclass


@dataclass(frozen=True)
class Counters:
    """Counter and module dimensions [mm] (defaults: the Run 2 counters file, crs.* keys)."""
    width: float = 51.34            # crs.scintillatorBarWidth
    thickness: float = 19.80        # crs.scintillatorBarThickness
    gap_large: float = 0.2          # crs.gapLarge (between di-counters)
    gap_small: float = 0.0          # crs.gapSmall (inside a di-counter)
    gap_modules: float = 3.66       # crs.gapBetweenModules
    gap_layers: float = 9.525       # crs.gapBetweenLayers (absorber)
    counters: int = 16              # counters per module layer
    n_layers: int = 4

    @property
    def layer_pitch(self):
        return self.thickness + self.gap_layers

    @property
    def module_span(self):
        """One layer of one module across the counters."""
        n = self.counters
        return n * self.width + (n // 2 - 1) * self.gap_large + (n // 2) * self.gap_small

    @property
    def joint_pitch(self):
        """A counter plus the module gap: the step of a track that crosses a module joint between layers."""
        return self.width + self.gap_modules


RUN2 = Counters()

FAMILIES = {   # key: (label, shifts(scale), scale(shifts of layers 1..3))
    "U": ("uniform (0, o, 2o, 3o)", lambda x: (0.0, x, 2 * x, 3 * x), lambda s: s[0]),
    "C": ("chevron (0, 2a, 3a, a)", lambda x: (0.0, 2 * x, 3 * x, x), lambda s: s[2]),
    "SV": ("skewed V (0, -2a, -3a, -a)", lambda x: (0.0, -2 * x, -3 * x, -x), lambda s: -s[2]),
    "Z": ("zigzag (0, 2a, a, 3a)", lambda x: (0.0, 2 * x, x, 3 * x), lambda s: s[1]),
    "ZZ": ("zigzag (0, o, 0, o)", lambda x: (0.0, x, 0.0, x), lambda s: s[0]),
    "V": ("V (0, o, o, 0)", lambda x: (0.0, x, x, 0.0), lambda s: s[0]),
    "IV": ("inverted V (0, -o, -o, 0)", lambda x: (0.0, -x, -x, 0.0), lambda s: -s[0]),
}


def shifts(family, scale):
    """The layer shifts (layers 0..3) of a family at a scale [mm]."""
    return tuple(float(v) for v in FAMILIES[family][1](float(scale)))


def scale_of(family, layer_shifts):
    """The scale of a pattern in a family, from its shifts (layer 0 first, which is 0)."""
    s = [float(v) for v in layer_shifts]
    return float(FAMILIES[family][2](s[1:]))


def family_of(label):
    """'U9' -> 'U', 'SV12.84' -> 'SV', 'run2' -> 'U' (the uniform family at 42 mm); None if not a family label."""
    if label == "run2":
        return "U"
    for k in sorted(FAMILIES, key=len, reverse=True):
        rest = label[len(k):]
        if label.startswith(k) and rest.replace(".", "", 1).isdigit():
            return k
    return None


def pair_angles(layer_shifts, pitch=RUN2.layer_pitch):
    """Per layer pair (i < j): ((i, j), angle) with the angle from the module normal [deg, + along the offset
    direction] at which a straight track crosses the module joint of both layers: atan((s_j - s_i) / ((j - i) pitch))."""
    s = list(layer_shifts)
    return [((i, j), math.degrees(math.atan2(s[j] - s[i], (j - i) * pitch)))
            for i in range(len(s)) for j in range(i + 1, len(s))]


def edge_separation(layer_shifts, width=RUN2.width):
    """The smallest distance between counter edges of two layers at normal incidence [mm]: over layer pairs, the shift
    difference folded into [0, width / 2] (counter edges repeat every counter width)."""
    s = list(layer_shifts)
    best = width / 2
    for i in range(len(s)):
        for j in range(i + 1, len(s)):
            d = (s[j] - s[i]) % width
            best = min(best, d, width - d)
    return best


def span(layer_shifts):
    """The module footprint added across the counters: max - min of the shifts [mm] (Run 2: 126)."""
    return max(layer_shifts) - min(layer_shifts)


def near_normal_alignments(layer_shifts, max_deg=15.0, pitch=RUN2.layer_pitch):
    """The layer pairs whose module joints line up for tracks within max_deg of the normal (the common angles)."""
    return [(ij, a) for ij, a in pair_angles(layer_shifts, pitch) if abs(a) < max_deg]
