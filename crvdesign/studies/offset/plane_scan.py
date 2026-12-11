"""The gap-free plane scan: the paired scan tool (:mod:`crvdesign.scan`) on the top sectors laid out as one gap-free
plane per layer (:func:`.plane.plane_layers`).

    python -m crvdesign.studies.offset.plane_scan STATS_JSON <scan arguments>

Only the scored build changes (the one the placed scoring builds with the sector yields): its top-sector counters are
replaced, layer by layer, by the plane's; every other sector, the absorbers and the gap-census build (no yields) stay
as placed. STATS_JSON gets {"builds": [the stats of plane_layers]}; the scan must make exactly one scored build per
point (a placed scan), so a points file of several designs is run one point per job. Measured cost: see the study
README.
"""
from __future__ import annotations

import json
import sys
from contextlib import contextmanager

from .plane import plane_from_counters


@contextmanager
def plane_builds(stats):
    """Within the block, layout.build returns the plane of every scored build and appends its stats to `stats`."""
    from crvfastsim.design import layout as L
    build0 = L.build

    def build(design, text, sector_yields=None, *a, **k):
        dg = build0(design, text, sector_yields, *a, **k)
        if sector_yields is None:
            return dg
        dg, st = plane_from_counters(dg, text)
        stats.append(st)
        return dg

    L.build = build
    try:
        yield
    finally:
        L.build = build0


def main(argv=None):
    from crvdesign import scan as S
    argv = sys.argv[1:] if argv is None else list(argv)
    if len(argv) < 2 or argv[0].startswith("-"):
        raise SystemExit(__doc__)
    out, scan_argv = argv[0], argv[1:]
    stats = []
    with plane_builds(stats):
        rc = S.main(scan_argv)
    with open(out, "w") as f:
        json.dump(dict(builds=stats), f, indent=1)
    if len(stats) != 1:
        raise SystemExit(f"plane scan: {len(stats)} scored builds, expected 1")
    return rc


if __name__ == "__main__":
    sys.exit(main())
