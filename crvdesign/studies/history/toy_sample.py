"""Toy cosmic-muon sample on the Run 2 top sector, the stand-in for the generators of the earlier studies.

    python -m crvdesign.studies.history.toy_sample OUT.npz --n 1000000 --cos-power 2 --p 3000 \
        [--z 5600 15600] [--x-half 3000] [--seed 1] [--dtype float64]

Muons start on a horizontal plane above the CRV going down, with zenith density proportional to
cos^n(zenith) sin(zenith) (n = 2: the cos^2 law; --flux-weight adds one more cos, the flux through a horizontal
plane), uniform azimuth, a uniform start position over the rectangle (z along the counters' width axis of the top
sectors, x along their length) and a fixed momentum [MeV/c]. The default start plane is the fast model's own
starting plane of the Run 2 CRV (needs crvfastsim); --y0 sets it explicitly.

Writes origin [n, 3], direction [n, 3], p [n] (the scan tool's --muons format) and the generation settings (meta).
"""
from __future__ import annotations

import argparse
import json

import numpy as np


def toy_muons(n, *, cos_power=2.0, flux_weight=False, max_zenith=90.0, p=3000.0, z=(5600.0, 15600.0), x0=-3904.0,
              x_half=3000.0, y0=3252.0, rng=None, dtype=np.float64):
    """dict(origin [n, 3], direction [n, 3] unit, downward, p [n]) in `dtype`."""
    rng = np.random.default_rng(rng)
    pw = cos_power + (1.0 if flux_weight else 0.0)
    # density cos^pw(t) sin(t) on [0, tmax]: u = cos(t) has density u^pw on [cos tmax, 1]
    cmin = max(np.cos(np.radians(max_zenith)), 0.0)
    r = rng.random(n)
    u = (cmin ** (pw + 1) + r * (1.0 - cmin ** (pw + 1))) ** (1.0 / (pw + 1))
    s = np.sqrt(np.clip(1.0 - u * u, 0.0, None))
    phi = rng.uniform(0.0, 2 * np.pi, n)
    d = np.stack([s * np.cos(phi), -u, s * np.sin(phi)], axis=1)
    o = np.stack([rng.uniform(x0 - x_half, x0 + x_half, n), np.full(n, float(y0)), rng.uniform(z[0], z[1], n)],
                 axis=1)
    dt = np.dtype(dtype)
    return dict(origin=o.astype(dt), direction=d.astype(dt), p=np.full(n, p, dt))


def default_start_plane():
    """The fast model's starting plane [mm] above the Run 2 CRV (crvfastsim)."""
    from crvfastsim import geometry as G
    from crvfastsim import transport as TR
    from crvfastsim.design import module as M
    return float(TR.msc_plane(G.from_offline_config(G.find_counters(M.RUN2_COUNTERS))))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("out")
    ap.add_argument("--n", type=int, default=1_000_000)
    ap.add_argument("--cos-power", type=float, default=2.0)
    ap.add_argument("--flux-weight", action="store_true", help="extra cos(zenith): flux through a horizontal plane")
    ap.add_argument("--max-zenith", type=float, default=90.0, help="deg")
    ap.add_argument("--p", type=float, default=3000.0, help="MeV/c")
    ap.add_argument("--z", type=float, nargs=2, default=(5600.0, 15600.0))
    ap.add_argument("--x-half", type=float, default=3000.0)
    ap.add_argument("--x0", type=float, default=-3904.0)
    ap.add_argument("--y0", type=float, default=None, help="start plane [mm]; default: the fast model's start plane")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--dtype", choices=("float32", "float64"), default="float64")
    a = ap.parse_args(argv)
    if a.y0 is None:
        a.y0 = default_start_plane()
    mu = toy_muons(a.n, cos_power=a.cos_power, flux_weight=a.flux_weight, max_zenith=a.max_zenith, p=a.p, z=a.z,
                   x0=a.x0, x_half=a.x_half, y0=a.y0, rng=a.seed, dtype=a.dtype)
    meta = dict(vars(a), kind="toy cos^n top sector")
    np.savez(a.out, **mu, meta=json.dumps(meta))
    print(json.dumps(meta))


if __name__ == "__main__":
    main()
