"""Cosmic muons through the CRV sectors: which sectors a muon line crosses, where, at which angles, and how the
un-vetoed muons spread over the sectors.

    python -m crvdesign.studies.missed_cosmics.flux crossings LINES.npz OUT.npz      (needs crvfastsim)
    python -m crvdesign.studies.missed_cosmics.flux summary OUT_DIR POP=CROSSINGS.npz[,more.npz] ... [--pmiss POP]

Each muon is a straight line from the fast model's starting plane (above every counter), as in the design scoring.
A line crosses a sector when it crosses at least one of that sector's counter boxes (axis-aligned in Run 2). Per
(muon, sector) the crossing holds the entry point into the first counter crossed, the number of counters crossed,
and the angles:
  zenith, azimuth = atan2(dz, dx) of the direction of travel;
  theta_normal = angle to the sector's normal (the counters' thinnest axis);
  theta_bar, theta_width = inclination along the counters (longest axis) and across them, in the planes with the
  normal.
LINES.npz: origin [n, 3], direction [n, 3], p [n] (MeV/c) and optionally livetime_s, pm (per-muon P(miss)).
The summary writes per population and sector histograms per live second (flux_hists.json) and rates, medians and the
expected un-vetoed muons per sector and per number of sectors crossed (flux_rates.json, from the population given
with --pmiss, whose crossing file carries pm).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

VARS = ("zenith", "azimuth", "theta_normal", "theta_bar", "theta_width", "p")
BINS = {"zenith": np.linspace(0, 90, 31), "azimuth": np.linspace(-180, 180, 37),
        "theta_normal": np.linspace(0, 90, 31), "theta_bar": np.linspace(0, 90, 31),
        "theta_width": np.linspace(0, 90, 31), "p": np.logspace(-1, 3.5, 28)}   # p in GeV/c


def slab(o, d, lo, hi):
    """Entry parameter [n, m] of lines (o, d) [n, 3] into boxes [lo, hi] [m, 3] (clipped at 0); inf where missed.
    A direction component of 0 is handled exactly (inside the slab: unbounded; outside: missed)."""
    o, d = np.asarray(o, np.float64), np.asarray(d, np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        inv = 1.0 / d
        t1 = (lo[None] - o[:, None]) * inv[:, None]
        t2 = (hi[None] - o[:, None]) * inv[:, None]
    par = (d == 0)[:, None, :]
    inside = (o[:, None] >= lo[None]) & (o[:, None] <= hi[None])
    tlo = np.where(par, np.where(inside, -np.inf, np.inf), np.minimum(t1, t2))
    thi = np.where(par, np.where(inside, np.inf, -np.inf), np.maximum(t1, t2))
    tmin, tmax = tlo.max(2), thi.min(2)
    hit = tmax > np.maximum(tmin, 0.0)
    return np.where(hit, np.maximum(tmin, 0.0), np.inf)


def crossings(o, d, lo, hi, sector, names, chunk=4000):
    """Per (muon, sector) crossing: muon, sector, t (path from the start to the entry), ncnt (counters crossed),
    entry [k, 3], and the sector axes. lo, hi [m, 3]: counter boxes; sector [m]: their sector index."""
    o, d = np.asarray(o, np.float64), np.asarray(d, np.float64)
    lo, hi, sector = np.asarray(lo, np.float64), np.asarray(hi, np.float64), np.asarray(sector)
    ns = len(names)
    present = [s for s in range(ns) if np.any(sector == s)]
    slo = np.full((ns, 3), np.inf)
    shi = np.full((ns, 3), -np.inf)
    for s in present:
        slo[s], shi[s] = lo[sector == s].min(0), hi[sector == s].max(0)
    out = {k: [np.zeros(0, int if k in ("muon", "sector", "ncnt") else float)] for k in ("muon", "sector", "t", "ncnt")}
    for a in range(0, len(o), chunk):
        oc, dc = o[a:a + chunk], d[a:a + chunk]
        sb = np.isfinite(slab(oc, dc, slo[present], shi[present]))        # sector bounding boxes first
        for js, s in enumerate(present):
            rows = np.flatnonzero(sb[:, js])
            if len(rows) == 0:
                continue
            m = sector == s
            t = slab(oc[rows], dc[rows], lo[m], hi[m])
            n = np.isfinite(t).sum(1)
            ok = n > 0
            out["muon"].append(a + rows[ok])
            out["sector"].append(np.full(int(ok.sum()), s))
            out["t"].append(t[ok].min(1))
            out["ncnt"].append(n[ok])
    res = {k: np.concatenate(v) for k, v in out.items()}
    order = np.lexsort((res["sector"], res["muon"]))
    res = {k: v[order] for k, v in res.items()}
    res["entry"] = o[res["muon"]] + res["t"][:, None] * d[res["muon"]]
    res["sector_names"] = np.asarray(names)
    halflen = 0.5 * (hi - lo)
    res["normal_axis"], res["bar_axis"], res["width_axis"] = sector_axes(halflen, sector, ns)
    return res


def sector_axes(halflen, sector, ns):
    """Per sector: normal axis (the counters' thinnest), bar axis (longest), width axis; -1 for a sector without
    counters."""
    out = [np.full(ns, -1), np.full(ns, -1), np.full(ns, -1)]
    for s in range(ns):
        if np.any(sector == s):
            h = halflen[sector == s][0]
            n, b = int(np.argmin(h)), int(np.argmax(h))
            out[0][s], out[1][s], out[2][s] = n, b, 3 - n - b
    return tuple(out)


def angles(d, res):
    """Per crossing: zenith, azimuth, theta_normal, theta_bar, theta_width [deg]."""
    dm = np.asarray(d, np.float64)[res["muon"]]
    s = res["sector"]
    i = np.arange(len(s))
    dn = np.abs(dm[i, res["normal_axis"][s]])
    db = np.abs(dm[i, res["bar_axis"][s]])
    dw = np.abs(dm[i, res["width_axis"][s]])
    return dict(zenith=np.degrees(np.arccos(np.clip(-dm[:, 1], -1, 1))), azimuth=np.degrees(np.arctan2(dm[:, 2], dm[:, 0])),
                theta_normal=np.degrees(np.arccos(np.clip(dn, 0, 1))), theta_bar=np.degrees(np.arctan2(db, dn)),
                theta_width=np.degrees(np.arctan2(dw, dn)))


def run2_boxes():
    """(lo, hi, sector, names) of the Run 2 counters (crvfastsim; the Offline counters file)."""
    from crvfastsim import geometry as G
    from crvfastsim.design.module import RUN2_COUNTERS
    g = G.from_offline_config(G.find_counters(RUN2_COUNTERS))
    return g.center - g.halflen, g.center + g.halflen, np.asarray(g.sector), list(g.sector_names)


def histograms(pop):
    """Per sector: counts per bin of every variable (p in GeV/c)."""
    h = {"live_s": pop["live"], "n_muons": pop["n_muons"], "n_hit": pop["n_hit"], "sectors": {}}
    for s, nm in enumerate(pop["names"]):
        m = pop["sector"] == s
        d = {"n": int(m.sum())}
        for v in VARS:
            x = pop["p_cross"][m] / 1e3 if v == "p" else pop[v][m]
            d[v] = np.histogram(x, BINS[v])[0].tolist()
        h["sectors"][nm] = d
    return h


def sector_rates(pops, pm_pop=None):
    """Per sector and population: crossings, crossings per live second, medians of zenith, momentum and angle to the
    normal; with pm_pop (a population carrying per-muon pm): the expected un-vetoed muons per sector (and those that
    cross only that sector), per number of sectors crossed, and with no counter."""
    names = next(iter(pops.values()))["names"]
    rates = {"live_s": {k: v["live"] for k, v in pops.items()}, "n_muons": {k: v["n_muons"] for k, v in pops.items()},
             "n_hit": {k: v["n_hit"] for k, v in pops.items()}, "sectors": {}}
    C = pops.get(pm_pop) if pm_pop else None
    if C is not None:
        pm = C["pm"]
        nsec = np.bincount(C["muon"], minlength=C["n_muons"])
    for s, nm in enumerate(names):
        r = {}
        for k, P in pops.items():
            m = P["sector"] == s
            r[k] = dict(n=int(m.sum()), rate=float(m.sum() / P["live"]) if P["live"] else None,
                        zen50=float(np.median(P["zenith"][m])) if m.any() else None,
                        p50=float(np.median(P["p_cross"][m]) / 1e3) if m.any() else None,
                        tn50=float(np.median(P["theta_normal"][m])) if m.any() else None)
        if C is not None:
            mu = C["muon"][C["sector"] == s]
            r["unvetoed"] = float(np.nansum(pm[mu]))
            r["unvetoed_only_sector"] = float(np.nansum(pm[mu][nsec[mu] == 1]))
        rates["sectors"][nm] = r
    if C is not None:
        rates["unvetoed_total"] = float(np.nansum(pm))
        rates["inefficiency"] = float(np.nanmean(pm))
        rates["no_counter"] = dict(n=int((nsec == 0).sum()), unvetoed=float(np.nansum(pm[nsec == 0])))
        rates["by_nsectors"] = {str(k): dict(n=int((nsec == k).sum()), unvetoed=float(np.nansum(pm[nsec == k])))
                                for k in range(int(nsec.max()) + 1)}
    return rates


def crossings_file(lines, out, boxes=None):
    """Crossings and angles of the lines in LINES.npz, written to OUT.npz (with livetime_s, n_muons, n_hit, pm)."""
    with np.load(lines, allow_pickle=False) as z:
        o, d, p = z["origin"], z["direction"], z["p"]
        live = float(z["livetime_s"]) if "livetime_s" in z.files else 0.0
        pm = z["pm"] if "pm" in z.files else None
    lo, hi, sec, names = boxes or run2_boxes()
    res = crossings(o, d, lo, hi, sec, names)
    extra = dict(pm=pm) if pm is not None else {}
    np.savez(out, **res, **angles(d, res), p_cross=np.asarray(p, np.float64)[res["muon"]], livetime_s=live,
             n_muons=len(p), n_hit=len(np.unique(res["muon"])), **extra)
    return res


def load_population(paths):
    """Concatenate crossing files of one population (muon indices offset per file; live seconds add)."""
    zs = [dict(np.load(p)) for p in paths]
    off = np.cumsum([0] + [int(z["n_muons"]) for z in zs[:-1]])
    out = {k: np.concatenate([z[k] for z in zs]) for k in ("sector",) + VARS[:-1] + ("p_cross", "ncnt")}
    out["muon"] = np.concatenate([z["muon"] + o for z, o in zip(zs, off)])
    out["live"] = float(sum(float(z["livetime_s"]) for z in zs))
    out["n_muons"] = int(sum(int(z["n_muons"]) for z in zs))
    out["n_hit"] = int(sum(int(z["n_hit"]) for z in zs))
    out["names"] = [str(s) for s in zs[0]["sector_names"]]
    if all("pm" in z for z in zs):
        out["pm"] = np.concatenate([np.asarray(z["pm"], np.float64) for z in zs])
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("crossings")
    c.add_argument("lines")
    c.add_argument("out")
    s = sub.add_parser("summary")
    s.add_argument("outdir")
    s.add_argument("pops", nargs="+", help="NAME=file.npz[,file.npz]")
    s.add_argument("--pmiss", help="the population whose crossing files carry per-muon pm")
    a = ap.parse_args(argv)
    if a.cmd == "crossings":
        res = crossings_file(a.lines, a.out)
        print(f"{len(res['muon'])} sector crossings")
        return
    pops = {}
    for spec in a.pops:
        name, _, files = spec.partition("=")
        pops[name] = load_population(files.split(","))
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "flux_hists.json").write_text(json.dumps({"bins": {k: v.tolist() for k, v in BINS.items()},
                                                     "pops": {k: histograms(v) for k, v in pops.items()}}))
    (out / "flux_rates.json").write_text(json.dumps(sector_rates(pops, a.pmiss), indent=1))


if __name__ == "__main__":
    main()
