"""Classes of un-vetoed cosmic muons: why a full simulation (Geant4 + Offline reconstruction) misses a muon that the
fast model scores on the same event, and how the light level of the two compares on vetoed control events.

    python -m crvdesign.studies.missed_cosmics.classify OUT.json EVENTS.json [EVENTS.json ...] [--layers offline]

Each EVENTS.json is one design's event records (produced next to the full simulation, which is not part of this
repository): {"tag", "events", "stock": {finder: misses}, "model_expected", "misses": [event], "controls": [event]}.
An event record holds
- "model": the fast model's crossings on the event's CRV-entry line: [{bar, sector, layer, pe: [per end], chord_mm}];
- "steps" (misses) or "steps_bar" (controls): Geant4 steps per counter [{bar, sp (track key), edep [MeV], ...}];
- "particles": [{key, isprim, pdg, ey (end y), scode, ...}], "entry": [{origin, direction, p [MeV/c]}];
- "pulses": reconstructed pulses [{bar, sipm, pe, time}], "miss": {finder: bool}, "model_pm_event".

Classes (the Geant4 primary muon against the model's line):
  path    the Geant4 muon misses most of the model's counters and crosses fewer than k layers of any sector
          (scattering, another overburden realisation, a muon that stops)
  light   the Geant4 muon crosses >= k layers of one sector, but fewer than k of them have a pulse above the cut
          (Landau fluctuations, light level)
  timing  pulses above the cut in >= k layers of one sector but no cluster (time window, finder)
  other
Layers come from the model's sector map (default) or from the Offline counter index (``--layers offline``: module =
bar // 64, layer = bar % 64 // 16, k = 3).
"""
from __future__ import annotations

import argparse
import json
from collections import defaultdict

import numpy as np

K = {"T": 3, "R": 3, "L": 3, "E": 3, "U": 3, "D": 3, "C": 2}       # stock k of N per sector type (C: 2 of 3)
THR = 8.0          # PE per counter above which a layer counts as lit (the stock per-pulse cut, approximately)
EDEP_MIN = 0.05    # MeV: a counter the Geant4 primary deposits more than this in counts as crossed
WINDOW_NS = 60.0   # pulses of one counter within this of its first pulse are summed
CLASSES = ("path", "light", "timing", "other")


def sector_map(events):
    """(Offline bar -> (sector, layer), sorted bars) from the model rows of all events."""
    seen = {}
    for e in events:
        for m in e["model"]:
            seen[m["bar"]] = (m["sector"], m["layer"])
    return seen, np.array(sorted(seen))


def lookup(seen, bars, b):
    """(sector, layer) of bar b; a bar the model never crossed gets the sector of its neighbours and no layer."""
    if b in seen:
        return seen[b]
    if not len(bars):
        return ("?", None)
    j = np.searchsorted(bars, b)
    lo = seen[int(bars[max(j - 1, 0)])][0]
    hi = seen[int(bars[min(j, len(bars) - 1)])][0]
    return (lo if lo == hi else f"{lo}|{hi}", None)


def offline_layers(b):
    """(module, layer) of an Offline counter index: 4 layers x 16 counters per module."""
    return (f"m{b // 64}", b % 64 // 16)


def g4_bars(e):
    """Per counter: energy of the primary muon and of everything else [MeV]."""
    prim = {p["key"] for p in e.get("particles", []) if p["isprim"] == 1}
    mu, other = defaultdict(float), defaultdict(float)
    for s in e.get("steps", e.get("steps_bar", [])):
        (mu if s["sp"] in prim else other)[s["bar"]] += s["edep"]
    return mu, other


def off_bars(e, window=WINDOW_NS):
    """Per counter: PE summed over its pulses within `window` of its first pulse."""
    out = defaultdict(list)
    for p in e["pulses"]:
        out[p["bar"]].append((p["time"], p["pe"]))
    pe = {}
    for b, v in out.items():
        v.sort()
        t0 = v[0][0]
        pe[b] = sum(q for t, q in v if t - t0 < window)
    return pe


def _layers(bars_values, cut, where):
    lay = defaultdict(set)
    for b, v in bars_values.items():
        if v > cut:
            s, l_ = where(b)
            lay[s].add(l_ if l_ is not None else b)
    return lay


def classify(e, where, k_of=lambda sec: K.get(str(sec)[:1], 3), thr=THR):
    """Class and features of one missed event. `where(bar) -> (sector or module, layer)`."""
    mbars = {m["bar"]: m for m in e["model"]}
    mu, other = g4_bars(e)
    touched = [b for b in mbars if mu.get(b, 0) > EDEP_MIN]
    frac = len(touched) / max(len(mbars), 1)
    lay = _layers(mu, EDEP_MIN, where)
    olay = _layers(off_bars(e), thr - 1e-12, where)
    g4max = max((len(v) for v in lay.values()), default=0)
    offmax = max((len(v) for v in olay.values()), default=0)
    sec = max(lay, key=lambda s: len(lay[s])) if lay else None
    k = k_of(sec) if sec else 3
    prim = [p for p in e.get("particles", []) if p["isprim"] == 1 and abs(p["pdg"]) == 13]
    ent = e["entry"][0] if e.get("entry") else None
    d = np.array(ent["direction"]) if ent else None
    if frac < 0.5 and g4max < k:
        cls = "path"
    elif g4max >= k and offmax < k:
        cls = "light"
    elif offmax >= k:
        cls = "timing"
    else:
        cls = "other"
    return dict(key=e.get("key"), cls=cls, model_pm=e.get("model_pm_event"), model_bars=len(mbars),
                g4_touched_model=len(touched), g4_bars=int(sum(v > EDEP_MIN for v in mu.values())),
                g4_max_layers=g4max, g4_sector=sec, off_max_layers=offmax, g4_other_mev=float(sum(other.values())),
                p_entry_gev=ent["p"] / 1e3 if ent else None,
                zenith=float(np.degrees(np.arccos(np.clip(-d[1], -1, 1)))) if ent else None,
                mu_end_y=prim[0].get("ey") if prim else None, mu_scode=prim[0].get("scode") if prim else None,
                miss=e.get("miss"))


def controls(events, min_chord=15.0):
    """On vetoed control events: per sector type the ratio of the reconstructed PE (pulses summed per counter) to the
    model's PE (both ends) on counters both cross (chord > min_chord mm), and the share of the model's counters the
    Geant4 muon touches."""
    ratio = defaultdict(list)
    share = []
    for e in events:
        mbars = {m["bar"]: m for m in e["model"]}
        mu, _ = g4_bars(e)
        off = off_bars(e)
        if mbars:
            share.append(len([b for b in mbars if mu.get(b, 0) > EDEP_MIN]) / len(mbars))
        for b, m in mbars.items():
            if mu.get(b, 0) > EDEP_MIN and b in off and m["chord_mm"] > min_chord:
                ratio[m["sector"][:1]].append(off[b] / max(sum(m["pe"]), 1e-9))
    pe = {s: dict(n=len(v), median=float(np.median(v)), q16=float(np.percentile(v, 16)),
                  q84=float(np.percentile(v, 84))) for s, v in ratio.items()}
    sh = dict(n=len(share), median=float(np.median(share)) if share else None,
              frac_ge_half=float(np.mean(np.array(share) >= 0.5)) if share else None)
    return pe, sh


def summarize(R, layers="model"):
    """One design's report: classes of the misses and the control comparison."""
    if layers == "offline":
        where, k_of = offline_layers, (lambda sec: 3)
    else:
        seen, bars = sector_map(R["misses"] + R["controls"])
        where, k_of = (lambda b: lookup(seen, bars, b)), (lambda sec: K.get(str(sec)[:1], 3))
    cl = [classify(e, where, k_of) for e in R["misses"]]
    pe, share = controls(R["controls"])
    return dict(events=R.get("events"), stock=R.get("stock"), model_expected=R.get("model_expected"), misses=cl,
                classes={c: sum(m["cls"] == c for m in cl) for c in CLASSES}, control_pe_ratio=pe,
                control_path_share=share)


def proxy_entry(a, b, axis_xy=(-3904.0, 0.0), r=800.0, z=(5400.0, 11800.0), n=2000):
    """Does the segment a -> b [mm] pass through the CE-like proxy cylinder (axis along z at axis_xy, radius r, z
    range)? (entered, closest distance to the axis along the segment). Sampled at n points."""
    a, b = np.asarray(a, np.float64), np.asarray(b, np.float64)
    t = np.linspace(0.0, 1.0, n)[:, None]
    p = a + t * (b - a)
    d = np.hypot(p[:, 0] - axis_xy[0], p[:, 1] - axis_xy[1])
    return bool(((d < r) & (p[:, 2] > z[0]) & (p[:, 2] < z[1])).any()), float(d.min())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("out")
    ap.add_argument("events", nargs="+")
    ap.add_argument("--layers", choices=("model", "offline"), default="model")
    a = ap.parse_args(argv)
    rep = {}
    for path in a.events:
        with open(path) as f:
            R = json.load(f)
        rep[R.get("tag", path)] = s = summarize(R, a.layers)
        print(f"{R.get('tag', path)}: classes {s['classes']}, control PE ratio "
              f"{ {k: round(v['median'], 3) for k, v in s['control_pe_ratio'].items()} }")
    with open(a.out, "w") as f:
        json.dump(rep, f, indent=1)


if __name__ == "__main__":
    main()
