"""Tests of the missed-cosmics study: offset-peak toy, classes of un-vetoed muons, sector crossings, redraw variance."""
from __future__ import annotations

import json

import numpy as np
import pytest

from crvdesign.studies.missed_cosmics import classify as C
from crvdesign.studies.missed_cosmics import flux as F
from crvdesign.studies.missed_cosmics import redraws as R
from crvdesign.studies.missed_cosmics import toy as T


# ---------------------------------------------------------------------------------------------------------- toy

def test_module_and_dead_intervals():
    c, P = T.module()
    assert len(c) == T.N_COUNTERS
    assert P == pytest.approx(16 * T.W + 7 * T.GAP_LARGE + T.GAP_MODULE)
    assert T.module(plane=True)[1] == pytest.approx(16 * T.W + 8 * T.GAP_LARGE)
    D, _ = T.dead()
    widths = {k: sorted({round(hi - lo, 9) for lo, hi, kk in D if kk == k}) for k in (0, 1, 2)}
    assert widths[0] == [pytest.approx(2 * T.COAT)]
    assert widths[1] == [pytest.approx(T.GAP_LARGE + 2 * T.COAT)]
    assert widths[2] == [pytest.approx(T.GAP_MODULE + 2 * T.COAT)]
    assert [sum(k == kk for *_, kk in D) for k in (0, 1, 2)] == [8, 7, 1]
    assert [sum(k == kk for *_, kk in T.dead(plane=True)[0]) for k in (0, 1, 2)] == [8, 8, 0]


def test_cover2():
    assert T.cover2([(0, 2, 0), (1, 3, 1)], 10) == pytest.approx(1.0)
    assert T.cover2([(0, 2, 0), (1, 3, 0)], 10) == pytest.approx(0.0)          # same layer twice
    assert T.cover2([(9, 11, 0), (0, 0.5, 1)], 10) == pytest.approx(0.5)       # wraps around the period
    assert T.cover2([(0, 2, 0), (1, 3, 1), (1.5, 4, 2)], 10) == pytest.approx(2.0)   # [1, 3]
    assert T.cover2([(3, 3, 0), (3, 3, 1)], 10) == 0.0


def test_p_miss_vertical():
    D, P = T.dead()
    # offset 0, vertical lines: every layer has the same dead lines, so >= 2 layers are dark on all of them
    assert T.p_miss(0.0, 0.0) == pytest.approx(sum(hi - lo for lo, hi, _ in D) / P)
    # no dead-line distance near 10, 20 or 30 mm: no line is dark in two layers
    assert T.p_miss(10.0, 0.0) == 0.0
    assert T.p_miss(T.W + T.GAP_SMALL, 0.0) > 0.0


def test_p_miss_lit_min_and_slope():
    s = 0.3
    o = -s * T.PY            # the layer offset cancels the slope: the four layers' dead lines line up along the line
    # an inclined line crosses more than any dead interval in z ...
    assert T.p_miss(o, s) == 0.0
    # ... but with too little light-giving path it still counts as dark (only at the module joint here)
    D, P = T.dead()
    joint = [hi - lo for lo, hi, k in D if k == 2][0]
    assert T.p_miss(o, s, lit_min=10.0) == pytest.approx((joint - 2 * s * T.T / 2 + 2 * s * 10.0) / P)
    assert T.p_miss(o, s, lit_min=5.0) == 0.0


def test_curve():
    offs = [0.0, 10.0, 51.34]
    c = T.curve(offs, [0.0, 0.3], [1.0, 0.0])
    assert c == pytest.approx([T.p_miss(o, 0.0) for o in offs])
    c2 = T.curve(offs, [0.0, 0.0], [0.5, 1.5])
    assert c2 == pytest.approx(2 * c)


def test_alignment_offsets():
    al = T.alignment_offsets(60.0)
    assert len(al) == 18
    assert [a[0] for a in al] == sorted(a[0] for a in al)
    assert all(a[0] <= 60.0 + 1e-9 for a in al)
    assert any(abs(o - T.W / 2) < 1e-9 and (k, n, kind) == (2, 1, "counter") for o, k, n, kind in al)
    kinds = {kind for *_, kind in al}
    assert kinds == {"counter", "di-counter gap", "module joint"}
    custom = T.alignment_offsets(10.0, layer_gaps=(1,), pitches={"x": 4.0})
    assert custom == [(4.0, 1, 1, "x"), (8.0, 1, 2, "x")]


def test_slope_weights_and_cli(tmp_path):
    hist = {"edges": [-0.1, 0.0, 0.1], "counts": [1, 3]}
    mid, w = T.slope_weights(hist)
    assert mid == pytest.approx([-0.05, 0.05]) and w == pytest.approx([0.25, 0.75])
    assert T.slope_weights(dict(hist, scale=0.5))[1] == pytest.approx([0.5, 1.5])
    (tmp_path / "s.json").write_text(json.dumps(hist))
    T.main([str(tmp_path / "o.json"), "--slopes", str(tmp_path / "s.json"), "--max-offset", "10", "--step", "5"])
    out = json.loads((tmp_path / "o.json").read_text())
    assert out["offsets"] == [0.0, 5.0, 10.0]
    assert out["placed"] == pytest.approx(T.curve([0, 5, 10], mid, w, lit_min=2.5).tolist())
    assert len(out["plane"]) == 3 and len(out["placed_strict"]) == 3
    assert out["alignments"] == []


def test_peak_at_alignment():
    # a counter-pitch alignment two layers apart is a peak against a nearby offset
    o = (T.W + T.GAP_SMALL) / 2
    assert T.p_miss(o, 0.0) > T.p_miss(o + 4.0, 0.0)


# ----------------------------------------------------------------------------------------------------- classify

BARS = (0, 16, 32, 48)      # one counter in each of the 4 layers of module 0 (Offline index: 64 per module)


def _event(prim_bars=(), pulses=(), key="e"):
    return {"key": key,
            "model": [{"bar": b, "sector": "T1", "layer": i, "pe": [20.0, 20.0], "chord_mm": 20.0}
                      for i, b in enumerate(BARS)],
            "steps": [{"bar": b, "sp": 1, "edep": 2.0} for b in prim_bars] + [{"bar": 5, "sp": 2, "edep": 1.0}],
            "particles": [{"key": 1, "isprim": 1, "pdg": 13, "ey": -100.0, "scode": 7},
                          {"key": 2, "isprim": 0, "pdg": 11}],
            "entry": [{"origin": [0, 0, 0], "direction": [0.0, -1.0, 0.0], "p": 5000.0}],
            "pulses": [{"bar": b, "sipm": 0, "pe": pe, "time": t} for b, pe, t in pulses],
            "miss": {"stock": True}, "model_pm_event": 0.01}


def _where(b):
    return ("T1", BARS.index(b)) if b in BARS else ("T1", None)


def test_offline_layers():
    assert C.offline_layers(0) == ("m0", 0)
    assert C.offline_layers(16) == ("m0", 1)
    assert C.offline_layers(64 + 48 + 3) == ("m1", 3)


def test_off_bars_window():
    e = _event(pulses=[(0, 5.0, 30.0), (0, 5.0, 0.0), (0, 50.0, 100.0), (16, 1.0, 10.0)])
    pe = C.off_bars(e)
    assert pe == {0: pytest.approx(10.0), 16: pytest.approx(1.0)}
    assert C.off_bars(e, window=200)[0] == pytest.approx(60.0)


def test_g4_bars():
    mu, other = C.g4_bars(_event(prim_bars=(0, 16)))
    assert dict(mu) == {0: 2.0, 16: 2.0}
    assert dict(other) == {5: 1.0}


@pytest.mark.parametrize("prim,pulse_pe,cls", [((), 20.0, "path"),
                                               (BARS, 3.0, "light"),
                                               (BARS, 20.0, "timing"),
                                               (BARS[:2], 3.0, "other")])
def test_classify(prim, pulse_pe, cls):
    e = _event(prim_bars=prim, pulses=[(b, pulse_pe, 0.0) for b in prim])
    r = C.classify(e, _where)
    assert r["cls"] == cls
    assert r["g4_max_layers"] == len(prim)
    assert r["zenith"] == pytest.approx(0.0)
    assert r["p_entry_gev"] == pytest.approx(5.0)
    assert r["mu_end_y"] == -100.0 and r["mu_scode"] == 7
    assert r["g4_other_mev"] == pytest.approx(1.0)
    # the Offline counter index gives the same layers for these counters
    assert C.classify(e, C.offline_layers, lambda s: 3)["cls"] == cls


def test_sector_map_lookup():
    ev = [{"model": [{"bar": 10, "sector": "T1", "layer": 0}, {"bar": 20, "sector": "T1", "layer": 1},
                     {"bar": 30, "sector": "T2", "layer": 0}]}]
    seen, bars = C.sector_map(ev)
    assert list(bars) == [10, 20, 30]
    assert C.lookup(seen, bars, 20) == ("T1", 1)
    assert C.lookup(seen, bars, 15) == ("T1", None)
    assert C.lookup(seen, bars, 25) == ("T1|T2", None)
    assert C.lookup(seen, bars, 99) == ("T2", None)
    assert C.lookup({}, np.array([]), 3) == ("?", None)


def test_controls():
    e = _event(prim_bars=BARS, pulses=[(b, 60.0, 0.0) for b in BARS])
    short = _event(prim_bars=BARS, pulses=[(b, 60.0, 0.0) for b in BARS])
    for m in short["model"]:
        m["chord_mm"] = 5.0
    pe, share = C.controls([e, short])
    assert set(pe) == {"T"}
    assert pe["T"]["n"] == 4
    assert pe["T"]["median"] == pytest.approx(1.5)
    assert share["n"] == 2 and share["median"] == 1.0 and share["frac_ge_half"] == 1.0
    assert C.controls([]) == ({}, dict(n=0, median=None, frac_ge_half=None))


def test_summarize_and_main(tmp_path):
    rep = {"tag": "d1", "events": 100, "stock": {"stock": 3}, "model_expected": 2.5,
           "misses": [_event((), [], "a"), _event(BARS, [(b, 3.0, 0.0) for b in BARS], "b"),
                      _event(BARS, [(b, 20.0, 0.0) for b in BARS], "c")],
           "controls": [_event(BARS, [(b, 30.0, 0.0) for b in BARS], "k")]}
    for layers in ("model", "offline"):
        s = C.summarize(rep, layers)
        assert s["classes"] == {"path": 1, "light": 1, "timing": 1, "other": 0}
        assert s["control_pe_ratio"]["T"]["median"] == pytest.approx(0.75)
    inp, out = tmp_path / "ev.json", tmp_path / "out.json"
    inp.write_text(json.dumps(rep))
    C.main([str(out), str(inp), "--layers", "offline"])
    got = json.loads(out.read_text())
    assert got["d1"]["classes"]["light"] == 1


def test_proxy_entry():
    hit, d = C.proxy_entry((-3904, 500, 8000), (-3904, -500, 8000))
    assert hit and d == pytest.approx(0.0, abs=1.0)
    hit, d = C.proxy_entry((0, 0, 8000), (0, 100, 8000))
    assert not hit and d == pytest.approx(3904.0)
    hit, _ = C.proxy_entry((-3904, 500, 3000), (-3904, -500, 3000))   # through the axis, but before the z range
    assert not hit


# --------------------------------------------------------------------------------------------------------- flux

def _boxes():
    """Sector 0: two counters along x (normal y, width z); sector 1: one counter of a side wall (normal x, bar y)."""
    lo = np.array([[-100, 0, 0], [-100, 0, 50], [200, -200, 0]], float)
    hi = np.array([[100, 20, 50], [100, 20, 100], [220, 0, 100]], float)
    return lo, hi, np.array([0, 0, 1]), ["T", "R"]


def _lines(dtype=np.float64):
    s = np.sqrt(0.5)
    o = np.array([[0, 100, 25], [210, 100, 25], [500, 100, 25], [0, 30, 25]], dtype)
    d = np.array([[0, -1, 0], [0, -1, 0], [0, -1, 0], [0, -s, s]], dtype)
    return o, d


def test_slab_parallel():
    lo, hi, *_ = _boxes()
    o, d = _lines()
    t = F.slab(o, d, lo, hi)
    assert t.shape == (4, 3)
    assert t[0] == pytest.approx([80, np.inf, np.inf])
    assert t[1] == pytest.approx([np.inf, np.inf, 100])
    assert np.isinf(t[2]).all()
    assert t[3, :2] == pytest.approx([10 * np.sqrt(2), 25 * np.sqrt(2)])


@pytest.mark.parametrize("chunk", [4000, 1])
def test_crossings(fdtype, chunk):
    lo, hi, sec, names = _boxes()
    o, d = _lines(fdtype)
    r = F.crossings(o, d, lo, hi, sec, names, chunk=chunk)
    assert r["muon"].tolist() == [0, 1, 3]
    assert r["sector"].tolist() == [0, 1, 0]
    assert r["ncnt"].tolist() == [1, 1, 2]
    assert r["t"] == pytest.approx([80, 100, 10 * np.sqrt(2)], rel=1e-6)
    assert r["entry"] == pytest.approx(np.array([[0, 20, 25], [210, 0, 25], [0, 20, 35]], float), abs=1e-4)
    assert r["normal_axis"].tolist() == [1, 0]
    assert r["bar_axis"].tolist() == [0, 1]
    assert r["width_axis"].tolist() == [2, 2]
    a = F.angles(d, r)
    assert a["zenith"] == pytest.approx([0, 0, 45], abs=1e-4)
    assert a["azimuth"][2] == pytest.approx(90, abs=1e-4)
    assert a["theta_normal"] == pytest.approx([0, 90, 45], abs=1e-4)
    assert a["theta_bar"] == pytest.approx([0, 90, 0], abs=1e-4)
    assert a["theta_width"] == pytest.approx([0, 0, 45], abs=1e-4)


def test_sector_axes_empty_sector():
    lo, hi, sec, _ = _boxes()
    n, b, w = F.sector_axes(0.5 * (hi - lo), sec, 3)
    assert n.tolist() == [1, 0, -1] and b.tolist() == [0, 1, -1] and w.tolist() == [2, 2, -1]
    o, d = _lines()
    r = F.crossings(o, d, lo, hi, sec, ["T", "R", "empty"])
    assert r["sector"].tolist() == [0, 1, 0]


def _population(tmp_path):
    o, d = _lines()
    lines = tmp_path / "lines.npz"
    np.savez(lines, origin=o, direction=d, p=np.array([1e3, 2e3, 3e3, 4e3]), livetime_s=10.0,
             pm=np.array([0.1, 0.2, 0.3, 0.4]))
    out = tmp_path / "cross.npz"
    F.crossings_file(lines, out, boxes=_boxes())
    return out


def test_crossings_file_and_population(tmp_path):
    f = _population(tmp_path)
    with np.load(f) as z:
        assert int(z["n_muons"]) == 4 and int(z["n_hit"]) == 3
        assert z["p_cross"].tolist() == [1e3, 2e3, 4e3]
        assert [str(s) for s in z["sector_names"]] == ["T", "R"]
    pop = F.load_population([f, f])
    assert pop["muon"].tolist() == [0, 1, 3, 4, 5, 7]
    assert pop["live"] == 20.0 and pop["n_muons"] == 8 and pop["n_hit"] == 6
    assert len(pop["pm"]) == 8
    h = F.histograms(pop)
    assert h["sectors"]["T"]["n"] == 4 and h["sectors"]["R"]["n"] == 2
    assert sum(h["sectors"]["T"]["zenith"]) == 4
    assert sum(h["sectors"]["T"]["p"]) == 4


def test_sector_rates(tmp_path):
    pop = F.load_population([_population(tmp_path)] * 2)
    r = F.sector_rates({"A": pop}, "A")
    assert r["sectors"]["T"]["A"]["rate"] == pytest.approx(4 / 20)
    assert r["sectors"]["T"]["unvetoed"] == pytest.approx(1.0)
    assert r["sectors"]["T"]["unvetoed_only_sector"] == pytest.approx(1.0)
    assert r["sectors"]["R"]["unvetoed"] == pytest.approx(0.4)
    assert r["unvetoed_total"] == pytest.approx(2.0)
    assert r["inefficiency"] == pytest.approx(0.25)
    assert r["no_counter"] == dict(n=2, unvetoed=pytest.approx(0.6))
    assert r["by_nsectors"]["1"]["n"] == 6
    assert "unvetoed" not in F.sector_rates({"A": pop})["sectors"]["T"]


def test_flux_summary_cli(tmp_path):
    f = _population(tmp_path)
    F.main(["summary", str(tmp_path / "s"), f"A={f},{f}", "--pmiss", "A"])
    rates = json.loads((tmp_path / "s" / "flux_rates.json").read_text())
    assert rates["inefficiency"] == pytest.approx(0.25)
    hists = json.loads((tmp_path / "s" / "flux_hists.json").read_text())
    assert hists["pops"]["A"]["sectors"]["R"]["n"] == 2


@pytest.mark.fastsim
def test_run2_boxes():
    lo, hi, sec, names = F.run2_boxes()
    assert lo.shape == hi.shape and lo.shape[1] == 3
    assert (hi > lo).all()
    assert len(sec) == len(lo) and sec.max() < len(names)


# ------------------------------------------------------------------------------------------------------ redraws

def test_var_parts_constant_rows(fdtype):
    X = np.repeat(np.array([0.1, 0.3, 0.5, 0.7])[:, None], 3, axis=1).astype(fdtype)
    p = R.var_parts(X)
    assert p["mean"] == pytest.approx(0.4, rel=1e-6)
    assert p["between"] == pytest.approx(p["total"], rel=1e-5)
    assert p["within"] == pytest.approx(0.0, abs=1e-6)
    assert p["n_muons"] == 4


def test_var_parts_synthetic(fdtype):
    rng = np.random.default_rng(3)
    n, K = 20000, 4
    mu = rng.normal(0.5, 0.2, n)                        # between = 0.04
    X = (mu[:, None] + rng.normal(0, 0.3, (n, K))).astype(fdtype)    # within = 0.09
    X[:50, 1:] = np.nan                                 # one live draw: not used
    X[50:100, 3] = np.nan                               # three live draws: used
    p = R.var_parts(X)
    assert p["n_muons"] == n - 50
    assert p["between"] == pytest.approx(0.04, abs=0.004)
    assert p["within"] == pytest.approx(0.09, abs=0.004)
    assert p["rho"] == pytest.approx(0.04 / 0.13, abs=0.03)


def test_var_parts_needs_two_draws():
    with pytest.raises(ValueError):
        R.var_parts(np.array([[0.1, np.nan], [np.nan, np.nan]]))


def test_sigma_and_draws_needed():
    parts = dict(between=0.04, within=0.09, n_muons=100)
    assert R.sigma(parts, 1) == pytest.approx(np.sqrt(0.13 / 100))
    assert R.sigma(parts, 1, n=400) == pytest.approx(np.sqrt(0.13 / 400))
    floor = np.sqrt(0.04 / 100)
    assert R.draws_needed(parts, floor * 0.99) is None
    tgt = 0.022
    K = R.draws_needed(parts, tgt)
    assert R.sigma(parts, K) <= tgt < R.sigma(parts, K - 1)
    assert R.draws_needed(parts, 1.0) == 1
