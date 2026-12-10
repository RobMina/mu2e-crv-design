"""crvdesign.studies.offset_patterns: pattern families, analytic joint alignment, scan collection, widths, figures."""
from __future__ import annotations

import json
import math

import numpy as np
import pytest

from crvdesign.studies.offset_patterns import figures, scans
from crvdesign.studies.offset_patterns.patterns import (FAMILIES, RUN2, edge_separation, family_of,
                                                        near_normal_alignments, pair_angles, scale_of, shifts, span)


# ---------------------------------------------------------------- patterns
def test_counters():
    assert RUN2.layer_pitch == pytest.approx(29.325)
    assert RUN2.joint_pitch == pytest.approx(55.0)
    assert RUN2.module_span == pytest.approx(16 * 51.34 + 7 * 0.2)


@pytest.mark.parametrize("fam", sorted(FAMILIES))
def test_family_round_trip(fam):
    for x in (6.0, 12.84, 42.0):
        sh = shifts(fam, x)
        assert sh[0] == 0.0 and len(sh) == 4
        assert scale_of(fam, sh) == pytest.approx(x)


def test_family_of():
    assert family_of("run2") == "U"
    assert family_of("U9") == "U" and family_of("SV12.84") == "SV" and family_of("ZZ42") == "ZZ"
    assert family_of("V28") == "V" and family_of("IV21") == "IV" and family_of("Z16") == "Z"
    assert family_of("stock") is None and family_of("U") is None and family_of("C1.2.3") is None


def test_analytic():
    run2 = shifts("U", 42.0)
    ang = dict(pair_angles(run2))
    assert ang[(0, 1)] == pytest.approx(math.degrees(math.atan(42.0 / 29.325)))
    assert ang[(0, 3)] == pytest.approx(ang[(0, 1)])          # uniform: every pair at the same angle
    assert span(run2) == 126.0
    assert edge_separation(run2) == pytest.approx(51.34 - 42.0)
    # a quarter counter: every counter edge distinct by w/4
    assert edge_separation(shifts("Z", 51.34 / 4)) == pytest.approx(51.34 / 4)
    # V: layers 1 and 2 coincide -> joints aligned at normal incidence
    v = near_normal_alignments(shifts("V", 28.0))
    assert ((1, 2), 0.0) in [(ij, round(a, 9)) for ij, a in v] and ((0, 3), 0.0) in [(ij, round(a, 9)) for ij, a in v]
    assert near_normal_alignments(run2) == []


# ---------------------------------------------------------------- scans
N = 300


def _job(root, name, rows, dtype="float64", pm=None):
    d = root / name
    d.mkdir()
    (d / "scan.json").write_text(json.dumps(dict(dtype=dtype, rows=rows)))
    for r in rows:
        if pm is not None:
            np.savez(d / f"p_miss_{r['label']}.npz", **pm[r["label"]])


def _row(label, sh, ineff, n_viol=0):
    vals = {"8": ineff * 1.5, "12": ineff * 3.0, "design|stock": ineff}
    return dict(label=label, design={"layer_shifts": list(sh)}, inefficiency=ineff, inefficiency_err=ineff / 10,
                inefficiency_sector={"T3": ineff / 4, "T4": ineff / 4},
                inefficiency_pe={k: dict(inefficiency=v, inefficiency_err=v / 10, inefficiency_sector={"T3": v / 4})
                                 for k, v in vals.items()},
                paired={"run2": {"design": dict(d_ineff=ineff - 1e-4, d_ineff_err=1e-6)}},
                gap_census=dict(n_violations=n_viol, extension_counters=6), uncovered_fraction=5e-5)


@pytest.fixture
def scan_root(tmp_path):
    rng = np.random.default_rng(4)
    base = rng.uniform(0, 2e-4, N)
    curve = {"U6": 1.3e-4, "U9": 0.86e-4, "U12": 0.9e-4, "U20": 1.2e-4, "run2": 1.0e-4}
    pm = {lab: {k: base + (v - base.mean()) * f for k, f in (("design", 1.0), ("8", 1.5), ("12", 3.0))}
          for lab, v in curve.items()}
    rows = [_row(lab, shifts("U", 42.0 if lab == "run2" else float(lab[1:])), float(np.mean(pm[lab]["design"])))
            for lab in curve]
    rows[2]["gap_census"]["n_violations"] = 0
    _job(tmp_path, "uni", rows, pm=pm)
    zz = {"Z16": 0.9e-4, "Z20": 0.95e-4}
    pmz = {lab: {"design": base + (v - base.mean())} for lab, v in zz.items()}
    _job(tmp_path, "zig", [_row(lab, shifts("Z", float(lab[1:])), float(np.mean(pmz[lab]["design"])), n_viol=1)
                           for lab in zz], pm=pmz)
    _job(tmp_path, "f32", [_row("U9", shifts("U", 9.0), 0.86e-4)], dtype="float32",
         pm={"U9": {"design": (pm["U9"]["design"]).astype(np.float32)}})
    _job(tmp_path, "other", [_row("stock", shifts("U", 42.0), 1e-4)])      # no family: ignored
    return tmp_path


def test_collect_and_finish(scan_root, tmp_path_factory):
    out = scans.collect(scan_root)
    assert sorted(out["families"]) == ["U", "Z"] and list(out["float32"]) == ["U9"]
    assert [r["label"] for r in out["families"]["U"]] == ["U6", "U9", "U12", "U20", "run2"]
    assert out["families"]["U"][-1]["scale"] == 42.0
    v = out["families"]["U"][1]["values"]
    assert v["design"]["t3"] == pytest.approx(v["design"]["ineff"] / 4) and v["design"]["d_run2"] < 0
    assert set(v) == {"design", "8", "12", "design|stock"}
    best = scans.paired_best(out)
    assert best == "U9"
    assert out["families"]["U"][1]["values"]["design"]["d_best"] == pytest.approx(0.0, abs=1e-15)
    u6 = out["families"]["U"][0]["values"]
    assert u6["design"]["d_best"] == pytest.approx(1.3e-4 - 0.86e-4)
    assert u6["12"]["d_best"] == pytest.approx(3 * (1.3e-4 - 0.86e-4))
    assert out["float32"]["U9"]["values"]["design"]["d_best"] == pytest.approx(0.0, abs=1e-9)
    res = tmp_path_factory.mktemp("s") / "scans.json"
    scans.main([str(scan_root), str(res)])
    got = json.loads(res.read_text())
    assert got["best_uniform"] == "U9" and "p_miss" not in got["families"]["U"][0]
    w = got["widths"]["U"]["design"]
    assert w["all"]["best"] == 9.0 and "no_new_gaps" in w
    assert "Z" in got["widths"] and "no_new_gaps" not in got["widths"]["Z"]["design"]   # every Z point opens gaps


def test_width():
    x = [0.0, 10.0, 20.0, 30.0]
    y = [3.0, 1.0, 1.2, 2.0]
    w = scans.width(x, y, 1.25)
    assert w["best"] == 10.0 and w["min"] == 1.0
    assert w["lo"] == pytest.approx(10.0 - 10.0 * 0.25 / 2.0)        # 3.0 -> 1.0 crosses 1.25 at 8.75
    assert w["hi"] == pytest.approx(20.0 + 10.0 * 0.05 / 0.8)
    assert not w["lo_open"] and not w["hi_open"]
    w2 = scans.width([0.0, 1.0], [1.0, 1.1])
    assert w2["lo_open"] and w2["hi_open"] and w2["width"] == 1.0


def test_shifts_from_offset():
    assert scans._shifts({"layer_offset": 9}) == [0.0, 9.0, 18.0, 27.0]
    assert scans._shifts({}) == [0.0, 42.0, 84.0, 126.0]


# ---------------------------------------------------------------- figures
def test_figures(scan_root, tmp_path_factory):
    out = tmp_path_factory.mktemp("f")
    sc = scans.finish(scans.collect(scan_root))
    (out / "scans.json").write_text(json.dumps(sc))
    figures.main([str(out / "png"), "--scans", str(out / "scans.json"), "--rank-max", "1e-3"])
    assert sorted(p.name for p in (out / "png").iterdir()) == ["patterns_alignment.png", "patterns_ranking.png"]
    figures.main([str(out / "png2"), "--pattern", "a=0,10,20,30", "--pattern", "b=0,42,0,42"])
    assert (out / "png2" / "patterns_alignment.png").exists()
    with pytest.raises(ValueError):
        figures._parse_pattern("bad=1")
    assert figures.fig_ranking(dict(families={}), out) is None
