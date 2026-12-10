"""crvdesign.studies.history: counters edits, sector selection, layer-footprint denominators, toy muons, vertical
geometry, split and collect. The fastsim tests run the same code on the simulation's real Run 2 build."""
from __future__ import annotations

import dataclasses
import json

import numpy as np
import pytest

from crvdesign.studies.history import collect, split
from crvdesign.studies.history.counters import edit_counters, keep_sectors, match_sectors
from crvdesign.studies.history.denominators import box_hits, layer_footprints, per_crossing, split_regions
from crvdesign.studies.history.toy_sample import toy_muons
from crvdesign.studies.history.vertical_geometry import module_window, parse_config, vertical_ineff

COUNTERS = """\
double         crs.scintillatorBarWidth = 51.34;  // mm
double crs.gapLarge = 0.2;
double crs.gapSmall = 0.0;
double crs.gapBetweenModules = 3.66;
vector<double> crs.offsetDirectionT1 = {0, 0, 1};
vector<double> crs.offsetDirectionR1 = {-1, 0, 0};
"""


# ---------------------------------------------------------------- fake geometry (the DesignGeometry fields used)
@dataclasses.dataclass
class FakeGeometry:
    sector_names: list
    axes: np.ndarray
    sector: np.ndarray
    module: np.ndarray
    layer: np.ndarray
    counter: np.ndarray
    segment: np.ndarray
    center: np.ndarray
    halflen: np.ndarray
    abs_sector: np.ndarray
    abs_center: np.ndarray
    abs_halflen: np.ndarray
    n_layers: np.ndarray
    fiber_diameter: np.ndarray
    stock_fiber: np.ndarray
    module_pitch: np.ndarray
    orient: np.ndarray | None = None


TOP_AXES = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]])   # thickness y, width z, length x


def top_stack(n_mod=4, n_cnt=4, width=50.0, gap=2.0, offset=0.0, thick=20.0, dtype=np.float64, sector=0):
    """Counters of one 4-layer top sector: layer l shifted by l*offset along z, module gap `gap`, no inner gaps."""
    pitch = n_cnt * width + gap
    rows = []
    for m in range(n_mod):
        for lay in range(4):
            for k in range(n_cnt):
                z = m * pitch + k * width + width / 2 + lay * offset
                rows.append((sector, m, lay, k, z, -lay * (thick + 1.0)))
    r = np.array(rows)
    n = len(r)
    center = np.stack([np.zeros(n), r[:, 5], r[:, 4]], axis=1).astype(dtype)
    halflen = np.tile([thick / 2, width / 2, 1000.0], (n, 1)).astype(dtype)
    return r[:, 0].astype(int), r[:, 1].astype(int), r[:, 2].astype(int), r[:, 3].astype(int), center, halflen, pitch


def fake_geometry(dtype=np.float64, offset=0.0):
    parts = [top_stack(sector=0, dtype=dtype, offset=offset), top_stack(sector=2, n_mod=2, dtype=dtype)]
    sec, mod, lay, cnt, cen, hl = (np.concatenate([p[i] for p in parts]) for i in range(6))
    cen[sec == 2, 1] -= 500.0
    return FakeGeometry(sector_names=["T1", "T2", "R1"], axes=np.stack([TOP_AXES] * 3), sector=sec, module=mod,
                        layer=lay, counter=cnt, segment=np.zeros_like(sec), center=cen, halflen=hl,
                        abs_sector=np.array([0, 2, 2]), abs_center=np.zeros((3, 3)), abs_halflen=np.ones((3, 3)),
                        n_layers=np.array([4, 4, 4]), fiber_diameter=np.array([1.4, 1.4, 1.8]),
                        stock_fiber=np.array([1.4, 1.4, 1.8]), module_pitch=np.array([parts[0][6], 0.0, parts[1][6]]))


# ---------------------------------------------------------------- counters
def test_edit_counters_values_and_record():
    text, edits = edit_counters(COUNTERS, gap_modules=5.0, gap_large=2, gap_small=1.0, bar_width=50.0)
    assert "crs.gapBetweenModules = 5.0;" in text and "crs.gapLarge = 2.0;" in text
    assert "crs.scintillatorBarWidth = 50.0;  // mm" in text
    assert edits["crs.gapBetweenModules"] == dict(old=3.66, new=5.0)
    assert edits["crs.gapSmall"] == dict(old=0.0, new=1.0)
    same, none = edit_counters(COUNTERS)
    assert same == COUNTERS and none == {}


def test_edit_counters_flip_and_errors():
    text, edits = edit_counters(COUNTERS, flip_offset=True)
    assert "crs.offsetDirectionT1 = {0, 0, -1};" in text and "crs.offsetDirectionR1 = {1, 0, 0};" in text
    assert edits["crs.offsetDirection*"] == dict(flipped=2)
    with pytest.raises(ValueError):
        edit_counters(COUNTERS + "double crs.gapLarge = 0.3;\n", gap_large=1.0)
    with pytest.raises(ValueError):
        edit_counters("double crs.gapSmall = 0;\n", flip_offset=True)


def test_match_sectors():
    names = ["T1", "T2", "T3", "R1", "TS"]
    assert match_sectors(names, "T*") == ["T1", "T2", "T3", "TS"]
    assert match_sectors(names, "R1, T2") == ["T2", "R1"]
    assert match_sectors(names, "X") == []


def test_keep_sectors_compacts(fdtype):
    dg = fake_geometry(fdtype)
    kept, names = keep_sectors(dg, "R*")
    assert names == ["R1"]
    assert kept.sector_names == ["R1"] and set(kept.sector.tolist()) == {0}
    assert len(kept.center) == np.sum(dg.sector == 2) and kept.center.dtype == fdtype
    assert kept.abs_sector.tolist() == [0, 0] and kept.fiber_diameter.tolist() == [1.8]
    both, names = keep_sectors(dg, "T*,R1")          # T2 has no counters: dropped
    assert names == ["T1", "R1"] and sorted(set(both.sector.tolist())) == [0, 1]
    with pytest.raises(ValueError):
        keep_sectors(dg, "T2")


# ---------------------------------------------------------------- denominators
def test_box_hits():
    o = np.array([[0.0, 10.0, 0.0], [5.0, 10.0, 0.0], [0.0, -10.0, 0.0]])
    d = np.array([[0.0, -1.0, 0.0], [0.0, -1.0, 0.0], [0.0, -1.0, 0.0]])
    t, hit = box_hits(o, d, np.array([-1.0, -1.0, -1.0]), np.array([1.0, 1.0, 1.0]))
    assert hit.tolist() == [True, False, False] and t[0] == pytest.approx(9.0)


def test_layer_footprints_vertical(fdtype):
    dg = fake_geometry(np.float64)
    z = np.array([30.0, 201.0, 2000.0])                  # on a counter, in a module gap, beyond the sector
    o = np.stack([np.zeros(3), np.full(3, 100.0), z], axis=1).astype(fdtype)
    d = np.tile([0.0, -1.0, 0.0], (3, 1)).astype(fdtype)
    lf = layer_footprints(dg, o, d)
    assert lf["sectors"].tolist() == ["T1", "R1"]
    # the gap at z=201 lies inside the layer footprint (the box over all its counters): it still counts
    assert lf["bits"][:, 0].tolist() == [15, 15, 0]
    assert lf["z_first"][0, 0] == pytest.approx(30.0) and np.isnan(lf["z_first"][2, 0])


def test_layer_footprints_inclined():
    dg = fake_geometry(np.float64)
    # steep line leaving the sector's z range between the layers: crosses layers 0 and 1 only
    # (45 degrees: layer 0 at z 770-790, layer 1 at 791-811, layer 2 beyond the footprint's end at z = 806)
    o = np.array([[0.0, 100.0, 680.0]])
    d = np.array([[0.0, -1.0, 1.0]]) / np.sqrt(2.0)
    lf = layer_footprints(dg, o, d)
    assert lf["bits"][0, 0] == 3


def test_per_crossing_and_split():
    bits = np.array([[15, 0], [15, 15], [7, 15], [15, 0]], np.uint8)
    lf = dict(bits=bits, z_first=np.array([[100.0, 0], [900.0, 0], [0, 0], [50.0, 0]], np.float32),
              sectors=np.array(["T1", "R1"]))
    pm = {"thr": np.array([0.1, 0.3, 0.9, np.nan], np.float32)}
    ref = {"thr": np.array([0.0, 0.1, 0.5, 0.2])}
    res = per_crossing(lf, pm, ref)["sectors"]
    assert res["T1"]["thr"]["n"] == 2 and res["T1"]["thr"]["ineff"] == pytest.approx(0.2, rel=1e-6)
    assert res["T1"]["thr"]["d"] == pytest.approx(0.15, rel=1e-6)
    assert res["R1"]["thr"]["n"] == 2 and res["any"]["thr"]["n"] == 3
    sp = split_regions(lf, pm, "T1", 500.0)
    assert sp["US"]["thr"]["n"] == 1 and sp["DS"]["thr"]["n"] == 1 and sp["all"]["thr"]["n"] == 2
    assert np.isnan(sp["US"]["thr"]["err"])


def test_split_job(tmp_path):
    bits = np.array([[15], [15], [15]], np.uint8)
    for lab, q in (("o42", [0.0, 1.0, 0.5]), ("o80", [0.2, 0.2, 0.2])):
        np.savez(tmp_path / f"layers_{lab}.npz", bits=bits, z_first=np.array([[1.0], [2.0], [9.0]], np.float32),
                 sectors=np.array(["T4"]))
        np.savez(tmp_path / f"p_miss_{lab}.npz", thr=np.array(q))
    res = split.split_job(str(tmp_path), "T4", 5.0, -1.0)
    assert [r["offset"] for r in res["rows"]] == [-80.0, -42.0]
    r42 = res["rows"][1]
    assert r42["US"]["thr"]["ineff"] == pytest.approx(0.5) and r42["DS"]["thr"]["n"] == 1


# ---------------------------------------------------------------- toy sample
def test_toy_muons(fdtype):
    mu = toy_muons(200_000, cos_power=2.0, rng=3, dtype=fdtype, y0=3000.0)
    d = mu["direction"].astype(np.float64)
    assert mu["origin"].dtype == fdtype and mu["p"].dtype == fdtype
    assert np.allclose(np.linalg.norm(d, axis=1), 1.0, atol=1e-6) and np.all(d[:, 1] <= 0)
    # cos(zenith) has density u^2 on [0, 1]: mean 3/4
    assert np.mean(-d[:, 1]) == pytest.approx(0.75, abs=3e-3)
    flux = toy_muons(200_000, cos_power=2.0, flux_weight=True, rng=3)
    assert np.mean(-flux["direction"][:, 1]) == pytest.approx(0.8, abs=3e-3)
    cut = toy_muons(10_000, max_zenith=30.0, rng=1)
    assert np.all(-cut["direction"][:, 1] >= np.cos(np.radians(30.0)) - 1e-12)
    o = mu["origin"]
    assert np.all(o[:, 1] == fdtype.type(3000.0)) and o[:, 2].min() >= 5600 and o[:, 2].max() <= 15600


# ---------------------------------------------------------------- vertical geometry
def test_vertical_ineff_offsets():
    # 4 counters of 50 mm, module gap 2 mm: with no offset every layer has the same gap -> the gap fraction fails
    dg, _ = keep_sectors(fake_geometry(np.float64), "T1")
    pitch, z = module_window(dg)
    assert pitch == pytest.approx(202.0)
    assert vertical_ineff(dg, 0.0, z) == pytest.approx(2.0 / 202.0, abs=1e-4)
    # offset of one counter width per layer: the gaps never line up, at most one layer misses -> 3 of 4 always met
    dg2, _ = keep_sectors(fake_geometry(np.float64, offset=50.0), "T1")
    pitch2, z2 = module_window(dg2)
    assert vertical_ineff(dg2, 0.0, z2) == 0.0
    # a coating makes every counter edge dead: 4 aligned counter edges fail
    assert vertical_ineff(dg, 0.25, z) > vertical_ineff(dg, 0.0, z)


def test_parse_config():
    assert parse_config("a:bar_width=50,gap_modules=5") == ("a", dict(bar_width=50.0, gap_modules=5.0))
    assert parse_config("plain") == ("plain", {})
    with pytest.raises(ValueError):
        parse_config("b:width=3")


# ---------------------------------------------------------------- collect
def test_collect(tmp_path):
    job = tmp_path / "t2" / "jobA_f32"
    job.mkdir(parents=True)
    rows = [dict(label=f"o{o}", design=["layer_offset=%g" % o, "n_layers=4"],
                 sectors={"T4": {"thr": dict(n=10, ineff=0.01 * o, err=0.001, **({"d": 0.1, "d_err": 0.01}
                                                                                  if o else {}))}})
            for o in (40, 0, 20)]
    (job / "summary.json").write_text(json.dumps(dict(ref=["o0"], rows=rows)))
    (job / "scan.json").write_text(json.dumps(dict(complete=True, n_muons=10)))
    (job / "repro.json").write_text(json.dumps(dict(edits={"crs.offsetDirection*": {"flipped": 4},
                                                           "crs.gapBetweenModules": {"old": 3.66, "new": 5.0}},
                                                    only_sectors="T4")))
    (job / "split.json").write_text(json.dumps(dict(rows=[dict(offset=-40.0, **{
        reg: {"thr": dict(n=1, ineff=0.5, err=0.1)} for reg in ("US", "DS", "all")})])))
    (tmp_path / "other").mkdir()                       # no summary.json: skipped
    res = collect.collect(tmp_path)
    assert list(res) == ["t2_jobA_f32"]
    r = res["t2_jobA_f32"]
    assert r["meta"]["sign"] == -1 and r["meta"]["dtype"] == "float32" and r["meta"]["gap_modules"] == 5.0
    c = r["curves"]["T4"]["thr"]
    assert c["offset"] == [-40.0, -20.0, 0.0] and c["ineff"] == pytest.approx([0.4, 0.2, 0.0])
    assert c["d"] == [0.1, 0.1, None]
    assert r["split"]["US"]["thr"]["offset"] == [-40.0]
    out = tmp_path / "o" / "res.json"
    collect.main([str(tmp_path), str(out)])
    assert json.loads(out.read_text())["t2_jobA_f32"]["complete"] is True


# ---------------------------------------------------------------- on the simulation's own Run 2 build
@pytest.mark.fastsim
def test_fastsim_run2_top_sector():
    from crvfastsim.design import module as M

    from crvdesign.studies.history.counters import edited_text
    text, edits = edited_text(M.RUN2_COUNTERS, gap_modules=5.0)
    assert edits["crs.gapBetweenModules"]["new"] == 5.0
    dg, names = keep_sectors(M.build(M.Design(layer_offset=42.0), text, None), "T4")
    assert names == ["T4"] and set(dg.sector.tolist()) == {0}
    pitch, z = module_window(dg)
    assert 700.0 < pitch < 900.0
    assert 0.0 <= vertical_ineff(dg, 0.0, z) <= vertical_ineff(dg, 0.25, z) < 0.2
    mu = toy_muons(2000, rng=1, y0=3252.0)
    lf = layer_footprints(dg, mu["origin"], mu["direction"])
    assert lf["bits"].shape == (2000, 1) and lf["sectors"].tolist() == ["T4"]


@pytest.mark.fastsim
def test_fastsim_start_plane():
    from crvdesign.studies.history.toy_sample import default_start_plane
    assert 2700.0 < default_start_plane() < 4000.0
