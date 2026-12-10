"""crvdesign.stats and crvdesign.studies.offset: scan tables from synthetic scan folders, the gap-free plane on a
synthetic top sector, the deadtime merge, the figures; the room driver on the real Run 2 geometry (fastsim)."""
from __future__ import annotations

import dataclasses
import json

import numpy as np
import pytest

from crvdesign.stats import mean_err, paired, sector_groups
from crvdesign.studies.offset import deadtime, figures, plane, tables

N_MU = 400


# ---------------------------------------------------------------- stats
def test_stats(fdtype):
    q = np.array([0.0, 1.0, np.nan, 0.5], fdtype)
    m, e, n = mean_err(q)
    assert n == 3 and m == pytest.approx(0.5) and e == pytest.approx(0.5 / np.sqrt(3))
    assert np.isnan(mean_err([np.nan])[0]) and np.isnan(mean_err([1.0])[1])
    d, de, n = paired(np.array([1.0, 2.0, np.nan, 4.0], fdtype), np.array([0.0, 1.0, 1.0, np.nan], fdtype))
    assert n == 2 and d == pytest.approx(1.0) and de == 0.0
    with pytest.raises(ValueError):
        paired([1.0], [1.0, 2.0])
    g = sector_groups({"T1": 1.0, "T3F": 0.5, "R2": 2.0, "U": 0.25})
    assert g["T"] == 1.5 and g["R"] == 2.0 and g["U"] == 0.25 and g["D"] == 0.0


# ---------------------------------------------------------------- tables
def _write_point(root, folder, off, pm, dtype="float64", census_ok=True):
    d = root / folder
    d.mkdir()
    mean = float(np.nanmean(pm["design"]))
    sec = {"T1": 0.6 * mean, "T3F": 0.1 * mean, "R1": 0.3 * mean}
    row = dict(label=folder, design={"layer_offset": off}, inefficiency=mean,
               inefficiency_err=0.0, inefficiency_sector=sec, n_bars=100 + int(off),
               inefficiency_pe={k: dict(inefficiency=float(np.nanmean(v)), inefficiency_err=0.0,
                                        inefficiency_sector={"T3": float(np.nanmean(v))})
                                for k, v in pm.items() if k != "design"},
               gap_census=dict(ok=census_ok, n_violations=0 if census_ok else 2, extension_counters=4),
               placement=dict(feasible=True, offset_clip_max_mm=1.5), wall_s=12.0, uncovered_fraction=1e-5)
    (d / "scan.json").write_text(json.dumps(dict(complete=True, dtype=dtype, rows=[row])))
    np.savez(d / f"p_miss_{folder}.npz", **pm)


@pytest.fixture
def scan_dir(tmp_path):
    rng = np.random.default_rng(5)
    base = rng.uniform(0, 1e-3, N_MU)
    for off in (0.0, 21.0, 42.0):
        pm = {"design": base + 1e-5 * abs(off - 42.0), "design|off": base,
              "design|slope:T3=-6:6": base + 5e-6 * abs(off - 42.0)}
        pm["design"][0] = np.nan                    # a stopped muon
        _write_point(tmp_path, f"o{int(off):03d}", off, pm, census_ok=off != 0.0)
    f32 = (base + 1e-7).astype(np.float32)
    f32[0] = np.nan
    _write_point(tmp_path, "f32_o042", 42.0, {"design": f32}, dtype="float32")
    _write_point(tmp_path, "notch_o045", 45.0, {"design": base + 3e-5})
    (tmp_path / "unrelated").mkdir()
    return tmp_path


def test_parse_folder():
    assert tables.parse_folder("o042") == ("clip", 42.0)
    assert tables.parse_folder("notch_o045") == ("notch", 45.0)
    assert tables.parse_folder("f32_o0") == ("f32", 0.0)
    assert tables.parse_folder("o-12.5") == ("clip", -12.5)
    assert tables.parse_folder("scan") is None


def test_scan_and_arm_tables(scan_dir, tmp_path_factory):
    pts = tables.load_points(scan_dir)
    assert set(pts) == {("clip", 0.0), ("clip", 21.0), ("clip", 42.0), ("f32", 42.0), ("notch", 45.0)}
    rows = tables.scan_rows(pts)
    modes = [(r["mode"], r["offset"]) for r in rows]
    assert modes == [("clip", 0.0), ("clip", 21.0), ("clip", 42.0), ("notch", 45.0), ("t3wide", 0.0),
                     ("t3wide", 21.0), ("t3wide", 42.0)]
    r42 = rows[2]
    assert r42["n_muons"] == N_MU - 1 and r42["f32_minus_f64"] == pytest.approx(1e-7, rel=1e-3)
    assert r42["offset_clip_max_mm"] == 1.5 and rows[0]["gap_census_ok"] == 0
    assert r42["ineff_T"] == pytest.approx(0.7 * pts[("clip", 42.0)]["row"]["inefficiency"])
    arms = tables.arm_rows(pts, 42.0)
    by = {(r["offset"], r["arm"]): r for r in arms}
    assert set(r["arm"] for r in arms) == {"stock", "off", "widened_t3"}
    assert by[(0.0, "stock")]["d_ref"] == pytest.approx(42e-5) and by[(42.0, "stock")]["d_ref"] == 0.0
    assert by[(0.0, "off")]["d_ref"] == pytest.approx(0.0, abs=1e-15)
    assert by[(21.0, "widened_t3")]["d_ref"] == pytest.approx(21 * 5e-6)
    out = tmp_path_factory.mktemp("t")
    tables.main([str(scan_dir), "--scan-tsv", str(out / "s.tsv"), "--arms-tsv", str(out / "a.tsv")])
    t = tables.read_tsv(out / "s.tsv")
    assert t["mode"].tolist()[:3] == ["clip"] * 3 and np.isnan(t["f32_minus_f64"][0])
    s = tables.summary(pts)
    assert s["f32_minus_f64"]["42"] == pytest.approx(1e-7, rel=1e-3) and s["max_abs_vs_row"] < 1e-5


def test_incomplete_point(tmp_path):
    d = tmp_path / "o010"
    d.mkdir()
    (d / "scan.json").write_text(json.dumps(dict(complete=False, rows=[])))
    with pytest.raises(ValueError):
        tables.load_points(tmp_path)


# ---------------------------------------------------------------- gap-free plane
@dataclasses.dataclass
class Geo:
    sector_names: list
    axes: np.ndarray
    sector: np.ndarray
    module: np.ndarray
    layer: np.ndarray
    counter: np.ndarray
    segment: np.ndarray
    center: np.ndarray
    halflen: np.ndarray
    orient: np.ndarray | None = None


def _placed(dtype):
    """Two top sectors (T1 and its filler T1F) and a side sector R1; 2 layers; module gap 4 mm, sector gap 30 mm."""
    rows = []
    w = 50.0
    for sec, z0 in ((0, 0.0), (1, 434.0)):            # T1: 2 modules of 4 counters; T1F: 1 module
        for m in range(2 if sec == 0 else 1):
            for lay in range(2):
                for k in range(4):
                    rows.append((sec, m, lay, k, z0 + m * (4 * w + 4.0) + k * w + w / 2 + 10.0 * lay, -25.0 * lay))
    for lay in range(2):
        rows.append((2, 0, lay, 0, 0.0, -500.0 - 25.0 * lay))
    r = np.array(rows)
    n = len(r)
    ax_top = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]])
    ax_side = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]])
    return Geo(sector_names=["T1", "T1F", "R1"], axes=np.stack([ax_top, ax_top, ax_side]),
               sector=r[:, 0].astype(int), module=r[:, 1].astype(int), layer=r[:, 2].astype(int),
               counter=r[:, 3].astype(int), segment=np.zeros(n, int),
               center=np.stack([np.zeros(n), r[:, 5], r[:, 4]], 1).astype(dtype),
               halflen=np.tile([10.0, w / 2, 1500.0], (n, 1)).astype(dtype))


def test_top_sectors():
    assert plane.top_sectors(["T1", "T1F", "R1", "RF", "TS"]).tolist() == [True, True, False, False, True]


def test_plane_layers(fdtype):
    dg = _placed(fdtype)
    new, st = plane.plane_layers(dg, plane.top_sectors(dg.sector_names), gap_small=0.0, gap_large=0.2)
    assert new.center.dtype == fdtype
    side = new.sector == 2
    assert side.sum() == 2 and np.allclose(new.center[side, 1], [-500.0, -525.0])
    for lay in (0, 1):
        m = (new.sector != 2) & (new.layer == lay)
        z = np.sort(new.center[m, 2].astype(np.float64))
        gaps = np.diff(z) - 50.0
        # edge to edge: alternately 0 (inside a di-counter) and 0.2 mm (between di-counters)
        assert np.allclose(gaps[0::2], 0.0, atol=1e-4) and np.allclose(gaps[1::2], 0.2, atol=1e-4)
        lo, hi = z[0] - 25.0, z[-1] + 25.0
        placed = (dg.sector != 2) & (dg.layer == lay)
        assert lo == pytest.approx(dg.center[placed, 2].min() - 25.0, abs=1e-3)
        assert hi >= dg.center[placed, 2].max() + 25.0 - 1e-3
        L = st["layers"][lay]
        assert L["plane"] == m.sum() and L["placed"] == placed.sum() and L["placed_gap_max"] == pytest.approx(30.0)
    # counters renumbered along the width within each (sector, layer)
    for s in (0, 1):
        for lay in (0, 1):
            m = (new.sector == s) & (new.layer == lay)
            c = new.counter[m][np.argsort(new.center[m, 2])]
            assert c.tolist() == list(range(m.sum()))
    assert st["n_bars_placed"] == len(dg.sector) and st["top_sectors"] == ["T1", "T1F"]


def test_plane_rejects_mixed_widths():
    dg = _placed(np.float64)
    dg.halflen[0, 1] = 30.0
    with pytest.raises(ValueError):
        plane.plane_layers(dg, plane.top_sectors(dg.sector_names), 0.0, 0.2)


def test_plane_table(tmp_path):
    rng = np.random.default_rng(2)
    base = rng.uniform(0, 1e-3, 100)
    for root, shift in (("plane", -1e-5), ("placed", 0.0)):
        (tmp_path / root).mkdir()
        pm = {"design": base + shift, "design|off": base + shift / 2}
        _write_point(tmp_path / root, "o042", 42.0, pm)
        if root == "plane":
            st = dict(builds=[dict(layers=[dict(placed=10, plane=11, plane_gaps=[0.0, 0.2], depth_spread=0.5)])])
            (tmp_path / root / "o042" / "plane_stats.json").write_text(json.dumps(st))
    rows = plane.plane_table(tmp_path / "plane", tmp_path / "placed")
    assert len(rows) == 1
    r = rows[0]
    assert r["d_placed"] == pytest.approx(-1e-5) and r["d_placed_off"] == pytest.approx(-5e-6)
    assert r["plane_gaps_mm"] == "0/0.2" and r["top_bars_plane"] == 11


# ---------------------------------------------------------------- deadtime merge
def test_deadtime_merge(tmp_path):
    specs = {"nominal": "nominal", "off21": {"layer_offset": 21}}
    reps = []
    for j, (b, nomv, offv) in enumerate(((10, 1.0, 1.2), (30, 2.0, 2.0))):
        reps.append(dict(bunches=b, designs={
            n: dict(ladder={"qualB": dict(total=v, err_bunch=0.1)}, coverage=0.99, coinc_per_bunch={"T": v, "R": 1.0})
            for n, v in (("nominal", nomv), ("off21", offv))}))
    rows = {r["design"]: r for r in deadtime.merge(reps, specs)}
    assert rows["nominal"]["offset"] == 42.0 and rows["nominal"]["ratio"] == pytest.approx(1.0)
    assert rows["off21"]["total"] == pytest.approx(0.25 * 1.2 + 0.75 * 2.0)
    assert rows["off21"]["ratio"] == pytest.approx((0.25 * 1.2 + 0.75 * 2.0) / (0.25 + 1.5))
    assert rows["off21"]["ratio_err"] == pytest.approx(np.std([1.2, 1.0], ddof=1) / np.sqrt(2))
    assert rows["off21"]["coinc_per_bunch"] == pytest.approx(0.25 * 2.2 + 0.75 * 3.0)
    run = tmp_path / "run"
    (run / "out").mkdir(parents=True)
    (run / "designs.json").write_text(json.dumps(specs))
    for j, r in enumerate(reps):
        (run / "out" / f"j{j:02d}.json").write_text(json.dumps(r))
    deadtime.main([str(run), str(tmp_path / "dt.tsv")])
    t = tables.read_tsv(tmp_path / "dt.tsv", text_cols=("design",))
    assert t["design"].tolist() == ["nominal", "off21"]
    with pytest.raises(ValueError):
        deadtime.merge([], specs)


# ---------------------------------------------------------------- figures
def test_figures(scan_dir, tmp_path_factory):
    out = tmp_path_factory.mktemp("fig")
    tables.main([str(scan_dir), "--scan-tsv", str(out / "s.tsv"), "--arms-tsv", str(out / "a.tsv")])
    dt = out / "dt.tsv"
    tables.write_tsv([dict(design="nominal", offset=42.0, ratio=1.0, ratio_err=0.0),
                      dict(design="o0", offset=0.0, ratio=0.9, ratio_err=0.02)], dt)
    pl = out / "pl.tsv"
    tables.write_tsv([dict(offset=0.0, ineff_T=1e-4, plane_gaps_mm="0/0.2"),
                      dict(offset=42.0, ineff_T=0.5e-4, plane_gaps_mm="0/0.2")], pl)
    figures.main([str(out / "png"), "--scan", str(out / "s.tsv"), "--arms", str(out / "a.tsv"), "--plane", str(pl),
                  "--deadtime", str(dt)])
    names = sorted(p.name for p in (out / "png").iterdir())
    assert names == ["offset_deadtime.png", "offset_finder.png", "offset_ineff_clip.png", "offset_ineff_notch.png",
                     "offset_ineff_t3wide.png", "offset_sectors.png"]


# ---------------------------------------------------------------- room (real Run 2 geometry)
def test_max_clean_offset():
    pts = [dict(offset=o, feasible=True, census_ok=o <= 20) for o in (30, 0, 10, 20, 40)]
    assert room_mod().max_clean_offset(pts) == 20
    assert room_mod().max_clean_offset([dict(offset=0, feasible=False, census_ok=True)]) is None


def room_mod():
    from crvdesign.studies.offset import room
    return room


@pytest.mark.fastsim
def test_fastsim_room_nominal():
    r = room_mod().room_scan([42.0], modes=("clip",))["clip"][0]
    assert r["feasible"] and r["census_ok"] and r["n_violations"] == 0 and r["extra_counters"] == 0
