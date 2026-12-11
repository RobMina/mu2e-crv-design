"""The study drivers around the paired scan tool: the history reproduction scan (crvdesign.studies.history.scan), the
gap-free plane scan (crvdesign.studies.offset.plane_scan) and the chain-ends distances
(crvdesign.studies.offset_patterns.ends). Synthetic counters, tables and muons; both dtypes. No Mu2e inputs."""
from __future__ import annotations

import json
from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("crvfastsim.design.knobs", reason="needs mu2e-fastsim (crvfastsim): pip install -e .[fastsim]")

import fastsim_synthetic as SY                                           # noqa: E402
from crvdesign.kit import task as KT                                     # noqa: E402
from crvdesign.studies.history import scan as HS                         # noqa: E402
from crvdesign.studies.offset import plane_scan as PS                    # noqa: E402
from crvdesign.studies.offset_patterns import ends as EN                 # noqa: E402
from crvfastsim.design import fom as F                                   # noqa: E402
from crvfastsim.design import layout as L                                # noqa: E402
from crvfastsim.design import module as M                                # noqa: E402
from test_offset import _placed                                          # noqa: E402

pytestmark = pytest.mark.fastsim

DTYPES = ("float32", "float64")
GAPS = "double crs.gapSmall = 0.0;\ndouble crs.gapLarge = 0.2;\n"


@pytest.fixture
def counters(tmp_path):
    p = tmp_path / "crv_counters_test.txt"
    p.write_text(SY.COUNTERS)
    return str(p)


def _scan_args(out, pts, dtype, refs=("o000",)):
    return ["--out", str(out), "--muons", "x.npz", "--lookup-dir", "x", "--dtype", dtype, "--pe-scale", "1",
            "--kappa", "1", "--f-acc", "0.5", "--beta", "1", "--aging-c1", "1", "--aging-ref", "1",
            "--designs", str(pts), "--refs", *refs, "--save-p-miss"]


def _points(tmp_path):
    pts = [dict(label="o000", design=["layer_offset=0"]), dict(label="o030", design=["layer_offset=30"])]
    p = tmp_path / "pts.json"
    p.write_text(json.dumps(pts))
    return p


# ---------------------------------------------------------------- history reproduction scan
@pytest.mark.parametrize("dtype", DTYPES)
def test_history_scan_edits_keeps_a_sector_and_writes_denominators(counters, tmp_path, monkeypatch, dtype):
    mu = SY.muons(1500, seed=5)
    seen = {}

    def setup(a):
        ctx = SY.ctx(counters)
        seen["ctx"] = ctx
        return ctx, F.FomConfig(), mu

    monkeypatch.setattr(KT, "setup", setup)
    out = tmp_path / "job"
    out.mkdir()
    argv = ["--counters", counters, "--gap-modules", "5.0", "--only-sectors", "A", "--denominators", "--",
            *_scan_args(out, _points(tmp_path), dtype)]
    assert HS.main(argv) == 0
    info = json.loads((out / "repro.json").read_text())
    assert info["edits"]["crs.gapBetweenModules"]["new"] == 5.0 and info["kept"] == ["A"] and info["builds"] >= 2
    assert info["denominators"]
    assert KT.setup is setup and M.build.__module__ == "crvfastsim.design.module"        # patches undone
    summ = json.loads((out / "summary.json").read_text())
    assert summ["ref"] == ["o000"] and [r["label"] for r in summ["rows"]] == ["o000", "o030"]
    rows = {r["label"]: r for r in summ["rows"]}
    assert set(rows["o000"]["sectors"]) == {"A", "any"}                     # sector B dropped from the build
    ref = rows["o000"]["sectors"]["A"]["design"]
    assert ref["n"] > 0 and 0.0 <= ref["ineff"] <= 1.0 and ref["d"] == 0.0
    assert "d" in rows["o030"]["sectors"]["A"]["design"]
    lf = np.load(out / "layers_o030.npz")
    assert lf["bits"].shape == (len(mu["p"]), 1) and lf["sectors"].tolist() == ["A"]
    scan = json.loads((out / "scan.json").read_text())
    assert {r["label"] for r in scan["rows"]} == {"o000", "o030"}


def test_history_scan_refusals(counters, tmp_path, monkeypatch):
    with pytest.raises(SystemExit):
        HS.main(["--gap-modules", "5"])                                       # no "--"
    with pytest.raises(SystemExit, match="save-p-miss"):
        HS.main(["--counters", counters, "--denominators", "--", "--out", str(tmp_path)])
    placed = SimpleNamespace(placement=object())                            # only its placement is read
    monkeypatch.setattr(KT, "setup", lambda a: (SY.ctx(counters), placed, SY.muons(10)))
    args = _scan_args(tmp_path, _points(tmp_path), "float64")
    with pytest.raises(SystemExit, match="unplaced"):
        HS.main(["--counters", counters, "--", *args])


# ---------------------------------------------------------------- gap-free plane scan
@pytest.mark.parametrize("dtype", DTYPES)
def test_plane_builds_replace_only_the_scored_build(monkeypatch, dtype):
    dg = _placed(np.dtype(dtype))
    monkeypatch.setattr(L, "build", lambda design, text, yields=None, *a, **k: dg)
    stats = []
    with PS.plane_builds(stats):
        assert L.build(None, GAPS) is dg and stats == []                     # the gap-census build stays placed
        new = L.build(None, GAPS, {"T1": 1.0})
    assert L.build(None, GAPS) is dg                                         # restored
    assert len(stats) == 1 and stats[0]["top_sectors"] == ["T1", "T1F"]
    assert new.center.dtype == np.dtype(dtype) and (new.sector == 2).sum() == 2


def test_plane_scan_main_needs_one_scored_build(monkeypatch, tmp_path):
    from crvdesign import scan as S
    dg = _placed(np.float64)
    monkeypatch.setattr(L, "build", lambda design, text, yields=None, *a, **k: dg)
    calls = {"n": 1}

    def fake_main(argv):
        for _ in range(calls["n"]):
            L.build(None, GAPS, {"T1": 1.0})
        return 0

    monkeypatch.setattr(S, "main", fake_main)
    out = tmp_path / "plane_stats.json"
    assert PS.main([str(out), "--out", "x"]) == 0
    assert len(json.loads(out.read_text())["builds"]) == 1
    calls["n"] = 2
    with pytest.raises(SystemExit, match="2 scored builds"):
        PS.main([str(out), "--out", "x"])
    with pytest.raises(SystemExit):
        PS.main([])


# ---------------------------------------------------------------- chain-ends distances
def test_distances_by_hand():
    """One sector, one layer of two counters 50 mm wide side by side (across-counter extent -50..50), 1000 mm long."""
    dg = SimpleNamespace(sector=np.array([0, 0]), layer=np.array([0, 0]),
                         halflen=np.array([[10.0, 25.0, 500.0], [10.0, 25.0, 500.0]]),
                         center=np.array([[0.0, -25.0, 0.0], [0.0, 25.0, 0.0]]),
                         axes=np.array([np.eye(3)]))
    # muon 0 crosses counter 0 at across -40 (10 from the chain end), along 450 (50 from the end);
    # muon 1 crosses counter 1 at across +5, along 0; muon 2 crosses nothing
    idx = np.array([[0, 0], [1, 1]])
    pos = np.array([[-10.0, -15.0, 450.0, 10.0, -15.0, 440.0], [-10.0, -20.0, 0.0, 10.0, -20.0, 0.0]])
    out = EN.distances(dg, idx, pos, 3)
    assert out["d_len"].tolist() == [50.0, 500.0, np.inf] and out["d_side"].tolist() == [10.0, 45.0, np.inf]
    assert out["n_cross"].tolist() == [1, 1, 0] and out["n_near_len"].tolist() == [1, 0, 0]
    assert out["n_near_side"].tolist() == [1, 1, 0] and out["sec_len"].tolist() == [0, 0, -1]


@pytest.mark.parametrize("dtype", DTYPES)
def test_ends_main_on_synthetic_designs(counters, tmp_path, monkeypatch, dtype):
    mu = {k: (v.astype(dtype) if k != "p" else v) for k, v in SY.muons(1200, seed=9).items()}
    monkeypatch.setattr(KT, "setup", lambda a: (SY.ctx(counters), F.FomConfig(), mu))
    pts = _points(tmp_path)
    out = tmp_path / "ends"
    args = ["--out", str(out), "--muons", "x.npz", "--lookup-dir", "x", "--dtype", "float64", "--pe-scale", "1",
            "--kappa", "1", "--f-acc", "0.5", "--beta", "1", "--aging-c1", "1", "--aging-ref", "1",
            "--designs", str(pts), "--labels", "o000,o030"]
    assert EN.main(args) == 0
    for lab in ("o000", "o030"):
        e = np.load(out / f"ends_{lab}.npz")
        cov = e["n_cross"] > 0
        assert e["d_len"].shape == (1200,) and cov.any() and np.all(np.isinf(e["d_len"][~cov]))
        assert np.all(e["d_len"][cov] >= -1e-3) and np.all(e["d_side"][cov] >= -1e-3)
        assert set(e["names"].tolist()) == {"A", "B"} and e["stopped"].shape == (1200,)
    from crvfastsim.design import below as BL
    assert BL.stack_reach.__module__ == "crvfastsim.design.below"                     # patch undone
    with pytest.raises(SystemExit, match="not in the points"):
        EN.main(args[:-1] + ["o000,nope"])
