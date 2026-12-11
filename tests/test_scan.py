"""crvdesign.scan (moved from mu2e-fastsim's crvfastsim.design.scan): every design point paired per muon with the
reference points, on synthetic counters. No Mu2e inputs."""
from __future__ import annotations

import json

import numpy as np
import pytest

pytest.importorskip("crvfastsim.design.knobs", reason="needs mu2e-fastsim (crvfastsim): pip install -e .[fastsim]")

import fastsim_synthetic as SY                                           # noqa: E402
from crvdesign import scan as S                                          # noqa: E402
from crvdesign.kit import task as KT                                     # noqa: E402
from crvfastsim.design import fom as F                                   # noqa: E402

pytestmark = pytest.mark.fastsim


@pytest.fixture
def counters(tmp_path):
    p = tmp_path / "crv_counters_test.txt"
    p.write_text(SY.COUNTERS)
    return str(p)


def test_paired_difference():
    a = np.array([0.1, 0.2, np.nan, 0.4, 0.0], np.float32)
    b = np.array([0.0, 0.2, 0.3, np.nan, 0.1], np.float32)
    d, se, n = S.paired(a, b)
    diff = np.array([0.1, 0.0, -0.1])
    assert n == 3 and d == pytest.approx(diff.mean(), abs=1e-7)
    assert se == pytest.approx(diff.std(ddof=1) / np.sqrt(3), rel=1e-6)
    assert S.paired(a[:1], b[:1])[2] == 1 and np.isnan(S.paired(a[:1], b[:1])[0])


def test_scan_pairs_every_point_with_the_references(counters, tmp_path, monkeypatch):
    mu = SY.muons(2000, seed=24)
    ctx = SY.ctx(counters)
    monkeypatch.setattr(KT, "setup", lambda a: (ctx, F.FomConfig(), mu))
    pts = [dict(label="uniform", design=["layer_offset=42"]),
           dict(label="chevron", design=["layer_shift_1=20", "layer_shift_2=40", "layer_shift_3=20"]),
           dict(label="flat", design=["layer_offset=0"])]
    (tmp_path / "pts.json").write_text(json.dumps(pts))
    args = ["--out", str(tmp_path), "--muons", "x.npz", "--lookup-dir", "x", "--dtype", "float64",
            "--pe-scale", "1", "--kappa", "1", "--f-acc", "0.5", "--beta", "1", "--aging-c1", "1", "--aging-ref", "1",
            "--designs", str(tmp_path / "pts.json"), "--pe-thresholds", "12", "--refs", "uniform", "flat",
            "--save-p-miss"]
    assert S.main(args) == 0
    out = json.loads((tmp_path / "scan.json").read_text())
    rows = {r["label"]: r for r in out["rows"]}
    assert [r["label"] for r in out["rows"]] == ["uniform", "chevron", "flat"] and out["refs"] == ["uniform", "flat"]
    for lab, r in rows.items():
        assert set(r["paired"]) == {"uniform", "flat"} and set(r["paired"]["flat"]) == {"design", "12"}
        if lab != "chevron":                       # a reference against itself
            assert r["paired"][lab]["design"]["d_ineff"] == 0.0
        z = np.load(tmp_path / f"p_miss_{lab}.npz")
        for ref in ("uniform", "flat"):
            q = np.load(tmp_path / f"p_miss_{ref}.npz")
            for t in ("design", "12"):
                d, se, n = S.paired(z[t], q[t])
                assert r["paired"][ref][t]["d_ineff"] == pytest.approx(d, abs=1e-15)
        # the paired difference is the difference of the inefficiencies when no muon stops
        if r["stopped_fraction"] == 0.0 and rows["uniform"]["stopped_fraction"] == 0.0:
            assert r["paired"]["uniform"]["design"]["d_ineff"] == pytest.approx(
                r["inefficiency"] - rows["uniform"]["inefficiency"], abs=1e-6)
    assert rows["chevron"]["gap_census"]["layer_shifts_mm"] == [0.0, 20.0, 40.0, 20.0]


def test_scan_refuses_unknown_references(counters, tmp_path, monkeypatch):
    (tmp_path / "pts.json").write_text(json.dumps([dict(label="a", design=[])]))
    monkeypatch.setattr(KT, "setup", lambda a: pytest.fail("no scoring before the check"))
    args = ["--out", str(tmp_path), "--muons", "x", "--lookup-dir", "x", "--dtype", "float32", "--pe-scale", "1",
            "--kappa", "1", "--f-acc", "0.5", "--beta", "1", "--aging-c1", "1", "--aging-ref", "1",
            "--designs", str(tmp_path / "pts.json"), "--refs", "b"]
    with pytest.raises(SystemExit):
        S.main(args)
