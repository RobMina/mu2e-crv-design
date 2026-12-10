"""Tests of the whole-CRV module-design study: the board, tiling areas, figures."""
from __future__ import annotations

import json
import math

import numpy as np
import pytest

from crvdesign.studies.module import board as B
from crvdesign.studies.module import figures as Fm
from crvdesign.studies.module import tiling as T

KNOB_COLS = ["config", *B.KNOBS]
ALLK_COLS = ["config", "k", "placement_feasible", "shield_modified", "ly_margin", "cost", "ineff_float64",
             "ineff_float32", "deadtime_model_float64"]


def _tsv(path, cols, rows):
    path.write_text("\n".join(["\t".join(cols)] + ["\t".join(str(v) for v in r) for r in rows]) + "\n")
    return path


def _board_files(tmp_path):
    knobs = _tsv(tmp_path / "knobs.tsv", KNOB_COLS, [
        ["A", 6, 1, 30.0, 42.38, 5984, 9.79, 0.0, 1.548],
        ["B", 6, 1, 30.0, 44.92, 5517, 22.28, 0.0, 1.672],
    ])
    allk = _tsv(tmp_path / "allk.tsv", ALLK_COLS, [
        ["run2", 3, 1, 0, 1.0, 1.0, 1.0e-4, 1.0e-4, 0.010],
        ["A", 4, 1, 0, 1.2, 1.3, 2.0e-5, 2.00001e-5, 0.008],
        ["A", 5, 1, 0, 1.2, 1.3, 6.0e-5, 6.0e-5, 0.004],
        ["B", 5, 1, 0, 1.1, 1.2, 5.0e-5, 5.00002e-5, 0.006],
        ["B", 6, 0, 0, 1.1, 1.2, 1.0e-6, "", 0.006],        # not placed
        ["C", 5, 1, 0, 0.8, 1.0, 1.0e-6, 1.0e-6, 0.001],    # no knobs row, light-yield margin < 1
    ])
    return knobs, allk


def test_join_and_roundtrip(tmp_path):
    knobs, allk = _board_files(tmp_path)
    rows = B.join(knobs, allk, run2_config="run2")
    assert len(rows) == 6
    r2 = rows[0]
    assert r2["n_layers"] == 4 and r2["thickness"] == pytest.approx(19.80) and r2["k"] == 3.0
    assert rows[1]["width"] == pytest.approx(42.38) and rows[1]["ineff_f64"] == pytest.approx(2e-5)
    assert math.isnan(rows[4]["ineff_f32"]) and math.isnan(rows[5]["n_layers"])
    B.write_board(rows, tmp_path / "board.tsv")
    back = B.read_board(tmp_path / "board.tsv")
    assert back[1]["config"] == "A" and back[1]["width"] == pytest.approx(42.38)
    assert math.isnan(back[4]["ineff_f32"])


def test_feasible_best_precision(tmp_path):
    rows = B.join(*_board_files(tmp_path), run2_config="run2")
    assert [B.feasible(r) for r in rows] == [True, True, True, True, False, False]
    best = B.best_by_k(rows)
    assert list(best) == [3.0, 4.0, 5.0]
    assert best[5.0]["config"] == "B" and best[4.0]["config"] == "A"
    assert B.best_by_k(rows, ly_min=0.5)[5.0]["config"] == "C"
    p = B.precision(rows)
    assert p["n"] == 5
    assert p["max_abs_rel"] == pytest.approx(5e-6, rel=1e-3)
    s = B.summary(rows)
    assert s["designs"] == 4 and s["rows"] == 6 and s["feasible_rows"] == 4
    assert s["best_by_k"]["5"]["config"] == "B"


def test_board_cli(tmp_path):
    knobs, allk = _board_files(tmp_path)
    B.main(["join", str(knobs), str(allk), str(tmp_path / "board.tsv"), "--run2-config", "run2"])
    B.main(["summary", str(tmp_path / "board.tsv"), "--out", str(tmp_path / "s.json")])
    s = json.loads((tmp_path / "s.json").read_text())
    assert s["feasible_rows"] == 4


def test_area_by_layers():
    c = np.array([[4, 4, 3], [2, 0, 1], [4, 3, 0]])
    a = T.area_by_layers(c, 4, grid_mm=1000.0)          # 1 m2 cells
    assert a == dict(full=3.0, one_short=2.0, two_short=2.0)


def test_parse_design(tmp_path):
    assert T.parse_design("run2") == ("run2", {})
    assert T.parse_design('a={"n_layers": 6}') == ("a", {"n_layers": 6})
    f = tmp_path / "d.json"
    f.write_text('{"width": 40}')
    assert T.parse_design(f"b={f}") == ("b", {"width": 40})


@pytest.mark.fastsim
def test_run2_tiling():
    r = T.design_tiling()
    assert r["n_layers"] == 4
    a = r["area_m2"]
    assert a["full"] > 10 * (a["one_short"] + a["two_short"]) > 0
    assert all(len(b["gap_mm_per_layer"]) == 4 for b in r["boundaries"])


def test_poisson_band():
    assert Fm.poisson_band(0) == (0.0, 1.0)
    assert Fm.poisson_band(4) == (2.0, 6.0)


def test_figures(tmp_path):
    run2 = {"n_layers": 4, "thickness": 19.8, "width": 51.34, "absorber": 9.53, "fiber_diameter": 1.4}
    a = {"n_layers": 6, "thickness": 30.0, "width": 42.38, "absorber": 9.79, "fiber_diameter": 1.548}
    assert Fm.stack_height(run2) == pytest.approx(4 * 19.8 + 3 * 9.53)
    outs = [Fm.fig_cross_sections([("Run 2", run2, "rect"), ("A", a, "rect"), ("A prisms", a, "tri")],
                                  tmp_path / "x.png")]
    rows = B.join(*_board_files(tmp_path), run2_config="run2")
    outs.append(Fm.fig_board(rows, tmp_path / "b.png", reference=(1e-4, 0.01)))
    allk = {"series": {n: {"rows": [dict(k=k, ineff=f * 10 ** -k, err=f * 1e-6, covered=f * 0.5 * 10 ** -k,
                                         covered_err=f * 1e-7) for k in range(1, 6)], "uncovered_frac": f * 1e-5}
                       for n, f in (("Run 2", 1.0), ("A", 0.5))}}
    outs.append(Fm.fig_allk(allk, tmp_path / "k.png"))
    outs.append(Fm.fig_checks([{"title": "rectangles", "rows": [["Run 2", 1, 0.0], ["D1", 43, 42.0]]},
                               {"title": "prisms", "rows": [["P1", 3, 2.7, 1.0], ["P2", 0, 0.5, 0.2]],
                                "extra_label": "fast model, data timing"}], tmp_path / "c.png"))
    for p in outs:
        assert p.exists() and p.stat().st_size > 1000


def test_figures_cli(tmp_path):
    d = tmp_path / "a.json"
    d.write_text(json.dumps({"n_layers": 6, "thickness": 30.0, "width": 42.38, "absorber": 9.79,
                             "fiber_diameter": 1.548}))
    knobs, allk = _board_files(tmp_path)
    B.write_board(B.join(knobs, allk, "run2"), tmp_path / "board.tsv")
    (tmp_path / "checks.json").write_text(json.dumps({"panels": [{"rows": [["D1", 4, 3.5]]}]}))
    Fm.main([str(tmp_path / "f"), "--design", f"A={d}", "--design", f"A prisms={d}", "--prism", "A prisms",
             "--board", str(tmp_path / "board.tsv"), "--checks", str(tmp_path / "checks.json")])
    assert sorted(p.name for p in (tmp_path / "f").iterdir()) == ["module_board.png", "module_checks.png",
                                                                   "module_cross_sections.png"]
