"""Tests of the granular-module study: replacement geometry, summary figures, the GP surrogate."""
from __future__ import annotations

import json

import numpy as np
import pytest

from crvdesign.studies.granular import figures as Fg
from crvdesign.studies.granular import geometry as G


# ----------------------------------------------------------------------------------------------------- geometry

def test_envelope_constants():
    assert G.SPAN == pytest.approx(822.84)
    assert G.STACK == pytest.approx(107.775)


def test_counter_offsets_rect():
    cg, span = G.counter_offsets(4, 10.0)
    assert cg == pytest.approx([0, 10, 20.2, 30.2])          # di-counters: no gap inside, 0.2 between
    assert span == pytest.approx(40.2)
    cg, span = G.counter_offsets(3, 10.0, "triangle")
    assert cg == [0, 5, 10] and span == 20


def test_run2_is_stock():
    g = G.family_geometry("run2")
    assert g["n"] == 16 and g["w"] == pytest.approx(51.34) and g["t"] == pytest.approx(19.80)
    assert g["height"] == pytest.approx(G.STACK)
    assert [a for _, a, _, _ in g["absorbers"]] == pytest.approx([9.525] * 3)
    assert g["off"] == pytest.approx(42.0)
    # layer j shifted by -42 j: the first counter edges
    assert [L[2][0][0] for L in g["layers"]] == pytest.approx([0, -42, -84, -126])
    # every layer spans the stock span
    for _, _, cnt in g["layers"]:
        assert cnt[-1][0] + cnt[-1][1] - cnt[0][0] == pytest.approx(G.SPAN)


@pytest.mark.parametrize("key", list(G.FAMILIES))
def test_families_fill_the_envelope(key):
    g = G.family_geometry(key)
    assert g["height"] == pytest.approx(G.STACK, abs=1e-9)
    _, prof, nl, stk, _, _ = G.FAMILIES[key]
    assert len(g["layers"]) == nl
    # the last layer covers the last stock layer's footprint
    assert g["layers"][-1][2][0][0] == pytest.approx(g["layers"][0][2][0][0] - 3 * 42.0)
    for _, _, cnt in g["layers"]:
        lo = min(c[0] for c in cnt)
        hi = max(c[0] + c[1] for c in cnt)
        assert hi - lo <= G.SPAN + 1e-9
        if prof == "rect":
            assert hi - lo == pytest.approx(G.SPAN)


def test_split_and_prisms():
    g = G.family_geometry("split8")
    assert g["t"] == pytest.approx(9.9) and len(g["absorbers"]) == 3
    assert [L[2][0][0] for L in g["layers"]] == pytest.approx([0, 0, -42, -42, -84, -84, -126, -126])
    p = G.family_geometry("tri20")
    assert p["n"] == 40 and p["w"] == 40.0
    assert {o for _, _, o in p["layers"][0][2]} == {1, -1}
    with pytest.raises(ValueError):
        G.module_geometry("rect", 6, "split", 16)
    with pytest.raises(ValueError):
        G.module_geometry("rect", 4, "uniform", 16, thickness=40.0)
    with pytest.raises(ValueError):
        G.module_geometry("hex", 4, "uniform", 16)


# ------------------------------------------------------------------------------------------------- figures

def _rank():
    mods = [dict(module=f"T{i}.m0", gain=1e-5 / (i + 1), gain_err=2e-6, pmiss_gap_edge=0.9, pmiss_sum=1.0)
            for i in range(4)]
    greedy = [dict(module=m["module"], gain=1e-5 * (1 - 0.5 ** (i + 1)), gain_err=2e-6) for i, m in enumerate(mods)]
    return dict(inefficiency=1e-4, modules=mods, greedy=greedy)


def _boxes():
    return [dict(module=f"T{i}.m0", sector=f"T{i}", lo=[0, 2500, 1000 * i], hi=[800, 2600, 1000 * i + 900])
            for i in range(4)] + [dict(module="R1.m0", sector="R1", lo=[900, 0, 0], hi=[1000, 2000, 900])]


def _curves():
    return [dict(label=lab, n_swapped=n, inefficiency=1e-4 - d * n, delta_inefficiency=-d * n,
                 delta_inefficiency_err=1e-6, dtype=dt)
            for lab, d in (("rect32", 1e-7), ("split8_k6", 2e-7)) for n in (1, 2, 4) for dt in ("float64", "float32")]


def _deadtime():
    return {"designs": {f"rect32_n{n}": dict(ratio=1 + 0.1 * n, ratio_err=0.05) for n in (1, 2, 4)}
            | {"splitA": dict(ratio=1.2, ratio_err=0.1, indicative=True)}, "split_alias": {"s1": "splitA"}}


def _study(tmp_path, fam, n=12, seed=0):
    rng = np.random.default_rng(seed)
    knobs = [dict(name="n", min=1, max=10, type="int"), dict(name="w", min=20.0, max=50.0, type="float")]
    rows = []
    for i in range(n):
        k, w = int(rng.integers(1, 11)), float(rng.uniform(20, 50))
        rows.append(dict(config=f"s{i}" if fam == "split" else f"{fam}{i}", n=k, w=w,
                         inefficiency=1e-4 * (1 - 0.01 * k) * w / 35, cost=1 + 0.01 * k, ly_margin=w / 35))
    p = tmp_path / f"pareto_{fam}.json"
    p.write_text(json.dumps(dict(knobs=knobs, rows=rows)))
    return p


def test_curve_points():
    x, y, e = Fg.curve_points(_curves(), "rect32")
    assert x.tolist() == [1, 2, 4] and y == pytest.approx([1e-7, 2e-7, 4e-7]) and e == pytest.approx([1e-6] * 3)


def test_load_studies_and_stars(tmp_path):
    p1, p2 = _study(tmp_path, "rect"), _study(tmp_path, "split", seed=1)
    twin = tmp_path / "pareto_rect_dt.json"
    twin.write_text(p1.read_text())
    st = Fg.load_studies([p1, p2, twin])
    assert set(st) == {"rect", "split"} and len(st["rect"]["rows"]) == 24
    assert all(r["study"] == "rect" for r in st["rect"]["rows"])
    rows = [dict(inefficiency=3, cost=1.0, ly_margin=1.2), dict(inefficiency=1, cost=1.2, ly_margin=1.0),
            dict(inefficiency=0.5, cost=1.0, ly_margin=0.9)]
    best, inb = Fg.pick_stars(rows, "cost", 1.05)
    assert best["inefficiency"] == 1 and inb["inefficiency"] == 3
    assert Fg.pick_stars(rows, "cost", 0.5)[1] is None
    assert Fg.pick_stars(rows[2:], "cost", 2) == (None, None)


def test_figures(tmp_path):
    rank, curves, dt = _rank(), _curves(), _deadtime()
    studies = Fg.load_studies([_study(tmp_path, "rect"), _study(tmp_path, "split", seed=1)])
    names = {"rect32": "rect32"}
    outs = [Fg.fig_cross_sections(tmp_path / "x.png"),
            Fg.fig_ranking(rank, tmp_path / "r.png"),
            Fg.fig_swap_map(_boxes(), ["T0.m0", "T2.m0"], tmp_path / "m.png"),
            Fg.fig_gain(rank, curves, tmp_path / "g.png", dt, names),
            Fg.fig_families(studies, tmp_path / "f.png", 1e-4),
            Fg.fig_deadtime(dt, tmp_path / "d.png", 1e-4, studies, curves, names)]
    for p in outs:
        assert p.exists() and p.stat().st_size > 1000


def test_gp_and_cli(tmp_path):
    pytest.importorskip("sklearn")
    from crvdesign.plotting.gp import gp_predict, sample_box, usable_rows
    files = [_study(tmp_path, "rect", 15), _study(tmp_path, "split", 15, seed=1)]
    st = Fg.load_studies(files)["rect"]
    pred, n = gp_predict(st["knobs"], st["rows"], ("inefficiency", "cost"), n_sample=500)
    assert n == 15 and pred["inefficiency"].shape == (500,)
    assert (pred["inefficiency"] > 0).all()
    assert pred["cost"].min() > 0.9 and pred["cost"].max() < 1.2
    S = sample_box(st["knobs"], 200, np.random.default_rng(1))
    assert (S[:, 0] == np.round(S[:, 0])).all() and S[:, 0].min() >= 1 and S[:, 0].max() <= 10
    assert len(usable_rows([dict(a=1.0), dict(a=float("nan")), dict(a=0.0)], ("a",))) == 1
    with pytest.raises(ValueError):
        gp_predict(st["knobs"], st["rows"][:1], ("cost",))
    (tmp_path / "rank.json").write_text(json.dumps(_rank()))
    (tmp_path / "boxes.json").write_text(json.dumps(_boxes()))
    (tmp_path / "curves.json").write_text(json.dumps(_curves()))
    (tmp_path / "dt.json").write_text(json.dumps(_deadtime()))
    Fg.main([str(tmp_path / "figs"), "--rank", str(tmp_path / "rank.json"), "--boxes", str(tmp_path / "boxes.json"),
             "--curves", str(tmp_path / "curves.json"), "--deadtime", str(tmp_path / "dt.json"),
             "--dt-name", "rect32=rect32", "--gp-samples", "300", "--pareto", *map(str, files)])
    made = sorted(p.name for p in (tmp_path / "figs").iterdir())
    assert made == sorted(["granular_cross_sections.png", "granular_ranking.png", "granular_swap_map.png",
                           "granular_gain.png", "granular_families.png", "granular_pareto_cost.png",
                           "granular_deadtime_mc.png"])
