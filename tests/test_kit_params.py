"""The crv_design kit's parameters and metrics for the simulation's design features (below, layer shifts and offsets,
placement, slope windows, profiles): the kit-level halves of mu2e-fastsim tests whose simulation halves stay there
(crv/tests/test_design_{below,layer_shifts,offset,placement,slope_windows,triangle}.py). Synthetic inputs only."""
from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("crvfastsim.design.knobs", reason="needs mu2e-fastsim (crvfastsim): pip install -e .[fastsim]")

import fastsim_placement_world as PW                                     # noqa: E402
import fastsim_synthetic as SY                                           # noqa: E402
from crvdesign.kit import task as KT                                     # noqa: E402
from crvdesign.kit import uva as KU                                      # noqa: E402
from crvfastsim.design import below as BL                                # noqa: E402
from crvfastsim.design import fom as F                                   # noqa: E402
from crvfastsim.design import module as M                                # noqa: E402
from crvfastsim.design import placement as P                             # noqa: E402
from kit_plugin import use_plugin                                        # noqa: E402
from mu2efastsim.endpoints import parameters as PR                       # noqa: E402
from mu2efastsim.endpoints import plugins                                # noqa: E402

pytestmark = pytest.mark.fastsim

CHEVRON = (0.0, 20.0, 40.0, 20.0)
V_PATTERN = (0.0, 30.0, 30.0, 0.0)


@pytest.fixture(autouse=True)
def _crvdesign_plugin(monkeypatch):
    use_plugin(monkeypatch, KT)
    yield
    plugins.by_task.cache_clear()


@pytest.fixture
def counters(tmp_path):
    p = tmp_path / "crv_counters_test.txt"
    p.write_text(SY.COUNTERS)
    return str(p)


def test_below_replicas_are_the_kit_default(tmp_path):
    """From test_design_below.py: the kit's below model is the simulation's replica default."""
    g = tmp_path / "w.gdml"
    g.write_text("<gdml/>")
    assert KT.BELOW_REPLICAS == BL.REPLICAS
    assert KT.below_config(str(g)).mode == "replicas" and KT.below_config("") is None


def test_layer_shift_params():
    """From test_design_layer_shifts.py."""
    assert set(KT.SHIFT_KNOBS) <= set(KT.FLOAT_KNOBS) and "layer_shift_span_mm" in KT.CENSUS_METRICS
    assert KT.design_dict(["layer_shift_1=30", "layer_shift_2=30.0", "layer_shift_3=0", "layer_offset="]) == \
        {"layer_shifts": (0.0, 30.0, 30.0, 0.0)}
    assert M.Design(**KT.design_dict(["layer_shift_1=30", "layer_shift_2=30", "layer_shift_3=0"])).layer_shifts == \
        V_PATTERN
    with pytest.raises(ValueError):
        KT.design_dict(["layer_shift_1=30", "layer_shift_2=30"])
    assert all(f"{k}=@p_{k}@" in KT.BODY for k in KT.SHIFT_KNOBS)
    base = {"task": "crv_design"}
    assert "clip_shield" in KT.OFFSET_ENDS and KU.validate({**base, "place_offset_ends": "clip_shield"})[
        "place_offset_ends"] == "clip_shield"
    assert KT.placement_config("first", 0, 3, 120, 500, "", 1.0, "clip_shield").offset_ends == "clip_shield"
    p = KU.validate({**base, "layer_shift_1": 30.0, "layer_shift_2": -30.0, "layer_shift_3": 0.0})
    assert (p["layer_shift_1"], p["layer_shift_2"]) == (30.0, -30.0)
    for bad in ({"layer_shift_1": 30.0}, {"layer_shift_1": 1.0, "layer_shift_2": 2.0, "layer_shift_3": 3.0,
                                          "layer_offset": 30.0},
                {"layer_shift_1": 1.0, "layer_shift_2": 2.0, "layer_shift_3": 3.0, "n_layers": 5},
                {"layer_shift_1": 501.0, "layer_shift_2": 0.0, "layer_shift_3": 0.0}):
        with pytest.raises(ValueError):
            KU.validate({**base, **bad})


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_layer_shift_census_metrics(counters, dtype):
    """From test_design_layer_shifts.py: the pattern census flattened into the kit's metrics."""
    r = F.evaluate(M.Design(layer_shifts=CHEVRON), SY.muons(3000), SY.ctx(counters), dtype=dtype)
    m = KT.metrics_of(r)
    assert m["layer_shift_span_mm"] == 40.0 and m["gap_census_ok"] == 1.0


def test_layer_offset_params():
    """From test_design_offset.py."""
    assert "layer_offset" in KT.FLOAT_KNOBS and "place_tie_walls" in KT.PLACE and KT.DEFAULTS["place_tie_walls"] == 0
    assert KT.design_dict(["layer_offset=30.0", "width="]) == {"layer_offset": 30.0}
    assert "layer_offset=@p_layer_offset@" in KT.BODY and "--place-tie-walls @p_place_tie_walls@" in KT.BODY
    assert KT.placement_config("first", 0, 3, 120, 500, "", 1.0).tie_walls
    assert not KT.placement_config("first", 0, 3, 120, 500, "").tie_walls
    assert KT.OFFSET_ENDS == P.OFFSET_ENDS and "--place-offset-ends @p_place_offset_ends@" in KT.BODY
    assert KT.placement_config("first", 0, 3, 120, 500, "", 1.0, "notch").offset_ends == "notch"
    assert KT.placement_config("first", 0, 3, 120, 500, "").offset_ends == "strict"
    p = PR.validate("crv_design", {"task": "crv_design", "layer_offset": 30.0, "place_tie_walls": 1.0},
                    KT.PARAMS, KT.DEFAULTS)
    assert p["layer_offset"] == 30.0 and p["place_tie_walls"] == 1
    assert PR.validate("crv_design", {"task": "crv_design", "place_offset_ends": "clip"}, KT.PARAMS,
                       KT.DEFAULTS)["place_offset_ends"] == "clip"
    for bad in ({"layer_offset": -1.0}, {"layer_offset": 501.0}, {"place_tie_walls": 2.0},
                {"place_offset_ends": "trim"}):
        with pytest.raises(ValueError):
            PR.validate("crv_design", {"task": "crv_design", **bad}, KT.PARAMS, KT.DEFAULTS)


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_layer_offset_census_metrics(counters, dtype):
    """From test_design_offset.py: no census metrics without an offset; with one, the census flattened."""
    mu = SY.muons(3000)
    base = F.evaluate(M.Design(), mu, SY.ctx(counters), dtype=dtype)
    assert not set(KT.CENSUS_METRICS) & set(KT.metrics_of(base))
    m = KT.metrics_of(F.evaluate(M.Design(layer_offset=30.0), mu, SY.ctx(counters), dtype=dtype))
    assert m["layer_offset_mm"] == 30.0 and m["gap_census_ok"] == 1.0 and m["offset_extension_counters"] == 0.0


def test_placement_params():
    """From test_design_placement.py."""
    assert KT.PLACE_POLICIES == P.POLICIES
    assert KT.placement_config("", 60, 3, 120, 500, "") is None
    c = KT.placement_config("each", 60, 3, 120, 500, "thin:u:Outer CRV-U:10")
    assert c.stagger_mm == (60.0, 50.0, 40.0, 30.0, 20.0, 10.0, 0.0) and c.remedies[0].min_thickness == 10.0
    assert KT.placement_config("first", 0, 3, 120, 500, "").stagger_mm == (0.0,)
    assert KT.placement_config("first", 45, 3, 120, 500, "").stagger_mm == (45.0, 35.0, 25.0, 15.0, 5.0, 0.0)  # a knob
    assert "placement_stagger_mm" in KT.PLACEMENT_METRICS and "placement_stagger_mm" in KT.METRICS
    assert KT.remedy_words("move:top:T1,T2,T3:0,0,1:50; thin:u:Outer CRV-U|Inner CRV-U:10;"
                           "movethin:b:T1,E1:0,0,1:60:Outer CRV-U:10") == [
        "move:top:T1,T2,T3:0,0,1:50", "thin:u:Outer CRV-U|Inner CRV-U:10", "movethin:b:T1,E1:0,0,1:60:Outer CRV-U:10"]
    for bad in ("move:top:T1:0,0:50", "shift:x:T1:1", "thin:u:x:10;thin:u:y:5"):
        with pytest.raises(ValueError):
            KT.remedy_words(bad)


@pytest.mark.parametrize("dtype", [np.float64, np.float32])
def test_placed_variant_metrics(tmp_path, dtype):
    """From test_design_placement.py: the placement and its variants flattened into the kit's metrics."""
    paths, cfg = PW.world(tmp_path)
    rem = (P.Remedy("thin", sheets="type2", min_thickness=5.0),
           P.Remedy("move", sectors=("A",), direction=(0, 0, 1), max_mm=600.0, step=50.0))
    cfg = P.PlacementConfig(upstream=cfg.upstream, downstream=cfg.downstream, hall=cfg.hall, stagger_mm=(0.0,),
                            remedies=rem)
    fc = F.FomConfig(placement=cfg, finder_cuts=False, stack_range=False)
    r = F.evaluate(PW.THICK, PW.muons(), PW.ctx(paths["counters"]), fc, dtype=dtype)
    m = KT.metrics_of(r)
    assert m["placement_feasible"] == 1.0 and m["placement_shield_modified"] == 1.0 and m["placement_n_variants"] == 3
    assert m["placement_stagger_mm"] == r["placement"]["stagger_mm"] == 0.0              # the one candidate
    plain = F.evaluate(PW.THICK, PW.muons(), PW.ctx(paths["counters"]),
                       F.FomConfig(finder_cuts=False, stack_range=False), dtype=dtype)
    assert not set(KT.PLACEMENT_METRICS) & set(KT.metrics_of(plain))


def test_slope_window_param():
    """From test_design_slope_windows.py."""
    assert KT.slope_windows("") == () and KT.slope_windows(None) == ()
    assert KT.slope_windows("T3=-6:6, R1=-5.5:5.") == (("T3", -6.0, 6.0), ("R1", -5.5, 5.0))
    for bad in ("T3=6:-6", "T3=-6", "T3:-6:6", "t3=-6:6", "T3=-6:6,T3=-5:5", "T3=a:6", "T3=-6:6:7"):
        with pytest.raises(ValueError):
            KT.slope_windows(bad)
    assert "slope_windows" in KT.FIXED and KT.DEFAULTS["slope_windows"] == ""
    assert "--slope-windows @p_slope_windows@" in KT.BODY
    p = PR.validate("crv_design", {"task": "crv_design", "slope_windows": "T3=-6:6"}, KT.PARAMS, KT.DEFAULTS)
    assert p["slope_windows"] == "T3=-6:6"
    assert PR.validate("crv_design", {"task": "crv_design"}, KT.PARAMS, KT.DEFAULTS)["slope_windows"] == ""


def test_profile_param():
    """From test_design_triangle.py."""
    assert KT.PROFILES == M.PROFILES and "profile" in KT.PARAMS and KT.DEFAULTS["profile"] == ""
    assert KT.design_dict(["profile=triangle", "width=42.38"]) == {"profile": "triangle", "width": 42.38}
    p = {"task": "crv_design", "n_layers": 5.0}
    assert KU.validate(p)["profile"] == "" and KU.validate({**p, "profile": "rect"})["profile"] == "rect"
    for bad in ({"profile": "triangle"}, {"profile": "hexagon"},       # triangles need table_mode native
                {"profile": "triangle", "table_mode": "native"},       # ... and a counter that names a table set
                {"profile": "triangle", "table_mode": "native", "thickness": 25.0, "width": 42.38,
                 "fiber_diameter": 1.548}):
        with pytest.raises(ValueError):
            KU.validate({**p, **bad})
    tri = {**p, "profile": "triangle", "table_mode": "native", "thickness": 30.0, "width": 42.38,
           "fiber_diameter": 1.548, "interlock": 1.0}
    assert KU.validate(tri)["interlock"] == 1.0
