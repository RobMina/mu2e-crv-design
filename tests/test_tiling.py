"""crvdesign.plotting.tiling on the Run 2 layout (moved from mu2e-fastsim crv/tests/test_design_placement_run2.py):
the top-sector boundaries with and without close-up, and the nominal figure. Needs the public Offline geometry
files (crv_counters_v10, the external shielding and the hall); skipped where they cannot be found."""
from __future__ import annotations

import json

import pytest

pytest.importorskip("crvfastsim.design.knobs", reason="needs mu2e-fastsim (crvfastsim): pip install -e .[fastsim]")

from crvdesign.plotting import tiling as TP                              # noqa: E402
from crvfastsim import geometry as G                                     # noqa: E402
from crvfastsim.design import envelope as E                              # noqa: E402
from crvfastsim.design import layout as L                                # noqa: E402
from crvfastsim.design import module as M                                # noqa: E402

pytestmark = pytest.mark.fastsim

FILES = (M.RUN2_COUNTERS, E.UPSTREAM, E.DOWNSTREAM, E.HALL)
# crvd04 A: 6 layers, 42.38 mm counters
P39 = dict(n_layers=6, spare_layers=1, thickness=30.0, width=42.38, absorber=9.79, fiber_diameter=1.548,
           max_length=5984.0)


@pytest.fixture(scope="module")
def env():
    try:
        for f in FILES:
            G.find_counters(f)
    except FileNotFoundError as e:
        pytest.skip(str(e))


def test_close_up_removes_the_top_boundary_cracks(env):
    """crvd04 A (42.38 mm counters): without close-up the no-overshoot tiling leaves each top sector's end strip
    open in every layer (28-54 mm at T2|T3, T3|T4, T4|T5); with it every boundary is the stock module gap."""
    gap0 = float(G.parse_simpleconfig(L.read_text(M.RUN2_COUNTERS))["crs.gapBetweenModules"])
    for close, check in ((False, lambda g: max(g) > 25.0), (True, lambda g: max(abs(x) for x in g) <= gap0 + 0.5)):
        cfg = L.LayoutConfig(close_up=close)
        d = M.Design(**P39)
        dg = L.build(d, L.counters_text(d, L.Placement(), cfg=cfg), None, cfg)
        rows, nl = TP.top_boxes(dg)
        bnd = {(b["prev"], b["next"]): b["gap_mm_per_layer"] for b in TP.boundaries(rows, nl)}
        for pair in (("T2F", "T3"), ("T3F", "T4"), ("T4", "T5")):
            assert check(bnd[pair]), (close, pair, bnd[pair])


def test_tiling_plot_nominal(env, tmp_path):
    out = tmp_path / "run2.png"
    assert TP.main(["--out", str(out)]) == 0
    s = json.loads((tmp_path / "run2.json").read_text())
    assert out.stat().st_size > 10000 and s["n_layers"] == 4
    assert all(max(abs(x) for x in b["gap_mm_per_layer"]) < 5.0 for b in s["boundaries"])
