"""Design optimization studies of the Mu2e Cosmic Ray Veto (CRV) with the mu2e-fastsim fast simulation.

Subpackages:
  plotting  figures shared by the studies (Pareto/density plot)
  studies   one subpackage per study family; each has its own README.md

The simulation of a given CRV design (geometry, optics, muon samples, veto and deadtime models) lives in
mu2e-fastsim (package ``crvfastsim``), an optional dependency: ``pip install -e .[fastsim]``.
"""
from __future__ import annotations

__version__ = "0.1.0"

# The mu2e-fastsim commit this package is checked against: the pin of the ``fastsim`` extra in pyproject.toml (a test
# keeps the two equal) and the default code ref of the kit task's mu2e-fastsim snapshot (crvdesign.kit.uva).
FASTSIM_COMMIT = "0c828db46e9320aaacbf38388ab68fa9a70eca32"


def have_crvfastsim() -> bool:
    """True when the simulation side (crvfastsim from mu2e-fastsim) can be imported."""
    try:
        import crvfastsim  # noqa: F401
    except Exception:   # ImportError, or a broken optional dependency inside crvfastsim
        return False
    return True
