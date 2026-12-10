"""Shared test setup: tests marked ``fastsim`` skip cleanly when mu2e-fastsim (crvfastsim) cannot be imported."""
from __future__ import annotations

import pytest

from crvdesign import have_crvfastsim

FLOAT_DTYPES = ("float32", "float64")


def pytest_collection_modifyitems(config, items):
    if have_crvfastsim():
        return
    skip = pytest.mark.skip(reason="needs mu2e-fastsim (crvfastsim): pip install -e .[fastsim]")
    for item in items:
        if "fastsim" in item.keywords:
            item.add_marker(skip)


@pytest.fixture(params=FLOAT_DTYPES)
def fdtype(request):
    """Both float precisions the simulation supports."""
    import numpy as np
    return np.dtype(request.param)
