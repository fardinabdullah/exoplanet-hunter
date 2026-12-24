"""Check that the main science libraries load and work on this machine."""

import importlib

import batman
import numpy as np
import pytest


@pytest.mark.parametrize("name", ["lightkurve", "astroquery", "emcee", "corner"])
def test_library_imports(name):
    importlib.import_module(name)


def test_batman_depth_without_limb_darkening_is_radius_ratio_squared():
    params = batman.TransitParams()
    params.t0, params.per, params.rp, params.a = 0.0, 3.0, 0.1, 9.0
    params.inc, params.ecc, params.w = 90.0, 0.0, 90.0
    params.limb_dark, params.u = "uniform", []
    time = np.linspace(-0.2, 0.2, 201)
    flux = batman.TransitModel(params, time).light_curve(params)
    assert flux.max() == pytest.approx(1.0)
    assert 1 - flux.min() == pytest.approx(0.01, rel=1e-6)
