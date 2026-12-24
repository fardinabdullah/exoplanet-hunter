"""Fake light curves shared by several test files."""

import numpy as np

from exohunter.download import LightCurve
from exohunter.search import in_transit


def fake_curve(planets, noise=5e-4, days=27.0, seed=0, minutes=10):
    """Return white noise with box transits: (period, t0, duration, depth)."""
    rng = np.random.default_rng(seed)
    time = np.arange(0, days, minutes / 1440)
    flux = np.ones(len(time))
    for period, t0, duration, depth in planets:
        flux[in_transit(time, period, t0, duration)] -= depth
    flux += rng.normal(0, noise, len(time))
    whole = np.zeros(len(time), int)
    return LightCurve(time, flux, np.full(len(time), noise), flux, whole, whole + 1)
