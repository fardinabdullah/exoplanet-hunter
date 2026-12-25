"""Fake light curves shared by several test files."""

from dataclasses import replace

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


def add_waves(curve, waves):
    """Add sine waves to a light curve: (cycles per day, height)."""
    extra = sum(h * np.sin(2 * np.pi * f * curve.time + f) for f, h in waves)
    return replace(curve, flux=curve.flux + extra)
