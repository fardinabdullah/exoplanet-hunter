from dataclasses import replace

import numpy as np
import pytest

from exohunter.clean import clean, estimate_trend, normalise, remove_bad
from exohunter.download import LightCurve

DEPTH, DURATION, PERIOD = 0.01, 0.15, 3.0


def make_curve(seed=1, noise=5e-4, drift=0.005):
    """One fake sector: slow drift, noise and a box-shaped transit."""
    rng = np.random.default_rng(seed)
    time = np.arange(0, 27, 1 / 720)
    in_transit = np.abs((time - 1.5 + PERIOD / 2) % PERIOD - PERIOD / 2) < DURATION / 2
    flux = (1 + drift * np.sin(time / 1.5)) * (1 - DEPTH * in_transit)
    flux = 1000 * (flux + rng.normal(0, noise, len(time)))
    curve = LightCurve(
        time,
        flux,
        np.full(len(time), 1000 * noise),
        flux,
        np.zeros(len(time), int),
        np.ones(len(time), int),
    )
    return curve, in_transit


def test_bad_points_are_removed_and_input_is_unchanged():
    curve, _ = make_curve()
    flux, quality = curve.flux.copy(), curve.quality.copy()
    flux[3], quality[5], quality[7] = np.nan, 1, 1 << 11
    dirty = replace(curve, flux=flux, quality=quality)
    before = dirty.flux.copy()
    assert len(remove_bad(dirty, 1)) == len(curve) - 2  # bit 11 is not in the mask
    clean(dirty)
    np.testing.assert_array_equal(dirty.flux, before)


def test_each_sector_is_normalised_separately():
    curve, _ = make_curve()
    sector = np.where(curve.time < 13, 1, 2)
    flux = curve.flux * np.where(sector == 1, 1, 3)
    result = normalise(replace(curve, flux=flux, sector=sector))
    for number in (1, 2):
        assert np.median(result.flux[sector == number]) == pytest.approx(1)


def test_drift_is_removed_and_transit_depth_is_kept():
    curve, _ = make_curve()
    result = clean(curve)
    kept = np.isin(curve.time, result.curve.time)
    inside = make_curve()[1][kept]
    assert np.median(result.curve.flux[~inside]) == pytest.approx(1, abs=5e-5)
    depth = 1 - np.median(result.curve.flux[inside])
    assert depth == pytest.approx(DEPTH, rel=0.03)


def test_short_window_erases_the_transit_unless_it_is_masked():
    curve, inside = make_curve()

    def depth(**kwargs):
        result = clean(curve, window=0.15, **kwargs).curve
        return 1 - np.median(result.flux[inside[np.isin(curve.time, result.time)]])

    assert depth() < 0.5 * DEPTH
    assert depth(in_transit=inside) == pytest.approx(DEPTH, rel=0.05)


def test_only_upward_outliers_are_clipped():
    curve, _ = make_curve()
    flux = curve.flux.copy()
    flux[100] *= 1.02
    flux[200] *= 0.98
    result = clean(replace(curve, flux=flux))
    assert curve.time[100] not in result.curve.time
    assert curve.time[200] in result.curve.time


def test_log_counts_add_up():
    result = clean(make_curve()[0])
    assert result.log[0].remaining - sum(s.removed for s in result.log) == len(
        result.curve
    )


def test_trend_does_not_cross_gaps():
    time = np.concatenate([np.arange(0, 5, 0.01), np.arange(10, 15, 0.01)])
    flux = np.where(time < 7, 1.0, 2.0)
    np.testing.assert_allclose(estimate_trend(time, flux, 1.0, 0.5), flux)
