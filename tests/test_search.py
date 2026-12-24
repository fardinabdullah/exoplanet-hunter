from dataclasses import replace

import numpy as np
import pytest
from helpers import fake_curve

from exohunter.search import (
    Signal,
    correlated_noise,
    detection_efficiency,
    find_signal,
    is_leftover,
    measure,
    period_grid,
    phase_days,
    search_planets,
)


def test_phase_is_zero_at_every_transit():
    np.testing.assert_allclose(phase_days(np.array([1.0, 4, 7]), 3, 1), 0, atol=1e-12)


def test_period_grid_steps_never_smear_a_transit():
    baseline = 80.0
    periods = period_grid(baseline, 0.5, 40, oversample=4)
    shift = np.abs(np.diff(periods)) * baseline / periods[:-1]
    assert np.all(shift <= 1.01 * 0.076 * periods[:-1] ** (1 / 3) / 4)
    assert periods.min() == pytest.approx(0.5)
    assert periods.max() == pytest.approx(40)


def test_known_transit_is_recovered():
    signal = find_signal(fake_curve([(3.7, 1.2, 0.125, 0.002)])).signal
    assert signal.detected
    assert signal.period == pytest.approx(3.7, abs=0.005)
    assert abs(phase_days(np.array([signal.t0]), 3.7, 1.2)[0]) < 0.02
    assert signal.depth == pytest.approx(0.002, abs=4 * signal.depth_err)
    assert signal.duration == pytest.approx(0.125, rel=0.35)


@pytest.mark.parametrize("seed", range(5))
def test_pure_noise_is_not_detected(seed):
    assert not find_signal(fake_curve([], seed=seed)).signal.detected


def test_two_planets_are_found_one_after_the_other():
    planets = [(3.1, 1.0, 0.1, 0.004), (7.3, 2.5, 0.12, 0.003)]
    _, searches = search_planets(fake_curve(planets))
    found = [s.signal.period for s in searches if s.signal.detected]
    assert found == pytest.approx([3.1, 7.3], abs=0.02)


def test_correlated_noise_raises_the_uncertainty():
    white = fake_curve([], days=60)
    assert correlated_noise(white.time, white.flux, 0.125)[1] < 1.3
    drift = white.flux + 5e-4 * np.sin(white.time * 11)
    assert correlated_noise(white.time, drift, 0.125)[1] > 1.5


def test_measure_handles_a_transit_that_falls_in_a_gap():
    curve = fake_curve([])
    signal = measure(curve.select(curve.time < 5), 20.0, 10.0, 0.1, 9.0)
    assert not signal.detected


def test_edges_of_a_found_dip_are_not_a_new_planet():
    first = Signal(4.0, 1, 0.1, 0.1, 1e-4, 100, 20, 9, True)
    for period, leftover in [(4.005, True), (8.01, True), (2.0, True), (4.1, False)]:
        assert is_leftover(replace(first, period=period), [first], 50.0) == leftover


def test_sde_is_not_changed_by_a_rising_floor():
    rng = np.random.default_rng(1)
    power = rng.normal(5, 1, 5000)
    power[1000] += 20
    rising = power + np.linspace(0, 10, 5000)
    assert detection_efficiency(rising) == pytest.approx(
        detection_efficiency(power), rel=0.05
    )
