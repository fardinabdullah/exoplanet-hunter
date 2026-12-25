import numpy as np
import pytest
from helpers import add_waves, fake_curve

import exohunter.search as search
from exohunter import plots
from exohunter.clean import clean, robust_sigma
from exohunter.config import load_config
from exohunter.search import (
    Signal,
    find_next,
    in_step,
    in_transit,
    is_wave,
    search_planets,
)
from exohunter.waves import bin_time, find_waves, fit_waves, remove_waves

PULSE = 1 / 0.189  # the pulsation of TIC 23229805, in cycles per day


def test_waves_are_found_with_the_right_speed_and_height():
    true = [(12.3456, 2e-3), (40.21, 1.5e-3), (PULSE, 7e-4)]
    curve = add_waves(fake_curve([]), true)
    waves = find_waves(curve.time, curve.flux)
    assert waves.freq == pytest.approx([f for f, _ in true], abs=0.002)
    heights = np.hypot(waves.sine, waves.cosine)
    # Each point is already an average here, so undo the correction for that.
    heights *= np.sinc(waves.freq * 10 / 1440)
    assert heights == pytest.approx([h for _, h in true], abs=5e-5)


def test_a_fast_wave_looks_smaller_in_long_averages():
    time = np.arange(0, 10, 1 / 1440)
    flux = 1e-3 * np.sin(2 * np.pi * 45 * time)
    middle, average, _ = bin_time(time, flux, 10)
    waves = fit_waves(middle, average, np.array([45.01]), 10 / 1440)
    assert np.ptp(average) < 0.9 * np.ptp(flux)
    np.testing.assert_allclose(waves.light(time), flux, atol=2e-5)


@pytest.mark.parametrize("seed", range(5))
def test_noise_has_no_waves(seed):
    curve = fake_curve([], seed=seed)
    assert len(find_waves(curve.time, curve.flux)) == 0


def test_one_round_takes_only_the_strongest_waves():
    curve = add_waves(fake_curve([]), [(12.3, 2e-3), (20.4, 1.2e-3), (33.3, 5e-4)])
    waves = find_waves(curve.time, curve.flux, share=0.5)
    assert sorted(waves.freq) == pytest.approx([12.3, 20.4], abs=0.01)


def test_removing_waves_keeps_the_transits():
    planet = (4.4, 1.2, 0.15, 1e-3)
    raw = add_waves(fake_curve([planet]), [(PULSE, 2e-3), (17.3, 1e-3)])
    before = clean(raw, in_transit=in_transit(raw.time, *planet[:3], 1.5))
    hidden = in_transit(before.curve.time, *planet[:3], 1.5)
    after = remove_waves(before, np.array([PULSE, 17.3]), hidden)
    assert robust_sigma(before.curve.flux) > 1e-3
    assert robust_sigma(after.curve.flux[~hidden]) == pytest.approx(5e-4, rel=0.08)
    inside = in_transit(after.curve.time, *planet[:3], 0.9)
    error = 5e-4 / np.sqrt(inside.sum())
    assert 1 - after.curve.flux[inside].mean() == pytest.approx(1e-3, abs=4 * error)
    np.testing.assert_allclose(after.before / after.trend, after.curve.flux)
    assert after.log[-1].name == "remove waves"


def test_a_pulsating_star_is_not_a_planet():
    raw = add_waves(fake_curve([]), [(PULSE, 7e-4), (2 * PULSE, 1e-4)])
    _, searches = search_planets(raw)
    assert not any(s.signal.detected for s in searches)


def test_a_planet_is_found_below_the_waves_of_its_star():
    raw = fake_curve([(5.3, 1.3, 0.17, 1e-3)])
    raw = add_waves(raw, [(PULSE, 1.5e-3), (17.3, 2e-3), (11.1, 6e-4)])
    cleaned, searches = search_planets(raw)
    found = [s.signal for s in searches if s.signal.detected]
    assert [s.period for s in found] == pytest.approx([5.3], abs=0.02)
    assert found[0].depth == pytest.approx(1e-3, abs=4 * found[0].depth_err)
    assert cleaned.log[-1].name == "remove waves"

    before, old, _ = find_next(raw, rounds=0)
    figure = plots.plot_waves(before, cleaned, [old, searches[0]], "Fake star")
    assert len(figure.axes) == 4
    assert plots.plot_spectrum(before.curve, "Fake star").axes[0].has_data()


@pytest.mark.parametrize("planet", [(0.9, 0.3, 0.08, 1e-2), (6.1, 2.0, 0.2, 8e-4)])
def test_a_real_dip_is_not_called_a_wave(planet):
    curve = add_waves(fake_curve([planet]), [(PULSE, 5e-4)])
    signal = Signal(*planet, 1e-5, 50, 10, 9, True)
    assert not is_wave(curve, signal)


def test_waves_in_step_with_an_orbit_are_kept():
    orbit = Signal(0.94, 0, 0.09, 0.01, 1e-5, 300, 15, 60, True)
    freq = np.array([1, 2, 9, 2.4, 30]) / orbit.period
    assert in_step(freq, [orbit], 80.0).tolist() == [True, True, True, False, False]


def test_the_light_of_a_close_orbit_is_not_removed():
    # A hot planet changes the star's light twice per orbit, like WASP-18 b.
    raw = add_waves(fake_curve([(0.94, 0.3, 0.09, 0.01)]), [(2 / 0.94, 4e-4)])
    cleaned, searches = search_planets(raw)
    assert searches[0].signal.detected
    assert "remove waves" not in [step.name for step in cleaned.log]


def test_a_deep_planet_survives_because_waves_are_removed_in_steps(monkeypatch):
    planet = (3.1, 1.0, 0.15, 3e-3)
    raw = add_waves(fake_curve([planet]), [(PULSE, 1.2e-2)])
    signal = find_next(raw)[1].signal
    assert signal.detected and signal.period == pytest.approx(planet[0], abs=0.01)
    # The transits also make small waves. Without steps we would remove them too.
    settings = load_config()
    settings["waves"]["round_share"] = 0
    monkeypatch.setattr(search, "load_config", lambda: settings)
    assert not find_next(raw)[1].signal.detected


def test_the_new_step_changes_nothing_for_a_quiet_star(monkeypatch):
    raw = fake_curve([(3.1, 1.0, 0.1, 0.004)])
    new = search_planets(raw)[1]
    settings = load_config()
    settings["waves"]["max_rounds"] = 0
    monkeypatch.setattr(search, "load_config", lambda: settings)
    assert [s.signal for s in search_planets(raw)[1]] == [s.signal for s in new]
