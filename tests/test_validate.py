from types import SimpleNamespace

import numpy as np
import pytest
from helpers import fake_curve

from exohunter import inject as injection
from exohunter.download import Star
from exohunter.inject import inject, is_recovered, orbit_and_duration, upside_down
from exohunter.search import Signal
from exohunter.validate import match

SUN = Star(1, 9, 5772, 100, 1.0, 0.05, 1.0, 0.05)


def planet(period):
    return SimpleNamespace(signal=SimpleNamespace(period=period))


@pytest.mark.parametrize(
    ("published", "status"),
    [(4.0, "found"), (8.0, "wrong multiple"), (2.0, "wrong multiple"), (5.0, "missed")],
)
def test_match(published, status):
    assert match(published, [planet(9.7), planet(4.001)], 0.01)[1] == status


def test_match_prefers_the_correct_period():
    right = planet(8.0)
    assert match(8.0, [planet(4.0), right], 0.01) == (right, "found")


def test_injected_planet_has_the_right_depth_and_changes_nothing_else():
    raw = fake_curve([], noise=1e-9)
    curve, duration = inject(raw, SUN, 10.0, 5.0, 2.5, 0.0)
    dip = 1 - curve.flux / raw.flux
    assert dip.max() == pytest.approx((10 / 109.1) ** 2, rel=0.25)  # limb darkening
    assert np.all(raw.flux > 0.999)
    near = np.abs((raw.time - 2.5 + 2.5) % 5 - 2.5) < duration / 2 + 0.01
    np.testing.assert_allclose(dip[~near], 0, atol=1e-9)


def test_earth_around_the_sun():
    a, duration = orbit_and_duration(SUN, 365.25, 0.00917, 0.0)
    assert a == pytest.approx(215, rel=0.01)
    assert duration * 24 == pytest.approx(13.1, rel=0.02)


def test_recovery_needs_detection_period_and_time():
    good = Signal(5.0, 12.5, 0.1, 1e-3, 1e-5, 20, 12, 5, True)
    assert is_recovered(good, 5.001, 2.5, 0.1)
    assert not is_recovered(good, 10.0, 2.5, 0.1)
    assert not is_recovered(good, 5.001, 3.5, 0.1)


def test_upside_down_turns_dips_into_bumps():
    raw = fake_curve([(3.0, 1.5, 0.12, 0.01)], noise=1e-6)
    flipped = upside_down(raw)
    assert flipped.flux.max() == pytest.approx(1.01, abs=1e-4)
    assert flipped.flux.min() > 0.9999


def test_without_planets_hides_every_transit():
    raw = fake_curve([(3.0, 1.5, 0.12, 0.01)])
    quiet = injection.without_planets(raw)
    assert quiet.flux.min() > 0.995
    assert len(quiet) > 0.9 * len(raw)


def test_a_star_with_a_planet_gives_no_false_alarm(monkeypatch):
    raw = fake_curve([(3.0, 1.5, 0.12, 0.01)])
    monkeypatch.setattr(injection, "resolve", lambda name: 1)
    monkeypatch.setattr(injection, "get_light_curve", lambda tic_id: raw)
    assert not injection.false_alarm("star")["false_alarm"]


def test_run_injection_finds_a_large_fake_planet(monkeypatch):
    monkeypatch.setattr(injection, "resolve", lambda name: 1)
    monkeypatch.setattr(injection, "get_star", lambda tic_id: SUN)
    monkeypatch.setitem(injection._RAW, "star", fake_curve([]))
    job = {"star": "star", "radius": 8.0, "period": 3.0, "phase": 0.4, "impact": 0.1}
    row = injection.run_injection(job)
    assert row["recovered"]
    assert row["found_period"] == pytest.approx(3.0, rel=0.002)
