import numpy as np
import pytest
from helpers import fake_curve

from exohunter.download import Star
from exohunter.fit import Fit
from exohunter.report import analyse, describe, format_value
from exohunter.search import Signal, in_transit
from exohunter.vet import (
    FAIL,
    PASS,
    UNCLEAR,
    Check,
    check_duration,
    check_odd_even,
    check_secondary,
    check_shape,
    check_size,
    overall,
    verdict,
)

SUN = Star(1, 9, 5772, 100, 1.0, 0.05, 1.0, 0.05)
SIGNAL = Signal(3.0, 1.5, 0.12, 0.01, 1e-4, 100, 20, 9, True)
DIP = (3.0, 1.5, 0.12, 0.01)


def make_fit(rp=0.1, b=0.2, duration=0.12, period=3.0):
    one = np.array([1.5, period, rp, b, np.log(duration), 0.3, 0.3, 1.0])
    return Fit(np.tile(one, (200, 1)), one, None, 0, 0, 0, True, "")


def test_planet_like_signal_passes_odd_even_and_secondary():
    curve = fake_curve([DIP])
    assert check_odd_even(curve, SIGNAL).status == PASS
    assert check_secondary(curve, SIGNAL).status == PASS


def test_two_stars_with_different_depths_fail():
    # Real period 6 days, with eclipses of 1.0% and 0.7% half an orbit apart.
    curve = fake_curve([(6.0, 1.5, 0.12, 0.010), (6.0, 4.5, 0.12, 0.007)])
    assert check_odd_even(curve, SIGNAL).status == FAIL


def test_deep_second_eclipse_fails_and_shallow_one_is_unclear():
    deep = fake_curve([DIP, (3.0, 3.0, 0.12, 0.003)])
    assert check_secondary(deep, SIGNAL).status == FAIL
    # A hot, bright planet can also give a small second dip.
    shallow = fake_curve([DIP, (3.0, 3.0, 0.12, 0.0004)], noise=2e-4)
    assert check_secondary(shallow, SIGNAL).status == UNCLEAR


def test_missing_transits_are_unclear():
    curve = fake_curve([DIP])
    odd = np.round((curve.time - 1.5) / 3).astype(int) % 2 == 1
    hidden = in_transit(curve.time, 3.0, 1.5, 0.12) & odd
    assert check_odd_even(curve.select(~hidden), SIGNAL).status == UNCLEAR


@pytest.mark.parametrize(("b", "status"), [(0.2, PASS), (1.0, FAIL)])
def test_shape(b, status):
    assert check_shape(make_fit(b=b)).status == status


@pytest.mark.parametrize(("hours", "status"), [(3, PASS), (4.5, UNCLEAR), (8, FAIL)])
def test_duration(hours, status):
    # A central transit of a Sun-like star with a 3-day period lasts about 3 h.
    assert check_duration(make_fit(duration=hours / 24), SUN).status == status


@pytest.mark.parametrize(("rp", "status"), [(0.1, PASS), (0.4, FAIL)])
def test_size(rp, status):
    assert check_size(make_fit(rp=rp), SUN).status == status


def test_unknown_star_is_unclear_not_passed():
    nan = float("nan")
    unknown = Star(1, 9, nan, nan, nan, nan, nan, nan)
    assert check_duration(make_fit(), unknown).status == UNCLEAR
    assert check_size(make_fit(), unknown).status == UNCLEAR


def test_verdict_is_careful():
    assert "does not prove" in verdict([Check("a", PASS, "")])
    assert "unclear: b" in verdict([Check("a", PASS, ""), Check("b", UNCLEAR, "")])
    assert "failed c" in verdict([Check("b", UNCLEAR, ""), Check("c", FAIL, "")])


@pytest.mark.parametrize(
    ("results", "worst"),
    [([PASS, PASS], PASS), ([PASS, UNCLEAR], UNCLEAR), ([FAIL, UNCLEAR, PASS], FAIL)],
)
def test_overall_is_the_worst_result(results, worst):
    assert overall([Check("a", result, "") for result in results]) == worst


@pytest.mark.parametrize(
    ("value", "text"),
    [
        ((14.6439, 0.6566, 0.6645), "14.64 ± 0.66"),
        ((0.225, 0.099, 0.073), "0.225 (+0.073 / −0.099)"),
        ((5.0, float("nan"), float("nan")), "5 (no uncertainty)"),
    ],
)
def test_values_are_rounded_to_their_uncertainty(value, text):
    assert format_value(value) == text


def test_whole_pipeline_on_a_fake_star():
    result = analyse(fake_curve([(3.0, 1.5, 0.12, 0.01)]), SUN)
    assert len(result.planets) == 1
    planet = result.planets[0]
    assert planet.values["period_days"][0] == pytest.approx(3.0, abs=0.002)
    assert "Earth's size" in describe(planet) or "Probably not" in describe(planet)


def test_transit_cut_by_a_gap_is_not_compared():
    curve = fake_curve([DIP], minutes=2)
    days = (curve.time - 1.5 + 1.5) % 3 - 1.5
    even = np.round((curve.time - 1.5) / 3).astype(int) % 2 == 0
    gap = even & (days > -0.04) & (days < 0.5)
    check = check_odd_even(curve.select(~gap), SIGNAL)
    assert check.status == UNCLEAR
    assert "complete" in check.detail
