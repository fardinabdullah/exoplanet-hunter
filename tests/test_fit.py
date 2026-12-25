import numpy as np
import pytest
from helpers import fake_curve

from exohunter.download import Star
from exohunter.fit import (
    NAMES,
    Fit,
    FitData,
    TransitModel,
    density_prior,
    derived_samples,
    in_bounds,
    mid_transit_depth,
    quick_fit,
    run_mcmc,
    scaled_orbit,
    stellar_density,
    summarise,
    transit_depth,
)
from exohunter.search import Signal

SUN_KM = 695_700
JUPITER_KM = 71_492
EARTH_KM = 6_378
#                 t0   period  rp   b    ln(duration)  q1   q2  level
TRUTH = np.array([13.0, 3.5, 0.08, 0.4, np.log(0.12), 0.3, 0.3, 1.0])


@pytest.fixture(scope="module")
def transit():
    """A fake light curve made with the full transit model, and its signal."""
    curve = fake_curve([], noise=4e-4, minutes=4)
    curve.flux[:] += TransitModel(1.0, 3000)(TRUTH, curve.time) - 1
    signal = Signal(3.501, 13.005, 0.11, 0.0064, 1e-4, 60, 10, 8, True)
    return curve, signal


def test_jupiter_blocks_about_one_percent_of_sunlight():
    assert transit_depth(JUPITER_KM, SUN_KM) == pytest.approx(0.0106, abs=1e-4)


def test_earth_blocks_about_84_parts_per_million():
    assert transit_depth(EARTH_KM, SUN_KM) == pytest.approx(84e-6, abs=1e-6)


@pytest.mark.parametrize(("planet", "star"), [(0, 1), (-1, 1), (1, 0)])
def test_non_positive_radius_is_rejected(planet, star):
    with pytest.raises(ValueError, match="positive"):
        transit_depth(planet, star)


def test_model_lasts_as_long_as_requested():
    time = 13.0 + np.linspace(-0.2, 0.2, 4001)
    inside = time[TransitModel(0.2, 2000)(TRUTH, time) < 1 - 1e-6]
    assert np.ptp(inside) == pytest.approx(0.12, abs=0.001)


def test_earth_like_orbit_gives_the_sun_density():
    # Earth: a = 215 solar radii, central transit of about 13 hours.
    a = scaled_orbit(365.25, 0.00917, 0.0, 13.1 / 24)
    assert a == pytest.approx(215, rel=0.01)
    samples = np.tile([0, 365.25, 0.00917, 0, np.log(13.1 / 24), 0.3, 0.3, 1], (9, 1))
    fit = Fit(samples, samples[0], None, 0, 0, 0, True, "")
    star = Star(0, 5, 5772, 50, 1.0, 0.01, 1.0, 0.05)
    values = derived_samples(fit, star)
    assert np.median(values["star_density_sun"]) == pytest.approx(1, rel=0.03)
    assert np.median(values["radius_earth"]) == pytest.approx(1, abs=0.02)
    assert np.median(values["orbit_au"]) == pytest.approx(1, abs=0.02)


def test_impossible_parameters_are_rejected():
    assert in_bounds(TRUTH)
    for name, value in [("rp", -0.1), ("b", 1.2), ("q1", 1.1), ("ln_dur", 0.1)]:
        theta = TRUTH.copy()
        theta[NAMES.index(name)] = value
        assert not in_bounds(theta)


def check(fit):
    """Every true value must be within four uncertainties of the result."""
    for i in (0, 1, 2, 4):
        middle, down, up = summarise(fit.samples[:, i])
        assert abs(middle - TRUTH[i]) < 4 * max(down, up), NAMES[i]
    assert summarise(fit.samples[:, 2])[1] < 0.004


def test_quick_fit_recovers_the_truth(transit):
    check(quick_fit(*transit))


def test_mcmc_recovers_the_truth(transit):
    fit = run_mcmc(*transit, max_steps=1500)
    assert 0.1 < fit.acceptance < 0.6
    check(fit)


def test_star_uncertainty_is_added_to_the_planet_radius(transit):
    fit = quick_fit(*transit)

    def error(star_error):
        star = Star(0, 9, 5800, 100, 1.0, star_error, 1.0, 0.1)
        return summarise(derived_samples(fit, star)["radius_earth"])[1]

    assert error(0.1) > 3 * error(0.0)


def test_star_density_helps_only_when_it_is_known(transit):
    a = scaled_orbit(TRUTH[1], TRUTH[2], TRUTH[3], np.exp(TRUTH[4]))
    density = stellar_density(TRUTH[1], a)
    star = Star(0, 9, 5800, 100, 1.0, 0.02, density, 0.05 * density)
    free, helped = quick_fit(*transit), quick_fit(*transit, star)
    assert summarise(helped.samples[:, 3])[1] < summarise(free.samples[:, 3])[1]
    check(helped)
    unknown = Star(0, 9, 5800, 100, np.nan, np.nan, np.nan, np.nan)
    assert density_prior(unknown) is None
    np.testing.assert_allclose(quick_fit(*transit, unknown).best, free.best)


def test_mid_transit_depth_is_the_blocked_light_at_the_centre():
    data = FitData(np.zeros(1), np.ones(1), np.ones(1), 0.2, 1.0)

    def depth(b, q1, level=1.0):
        theta = np.array([13.0, 3.5, 0.1, b, np.log(0.12), q1, 0.3, level])
        fit = Fit(np.tile(theta, (5, 1)), theta, data, 0, 0, 0, True, "")
        return mid_transit_depth(fit, draws=3)

    # A star that is equally bright everywhere: the radius ratio squared.
    assert depth(0.2, q1=0.0) == pytest.approx([0.01] * 3, rel=1e-3)
    assert depth(0.2, q1=0.0, level=1.01) == pytest.approx([0.01] * 3, rel=1e-3)
    # A real star is brightest at its centre and faint at its edge.
    assert np.all(depth(0.0, q1=0.4) > 0.0105)
    assert np.all(depth(0.95, q1=0.4) < 0.0095)
