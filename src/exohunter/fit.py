"""Fit transit models and derive planet properties (Phase 4)."""

from dataclasses import dataclass

import batman
import emcee
import numpy as np
from astropy import constants as const
from scipy.optimize import least_squares

from exohunter.config import load_config
from exohunter.download import LightCurve, Star
from exohunter.search import Signal, correlated_noise, in_transit, phase_days

SUN_IN_EARTHS = float(const.R_sun / const.R_earth)
SUN_IN_AU = float(const.R_sun / const.au)
G_SUN = float((const.G * const.M_sun / const.R_sun**3).value) * 86400**2

# rp = planet/star radius ratio, b = impact parameter, ln_dur = ln(duration in
# days), q1 and q2 = limb darkening (Kipping 2013), level = flux out of transit.
# We fit the duration, not a / R_star, because a / R_star and b are strongly
# linked and MCMC then moves very slowly.
NAMES = ("t0", "period", "rp", "b", "ln_dur", "q1", "q2", "level")
LOW = np.array([-np.inf, 0.0, 0.0, 0.0, np.log(0.2 / 24), 0.0, 0.0, 0.9])
HIGH = np.array([np.inf, np.inf, 0.5, 1.5, np.log(1.0), 1.0, 1.0, 1.1])


@dataclass(frozen=True)
class FitData:
    """Data near the transits, with uncertainties that include correlated noise."""

    time: np.ndarray
    flux: np.ndarray
    error: np.ndarray
    half_width: float
    beta: float


@dataclass(frozen=True)
class Fit:
    """A fitted transit: parameter samples and how the fit was made."""

    samples: np.ndarray
    best: np.ndarray
    data: FitData
    steps: int
    autocorr_time: float
    acceptance: float
    converged: bool
    method: str


def transit_depth(planet_radius: float, star_radius: float) -> float:
    """Return the fraction of starlight blocked in a central transit.

    This simple version ignores limb darkening: the depth is the area of the
    planet's disc divided by the area of the star's disc.

    Parameters
    ----------
    planet_radius, star_radius : float
        Radii in the same unit (for example km). Both must be positive.

    Returns
    -------
    float
        Transit depth, for example 0.01 for a 1% dip.
    """
    if planet_radius <= 0 or star_radius <= 0:
        raise ValueError("Radii must be positive.")
    return (planet_radius / star_radius) ** 2


def limb_coefficients(q1: float, q2: float) -> tuple[float, float]:
    """Turn Kipping's q1, q2 (each 0 to 1) into quadratic coefficients u1, u2."""
    return 2 * np.sqrt(q1) * q2, np.sqrt(q1) * (1 - 2 * q2)


def scaled_orbit(
    period: np.ndarray, rp: np.ndarray, b: np.ndarray, duration: np.ndarray
) -> np.ndarray:
    """Return a / R_star for a given transit duration (circular orbit)."""
    chord = np.clip((1 + rp) ** 2 - b**2, 1e-9, None)
    return np.sqrt(chord / np.sin(np.pi * duration / period) ** 2 + b**2)


def stellar_density(period: np.ndarray, a: np.ndarray) -> np.ndarray:
    """Return the star's density, in Sun units, from Kepler's third law.

    (a / R)^3 = G M P^2 / (4 pi^2 R^3), and M / R^3 is the density.
    """
    return 4 * np.pi**2 * a**3 / (G_SUN * period**2)


def density_prior(star: Star | None) -> tuple[float, float] | None:
    """Return ln(density) of the star and its uncertainty, or None if unknown.

    ``density_scatter`` is added because a slightly oval orbit changes the
    density that a circular model finds.
    """
    if star is None or not (np.isfinite(star.mass) and np.isfinite(star.radius)):
        return None
    mass_err = star.mass_err if np.isfinite(star.mass_err) else 0.1 * star.mass
    radius_err = star.radius_err if np.isfinite(star.radius_err) else 0.1 * star.radius
    error = np.hypot(mass_err / star.mass, 3 * radius_err / star.radius)
    scatter = load_config()["fit"]["density_scatter"]
    return float(np.log(star.mass / star.radius**3)), float(np.hypot(error, scatter))


def density_pull(theta: np.ndarray, prior: tuple[float, float] | None) -> float:
    """Return how many sigmas the implied density is from the star's density."""
    if prior is None:
        return 0.0
    a = scaled_orbit(theta[1], theta[2], theta[3], np.exp(theta[4]))
    return float((np.log(stellar_density(theta[1], a)) - prior[0]) / prior[1])


class TransitModel:
    """A fast transit model for a circular orbit.

    The curve is computed once on a fine grid of times from mid-transit, and
    then read off for every orbit. This is much faster than computing each point.
    """

    def __init__(self, half_width: float, points: int = 300) -> None:
        """Prepare a grid that covers ``half_width`` days on each side."""
        self.grid = np.linspace(0, half_width * 1.02, points)
        self.params = batman.TransitParams()
        self.params.t0, self.params.ecc, self.params.w = 0.0, 0.0, 90.0
        self.params.limb_dark = "quadratic"
        self._set(5.0, 0.1, 0.2, 10.0, 0.3, 0.3)
        self.model = batman.TransitModel(self.params, self.grid)

    def _set(
        self,
        period: float,
        rp: float,
        b: float,
        a: float,
        q1: float,
        q2: float,
    ) -> None:
        self.params.per, self.params.rp, self.params.a = period, rp, a
        self.params.inc = np.degrees(np.arccos(min(b / a, 1.0)))
        self.params.u = list(limb_coefficients(q1, q2))

    def __call__(self, theta: np.ndarray, time: np.ndarray) -> np.ndarray:
        """Return the model flux at ``time`` for parameters ordered as NAMES."""
        t0, period, rp, b, ln_dur, q1, q2, level = theta
        a = scaled_orbit(period, rp, b, np.exp(ln_dur))
        self._set(period, rp, b, a, q1, q2)
        curve = self.model.light_curve(self.params)
        return level * np.interp(np.abs(phase_days(time, period, t0)), self.grid, curve)


def select_data(curve: LightCurve, signal: Signal) -> FitData:
    """Keep data near the transits and set realistic uncertainties."""
    width = load_config()["fit"]["window_durations"]
    half = min(width * signal.duration, 0.45 * signal.period)
    near = np.abs(phase_days(curve.time, signal.period, signal.t0)) < half
    away = ~in_transit(curve.time, signal.period, signal.t0, signal.duration, 1.5)
    white, beta = correlated_noise(curve.time[away], curve.flux[away], signal.duration)
    error = np.full(near.sum(), white * beta)
    return FitData(curve.time[near], curve.flux[near], error, half, beta)


def in_bounds(theta: np.ndarray) -> bool:
    """Return True if the parameters are physically allowed."""
    return bool(
        np.all(theta >= LOW)
        and np.all(theta <= HIGH)
        and theta[3] < 1 + theta[2]
        and np.exp(theta[4]) < 0.3 * theta[1]
    )


def first_guess(signal: Signal) -> np.ndarray:
    """Return starting parameters from the BLS result."""
    rp = np.sqrt(np.clip(signal.depth, 1e-5, 0.2))
    ln_dur = np.log(np.clip(signal.duration, 0.3 / 24, 0.9))
    return np.array([signal.t0, signal.period, rp, 0.3, ln_dur, 0.3, 0.3, 1.0])


def quick_fit(
    curve: LightCurve, signal: Signal, star: Star | None = None, draws: int = 2000
) -> Fit:
    """Fit by least squares in a few seconds, with approximate uncertainties.

    Several impact parameters are tried, because this fit can stop in a local
    minimum. The uncertainties assume a simple, symmetric (Gaussian) shape.
    """
    data = select_data(curve, signal)
    model, prior = TransitModel(data.half_width), density_prior(star)
    guess = first_guess(signal)
    scale = np.array([0.01, 0.01 * signal.duration, 0.01, 0.2, 0.05, 0.2, 0.2, 1e-4])

    def residual(theta: np.ndarray) -> np.ndarray:
        chi = (data.flux - model(theta, data.time)) / data.error
        # Weak pull towards typical limb darkening, which small planets need.
        return np.concatenate(
            [chi, (theta[5:7] - 0.3) / 0.3, [density_pull(theta, prior)]]
        )

    span = np.ptp(data.time)
    low, high = LOW.copy(), HIGH.copy()
    low[:2] = signal.t0 - signal.duration, signal.period * 0.99
    high[:2] = signal.t0 + signal.duration, signal.period * 1.01
    fits = []
    for b in (0.1, 0.5, 0.8):
        start = guess.copy()
        start[3] = b
        fits.append(
            least_squares(
                residual,
                start,
                bounds=(low, high),
                x_scale=scale,
                diff_step=np.array([1e-7, 1e-3 * signal.duration / span, *[1e-4] * 6]),
            )
        )
    best = min(fits, key=lambda f: f.cost)
    covariance = np.linalg.pinv(best.jac.T @ best.jac)
    rng = np.random.default_rng(load_config()["fit"]["seed"])
    samples = rng.multivariate_normal(best.x, covariance, draws, method="eigh")
    keep = np.array([in_bounds(s) for s in samples])
    samples = samples[keep] if keep.sum() > 50 else np.clip(samples, LOW, HIGH)
    return Fit(samples, best.x, data, 0, np.nan, np.nan, True, "least squares")


def run_mcmc(
    curve: LightCurve,
    signal: Signal,
    star: Star | None = None,
    max_steps: int | None = None,
) -> Fit:
    """Fit with MCMC and return samples of every parameter.

    The chain grows in chunks until it is ``min_autocorr_times`` longer than its
    own memory (the autocorrelation time), which is our convergence test.
    """
    settings = load_config()["fit"]
    start = quick_fit(curve, signal, star)
    prior = density_prior(star)
    data, model = start.data, TransitModel(start.data.half_width)
    limit = max_steps or settings["max_steps"]

    def log_probability(theta: np.ndarray) -> float:
        # Priors: flat inside the bounds, plus the star's known density.
        if not in_bounds(theta):
            return -np.inf
        chi = (data.flux - model(theta, data.time)) / data.error
        return -0.5 * (float(chi @ chi) + density_pull(theta, prior) ** 2)

    rng = np.random.default_rng(settings["seed"])
    walkers = start.samples[rng.integers(len(start.samples), size=settings["walkers"])]
    sampler = emcee.EnsembleSampler(
        settings["walkers"],
        len(NAMES),
        log_probability,
        moves=[(emcee.moves.DEMove(), 0.8), (emcee.moves.DESnookerMove(), 0.2)],
    )
    sampler._random = np.random.RandomState(settings["seed"])
    state, tau, converged = walkers, np.inf, False
    while sampler.iteration < limit and not converged:
        state = sampler.run_mcmc(state, settings["chunk_steps"])
        tau = float(np.max(sampler.get_autocorr_time(tol=0)))
        converged = sampler.iteration > settings["min_autocorr_times"] * tau
    burn = int(min(max(3 * tau, 200), sampler.iteration // 2))
    samples = sampler.get_chain(discard=burn, flat=True)
    chances = sampler.get_log_prob(discard=burn, flat=True)
    return Fit(
        samples,
        samples[np.argmax(chances)],
        data,
        sampler.iteration,
        tau,
        float(np.mean(sampler.acceptance_fraction)),
        bool(converged),
        "MCMC",
    )


def mid_transit_depth(fit: Fit, draws: int = 1000) -> np.ndarray:
    """Return the depth in the middle of the transit, for some of the samples.

    It is not exactly the radius ratio squared: a star is brightest at its centre,
    so a planet blocks a little more light there and a little less near the edge.
    """
    rng = np.random.default_rng(load_config()["fit"]["seed"])
    model = TransitModel(fit.data.half_width)
    chosen = fit.samples[rng.integers(len(fit.samples), size=draws)]
    # theta[0] is the mid-transit time, and theta[7] the flux out of transit.
    return np.array([1 - model(theta, theta[:1])[0] / theta[7] for theta in chosen])


def summarise(values: np.ndarray) -> tuple[float, float, float]:
    """Return the median, and the distances down and up to the 68% interval."""
    low, middle, high = np.percentile(values, [15.865, 50, 84.135])
    return float(middle), float(middle - low), float(high - middle)


def derived_samples(fit: Fit, star: Star) -> dict[str, np.ndarray]:
    """Turn fitted parameters into physical values, one for every sample.

    Star values are drawn at random from their own uncertainties, so the star's
    uncertainty is included in the planet's radius and orbit size.
    """
    rng = np.random.default_rng(load_config()["fit"]["seed"])
    t0, period, rp, b, ln_dur, *_ = fit.samples.T
    a = scaled_orbit(period, rp, b, np.exp(ln_dur))
    radius_err = star.radius_err if np.isfinite(star.radius_err) else 0.1 * star.radius
    star_radius = np.abs(rng.normal(star.radius, radius_err, len(rp)))
    return {
        "period_days": period,
        "t0_btjd": t0,
        "radius_ratio": rp,
        "impact_parameter": b,
        "a_over_rstar": a,
        "inclination_deg": np.degrees(np.arccos(np.clip(b / a, 0, 1))),
        "duration_hours": np.exp(ln_dur) * 24,
        "radius_earth": rp * star_radius * SUN_IN_EARTHS,
        "orbit_au": a * star_radius * SUN_IN_AU,
        "star_density_sun": stellar_density(period, a),
    }
