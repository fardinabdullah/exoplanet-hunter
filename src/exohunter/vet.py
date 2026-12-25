"""Check signals for signs of false positives (Phase 5).

Passing every check does not prove that a signal is a planet. For example, we
cannot separate the target from a star closer than about half a TESS pixel.
"""

from dataclasses import dataclass

import numpy as np

from exohunter.config import load_config
from exohunter.download import LightCurve, Star
from exohunter.fit import G_SUN, Fit, derived_samples
from exohunter.neighbours import Field, measure_offset, possible_sources
from exohunter.search import Signal, correlated_noise, in_transit, phase_days

PASS, UNCLEAR, FAIL = "passed", "unclear", "failed"


@dataclass(frozen=True)
class Check:
    """The result of one vetting test."""

    name: str
    status: str
    detail: str


def _noise(curve: LightCurve, signal: Signal) -> float:
    """Return the uncertainty per point, including correlated noise."""
    away = ~in_transit(curve.time, signal.period, signal.t0, signal.duration, 1.5)
    white, beta = correlated_noise(curve.time[away], curve.flux[away], signal.duration)
    return white * beta


def check_odd_even(curve: LightCurve, signal: Signal) -> Check:
    """Compare the depths of odd and even transits.

    Two different stars that eclipse each other give two different depths. BLS
    can mix them into one signal with half of the true period.
    """
    name = "odd/even depth"
    settings = load_config()["vet"]
    days = phase_days(curve.time, signal.period, signal.t0)
    epoch = np.round((curve.time - signal.t0 - days) / signal.period).astype(int)
    core = np.abs(days) < 0.3 * signal.duration
    numbers, counts = np.unique(epoch[core], return_counts=True)
    # Use complete transits only: a transit cut by a gap has a wrong depth.
    whole = numbers[counts >= 0.7 * counts.max()] if len(counts) else numbers
    core &= np.isin(epoch, whole)
    noise = _noise(curve, signal)
    groups = [curve.flux[core & (epoch % 2 == odd)] for odd in (1, 0)]
    if min(len(g) for g in groups) < 5:
        return Check(name, UNCLEAR, "no complete odd or no complete even transit")
    depths = [1 - g.mean() for g in groups]
    error = noise * np.sqrt(sum(1 / len(g) for g in groups))
    difference = abs(depths[0] - depths[1])
    sigma, fraction = difference / error, difference / max(np.mean(depths), 1e-9)
    detail = f"depths differ by {fraction:.1%} ({sigma:.1f} sigma)"
    if sigma < settings["odd_even_sigma"]:
        return Check(name, PASS, detail)
    # A smaller difference also fails when it is beyond any doubt.
    clear = sigma > settings["odd_even_certain_sigma"]
    limit = settings["odd_even_certain_fraction" if clear else "odd_even_fraction"]
    bad = fraction > limit
    return Check(name, FAIL if bad else UNCLEAR, detail)


def check_secondary(curve: LightCurve, signal: Signal) -> Check:
    """Look for a second dip at every other part of the orbit.

    A planet gives almost no second dip. A star that shines by itself does,
    when it passes behind the main star.
    """
    name = "secondary eclipse"
    settings = load_config()["vet"]
    phase = (curve.time - signal.t0) % signal.period
    width = signal.duration
    centres = np.arange(1.5 * width, signal.period - 1.5 * width, width / 4)
    order = np.argsort(phase)
    phase, flux = phase[order], curve.flux[order]
    total = np.concatenate([[0.0], np.cumsum(1 - flux)])
    first = np.searchsorted(phase, centres - width / 2)
    last = np.searchsorted(phase, centres + width / 2)
    count = last - first
    enough = count >= 0.3 * np.median(count) if len(count) else np.array([], bool)
    if enough.sum() < 8:
        return Check(name, UNCLEAR, "the orbit is not covered well enough")
    depth = (total[last] - total[first])[enough] / count[enough]
    error = _noise(curve, signal) / np.sqrt(count[enough])
    best = int(np.argmax(depth / error))
    sigma, fraction = depth[best] / error[best], depth[best] / signal.depth
    detail = (
        f"strongest second dip: {depth[best] * 1e6:.0f} ppm at orbital phase "
        f"{centres[enough][best] / signal.period:.2f} ({sigma:.1f} sigma)"
    )
    if sigma < settings["secondary_sigma"]:
        return Check(name, PASS, detail)
    bad = fraction > settings["secondary_fraction"]
    return Check(name, FAIL if bad else UNCLEAR, detail)


def check_shape(fit: Fit) -> Check:
    """Check for a V-shaped dip, where the disc never fully covers the star.

    Planets usually give a U shape with a flat floor. A V shape is common for
    two stars, but a planet that only grazes the star's edge also makes one.
    """
    unclear, fail = load_config()["vet"]["grazing_probability"]
    rp, b = fit.samples[:, 2], fit.samples[:, 3]
    chance = float(np.mean(b > 1 - rp))
    status = FAIL if chance > fail else UNCLEAR if chance > unclear else PASS
    return Check("U or V shape", status, f"chance that it is V-shaped: {chance:.0%}")


def check_duration(fit: Fit, star: Star) -> Check:
    """Compare the duration with the longest one possible for this star."""
    name = "duration"
    low, unclear, fail = load_config()["vet"]["duration_ratio"]
    if not (np.isfinite(star.mass) and np.isfinite(star.radius)):
        return Check(name, UNCLEAR, "the star's mass or radius is not known")
    period, rp = np.median(fit.samples[:, 1]), np.median(fit.samples[:, 2])
    density = star.mass / star.radius**3
    a = (G_SUN * density * period**2 / (4 * np.pi**2)) ** (1 / 3)
    longest = period / np.pi * np.arcsin(min(1.0, (1 + rp) / a))
    observed = float(np.exp(np.median(fit.samples[:, 4])))
    ratio = observed / longest
    status = FAIL if ratio > fail else PASS if low <= ratio <= unclear else UNCLEAR
    detail = f"{observed * 24:.2f} h; a central transit would last {longest * 24:.2f} h"
    return Check(name, status, detail)


def check_size(fit: Fit, star: Star) -> Check:
    """Check that the object is not too large to be a planet."""
    limit = load_config()["vet"]["max_radius_earth"]
    radius = derived_samples(fit, star)["radius_earth"]
    if not np.all(np.isfinite(radius)):
        return Check("planet size", UNCLEAR, "the star's radius is not known")
    chance = float(np.mean(radius > limit))
    status = FAIL if chance > 0.5 else UNCLEAR if chance > 0.05 else PASS
    return Check("planet size", status, f"{np.median(radius):.1f} Earth radii")


def check_neighbours(
    field: Field | None, signal: Signal, others: list[Signal]
) -> Check:
    """Check that the target dims, and not a star next to it."""
    name = "neighbouring stars"
    settings = load_config()["neighbours"]
    offset = measure_offset(field.centroids, signal, others) if field else None
    if field is None or offset is None:
        return Check(name, UNCLEAR, "the centre of light could not be measured")
    share = min(c.target_share for c in field.centroids)
    # Neighbours pull the centre of light away from the target, so the target
    # itself can have a small offset. Allow for that.
    allowed = settings["min_offset_arcsec"] + (1 - share) * 2 * settings["pixel_arcsec"]
    detail = (
        f"the dimming star is {offset.distance:.1f} arcsec from the centre of light "
        f"({offset.sigma:.1f} sigma)"
    )
    suspects = possible_sources(field, signal, offset)
    names = ", ".join(
        f"TIC {s.tic_id} at {s.distance:.0f} arcsec" for s in suspects[:2]
    )
    if offset.sigma > settings["offset_sigma"] and offset.distance > allowed:
        return Check(name, FAIL, detail + (f"; best match: {names}" if names else ""))
    if suspects:
        more = f" and {len(suspects) - 2} more" if len(suspects) > 2 else ""
        return Check(name, UNCLEAR, f"{detail}; cannot rule out {names}{more}")
    return Check(name, PASS, detail)


def vet(
    curve: LightCurve,
    signal: Signal,
    fit: Fit,
    star: Star,
    field: Field | None = None,
    others: list[Signal] | None = None,
) -> list[Check]:
    """Run every check. Hide the transits of other planets in ``curve`` first."""
    return [
        check_odd_even(curve, signal),
        check_secondary(curve, signal),
        check_shape(fit),
        check_duration(fit, star),
        check_size(fit, star),
        check_neighbours(field, signal, others or []),
    ]


def overall(checks: list[Check]) -> str:
    """Return the worst result of all checks: failed, unclear or passed."""
    results = [check.status for check in checks]
    return next((s for s in (FAIL, UNCLEAR) if s in results), PASS)


def verdict(checks: list[Check]) -> str:
    """Return one honest sentence that sums up all checks."""
    failed = [c.name for c in checks if c.status == FAIL]
    unclear = [c.name for c in checks if c.status == UNCLEAR]
    if failed:
        return f"Probably not a planet: failed {', '.join(failed)}."
    if unclear:
        return f"Candidate, but unclear: {', '.join(unclear)}."
    return "Passed every check we can do. This alone does not prove it is a planet."
