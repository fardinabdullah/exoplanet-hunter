"""Clean and detrend light curves (Phase 2).

Every step returns a new light curve and adds one line to a log, so the raw data
never change and each result can be repeated.
"""

from dataclasses import dataclass, replace

import numpy as np

from exohunter.config import load_config
from exohunter.download import LightCurve

MAD_TO_SIGMA = 1.4826  # median absolute deviation -> standard deviation


@dataclass(frozen=True)
class Step:
    """One line of the cleaning log."""

    name: str
    removed: int
    remaining: int
    note: str


@dataclass(frozen=True)
class CleanResult:
    """A cleaned light curve and how it was made.

    ``curve.flux`` is flat with a normal level of 1. ``before`` holds the
    normalised flux before detrending, and ``trend`` is what was divided out.
    """

    curve: LightCurve
    before: np.ndarray
    trend: np.ndarray
    log: list[Step]


def robust_sigma(values: np.ndarray) -> float:
    """Return the scatter of ``values``, hardly affected by outliers."""
    return float(MAD_TO_SIGMA * np.median(np.abs(values - np.median(values))))


def remove_bad(curve: LightCurve, bitmask: int) -> LightCurve:
    """Remove points with a serious quality flag or with missing values."""
    good = (curve.quality & bitmask) == 0
    for values in (curve.time, curve.flux, curve.flux_err):
        good &= np.isfinite(values)
    return curve.select(good)


def normalise(curve: LightCurve) -> LightCurve:
    """Divide each sector by its own median, so the normal level is 1."""
    flux, error = curve.flux.copy(), curve.flux_err.copy()
    for sector in np.unique(curve.sector):
        here = curve.sector == sector
        level = np.median(flux[here])
        flux[here] /= level
        error[here] /= level
    return replace(curve, flux=flux, flux_err=error)


def biweight(values: np.ndarray, tuning: float = 5.0) -> float:
    """Return a robust average that gives outliers little or no weight."""
    centre = float(np.median(values))
    for _ in range(5):
        spread = float(np.median(np.abs(values - centre)))
        if spread == 0:
            return centre
        u = (values - centre) / (tuning * spread)
        weight = np.where(np.abs(u) < 1, (1 - u**2) ** 2, 0.0)
        centre = float(np.sum(weight * values) / np.sum(weight))
    return centre


def split_at_gaps(time: np.ndarray, gap: float) -> list[slice]:
    """Return slices for the stretches of data between gaps longer than ``gap``."""
    edges = np.flatnonzero(np.diff(time) > gap) + 1
    bounds = [0, *edges.tolist(), len(time)]
    return [slice(a, b) for a, b in zip(bounds[:-1], bounds[1:], strict=True)]


def estimate_trend(
    time: np.ndarray,
    flux: np.ndarray,
    window: float,
    gap: float,
    ignore: np.ndarray | None = None,
) -> np.ndarray:
    """Return the slow trend: a biweight average in a sliding time window.

    The average is computed at evenly spaced knots, then joined by straight
    lines. Points where ``ignore`` is true (known transits) are not used.
    """
    use = np.ones(len(time), bool) if ignore is None else ~ignore
    trend = np.empty(len(time))
    for part in split_at_gaps(time, gap):
        t, t_use, f_use = time[part], time[part][use[part]], flux[part][use[part]]
        if len(t_use) == 0:
            trend[part] = np.median(flux[part])
            continue
        knots = np.linspace(t[0], t[-1], max(2, int((t[-1] - t[0]) / window * 10) + 1))
        first = np.searchsorted(t_use, knots - window / 2)
        last = np.searchsorted(t_use, knots + window / 2)
        filled = last > first
        levels = [
            biweight(f_use[a:b])
            for a, b in zip(first[filled], last[filled], strict=True)
        ]
        trend[part] = np.interp(t, knots[filled], levels)
    return trend


def clean(
    curve: LightCurve,
    window: float | None = None,
    in_transit: np.ndarray | None = None,
) -> CleanResult:
    """Run every cleaning step and return the result with its log.

    Parameters
    ----------
    curve : LightCurve
        A raw light curve from :mod:`exohunter.download`.
    window : float, optional
        Detrending window in days. The default is in ``configs/default.yaml``.
    in_transit : array of bool, optional
        True for points of ``curve`` inside known transits. They stay in the
        data but are not used to estimate the trend.
    """
    settings = load_config()["clean"]
    window = settings["window_days"] if window is None else window
    log = [Step("raw data", 0, len(curve), "as downloaded")]

    def add(name: str, remaining: int, note: str) -> None:
        log.append(Step(name, log[-1].remaining - remaining, remaining, note))

    # Remember transits by time, because the steps below remove points.
    times_in_transit = np.array([]) if in_transit is None else curve.time[in_transit]

    curve = remove_bad(curve, settings["quality_bitmask"])
    if len(curve) == 0:
        raise ValueError("No good data points are left after quality filtering.")
    add("quality flags and NaN", len(curve), f"bitmask {settings['quality_bitmask']}")

    curve = normalise(curve)
    add("normalise", len(curve), "each sector divided by its median")

    def trend_of(part: LightCurve) -> np.ndarray:
        ignore = np.isin(part.time, times_in_transit)
        return estimate_trend(
            part.time, part.flux, window, settings["gap_days"], ignore
        )

    # Upward only: a downward clip could delete the transits.
    residual = curve.flux - trend_of(curve)
    limit = settings["sigma_upper"] * robust_sigma(residual)
    curve = curve.select(residual < limit)
    add("sigma clip (upward)", len(curve), f"above +{settings['sigma_upper']} sigma")

    trend = trend_of(curve)
    before = curve.flux
    curve = replace(curve, flux=before / trend, flux_err=curve.flux_err / trend)
    add("detrend", len(curve), f"biweight, {window:g}-day window")
    return CleanResult(curve, before, trend, log)
