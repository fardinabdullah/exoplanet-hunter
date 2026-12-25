"""Search for periodic transits with Box Least Squares (Phase 3)."""

from collections.abc import Sequence
from dataclasses import dataclass, replace

import numpy as np
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter

from exohunter.clean import CleanResult, clean, robust_sigma
from exohunter.config import load_config
from exohunter.download import LightCurve
from exohunter.waves import bin_time, find_waves, remove_waves


@dataclass(frozen=True)
class Signal:
    """One periodic dip. Times are in days, ``depth`` is a fraction of 1."""

    period: float
    t0: float
    duration: float
    depth: float
    depth_err: float
    snr: float
    sde: float
    transits: int
    detected: bool


@dataclass(frozen=True)
class Search:
    """A signal with the periodogram it came from."""

    signal: Signal
    periods: np.ndarray
    power: np.ndarray


def phase_days(time: np.ndarray, period: float, t0: float) -> np.ndarray:
    """Return the time from the nearest mid-transit, in days."""
    return (time - t0 + period / 2) % period - period / 2


def in_transit(
    time: np.ndarray, period: float, t0: float, duration: float, width: float = 1.0
) -> np.ndarray:
    """Return True for points within ``width`` durations centred on a transit."""
    return np.abs(phase_days(time, period, t0)) < width * duration / 2


def period_grid(
    baseline: float, minimum: float, maximum: float, oversample: float
) -> np.ndarray:
    """Return trial periods that are close enough to not miss a transit.

    A small period error adds up over many orbits. The step is chosen so the
    total shift stays below ``1 / oversample`` of a transit of a Sun-like star,
    which lasts about 0.076 * period**(1/3) days. This gives equal steps in
    ``period**(-1/3)``.
    """
    step = 0.076 / (3 * baseline * oversample)
    low, high = maximum ** (-1 / 3), minimum ** (-1 / 3)
    return np.linspace(low, high, int(np.ceil((high - low) / step)) + 1) ** -3.0


def periodogram(
    time: np.ndarray, flux: np.ndarray, error: np.ndarray, settings: dict
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return periods with the best SNR, duration and transit time at each one."""
    baseline = time[-1] - time[0]
    longest = min(settings["max_period_days"], baseline / (settings["min_transits"]))
    shortest = settings["min_period_days"]
    if longest <= shortest:
        raise ValueError("The light curve is too short to search for planets.")
    periods = period_grid(baseline, shortest, longest, settings["oversample"])
    durations = np.array(settings["durations_hours"]) / 24
    model = BoxLeastSquares(time, flux, error)
    parts = []
    # Search in blocks, so short periods are not tested with very long transits.
    edges = np.geomspace(shortest, longest * 1.0001, 6)
    for low, high in zip(edges[:-1], edges[1:], strict=True):
        block = periods[(periods >= low) & (periods < high)]
        if len(block) == 0:
            continue
        allowed = durations[durations <= settings["max_duration_fraction"] * low]
        allowed = allowed if len(allowed) else durations[:1]
        parts.append(model.power(block, allowed, objective="snr", oversample=5))
    order = np.argsort(np.concatenate([p.period for p in parts]))
    return tuple(
        np.concatenate([np.asarray(getattr(p, name)) for p in parts])[order]
        for name in ("period", "power", "duration", "transit_time")
    )


def detection_efficiency(power: np.ndarray) -> float:
    """Return the SDE: how far the highest peak stands above the others.

    The floor of a BLS periodogram rises towards long periods, so we subtract a
    running median first. Otherwise short periods would be judged too strictly.
    """
    size = max(3, min(301, len(power) // 5))
    flat = power - median_filter(power, size=size, mode="nearest")
    return float((flat[np.argmax(power)] - flat.mean()) / flat.std())


def correlated_noise(
    time: np.ndarray, flux: np.ndarray, duration: float
) -> tuple[float, float]:
    """Return the white noise per point, and beta, its increase on long scales.

    Averaging N points should reduce white noise by sqrt(N). When real noise is
    correlated in time it drops less, by a factor beta >= 1.
    """
    white = robust_sigma(flux)
    _, binned, count = bin_time(time, flux, duration * 1440)
    full = count > 0.5 * count.max()
    if full.sum() < 10 or white == 0:
        return white, 1.0
    expected = white / np.sqrt(np.median(count[full]))
    return white, max(1.0, robust_sigma(binned[full]) / expected)


def measure(
    curve: LightCurve, period: float, t0: float, duration: float, sde: float
) -> Signal:
    """Measure the depth and signal-to-noise ratio of a dip in the full data."""
    settings = load_config()["search"]
    inside = in_transit(curve.time, period, t0, duration)
    near = in_transit(curve.time, period, t0, duration, 3) & ~in_transit(
        curve.time, period, t0, duration, 1.3
    )
    away = ~in_transit(curve.time, period, t0, duration, 1.5)
    epochs = np.unique(np.round((curve.time[inside] - t0) / period))
    if inside.sum() < 3 or near.sum() < 3:
        return Signal(period, t0, duration, 0.0, np.inf, 0.0, sde, len(epochs), False)
    white, beta = correlated_noise(curve.time[away], curve.flux[away], duration)
    depth = float(curve.flux[near].mean() - curve.flux[inside].mean())
    error = float(white * beta * np.sqrt(1 / inside.sum() + 1 / near.sum()))
    snr = depth / error
    detected = (
        snr >= settings["min_snr"]
        and sde >= settings["min_sde"]
        and len(epochs) >= settings["min_transits"]
    )
    return Signal(
        period, t0, duration, depth, error, snr, sde, len(epochs), bool(detected)
    )


def find_signal(curve: LightCurve) -> Search:
    """Return the strongest periodic dip in a cleaned light curve."""
    settings = load_config()["search"]
    time, flux, count = bin_time(curve.time, curve.flux, settings["bin_minutes"])
    error = robust_sigma(curve.flux) / np.sqrt(count)
    periods, power, durations, times = periodogram(time, flux, error, settings)
    best = int(np.argmax(power))
    # Look again around the peak with much finer steps in period and time.
    step = periods[min(best + 1, len(periods) - 1)] - periods[max(best - 1, 0)]
    fine = np.linspace(periods[best] - step, periods[best] + step, 200)
    widths = durations[best] * np.linspace(0.6, 1.4, 9)
    result = BoxLeastSquares(time, flux, error).power(
        fine, widths, objective="snr", oversample=10
    )
    top = int(np.argmax(result.power))
    period = float(result.period[top])
    duration = float(result.duration[top])
    # Use the transit nearest the middle of the data as the reference time.
    t0 = float(result.transit_time[top])
    t0 += period * round((float(np.median(time)) - t0) / period)
    signal = measure(curve, period, t0, duration, detection_efficiency(power))
    return Search(signal, periods, power)


def transit_mask(
    time: np.ndarray, signals: Sequence[Signal], width: float
) -> np.ndarray:
    """Return True for points inside a transit of any signal in the list."""
    mask = np.zeros(len(time), bool)
    for s in signals:
        mask |= in_transit(time, s.period, s.t0, s.duration, width)
    return mask


def is_leftover(signal: Signal, found: Sequence[Signal], baseline: float) -> bool:
    """Return True if a signal repeats the period, or half or twice it, of another.

    After a deep dip is hidden, its edges can remain and look like a new signal.
    Periods count as equal when the shift over the whole light curve is shorter
    than one transit. A real planet in such an exact 2:1 orbit would be missed.
    """
    return any(
        abs(signal.period / s.period / n - 1) < s.duration / baseline
        for s in found
        for n in (0.5, 1, 2)
    )


def is_wave(curve: LightCurve, signal: Signal) -> bool:
    """Return True if the star's own waves explain most of a dip.

    We look for waves in the light outside the dips only, and let them predict the
    light inside. They can predict the low part of a pulsation, but not a transit.
    """
    settings, dip = load_config(), (signal.period, signal.t0, signal.duration)
    outside = ~in_transit(curve.time, *dip, settings["search"]["mask_width"])
    waves = find_waves(curve.time[outside], curve.flux[outside])
    flat = replace(curve, flux=curve.flux - waves.light(curve.time))
    left = measure(flat, *dip, signal.sde).depth
    return left < settings["waves"]["real_share"] * signal.depth


def in_step(freq: np.ndarray, signals: Sequence[Signal], baseline: float) -> np.ndarray:
    """Return True for waves that repeat with the orbit of a signal in the list.

    They can be the changing light of a hot planet or of a close pair of stars.
    Our checks must see this light, so it is not removed like a pulsation.
    """
    same = np.zeros(len(freq), bool)
    for s in signals:
        turns = freq * s.period
        close = np.abs(turns - np.round(turns)) < 0.5 * s.period / baseline
        same |= close & (turns < load_config()["waves"]["orbit_waves"])
    return same


def find_next(
    raw: LightCurve,
    found: Sequence[Signal] = (),
    freq: Sequence[float] = (),
    rounds: int | None = None,
) -> tuple[CleanResult, Search, np.ndarray]:
    """Search for one more planet; remove the star's own waves if they disturb.

    Each round removes only the strongest waves and then searches again. A hidden
    planet also makes small waves in the spectrum, and removing all waves at once
    could remove the planet too.

    Parameters
    ----------
    raw : LightCurve
        A raw light curve.
    found : sequence of Signal
        The signals that we know already. Their transits are hidden.
    freq : sequence of float
        Frequencies of the waves that we remove already.
    rounds : int, optional
        Largest number of rounds; 0 never removes waves. The default is in
        ``configs/default.yaml``.

    Returns
    -------
    The cleaned light curve, the search, and the frequencies of all removed waves.
    """
    settings, width = load_config()["waves"], load_config()["search"]["mask_width"]
    rounds = settings["max_rounds"] if rounds is None else rounds
    detrended = clean(raw, in_transit=transit_mask(raw.time, found, width))
    time = detrended.curve.time
    hidden, baseline = transit_mask(time, found, width), float(np.ptp(time))
    for rounds_left in range(rounds, -1, -1):
        cleaned = remove_waves(detrended, freq, hidden)
        visible = cleaned.curve.select(~hidden)
        search = find_signal(visible)
        signal = search.signal
        if signal.detected and not is_leftover(signal, found, baseline):
            if rounds == 0 or not is_wave(visible, signal):
                return cleaned, search, freq
        if rounds_left == 0:
            break
        most = settings["max_waves"] - len(freq)
        waves = find_waves(visible.time, visible.flux, settings["round_share"], most)
        new = waves.freq[~in_step(waves.freq, found, baseline)]
        if len(new) == 0:
            break
        freq = np.append(freq, new)
    failed = replace(search, signal=replace(signal, detected=False))
    return cleaned, failed, freq


def search_planets(
    raw: LightCurve, rounds: int | None = None
) -> tuple[CleanResult, list[Search]]:
    """Clean a raw light curve and search it again and again for planets.

    After each detection we clean again with its transits protected, hide them,
    and search the rest. The last search in the list is the first failure, or
    the final detection if ``max_planets`` was reached. ``rounds`` limits the
    removal of the star's own waves, see :func:`find_next`.
    """
    settings = load_config()["search"]
    width = settings["mask_width"]
    searches, found, freq = [], [], ()
    while len(found) < settings["max_planets"]:
        cleaned, search, freq = find_next(raw, found, freq, rounds)
        searches.append(search)
        if not search.signal.detected:
            break
        found.append(search.signal)
    if len(found) == settings["max_planets"]:
        cleaned = clean(raw, in_transit=transit_mask(raw.time, found, width))
        hidden = transit_mask(cleaned.curve.time, found, width)
        cleaned = remove_waves(cleaned, freq, hidden)
    # Measure every signal again in the final light curve.
    final = []
    for index, search in enumerate(searches):
        if not search.signal.detected:
            final.append(search)
            continue
        others = [s for i, s in enumerate(found) if i != index]
        visible = cleaned.curve.select(~transit_mask(cleaned.curve.time, others, width))
        s = search.signal
        signal = measure(visible, s.period, s.t0, s.duration, s.sde)
        final.append(Search(signal, search.periods, search.power))
    return cleaned, final
