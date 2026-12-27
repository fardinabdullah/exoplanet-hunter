"""Find the light waves of a pulsating star, so that they can be removed.

Some stars swell and shrink, or ripple, in a steady rhythm. Their brightness then
follows a sum of sine waves. A transit search can mistake the low part of a wave
for a planet, and a real planet can stay hidden below the waves.
"""

from collections.abc import Sequence
from dataclasses import dataclass, replace

import numpy as np

from exohunter.clean import CleanResult, Step
from exohunter.config import load_config


@dataclass(frozen=True)
class Waves:
    """A sum of sine waves: ``freq`` in cycles per day, heights as a part of 1."""

    freq: np.ndarray
    sine: np.ndarray
    cosine: np.ndarray
    middle: float  # the time from which the waves are counted

    def __len__(self) -> int:
        """Return the number of waves."""
        return len(self.freq)

    def light(self, time: np.ndarray, width: float = 0.0) -> np.ndarray:
        """Return the brightness change that the waves cause at each time.

        ``width`` is the length in days of one average. A fast wave goes up and
        down within a long average, and therefore looks smaller in it.
        """
        total = np.zeros(len(time))
        shrink = np.sinc(self.freq * width)
        for freq, sine, cosine in zip(
            self.freq, self.sine * shrink, self.cosine * shrink, strict=True
        ):
            angle = 2 * np.pi * freq * (time - self.middle)
            total += sine * np.sin(angle) + cosine * np.cos(angle)
        return total


def bin_time(
    time: np.ndarray, flux: np.ndarray, minutes: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Average the flux in time bins; return bin time, flux and point count."""
    _, index = np.unique(
        np.floor((time - time[0]) / (minutes / 1440)), return_inverse=True
    )
    count = np.bincount(index)
    return (
        np.bincount(index, time) / count,
        np.bincount(index, flux) / count,
        count,
    )


def spectrum(
    time: np.ndarray, flux: np.ndarray, width: float
) -> tuple[np.ndarray, np.ndarray]:
    """Return frequencies (cycles per day) and the height of the wave at each one.

    This is a Fourier transform of averages over ``width`` days. We put them on an
    even time grid, with zero in the gaps, and add zeros at the end, which gives
    about ten steps across the narrowest possible peak.
    """
    place = np.round((time - time[0]) / width).astype(int)
    size = 2 ** int(np.ceil(np.log2(10 * (place[-1] + 1))))
    even = np.zeros(size)
    even[place] = flux - flux.mean()
    height = 2 * np.abs(np.fft.rfft(even)) / len(time)
    return np.fft.rfftfreq(size, width), height


def noise_level(freq: np.ndarray, height: np.ndarray, width: float = 3.0) -> np.ndarray:
    """Return the usual height of the spectrum near each frequency.

    We take the median in blocks of ``width`` cycles per day, because a few high
    peaks hardly change a median.
    """
    blocks = max(1, round(np.ptp(freq) / width))
    middle = [part.mean() for part in np.array_split(freq, blocks)]
    level = [np.median(part) for part in np.array_split(height, blocks)]
    return np.interp(freq, middle, level)


def _solve(shape: np.ndarray, flux: np.ndarray) -> np.ndarray:
    """Return the least-squares weights of the columns in ``shape``."""
    return np.linalg.lstsq(shape.T @ shape, shape.T @ flux, rcond=None)[0]


def fit_waves(
    time: np.ndarray, flux: np.ndarray, freq: Sequence[float], width: float
) -> Waves:
    """Fit all waves at the same time, and improve their frequencies.

    ``time`` and ``flux`` are averages over ``width`` days.
    """
    middle, freq = float(np.mean(time)), np.asarray(freq, float)
    turns, count = 2 * np.pi * (time - middle)[:, None], len(freq)
    for last in (False, False, True):
        sin, cos = np.sin(turns * freq), np.cos(turns * freq)
        shape = np.column_stack([sin, cos, np.ones(len(time))])
        parts = _solve(shape, flux)
        sine, cosine = parts[:count], parts[count : 2 * count]
        if last:
            break
        # How the light changes when a frequency grows a little.
        slope = turns * (sine * cos - cosine * sin)
        shift = _solve(np.column_stack([shape, slope]), flux)[-count:]
        limit = 0.5 / np.ptp(time)
        freq = freq + np.clip(shift, -limit, limit)
    shrink = np.sinc(freq * width)
    return Waves(freq, sine / shrink, cosine / shrink, middle)


def highest_peaks(
    freq: np.ndarray, height: np.ndarray, lowest: float, apart: float = 0.5
) -> list[float]:
    """Return the frequencies of all separate peaks of at least ``lowest``.

    Gaps in the data give every peak some false neighbours. So we take the highest
    peak, skip everything closer than ``apart`` cycles per day, and continue.
    """
    height, peaks = height.copy(), []
    while height.max() >= lowest:
        peaks.append(float(freq[np.argmax(height)]))
        height[np.abs(freq - peaks[-1]) < apart] = -1
    return peaks


def find_waves(
    time: np.ndarray, flux: np.ndarray, share: float = 0.0, most: int | None = None
) -> Waves:
    """Find the waves of a star, the strongest first.

    Parameters
    ----------
    time, flux : array
        A cleaned light curve without the known transits.
    share : float
        Stop at waves that are lower than this part of the highest one.
    most : int, optional
        Largest number of waves. The default is in ``configs/default.yaml``.
    """
    settings = load_config()["waves"]
    width = settings["bin_minutes"] / 1440
    most = settings["max_waves"] if most is None else most
    time, flux, _ = bin_time(time, flux, settings["bin_minutes"])
    none = np.array([])
    waves, lowest = Waves(none, none, none, float(np.mean(time))), 0.0
    while len(waves) < most:
        freq, height = spectrum(time, flux - waves.light(time, width), width)
        slow, fast = settings["cycles_per_day"]
        good = (freq >= slow) & (freq <= fast)
        freq, height = freq[good], height[good]
        height[height < settings["min_strength"] * noise_level(freq, height)] = 0
        top = height.max()
        if top == 0 or top < lowest:
            break
        lowest = max(lowest, share * top)
        # Fit peaks of similar height together. This is faster than one by one.
        new = highest_peaks(freq, height, max(lowest, 0.7 * top))
        together = np.append(waves.freq, new)[:most]
        waves = fit_waves(time, flux, together, width)
    return waves


def remove_waves(
    cleaned: CleanResult, freq: Sequence[float], in_transit: np.ndarray
) -> CleanResult:
    """Divide waves with the given frequencies out of a cleaned light curve.

    Points where ``in_transit`` is true (known transits) are not used in the fit.
    The waves become part of the trend, and the log gets one more line.
    """
    if len(freq) == 0:
        return cleaned
    minutes = load_config()["waves"]["bin_minutes"]
    curve, use = cleaned.curve, ~in_transit
    time, flux, _ = bin_time(curve.time[use], curve.flux[use], minutes)
    level = 1 + fit_waves(time, flux, freq, minutes / 1440).light(curve.time)
    curve = replace(curve, flux=curve.flux / level, flux_err=curve.flux_err / level)
    note = f"{len(freq)} sine wave{'s' if len(freq) > 1 else ''} of the star itself"
    log = [*cleaned.log, Step("remove waves", 0, len(curve), note)]
    return CleanResult(curve, cleaned.before, cleaned.trend * level, log)
