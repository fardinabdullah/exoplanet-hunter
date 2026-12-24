"""Publication-style figures shared by the notebooks, scripts and web app."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from exohunter.clean import CleanResult, clean, robust_sigma, split_at_gaps
from exohunter.download import LightCurve
from exohunter.search import Search, Signal, phase_days

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GRID = "#191919", "#666666", "#e4e4e4"

STYLE = {
    "figure.dpi": 110,
    "savefig.dpi": 160,
    "font.size": 10,
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.edgecolor": MUTED,
    "axes.titlelocation": "left",
    "axes.titlesize": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "axes.axisbelow": True,
    "grid.color": GRID,
    "grid.linewidth": 0.6,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "legend.frameon": False,
}
plt.rcParams.update(STYLE)


def new_figure(
    rows: int = 1, cols: int = 1, size: tuple[float, float] = (9, 4), **kwargs: object
) -> tuple[Figure, np.ndarray]:
    """Return a styled figure and a 2-D array of its axes."""
    return plt.subplots(
        rows, cols, figsize=size, squeeze=False, layout="constrained", **kwargs
    )


def save(figure: Figure, path: Path) -> Path:
    """Save a figure, creating its folder, and close it."""
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, facecolor="white")
    plt.close(figure)
    return path


def _points(ax: Axes, x: np.ndarray, y: np.ndarray, color: str, **kwargs: object):  # noqa: ANN202
    """Draw many small points as one image layer, so files stay small."""
    options = {"ms": 1.5, "alpha": 0.6, "mew": 0, "rasterized": True} | kwargs
    return ax.plot(x, y, ".", color=color, **options)


def plot_raw(curve: LightCurve, title: str) -> Figure:
    """Plot SAP (raw) above PDCSAP (corrected) flux, marking flagged points."""
    figure, axes = new_figure(2, 1, (9, 5.5), sharex=True)
    flagged = curve.quality != 0
    panels = [
        (axes[0, 0], curve.sap_flux, f"{title}: SAP flux (raw)"),
        (axes[1, 0], curve.flux, "PDCSAP flux (instrument trends removed)"),
    ]
    for ax, flux, name in panels:
        _points(ax, curve.time[~flagged], flux[~flagged], BLUE, label="good")
        _points(
            ax, curve.time[flagged], flux[flagged], ORANGE, ms=4, label="quality flag"
        )
        ax.set(title=name, ylabel="Flux (e$^-$/s)")
    axes[0, 0].legend(loc="lower right", bbox_to_anchor=(1, 1), ncols=2, markerscale=3)
    axes[1, 0].set_xlabel("Time (BJD − 2457000, days)")
    return figure


def plot_cleaning(result: CleanResult, title: str) -> Figure:
    """Plot the flux with its trend above the cleaned, flat flux."""
    figure, axes = new_figure(2, 1, (9, 5.5), sharex=True)
    top, bottom = axes[:, 0]
    time = result.curve.time
    _points(top, time, result.before, BLUE, label="normalised flux")
    for part in split_at_gaps(time, 0.5):
        label = "trend" if part.start == 0 else None
        top.plot(time[part], result.trend[part], color=ORANGE, lw=2, label=label)
    top.set(title=f"{title}: before detrending", ylabel="Relative flux")
    top.legend(loc="lower right", bbox_to_anchor=(1, 1), ncols=2, markerscale=6)
    _points(bottom, time, result.curve.flux, BLUE)
    bottom.set(
        title="After detrending",
        ylabel="Relative flux",
        xlabel="Time (BJD − 2457000, days)",
    )
    return figure


def plot_windows(
    curve: LightCurve, windows: list[float], centre: float, half_width: float = 1.0
) -> Figure:
    """Show how each detrending window treats one transit at time ``centre``."""
    figure, axes = new_figure(1, len(windows), (9, 3.4), sharey=True)
    for ax, window in zip(axes[0], windows, strict=True):
        cleaned = clean(curve, window=window).curve
        near = np.abs(cleaned.time - centre) < half_width
        hours = (cleaned.time[near] - centre) * 24
        _points(ax, hours, cleaned.flux[near], BLUE, ms=2.5)
        ax.set(title=f"{window:g}-day window", xlabel="Hours from mid-transit")
    axes[0, 0].set_ylabel("Relative flux")
    return figure


def plot_periodogram(search: Search, title: str, ax: Axes | None = None) -> Figure:
    """Plot BLS power against trial period and mark the best period."""
    if ax is None:
        ax = new_figure(size=(9, 3))[1][0, 0]
    best = search.signal.period
    ax.plot(search.periods, search.power, color=BLUE, lw=0.7, rasterized=True)
    ax.axvline(best, color=ORANGE, lw=6, alpha=0.3, label=f"best: {best:.4f} days")
    ax.set(xscale="log", title=title, xlabel="Trial period (days)", ylabel="BLS SNR")
    ax.set_xticks([p for p in (0.5, 1, 2, 5, 10, 20, 40) if p <= search.periods[-1]])
    ax.xaxis.set_major_formatter("{x:g}")
    ax.minorticks_off()
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1))
    return ax.figure


def binned(
    x: np.ndarray, y: np.ndarray, edges: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return the centre, mean and standard error of ``y`` in each bin of ``x``."""
    index = np.digitize(x, edges) - 1
    rows = [
        (x[index == i].mean(), y[index == i].mean(), y[index == i].std() / np.sqrt(n))
        for i in range(len(edges) - 1)
        if (n := np.sum(index == i)) >= 3
    ]
    return tuple(np.array(rows).reshape(-1, 3).T)


def plot_folded(
    curve: LightCurve,
    signal: Signal,
    title: str,
    ax: Axes | None = None,
    half_width: float = 2.0,
) -> Figure:
    """Plot all transits stacked on each other, with binned averages.

    ``half_width`` is the plotted range on each side, in transit durations.
    """
    if ax is None:
        ax = new_figure(size=(6.5, 4))[1][0, 0]
    phase = phase_days(curve.time, signal.period, signal.t0) * 24
    limit = half_width * signal.duration * 24
    near = np.abs(phase) < limit
    x, y = phase[near], (curve.flux[near] - 1) * 1e6
    _points(ax, x, y, BLUE, alpha=0.25, ms=2.5, label="2-minute data")
    centre, mean, error = binned(x, y, np.linspace(-limit, limit, 41))
    ax.errorbar(centre, mean, error, fmt="o", ms=4.5, color=ORANGE, label="binned")
    outside = y[np.abs(x) > 0.75 * signal.duration * 24]
    spread = 2 * robust_sigma(outside) if len(outside) else 1
    low = min(mean.min() if len(mean) else 0, -signal.depth * 1e6)
    ax.set_ylim(low - 1.2 * spread, 1.5 * spread)
    ax.set(title=title, xlabel="Hours from mid-transit", ylabel="Flux change (ppm)")
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1), ncols=2)
    return ax.figure


def plot_planets(curve: LightCurve, signals: list[Signal], title: str) -> Figure:
    """Plot the folded transit of each signal, side by side."""
    figure, axes = new_figure(1, len(signals), (3.6 * len(signals), 3.6))
    for ax, signal in zip(axes[0], signals, strict=True):
        plot_folded(curve, signal, f"{signal.period:.3f} days", ax)
        ax.get_legend().remove()
    for ax in axes[0, 1:]:
        ax.set_ylabel("")
    handles = axes[0, 0].get_legend_handles_labels()
    figure.legend(*handles, loc="outside upper right", ncols=2)
    figure.suptitle(title, x=0.01, ha="left", fontsize=11)
    return figure
