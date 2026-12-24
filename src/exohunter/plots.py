"""Publication-style figures shared by the notebooks, scripts and web app."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from exohunter.clean import CleanResult, clean, split_at_gaps
from exohunter.download import LightCurve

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
