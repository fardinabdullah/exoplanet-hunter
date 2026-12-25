"""Publication-style figures shared by the notebooks, scripts and web app."""

from pathlib import Path

import corner
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from exohunter.clean import CleanResult, clean, robust_sigma, split_at_gaps
from exohunter.config import load_config
from exohunter.download import LightCurve, Star
from exohunter.fit import Fit, TransitModel, derived_samples, summarise
from exohunter.inject import completeness
from exohunter.search import Search, Signal, phase_days
from exohunter.waves import bin_time, noise_level, spectrum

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


def plot_spectrum(curve: LightCurve, title: str) -> Figure:
    """Plot how high a sine wave is at every frequency, with our limit for a wave."""
    settings = load_config()["waves"]
    minutes, (low, high) = settings["bin_minutes"], settings["cycles_per_day"]
    time, flux, _ = bin_time(curve.time, curve.flux, minutes)
    freq, height = spectrum(time, flux, minutes / 1440)
    use = (freq >= low) & (freq <= high)
    freq, height = freq[use], height[use] * 1e6
    limit = settings["min_strength"] * noise_level(freq, height)
    figure, axes = new_figure(size=(9, 3))
    ax = axes[0, 0]
    ax.plot(freq, height, color=BLUE, lw=0.7, rasterized=True)
    ax.plot(freq, limit, color=ORANGE, lw=2, label="limit for a clear wave")
    ax.set(xlabel="Waves per day", ylabel="Height (ppm)", title=title)
    ax.legend(loc="upper right")
    return figure


def plot_waves(
    before: CleanResult, after: CleanResult, searches: list[Search], title: str
) -> Figure:
    """Show how a search changes when the star's own waves are removed.

    ``before`` and ``after`` are the light curve with and without the waves, and
    ``searches`` holds the first search of each.
    """
    figure, axes = new_figure(2, 2, (11, 7))
    figure.suptitle(title, x=0.01, ha="left")
    curve, waves = before.curve, after.trend / before.trend - 1
    start = curve.time[0] + 1
    part = (curve.time > start) & (curve.time < start + 1.5)
    hours, ax = (curve.time[part] - start) * 24, axes[0, 0]
    _points(ax, hours, (curve.flux[part] - 1) * 1e6, BLUE, ms=3)
    ax.plot(hours, waves[part] * 1e6, color=ORANGE, lw=2, label="waves that we remove")
    ax.set(xlabel="Hours", ylabel="Flux change (ppm)", title="1. The star pulsates")
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1))
    plot_periodogram(searches[0], "2. Search with the waves", axes[0, 1])
    plot_periodogram(searches[1], "3. Search without the waves", axes[1, 0])
    plot_folded(after.curve, searches[1].signal, "4. The new dip", axes[1, 1])
    return figure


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


def plot_fit(fit: Fit, title: str) -> Figure:
    """Plot the folded data with the best model, and the residuals below."""
    figure, axes = new_figure(
        2, 1, (6.5, 5.5), sharex=True, gridspec_kw={"height_ratios": [3, 1]}
    )
    top, bottom = axes[:, 0]
    data, best = fit.data, fit.best
    model = TransitModel(data.half_width)
    x = phase_days(data.time, best[1], best[0]) * 24
    flux = (data.flux / best[7] - 1) * 1e6
    residual = flux - (model(best, data.time) / best[7] - 1) * 1e6
    limit = data.half_width * 24
    edges = np.linspace(-limit, limit, 41)

    _points(top, x, flux, BLUE, alpha=0.25, ms=2.5, label="2-minute data")
    centre, mean, error = binned(x, flux, edges)
    top.errorbar(centre, mean, error, fmt="o", ms=4.5, color=ORANGE, label="binned")
    hours = np.linspace(-limit, limit, 600)
    curve = (model(best, best[0] + hours / 24) / best[7] - 1) * 1e6
    top.plot(hours, curve, color=INK, lw=1.8, zorder=3, label="best model")
    spread = 3 * robust_sigma(residual)
    top.set(title=title, ylabel="Flux change (ppm)")
    top.set_ylim(curve.min() - spread, spread)
    top.legend(loc="lower left", fontsize=8)

    centre, mean, error = binned(x, residual, edges)
    bottom.axhline(0, color=INK, lw=1.2)
    bottom.errorbar(centre, mean, error, fmt="o", ms=4.5, color=ORANGE)
    bottom.set(xlabel="Hours from mid-transit", ylabel="Residual (ppm)")
    return figure


def plot_corner(fit: Fit, star: Star) -> Figure:
    """Plot the posterior of the main parameters and how they are linked."""
    values = derived_samples(fit, star)
    labels = {
        "period_days": "Period (days)",
        "radius_ratio": "$R_p/R_*$",
        "impact_parameter": "Impact parameter",
        "a_over_rstar": "$a/R_*$",
        "duration_hours": "Duration (h)",
    }
    table = np.column_stack([values[name] for name in labels])
    # Show the period as seconds from its median: the digits are easier to read.
    middle = np.median(table[:, 0])
    table[:, 0] = (table[:, 0] - middle) * 86400
    names = [f"Period − {middle:.5f} d (s)", *list(labels.values())[1:]]
    figure = plt.figure(figsize=(9, 9))
    corner.corner(
        table,
        labels=names,
        quantiles=[0.15865, 0.5, 0.84135],
        color=BLUE,
        fig=figure,
        plot_datapoints=False,
        label_kwargs={"fontsize": 9},
    )
    for ax, column in zip(
        np.diag(np.reshape(figure.axes, (5, 5))), table.T, strict=True
    ):
        middle, down, up = summarise(column)
        digits = max(0, 1 - int(np.floor(np.log10(min(down, up)))))
        ax.set_title(
            f"${middle:.{digits}f}_{{-{down:.{digits}f}}}^{{+{up:.{digits}f}}}$",
            fontsize=10,
            loc="center",
        )
    for ax in figure.axes:
        ax.grid(False)
        ax.tick_params(labelsize=7)
    return figure


def plot_validation(table: pd.DataFrame) -> Figure:
    """Compare our periods and radii with the published ones.

    The upper panels show the values, the lower panels the differences.
    """
    found = table[table["status"] == "found"]
    figure, axes = new_figure(
        2, 2, (9.5, 6.5), sharex="col", gridspec_kw={"height_ratios": [2.2, 1]}
    )
    names = {"period": "Period (days)", "radius": "Radius (Earths)"}
    for column, (key, label) in enumerate(names.items()):
        top, bottom = axes[:, column]
        x, y = found[f"{key}_published"], found[key]
        x_err = found[f"{key}_published_err"].fillna(0)
        y_err = found[f"{key}_err"]
        ends = np.array([x.min() * 0.75, x.max() * 1.35])
        top.plot(ends, ends, color=MUTED, lw=1, label="perfect agreement")
        options = {"fmt": "o", "ms": 6, "color": BLUE, "mec": "white", "lw": 1.3}
        top.errorbar(x, y, y_err, x_err, **options, label="planet")
        top.set(
            xscale="log",
            yscale="log",
            ylabel=f"This work: {label[0].lower()}{label[1:]}",
        )
        top.set(title=label)
        bottom.axhline(0, color=MUTED, lw=1)
        if key == "period":
            scale, unit = 86400, "seconds"
        else:
            scale, unit = 100 / x, "%"
        error = np.hypot(x_err, y_err) if key == "radius" else y_err
        bottom.errorbar(x, (y - x) * scale, error * scale, **options)
        bottom.set(
            xlabel=f"Published {label[0].lower()}{label[1:]}",
            ylabel=f"Difference ({unit})",
        )
        for axis in (top.xaxis, top.yaxis, bottom.xaxis):
            axis.set_major_formatter("{x:g}")
        ticks = [1, 2, 5, 10, 20]
        for ax in (top, bottom):
            ax.set_xticks(ticks)
            ax.minorticks_off()
        top.set_yticks(ticks)
        top.set(xlim=ends, ylim=ends)
    axes[0, 0].legend(loc="upper left")
    return figure


def plot_completeness(
    table: pd.DataFrame, radius_edges: list[float], period_edges: list[float]
) -> Figure:
    """Draw one heatmap of the recovered fraction for each star."""
    stars = list(dict.fromkeys(table["star"]))
    figure, axes = new_figure(1, len(stars), (4.8 * len(stars), 4.2), sharey=True)
    for ax, star in zip(axes[0], stars, strict=True):
        part = table[table["star"] == star]
        fraction, _ = completeness(part, radius_edges, period_edges)
        image = ax.imshow(
            fraction, origin="lower", cmap="Blues", vmin=0, vmax=1, aspect="auto"
        )
        for (row, column), value in np.ndenumerate(fraction):
            color = "white" if value > 0.55 else INK
            ax.text(column, row, f"{value:.0%}", ha="center", va="center", color=color)
        ax.grid(False)
        ax.set_xticks(np.arange(len(period_edges)) - 0.5, period_edges)
        ax.set_yticks(np.arange(len(radius_edges)) - 0.5, radius_edges)
        ax.set(title=star, xlabel="Period (days)")
    axes[0, 0].set_ylabel("Planet radius (Earths)")
    figure.colorbar(image, ax=axes[0].tolist(), label="Fraction recovered")
    return figure


def plot_candidates(table: pd.DataFrame, points: pd.DataFrame, cols: int = 3) -> Figure:
    """Show the stacked transits of every chosen TOI, and our result in words.

    ``table`` and ``points`` are the two files that ``exohunter.candidates`` saves.
    """
    chosen = table[table["chosen"].astype(bool)]
    rows = -(-len(chosen) // cols)
    figure, axes = new_figure(rows, cols, (3.3 * cols, 2.6 * rows + 0.4))
    for ax in axes.flat[len(chosen) :]:
        ax.set_visible(False)
    for ax, (_, toi) in zip(axes.flat, chosen.iterrows(), strict=False):
        part = points[points["toi"] == toi["toi"]]
        data, model = (part[part["kind"] == kind] for kind in ("data", "model"))
        depth = -toi["depth_toi"]
        ax.axhline(depth, color=MUTED, lw=1.3, ls=(0, (5, 3)), label="TOI list")
        options = {"fmt": "o", "ms": 4, "color": ORANGE, "lw": 1.1, "label": "data"}
        ax.errorbar(data["hours"], data["ppm"], data["ppm_err"], **options)
        x, y = model["hours"], model["ppm"]
        ax.plot(x, y, color=INK, lw=1.8, zorder=3, label="our model")
        ax.set_title(f"TOI {toi['toi']:.2f} ({toi['period_toi']:.2f} d)", fontsize=10)
        ax.set_title(toi["result"], loc="right", fontsize=10, fontweight="bold")
        if isinstance(toi.get("published_name"), str):  # empty for other TOIs
            note = f"confirmed\nby others:\n{toi['published_name']}"
            ax.text(0.03, 0.5, note, transform=ax.transAxes, va="center", fontsize=8)
    for ax in axes[-1]:
        ax.set_xlabel("Hours from mid-transit")
    for ax in axes[:, 0]:
        ax.set_ylabel("Flux change (ppm)")
    handles = axes[0, 0].get_legend_handles_labels()
    figure.legend(*handles, loc="outside upper right", ncols=3)
    return figure
