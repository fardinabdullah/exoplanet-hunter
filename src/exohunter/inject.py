"""Measure which planets the search can find, and how often it is wrong.

Injection-recovery hides fake transits in real raw data and runs the same
cleaning and search as for real planets. Run ``python -m exohunter.inject``.
"""

import argparse
import multiprocessing
from dataclasses import replace
from typing import Any

import numpy as np
import pandas as pd

from exohunter.clean import clean
from exohunter.config import load_config, resolve_path
from exohunter.download import LightCurve, Star, get_light_curve, get_star
from exohunter.download import resolve_target as resolve
from exohunter.fit import G_SUN, SUN_IN_EARTHS, TransitModel
from exohunter.search import Signal, find_signal, phase_days, search_planets
from exohunter.search import transit_mask as mask_of

_RAW: dict[str, LightCurve] = {}


def without_planets(raw: LightCurve) -> LightCurve:
    """Return raw data without the transits of every planet we can detect."""
    _, searches = search_planets(raw)
    found = [s.signal for s in searches if s.signal.detected]
    width = load_config()["search"]["mask_width"]
    return raw.select(~mask_of(raw, found, width))


def orbit_and_duration(
    star: Star, period: float, rp: float, b: float
) -> tuple[float, float]:
    """Return a / R_star and the transit duration (days) for a circular orbit."""
    density = star.mass / star.radius**3
    a = (G_SUN * density * period**2 / (4 * np.pi**2)) ** (1 / 3)
    sin_i = np.sqrt(1 - (b / a) ** 2)
    chord = np.sqrt((1 + rp) ** 2 - b**2)
    return a, period / np.pi * np.arcsin(min(1.0, chord / (a * sin_i)))


def inject(
    raw: LightCurve, star: Star, radius: float, period: float, t0: float, b: float
) -> tuple[LightCurve, float]:
    """Multiply raw flux by a transit model; return it with the duration."""
    rp = radius / (star.radius * SUN_IN_EARTHS)
    _, duration = orbit_and_duration(star, period, rp, b)
    theta = np.array([t0, period, rp, b, np.log(duration), 0.3, 0.3, 1.0])
    model = np.ones(len(raw))
    known = np.isfinite(raw.time)
    model[known] = TransitModel(0.8 * duration)(theta, raw.time[known])
    return replace(raw, flux=raw.flux * model), duration


def is_recovered(signal: Signal, period: float, t0: float, duration: float) -> bool:
    """Return True if a detected signal is the planet that we injected."""
    offset = abs(phase_days(np.array([signal.t0]), period, t0)[0])
    same_period = abs(signal.period / period - 1) < 0.01
    return bool(signal.detected and same_period and offset < duration)


def run_injection(job: dict[str, Any]) -> dict[str, Any]:
    """Inject one fake planet, search for it, and return one table row."""
    name = job["star"]
    star = get_star(resolve(name))
    if name not in _RAW:
        # The planet-free light curve is prepared once by the main process.
        saved = np.load(resolve_path(f"data/injection_{name}.npz"))
        _RAW[name] = LightCurve(**saved)
    raw = _RAW[name]
    t0 = float(np.nanmin(raw.time)) + job["phase"] * job["period"]
    curve, duration = inject(raw, star, job["radius"], job["period"], t0, job["impact"])
    signal = find_signal(clean(curve).curve).signal
    return job | {
        "found_period": signal.period,
        "snr": signal.snr,
        "sde": signal.sde,
        "recovered": is_recovered(signal, job["period"], t0, duration),
    }


def make_jobs(settings: dict[str, Any]) -> list[dict[str, Any]]:
    """Return random fake planets, the same number in every heatmap cell."""
    rng = np.random.default_rng(settings["seed"])
    radii, periods = settings["radius_edges"], settings["period_edges"]
    return [
        {
            "star": star,
            "radius": float(np.exp(rng.uniform(*np.log(radii[i : i + 2])))),
            "period": float(np.exp(rng.uniform(*np.log(periods[j : j + 2])))),
            "phase": float(rng.uniform()),
            "impact": float(rng.uniform(0, settings["max_impact"])),
        }
        for star in settings["stars"]
        for i in range(len(radii) - 1)
        for j in range(len(periods) - 1)
        for _ in range(settings["per_cell"])
    ]


def completeness(
    table: pd.DataFrame, radius_edges: list[float], period_edges: list[float]
) -> tuple[np.ndarray, np.ndarray]:
    """Return the recovered fraction and the count in each radius-period cell."""
    bins = [np.array(radius_edges, float), np.array(period_edges, float)]
    good = table[table["recovered"].astype(bool)]
    total = np.histogram2d(table["radius"], table["period"], bins)[0]
    hits = np.histogram2d(good["radius"], good["period"], bins)[0]
    with np.errstate(invalid="ignore"):
        return hits / total, total


def upside_down(raw: LightCurve) -> LightCurve:
    """Mirror each sector around its median, so dips become bumps."""
    flux = raw.flux.copy()
    for sector in np.unique(raw.sector):
        here = raw.sector == sector
        flux[here] = 2 * np.nanmedian(flux[here]) - flux[here]
    return replace(raw, flux=flux)


def false_alarm(name: str) -> dict[str, Any]:
    """Search one real light curve that cannot contain transits."""
    raw = upside_down(without_planets(get_light_curve(resolve(name))))
    signal = find_signal(clean(raw).curve).signal
    return {
        "star": name,
        "period": signal.period,
        "snr": signal.snr,
        "sde": signal.sde,
        "false_alarm": signal.detected,
    }


def main() -> None:
    """Run both tests from the command line and save their tables."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--limit", type=int, help="only this many random injections")
    parser.add_argument("--only", choices=["inject", "alarms"])
    options = parser.parse_args()
    settings = load_config()["inject"]
    with multiprocessing.Pool(options.workers) as pool:
        if options.only != "inject":
            rows = pool.map(false_alarm, load_config("targets")["validation"], 1)
            alarms = pd.DataFrame(rows)
            print(alarms.to_string(index=False), flush=True)
            path = resolve_path(settings["false_alarm_output"])
            alarms.to_csv(path, index=False, float_format="%.5g")
        if options.only != "alarms":
            for name in settings["stars"]:
                raw = without_planets(get_light_curve(resolve(name)))
                np.savez(resolve_path(f"data/injection_{name}.npz"), **vars(raw))
            jobs = make_jobs(settings)
            np.random.default_rng(0).shuffle(jobs)
            jobs = jobs[: options.limit]
            rows = []
            for row in pool.imap_unordered(run_injection, jobs, chunksize=4):
                rows.append(row)
                if len(rows) % 50 == 0:
                    print(f"{len(rows)} of {len(jobs)} done", flush=True)
            table = pd.DataFrame(rows).sort_values(["star", "radius", "period"])
            print(f"recovered {table['recovered'].mean():.0%} of {len(table)}")
            if options.limit is None:
                path = resolve_path(settings["output"])
                table.to_csv(path, index=False, float_format="%.5g")


if __name__ == "__main__":
    main()
