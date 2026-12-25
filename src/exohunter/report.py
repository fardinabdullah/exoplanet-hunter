"""Run the whole pipeline on one star and build tables and summaries."""

import argparse
import logging
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from exohunter.clean import CleanResult
from exohunter.config import load_config
from exohunter.download import (
    LightCurve,
    Star,
    get_light_curve,
    get_star,
    resolve_target,
)
from exohunter.fit import Fit, derived_samples, quick_fit, run_mcmc, summarise
from exohunter.neighbours import Field, get_field
from exohunter.search import Search, Signal, search_planets, transit_mask
from exohunter.vet import Check, verdict, vet


@dataclass(frozen=True)
class PlanetResult:
    """Everything we know about one detected signal."""

    signal: Signal
    curve: LightCurve
    fit: Fit
    values: dict[str, tuple[float, float, float]]
    checks: list[Check]

    @property
    def verdict(self) -> str:
        """Return the one-sentence vetting result."""
        return verdict(self.checks)


@dataclass(frozen=True)
class StarResult:
    """The full pipeline output for one star."""

    star: Star
    raw: LightCurve
    cleaned: CleanResult
    searches: list[Search]
    planets: list[PlanetResult]


def examine(
    cleaned: CleanResult,
    signal: Signal,
    others: list[Signal],
    star: Star,
    field: Field | None,
    mcmc: bool,
) -> PlanetResult:
    """Fit and vet one signal while the transits of the ``others`` are hidden."""
    width = load_config()["search"]["mask_width"]
    curve = cleaned.curve.select(~transit_mask(cleaned.curve.time, others, width))
    fit = (run_mcmc if mcmc else quick_fit)(curve, signal, star)
    values = {k: summarise(v) for k, v in derived_samples(fit, star).items()}
    checks = vet(curve, signal, fit, star, field, others)
    return PlanetResult(signal, curve, fit, values, checks)


def analyse(
    raw: LightCurve, star: Star, mcmc: bool = False, field: Field | None = None
) -> StarResult:
    """Clean, search, fit and vet one light curve.

    ``field`` describes the sky around the star. Without it, the check for
    neighbouring stars stays unclear.

    With ``mcmc=False`` the fit takes seconds and its uncertainties are
    approximate. With ``mcmc=True`` it takes minutes and they are reliable.
    """
    cleaned, searches = search_planets(raw)
    signals = [s.signal for s in searches if s.signal.detected]
    planets = []
    for signal in signals:
        others = [s for s in signals if s is not signal]
        planets.append(examine(cleaned, signal, others, star, field, mcmc))
    return StarResult(star, raw, cleaned, searches, planets)


def sectors_used(raw: LightCurve) -> list[int]:
    """Return the sector numbers in a light curve."""
    return [int(sector) for sector in np.unique(raw.sector)]


def analyse_target(
    name: str, mcmc: bool = False, max_sectors: int | None = None
) -> StarResult:
    """Download one star by name or TIC number and run the whole pipeline."""
    tic_id = resolve_target(name)
    raw = get_light_curve(tic_id, max_sectors)
    field = get_field(tic_id, sectors_used(raw))
    return analyse(raw, get_star(tic_id), mcmc, field)


def format_value(value: tuple[float, float, float]) -> str:
    """Return ``middle ± error`` with two meaningful digits in the error."""
    middle, down, up = value
    error = max(down, up)
    if not np.isfinite(error) or error <= 0:
        return f"{middle:.4g} (no uncertainty)"
    digits = max(0, 1 - int(np.floor(np.log10(error))))
    if max(down, up) < 1.3 * min(down, up):
        return f"{middle:.{digits}f} ± {error:.{digits}f}"
    return f"{middle:.{digits}f} (+{up:.{digits}f} / −{down:.{digits}f})"


def describe(planet: PlanetResult) -> str:
    """Return a plain-English summary of one signal."""
    period = planet.values["period_days"][0]
    radius = planet.values["radius_earth"]
    if any(c.status == "failed" for c in planet.checks):
        return f"A dip that repeats every {period:.2f} days. {planet.verdict}"
    size = f"{radius[0]:.1f} times Earth's size"
    return (
        f"If it is a planet, it is about {size} and orbits every {period:.2f} days. "
        f"{planet.verdict}"
    )


def explain_no_planet(best: Signal) -> str:
    """Say in plain English why the strongest signal was not accepted."""
    limits = load_config()["search"]
    if best.snr >= limits["min_snr"] and best.sde >= limits["min_sde"]:
        return (
            f"The best signal repeats every {best.period:.2f} days, but the star's own "
            "light waves can explain it, so it is not a transit."
        )
    return (
        f"No planet signal is strong enough. The best one repeats every "
        f"{best.period:.2f} days with SNR {best.snr:.1f} and SDE {best.sde:.1f}. "
        f"We need at least {limits['min_snr']:g} for both."
    )


def vetting_table(planet: PlanetResult) -> pd.DataFrame:
    """Return the vetting checks as a table."""
    return pd.DataFrame(planet.checks)


def values_table(planet: PlanetResult) -> pd.DataFrame:
    """Return the fitted values, with uncertainties, as a table."""
    rows: list[dict[str, Any]] = [
        {"parameter": name, "value": format_value(value)}
        for name, value in planet.values.items()
    ]
    return pd.DataFrame(rows)


def main() -> None:
    """Run the pipeline from the command line and print a report."""
    parser = argparse.ArgumentParser(description="Search one star for planets.")
    parser.add_argument("target", help='star name or TIC number, e.g. "WASP-62"')
    parser.add_argument("--mcmc", action="store_true", help="slower, better errors")
    parser.add_argument("--sectors", type=int, help="how many TESS sectors to use")
    options = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    result = analyse_target(options.target, options.mcmc, options.sectors)
    print(f"\n{options.target}: {len(result.planets)} signal(s) detected")
    for planet in result.planets:
        print(f"\n{describe(planet)}\n")
        print(values_table(planet).to_string(index=False))
        print()
        print(vetting_table(planet).to_string(index=False))


if __name__ == "__main__":
    main()
