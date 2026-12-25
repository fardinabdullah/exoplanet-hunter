"""Compare the pipeline with published planets (Phase 6).

Run ``python -m exohunter.validate --mcmc`` to repeat the whole validation. Each
star is saved when it finishes, so a stopped run continues where it left off.
"""

import argparse
import json
import multiprocessing
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from exohunter.config import load_config, resolve_path
from exohunter.download import (
    get_light_curve,
    get_published_planets,
    get_star,
    resolve_target,
)
from exohunter.neighbours import get_field
from exohunter.report import PlanetResult, StarResult, analyse, sectors_used

COMPARED = {
    "period": ("period_days", "pl_orbper"),
    "radius": ("radius_earth", "pl_rade"),
    "ratio": ("radius_ratio", "pl_ratror"),
    "duration": ("duration_hours", "pl_trandur"),
}


def match(
    period: float, results: list[PlanetResult], tolerance: float
) -> tuple[PlanetResult | None, str]:
    """Find the detected signal for a published period.

    Returns the result and "found", "wrong multiple" (half or twice the period)
    or "missed".
    """
    for multiple, label in (
        (1, "found"),
        (0.5, "wrong multiple"),
        (2, "wrong multiple"),
    ):
        for result in results:
            if abs(result.signal.period / (period * multiple) - 1) < tolerance:
                return result, label
    return None, "missed"


def compare_star(
    name: str, result: StarResult, published: list[dict[str, Any]]
) -> list[dict[str, Any]]:
    """Return one row for each transiting planet, plus one for each extra signal."""
    tolerance = load_config()["validate"]["period_tolerance"]
    baseline = float(np.ptp(result.cleaned.curve.time))
    rows, used = [], []
    for planet in published:
        if not planet.get("tran_flag"):
            continue  # found with another method; it never crosses its star
        found, status = match(planet["pl_orbper"], result.planets, tolerance)
        row = {
            "star": name,
            "planet": planet["pl_name"],
            "status": status,
            "sectors": len(np.unique(result.raw.sector)),
            "baseline_days": round(baseline, 1),
        }
        row |= published_values(planet)
        if found:
            used.append(found)
            row |= measured(found)
        rows.append(row)
    for extra in result.planets:
        if not any(extra is u for u in used):
            rows.append(
                {"star": name, "planet": "(extra signal)", "status": "extra"}
                | {"baseline_days": round(baseline, 1)}
                | measured(extra)
            )
    return rows


def published_values(planet: dict[str, Any]) -> dict[str, Any]:
    """Return the Exoplanet Archive's values for one planet as table columns."""
    row: dict[str, Any] = {}
    for label, (_, column) in COMPARED.items():
        row[f"{label}_published"] = planet[column]
        errors = [planet.get(f"{column}err{i}") for i in (1, 2)]
        known = [abs(e) for e in errors if e is not None]
        row[f"{label}_published_err"] = max(known) if known else None
    return row


def measured(planet: PlanetResult) -> dict[str, Any]:
    """Return our own values for one signal as table columns."""
    row: dict[str, Any] = {"snr": planet.signal.snr, "transits": planet.signal.transits}
    for label, (name, _) in COMPARED.items():
        middle, down, up = planet.values[name]
        row |= {label: middle, f"{label}_err": max(down, up)}
    row["impact"] = planet.values["impact_parameter"][0]
    row["converged"] = planet.fit.converged
    row["method"] = planet.fit.method
    row["not_passed"] = "; ".join(
        f"{c.name}: {c.status}" for c in planet.checks if c.status != "passed"
    )
    return row


def run_star(job: tuple[str, bool, Path]) -> str:
    """Analyse one star and save its rows; skip it if they already exist."""
    name, mcmc, folder = job
    path = folder / f"{name.replace(' ', '_')}.json"
    if path.exists():
        return f"{name}: already done"
    tic_id = resolve_target(name)
    raw = get_light_curve(tic_id)
    field = get_field(tic_id, sectors_used(raw))
    result = analyse(raw, get_star(tic_id), mcmc, field)
    rows = compare_star(name, result, get_published_planets(tic_id))
    path.write_text(json.dumps(rows, indent=1, default=float), encoding="utf-8")
    return f"{name}: " + ", ".join(f"{r['planet']} {r['status']}" for r in rows)


def run_all(mcmc: bool, workers: int) -> pd.DataFrame:
    """Analyse every validation star and return one table."""
    names = load_config("targets")["validation"]
    folder = resolve_path("data/validation") / ("mcmc" if mcmc else "quick")
    folder.mkdir(parents=True, exist_ok=True)
    jobs = [(name, mcmc, folder) for name in names]
    with multiprocessing.Pool(workers) as pool:
        for message in pool.imap(run_star, jobs, chunksize=1):
            print(message, flush=True)
    rows = []
    for name in names:
        path = folder / f"{name.replace(' ', '_')}.json"
        rows += json.loads(path.read_text(encoding="utf-8"))
    return pd.DataFrame(rows)


def main() -> None:
    """Run the validation from the command line and save the table."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--mcmc", action="store_true", help="use the full MCMC fit")
    parser.add_argument("--workers", type=int, default=2)
    options = parser.parse_args()
    table = run_all(options.mcmc, options.workers)
    if options.mcmc:
        path = resolve_path(load_config()["validate"]["output"])
        table.to_csv(path, index=False, float_format="%.9g")
        print(f"saved {path}")


if __name__ == "__main__":
    main()
