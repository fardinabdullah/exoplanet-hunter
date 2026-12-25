"""Test the search on pulsating stars, with and without removing their waves.

Run ``python -m exohunter.pulsators``. We search the real light of each star, the
same light upside down, which cannot contain transits, and the light with hidden
fake planets.
"""

import argparse
import multiprocessing
from typing import Any

import numpy as np
import pandas as pd

from exohunter.config import load_config, resolve_path
from exohunter.download import get_light_curve, get_star
from exohunter.fit import SUN_IN_EARTHS
from exohunter.inject import inject, is_recovered, upside_down
from exohunter.search import search_planets


def make_jobs() -> list[dict[str, Any]]:
    """List every light curve that we search, with random fake planets."""
    settings = load_config()["pulsators"]
    rng = np.random.default_rng(settings["seed"])
    jobs = []
    for tic_id in load_config("targets")["pulsators"]:
        jobs.append({"tic_id": tic_id, "kind": "real light"})
        jobs.append({"tic_id": tic_id, "kind": "upside down"})
        for _ in range(settings["fakes"]):
            fake = {"tic_id": tic_id, "kind": "fake planet"}
            for name in ("radius", "period"):
                low, high = np.log(settings[f"{name}_range"])
                fake[name] = float(np.exp(rng.uniform(low, high)))
            fake["impact"] = float(rng.uniform(0, settings["max_impact"]))
            fake["phase"] = float(rng.uniform())
            jobs.append(fake)
    return jobs


def run_job(job: dict[str, Any]) -> dict[str, Any]:
    """Search one light curve twice: as before (old), and with the new wave step.

    ``found`` says if the fake planet was found. ``others`` counts all signals
    that are not the fake planet.
    """
    raw, row = get_light_curve(job["tic_id"]), dict(job)
    if job["kind"] == "upside down":
        raw = upside_down(raw)
    if job["kind"] == "fake planet":
        star, period = get_star(job["tic_id"]), job["period"]
        t0 = float(np.nanmin(raw.time)) + job["phase"] * period
        raw, duration = inject(raw, star, job["radius"], period, t0, job["impact"])
        row["depth_ppm"] = 1e6 * (job["radius"] / star.radius / SUN_IN_EARTHS) ** 2
    for name, rounds in (("old", 0), ("new", None)):
        signals = [s.signal for s in search_planets(raw, rounds)[1]]
        signals = [s for s in signals if s.detected]
        fakes = []
        if job["kind"] == "fake planet":
            fakes = [s for s in signals if is_recovered(s, period, t0, duration)]
            row[f"{name}_found"] = bool(fakes)
        row[f"{name}_others"] = len(signals) - len(fakes)
        row[f"{name}_periods"] = " ".join(f"{s.period:.4f}" for s in signals)
    return row


def summary(table: pd.DataFrame) -> pd.DataFrame:
    """Count light curves, found fake planets and other signals of each kind."""
    names = ["old_found", "new_found", "old_others", "new_others"]
    numbers = table[["kind"]].join(table[names].astype(float))
    result = numbers.groupby("kind").sum()
    result.insert(0, "searched", table["kind"].value_counts())
    return result.astype(int)


def main() -> None:
    """Run the test from the command line and save the table."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--workers", type=int, default=2)
    options = parser.parse_args()
    jobs, rows = make_jobs(), []
    path = resolve_path(load_config()["pulsators"]["output"])
    with multiprocessing.Pool(options.workers) as pool:
        for row in pool.imap(run_job, jobs, chunksize=1):
            rows.append(row)
            if len(rows) % 10 == 0:
                print(f"{len(rows)} of {len(jobs)} done", flush=True)
    table = pd.DataFrame(rows).drop(columns="phase")
    table.to_csv(path, index=False, float_format="%.5g")
    print(summary(table).to_string())
    print(f"saved {path}")


if __name__ == "__main__":
    main()
