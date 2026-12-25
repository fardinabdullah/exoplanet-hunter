"""Run the pipeline on TESS Objects of Interest (TOIs) that are not confirmed.

``python -m exohunter.candidates --choose`` applies the fixed rule in
``configs/targets.yaml`` to the public TOI list.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from typing import Any

import numpy as np
import pandas as pd

from exohunter.config import load_config, resolve_path
from exohunter.download import (
    Star,
    get_star,
    get_toi_table,
    resolve_target,
    sectors_to_use,
)
from exohunter.inject import completeness

# Our short names for the columns of the public TOI list.
COLUMNS = {
    "TOI": "toi",
    "TIC ID": "tic_id",
    "TFOPWG Disposition": "disposition",
    "TESS Mag": "tmag",
    "Period (days)": "period",
    "Period (days) err": "period_err",
    "Epoch (BJD)": "epoch",
    "Epoch (BJD) err": "epoch_err",
    "Duration (hours)": "duration",
    "Duration (hours) err": "duration_err",
    "Depth (ppm)": "depth",
    "Depth (ppm) err": "depth_err",
    "Planet Radius (R_Earth)": "radius",
    "Planet Radius (R_Earth) err": "radius_err",
    "Stellar Radius (R_Sun)": "star_radius",
}


def toi_list() -> pd.DataFrame:
    """Return the public TOI list with our short column names, in TOI order."""
    return get_toi_table()[list(COLUMNS)].rename(columns=COLUMNS).sort_values("toi")


def injection_stars() -> list[tuple[Star, np.ndarray]]:
    """Return each star of the injection test with its recovered fractions."""
    settings = load_config()["inject"]
    table = pd.read_csv(resolve_path(settings["output"]))
    edges = settings["radius_edges"], settings["period_edges"]
    return [
        (get_star(resolve_target(name)), completeness(part, *edges)[0])
        for name, part in table.groupby("star")
    ]


def similar_recovery(
    toi: pd.Series, tests: list[tuple[Star, np.ndarray]], sectors: int
) -> float:
    """Return the fraction of similar fake planets that we found again.

    A test star counts only if the TOI's star is not larger and not fainter, so
    that the TOI is at least as easy to find. With fewer sectors than in the test
    there are fewer transits. The signal grows with the radius squared and with
    the square root of the number of transits, so we then look up a planet that is
    smaller by the fourth root of the missing part.
    """
    settings = load_config()
    share = sectors / settings["download"]["max_sectors"]
    rows, columns = (
        settings["inject"]["radius_edges"],
        settings["inject"]["period_edges"],
    )
    row = int(np.digitize(toi["radius"] * share**0.25, rows)) - 1
    column = int(np.digitize(toi["period"], columns)) - 1
    if not (0 <= row < len(rows) - 1 and 0 <= column < len(columns) - 1):
        return 0.0  # outside the range that we tested
    fractions = [
        float(fraction[row, column])
        for star, fraction in tests
        if toi["star_radius"] <= star.radius and toi["tmag"] <= star.tmag
    ]
    return max(fractions, default=0.0)


def choose(
    tois: pd.DataFrame, rule: dict[str, Any], tests: list[tuple[Star, np.ndarray]]
) -> pd.DataFrame:
    """Return every TOI that fits the rule, with the sectors that we would use."""
    most = load_config()["download"]["max_sectors"]
    right = tois["disposition"] == rule["disposition"]
    tois = tois[right & tois["period"].between(*rule["period_days"])]

    def easy(toi: pd.Series, sectors: int) -> bool:
        return similar_recovery(toi, tests, sectors) >= rule["min_recovery"]

    # Ask MAST only about TOIs that could fit if they had the most sectors.
    tois = tois[[easy(toi, most) for _, toi in tois.iterrows()]]
    with ThreadPoolExecutor(4) as pool:
        tois = tois.assign(sectors=list(pool.map(sectors_to_use, tois["tic_id"])))
    fits = [
        bool(t["sectors"]) and easy(t, len(t["sectors"])) for _, t in tois.iterrows()
    ]
    return tois[fits]


def main() -> None:
    """Apply the rule from the command line and compare it with the saved list."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--choose", action="store_true", help="apply the rule")
    parser.parse_args()
    settings = load_config("targets")["toi_candidates"]
    chosen = choose(toi_list(), settings["rule"], injection_stars())
    print(
        chosen[["toi", "tic_id", "period", "radius", "sectors"]].to_string(index=False)
    )
    same = chosen["toi"].tolist() == [item["toi"] for item in settings["list"]]
    print("same as the saved list" if same else "DIFFERENT from the saved list")


if __name__ == "__main__":
    main()
