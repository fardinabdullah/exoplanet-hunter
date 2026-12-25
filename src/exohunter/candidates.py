"""Run the pipeline on TESS Objects of Interest (TOIs) that are not confirmed.

``python -m exohunter.candidates --choose`` applies the fixed rule in
``configs/targets.yaml`` to the public TOI list. ``python -m exohunter.candidates``
analyses every chosen star and saves the tables. A signal that passes every check
is still only a candidate.
"""

import argparse
import json
import multiprocessing
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from functools import cache
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from exohunter.clean import clean
from exohunter.config import load_config, resolve_path
from exohunter.download import (
    BTJD_OFFSET,
    LightCurve,
    Star,
    get_light_curve,
    get_published_planets,
    get_star,
    get_toi_table,
    resolve_target,
    sectors_to_use,
)
from exohunter.fit import (
    SUN_IN_EARTHS,
    FitData,
    TransitModel,
    mid_transit_depth,
    select_data,
    summarise,
)
from exohunter.inject import completeness, inject, is_recovered
from exohunter.neighbours import get_field
from exohunter.report import PlanetResult, StarResult, analyse, examine, sectors_used
from exohunter.search import (
    Signal,
    bin_time,
    in_transit,
    measure,
    phase_days,
    search_planets,
    transit_mask,
)
from exohunter.validate import match, measured, published_values
from exohunter.vet import overall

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
COMPARED = ("period", "depth", "radius", "duration")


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


@cache
def tested_range() -> tuple[int, list[float], list[float]]:
    """Return the sectors, radius cells and period cells of the injection test."""
    settings = load_config()
    cells = settings["inject"]
    most = settings["download"]["max_sectors"]
    return most, cells["radius_edges"], cells["period_edges"]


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
    most, rows, columns = tested_range()
    row = int(np.digitize(toi["radius"] * (sectors / most) ** 0.25, rows)) - 1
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
    """Return every TOI that fits the rule, with the sectors that we would use.

    ``promised`` is the fraction of similar fake planets that we found around the
    test stars.
    """
    most, limit = tested_range()[0], rule["min_recovery"]
    right = tois["disposition"] == rule["disposition"]
    tois = tois[right & tois["period"].between(*rule["period_days"])]
    # Ask MAST only about TOIs that could fit if they had the most sectors.
    best = [similar_recovery(toi, tests, most) for _, toi in tois.iterrows()]
    tois = tois[np.array(best) >= limit]
    with ThreadPoolExecutor(4) as pool:
        tois = tois.assign(sectors=list(pool.map(sectors_to_use, tois["tic_id"])))
    # Without any sector the radius counts as zero, which is outside the range.
    promised = [
        similar_recovery(t, tests, len(t["sectors"])) for _, t in tois.iterrows()
    ]
    tois = tois.assign(promised=promised)
    return tois[tois["promised"] >= limit]


def predicted_transit(toi: dict[str, Any], time: float) -> tuple[float, float]:
    """Return the predicted mid-transit nearest to ``time``, and its uncertainty.

    Both are in days (BTJD). We add whole orbits to the transit time in the TOI
    list, so the uncertainty of the period grows with every orbit.
    """
    first = toi["epoch"] - BTJD_OFFSET
    orbits = round((time - first) / toi["period"])
    error = np.hypot(toi["epoch_err"], orbits * toi["period_err"])
    return first + orbits * toi["period"], float(error)


def time_offset(toi: dict[str, Any], planet: PlanetResult) -> tuple[float, float]:
    """Return how late our transit is compared with the TOI list, in hours."""
    time, down, up = planet.values["t0_btjd"]
    expected, error = predicted_transit(toi, time)
    return (time - expected) * 24, float(np.hypot(error, max(down, up))) * 24


def match_toi(
    toi: dict[str, Any], planets: list[PlanetResult]
) -> tuple[PlanetResult | None, str]:
    """Find the signal of a TOI: it needs the same period and transit times."""
    tolerance = load_config()["validate"]["period_tolerance"]
    planet, status = match(toi["period"], planets, tolerance)
    if planet is not None and status == "found":
        offset, error = time_offset(toi, planet)
        if abs(offset) > planet.values["duration_hours"][0] + 3 * error:
            return None, "missed"  # same period by chance, but other times
    return planet, status


def look_at_prediction(
    toi: dict[str, Any], raw: LightCurve, others: list[Signal]
) -> tuple[LightCurve, Signal]:
    """Clean the data and measure the dip at the times that the TOI list predicts.

    No search is needed here, so this can show why the search missed a TOI. The
    predicted times are uncertain, so we move them by up to 3 sigma and keep the
    clearest dip. The transits of ``others`` are hidden.
    """
    width = load_config()["search"]["mask_width"]
    middle, error = predicted_transit(toi, float(np.nanmedian(raw.time)))
    period, duration = toi["period"], toi["duration"] / 24
    hidden = transit_mask(raw.time, others, width)
    ours = in_transit(raw.time, period, middle, duration, width)
    curve = clean(raw, in_transit=hidden | ours).curve
    curve = curve.select(~transit_mask(curve.time, others, width))
    times = middle + 3 * error * np.linspace(-1, 1, 25)
    dips = [measure(curve, period, time, duration, sde=0.0) for time in times]
    return curve, max(dips, key=lambda dip: dip.snr)


def our_values(planet: PlanetResult, fast_result: str) -> dict[str, Any]:
    """Return our measurements and the result of every check as table columns."""
    row = measured(planet) | {"sde": planet.signal.sde}
    time, down, up = planet.values["t0_btjd"]
    row |= {"t0_btjd": time, "t0_btjd_err": max(down, up)}
    depth, down, up = summarise(mid_transit_depth(planet.fit) * 1e6)
    row |= {"depth": depth, "depth_err": max(down, up)}
    for check in planet.checks:
        name = "".join(c if c.isalnum() else "_" for c in check.name.lower())
        row[f"check_{name}"] = check.status
    details = [f"{c.name}: {c.status}, {c.detail}" for c in planet.checks]
    return row | {
        "result": overall(planet.checks),
        "fast_result": fast_result,
        "details": "; ".join(details),
    }


def compare_toi(
    toi: dict[str, Any], result: StarResult, fast_results: list[str]
) -> tuple[dict[str, Any], PlanetResult | None, pd.DataFrame]:
    """Compare one TOI with our signals; also return its stacked transits."""
    planet, status = match_toi(toi, result.planets)
    others = [p.signal for p in result.planets if p is not planet]
    curve, dip = look_at_prediction(toi, result.raw, others)
    row = {name: toi[name] for name in ("toi", "tic_id", "chosen", "disposition")}
    row |= {"status": status, "result": "not found"}
    for name in COMPARED:
        row |= {f"{name}_toi": toi[name], f"{name}_toi_err": toi[f"{name}_err"]}
    row["star_radius_toi"] = toi["star_radius"]
    # What we see at the predicted times, without searching.
    row |= {"dip_ppm": dip.depth * 1e6, "dip_err": dip.depth_err * 1e6}
    row |= {"dip_snr": dip.snr, "dip_transits": dip.transits}
    row["dip_time_err_hours"] = predicted_transit(toi, dip.t0)[1] * 24
    if planet is None:
        best = result.searches[-1].signal  # the best signal that we did not accept
        row |= {"search_period": best.period, "search_snr": best.snr}
        row["search_sde"] = best.sde
        return row, None, folded_points(select_data(curve, dip), dip)
    index = next(i for i, p in enumerate(result.planets) if p is planet)
    row |= our_values(planet, fast_results[index])
    offset, error = time_offset(toi, planet)
    row |= {"offset_hours": offset, "offset_hours_err": error}
    for name in COMPARED:
        error = np.hypot(row[f"{name}_err"], row[f"{name}_toi_err"])
        row[f"{name}_sigma"] = (row[name] - row[f"{name}_toi"]) / error
    return row, planet, folded_points(planet.fit.data, planet.signal, planet.fit.best)


def folded_points(
    data: FitData, signal: Signal, best: np.ndarray | None = None, bins: int = 36
) -> pd.DataFrame:
    """Return all transits stacked and averaged, then our best model if given.

    The column ``kind`` says whether a row belongs to the data or to the model.
    """
    t0, period, level = signal.t0, signal.period, 1.0
    if best is not None:
        t0, period, level = best[0], best[1], best[7]
    phase = phase_days(data.time, period, t0)
    order = np.argsort(phase)
    width = 2 * data.half_width * 1440 / bins
    days, flux, count = bin_time(phase[order], data.flux[order] / level, width)
    table = pd.DataFrame({"kind": "data", "hours": days * 24})
    table["ppm"] = (flux - 1) * 1e6
    table["ppm_err"] = data.error[0] / np.sqrt(count) * 1e6
    if best is None:
        return table
    days = np.linspace(-data.half_width, data.half_width, 121)
    model = TransitModel(data.half_width)(best, t0 + days) / level
    smooth = {"kind": "model", "hours": days * 24, "ppm": (model - 1) * 1e6}
    return pd.concat([table, pd.DataFrame(smooth)], ignore_index=True)


def compare_star(
    result: StarResult, listed: list[dict[str, Any]], fast_results: list[str]
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Return one row for each TOI of a star and each extra signal, and the points.

    ``listed`` holds every TOI of the star, also the ones that we did not choose.
    """
    rows, points, used = [], [], []
    for toi in listed:
        row, planet, table = compare_toi(toi, result, fast_results)
        rows.append(row)
        points += table.assign(toi=toi["toi"]).to_dict("records")
        if planet is not None:
            used.append(planet)
    for planet, fast in zip(result.planets, fast_results, strict=True):
        if not any(planet is u for u in used):
            extra = {"tic_id": result.star.tic_id, "chosen": False, "status": "extra"}
            rows.append(extra | our_values(planet, fast))
    common = {
        "sectors": " ".join(str(s) for s in sectors_used(result.raw)),
        "star_radius": result.star.radius,
        "star_radius_err": result.star.radius_err,
    }
    return [row | common for row in rows], points


def analyse_star(tic_id: int) -> tuple[StarResult, list[str]]:
    """Run the pipeline with the full MCMC fit; also return the fast fit's results."""
    raw, star = get_light_curve(tic_id), get_star(tic_id)
    field = get_field(tic_id, sectors_used(raw))
    fast = analyse(raw, star, field=field)
    signals = [planet.signal for planet in fast.planets]
    planets = []
    for signal in signals:
        others = [s for s in signals if s is not signal]
        planets.append(examine(fast.cleaned, signal, others, star, field, mcmc=True))
    return replace(fast, planets=planets), [overall(p.checks) for p in fast.planets]


def run_star(job: tuple[int, list[dict[str, Any]], Path]) -> str:
    """Analyse one star and save its rows; skip it if they already exist."""
    tic_id, listed, path = job
    if path.exists():
        return f"TIC {tic_id}: already done"
    result, fast_results = analyse_star(tic_id)
    rows, points = compare_star(result, listed, fast_results)
    text = json.dumps({"rows": rows, "points": points}, indent=1, default=float)
    path.write_text(text, encoding="utf-8")
    found = [f"{row.get('toi', 'extra')} {row['status']}" for row in rows]
    return f"TIC {tic_id}: {', '.join(found)}"


def count_fakes(toi: dict[str, Any], raw: LightCurve, star: Star, count: int) -> int:
    """Hide fake planets like this TOI in its own star's data; count the finds.

    The fakes have the period and depth of the TOI, but random transit times and
    random tracks across the star. The TOI's own transits are removed first. So we
    learn how often our search would miss such a planet around this very star.
    """
    settings = load_config()
    _, own = look_at_prediction(toi, raw, [])
    raw = raw.select(~transit_mask(raw.time, [own], settings["search"]["mask_width"]))
    radius = float(np.sqrt(toi["depth"] * 1e-6)) * star.radius * SUN_IN_EARTHS
    period, start = toi["period"], float(np.nanmin(raw.time))
    rng = np.random.default_rng(settings["inject"]["seed"])
    found = 0
    for _ in range(count):
        t0 = start + rng.uniform() * period
        impact = rng.uniform(0, settings["inject"]["max_impact"])
        fake, duration = inject(raw, star, radius, period, t0, impact)
        signals = [search.signal for search in search_planets(fake)[1]]
        found += any(is_recovered(s, period, t0, duration) for s in signals)
    return found


def run_fakes(job: tuple[dict[str, Any], int, Path]) -> str:
    """Count the fake planets that we find for one TOI, and save the number."""
    toi, count, path = job
    if not path.exists():
        raw, star = get_light_curve(toi["tic_id"]), get_star(toi["tic_id"])
        path.write_text(str(count_fakes(toi, raw, star, count)), encoding="utf-8")
    return f"TOI {toi['toi']}: found {path.read_text()} of {count} fake planets"


def already_published(row: dict[str, Any]) -> dict[str, Any]:
    """Return the Exoplanet Archive's values if a signal is already a known planet.

    The TOI list can be slow to change: some of its "candidates" are planets that a
    paper has already confirmed. We recognise them by the star and the period.
    """
    tolerance = load_config()["validate"]["period_tolerance"]
    period = row.get("period_toi", row.get("period"))
    for planet in get_published_planets(row["tic_id"]):
        if abs((planet["pl_orbper"] or 0) / period - 1) < tolerance:
            return {"published_name": planet["pl_name"]} | published_values(planet)
    return {}


def make_jobs() -> list[tuple[int, list[dict[str, Any]], Path]]:
    """List every chosen star with all of its TOIs and the file for its results."""
    saved = load_config("targets")["toi_candidates"]["list"]
    folder = resolve_path("data/candidates")
    folder.mkdir(parents=True, exist_ok=True)
    tois = toi_list()
    tois["chosen"] = tois["toi"].isin([item["toi"] for item in saved])
    return [
        (
            item["tic_id"],
            tois[tois["tic_id"] == item["tic_id"]].to_dict("records"),
            folder / f"TIC_{item['tic_id']}.json",
        )
        for item in saved
    ]


def run_all(workers: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Analyse every chosen star; return the table and the stacked transits."""
    jobs, count = make_jobs(), load_config()["candidates"]["fakes"]
    fakes = {
        toi["toi"]: (toi, count, path.with_name(f"fakes_{toi['toi']}_{count}.txt"))
        for _, listed, path in jobs
        for toi in listed
        if toi["chosen"]
    }
    with multiprocessing.Pool(workers) as pool:
        for message in pool.imap(run_star, jobs, chunksize=1):
            print(message, flush=True)
        for message in pool.imap(run_fakes, fakes.values(), chunksize=1):
            print(message, flush=True)
    saved = [json.loads(path.read_text(encoding="utf-8")) for *_, path in jobs]
    rows = [row for star in saved for row in star["rows"]]
    table = pd.DataFrame([row | already_published(row) for row in rows])
    found = {name: int(path.read_text()) for name, (*_, path) in fakes.items()}
    table["fakes_found"] = table["toi"].map(found)
    table["fakes"] = table["fakes_found"].where(table["fakes_found"].isna(), count)
    return table, pd.DataFrame([point for star in saved for point in star["points"]])


def show_choice() -> None:
    """Apply the rule to the TOI list and compare it with the saved choice."""
    settings = load_config("targets")["toi_candidates"]
    chosen = choose(toi_list(), settings["rule"], injection_stars())
    columns = ["toi", "tic_id", "period", "radius", "sectors", "promised"]
    print(chosen[columns].to_string(index=False))
    same = chosen["toi"].tolist() == [item["toi"] for item in settings["list"]]
    print("same as the saved list" if same else "DIFFERENT from the saved list")


def main() -> None:
    """Choose the TOIs, or analyse the chosen ones and save the tables."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--choose", action="store_true", help="only apply the rule")
    parser.add_argument("--workers", type=int, default=2)
    options = parser.parse_args()
    if options.choose:
        show_choice()
        return
    settings = load_config()["candidates"]
    table, points = run_all(options.workers)
    table.to_csv(resolve_path(settings["output"]), index=False, float_format="%.9g")
    points_path = resolve_path(settings["points_output"])
    points.to_csv(points_path, index=False, float_format="%.6g")
    print(f"saved {settings['output']} and {settings['points_output']}")


if __name__ == "__main__":
    main()
