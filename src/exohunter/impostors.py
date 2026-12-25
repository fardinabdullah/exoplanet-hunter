"""Test the neighbouring-star check on real planets and proven impostors.

Run ``python -m exohunter.impostors``. Real planets should pass. Impostors, whose
dips other astronomers traced to a neighbouring star, should not.
"""

import argparse
import multiprocessing
from typing import Any

import pandas as pd

from exohunter.config import load_config, resolve_path
from exohunter.download import get_light_curve, get_published_planets, resolve_target
from exohunter.neighbours import (
    Field,
    get_field,
    measure_offset,
    possible_sources,
)
from exohunter.report import sectors_used
from exohunter.search import Signal, search_planets
from exohunter.vet import check_neighbours


def same_period(found: float, expected: float, kind: str) -> bool:
    """Return whether two periods agree.

    For eclipsing stars, half or double the period is the same signal, because
    the two stars can take turns to dim. For planets it is not.
    """
    ratios = (0.5, 1.0, 2.0) if kind == "impostor" else (1.0,)
    tolerance = load_config()["validate"]["period_tolerance"]
    return any(abs(found / expected / ratio - 1) < tolerance for ratio in ratios)


def describe_signal(field: Field, signal: Signal, others: list[Signal]) -> dict:
    """Return the measured offset and the check result as table columns."""
    check = check_neighbours(field, signal, others)
    row: dict[str, Any] = {
        "period": signal.period,
        "depth_ppm": signal.depth * 1e6,
        "result": check.status,
    }
    offset = measure_offset(field.centroids, signal, others)
    if offset is not None:
        row |= {"east": offset.position[0], "north": offset.position[1]}
        row |= {"east_err": offset.error[0], "north_err": offset.error[1]}
        row["sigma"] = offset.sigma
        suspects = possible_sources(field, signal, offset)
        row["best_match"] = suspects[0].tic_id if suspects else None
        row["match_distance"] = suspects[0].distance if suspects else None
    return row


def run_target(job: tuple[str, int, list[dict[str, Any]]]) -> list[dict[str, Any]]:
    """Search one star and test every expected signal that we find."""
    kind, tic_id, expected = job
    raw = get_light_curve(tic_id)
    field = get_field(tic_id, sectors_used(raw))
    signals = [s.signal for s in search_planets(raw)[1] if s.signal.detected]
    rows = []
    for item in expected:
        row = {"kind": kind, "name": item["name"], "true_source": item.get("source")}
        match = [s for s in signals if same_period(s.period, item["period"], kind)]
        if match:
            others = [s for s in signals if s is not match[0]]
            row |= describe_signal(field, match[0], others)
        else:
            row["result"] = "not detected"
        rows.append(row)
    return rows


def make_jobs() -> list[tuple[str, int, list[dict[str, Any]]]]:
    """List the validation planets and the impostors."""
    targets, jobs = load_config("targets"), []
    for name in targets["validation"]:
        tic_id = resolve_target(name)
        planets = [
            {"name": p["pl_name"], "period": p["pl_orbper"]}
            for p in get_published_planets(tic_id)
            if p["tran_flag"]
        ]
        jobs.append(("planet", tic_id, planets))
    for item in targets["impostors"]:
        named = item | {"name": f"TIC {item['tic_id']}"}
        jobs.append(("impostor", item["tic_id"], [named]))
    return jobs


def main() -> None:
    """Run the test from the command line and save the table."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--workers", type=int, default=2)
    options = parser.parse_args()
    rows = []
    with multiprocessing.Pool(options.workers) as pool:
        for found in pool.imap(run_target, make_jobs(), chunksize=1):
            for row in found:
                print(row["kind"], row["name"], row["result"], flush=True)
            rows += found
    table = pd.DataFrame(rows).astype({"true_source": "Int64", "best_match": "Int64"})
    path = resolve_path(load_config()["neighbours"]["output"])
    table.to_csv(path, index=False, float_format="%.6g")
    print(table.groupby("kind")["result"].value_counts().to_string())
    print(f"saved {path}")


if __name__ == "__main__":
    main()
