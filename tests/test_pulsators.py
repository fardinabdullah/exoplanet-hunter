import pandas as pd
import pytest
from helpers import add_waves, fake_curve

from exohunter import pulsators
from exohunter.config import load_config
from exohunter.download import Star


def test_every_star_gets_the_same_random_jobs_each_time():
    jobs = pulsators.make_jobs()
    assert jobs == pulsators.make_jobs()
    settings = load_config()["pulsators"]
    for tic_id in load_config("targets")["pulsators"]:
        kinds = [job["kind"] for job in jobs if job["tic_id"] == tic_id]
        assert kinds == ["real light", "upside down"] + ["fake planet"] * 10
    low, high = settings["period_range"]
    assert all(low <= job.get("period", low) <= high for job in jobs)


def test_the_new_search_finds_a_planet_that_the_old_one_misses(monkeypatch):
    raw = add_waves(fake_curve([]), [(1 / 0.189, 1.5e-3), (17.3, 2e-3)])
    star = Star(1, 9, 7000, 100, 1.5, 0.05, 1.5, 0.05)
    monkeypatch.setattr(pulsators, "get_light_curve", lambda tic_id: raw)
    monkeypatch.setattr(pulsators, "get_star", lambda tic_id: star)
    fake = {"radius": 7, "period": 4.4, "impact": 0.2, "phase": 0.3}
    row = pulsators.run_job({"tic_id": 1, "kind": "fake planet"} | fake)
    assert (row["old_found"], row["new_found"]) == (False, True)
    assert row["new_others"] == 0
    assert row["depth_ppm"] == pytest.approx(1830, abs=10)


def test_summary_counts_finds_and_other_signals():
    table = pd.DataFrame(
        {
            "kind": ["fake planet", "fake planet", "upside down"],
            "old_found": [False, True, None],
            "new_found": [True, True, None],
            "old_others": [2, 0, 1],
            "new_others": [0, 0, 0],
        }
    )
    result = pulsators.summary(table)
    assert result.loc["fake planet"].tolist() == [2, 1, 2, 2, 0]
    assert result.loc["upside down"].tolist() == [1, 0, 0, 1, 0]
