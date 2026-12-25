"""Tests for the unconfirmed TOIs: selection, comparison and figure."""

import numpy as np
import pandas as pd
import pytest

from exohunter import candidates, download
from exohunter.candidates import choose, similar_recovery
from exohunter.config import load_config
from exohunter.download import Star
from exohunter.inject import completeness

SUN = Star(1, 9, 5772, 100, 1.0, 0.05, 1.0, 0.05)
RULE = {"disposition": "PC", "period_days": [1, 13], "min_recovery": 0.8}
TOI = {
    "toi": 1.01,
    "tic_id": 1,
    "disposition": "PC",
    "tmag": 8.0,
    "period": 3.0,
    "radius": 3.5,
    "star_radius": 0.9,
}


def easy_above_three_earths():
    """Return a test star where only planets above 3 Earth radii are found."""
    settings = load_config()["inject"]
    fraction = np.ones((len(settings["radius_edges"]) - 1, 5))
    fraction[:3] = 0.1  # the cells up to 3 Earth radii
    return [(SUN, fraction)]


def recovery(sectors=3, **changes):
    return similar_recovery(
        pd.Series(TOI | changes), easy_above_three_earths(), sectors
    )


def test_completeness_counts_each_cell():
    table = pd.DataFrame(
        {"radius": [1, 1, 5], "period": [2, 2, 2], "recovered": [True, False, True]}
    )
    fraction, total = completeness(table, [0, 2, 6], [1, 4])
    assert fraction.tolist() == [[0.5], [1.0]]
    assert total.tolist() == [[2], [1]]


def test_recovery_of_similar_planets():
    assert recovery() == 1.0
    assert recovery(radius=2.5) == 0.1
    # A larger or a fainter star is harder than our test star: no promise.
    assert recovery(star_radius=1.1) == 0.0
    assert recovery(tmag=9.5) == 0.0
    # Outside the tested range, or not known: no promise either.
    assert recovery(radius=11.0) == 0.0
    assert recovery(radius=np.nan) == 0.0
    assert recovery(period=40.0) == 0.0


def test_fewer_sectors_make_a_planet_harder_to_find():
    # One sector instead of three is like a planet that is 24% smaller.
    assert recovery(radius=3.9, sectors=3) == 1.0
    assert recovery(radius=3.9, sectors=1) == 0.1
    assert recovery(radius=4.1, sectors=1) == 1.0


def test_choose_keeps_every_toi_that_fits_and_no_other(monkeypatch):
    changes = [
        {},
        {"disposition": "FP"},
        {"disposition": "CP"},
        {"period": 0.9},
        {"period": 13.1},
        {"radius": 2.0},
        {"tic_id": 2},  # one sector only: 3.5 counts as 2.7 Earth radii
        {"tic_id": 3},  # no 2-minute data
        {"tic_id": 2, "radius": 5.0},
    ]
    rows = [TOI | change | {"toi": i} for i, change in enumerate(changes)]
    sectors = {1: [1, 2, 3], 2: [7], 3: []}
    monkeypatch.setattr(candidates, "sectors_to_use", lambda tic: sectors[tic])
    chosen = choose(pd.DataFrame(rows), RULE, easy_above_three_earths())
    assert chosen["toi"].tolist() == [0, 8]
    assert chosen["sectors"].tolist() == [[1, 2, 3], [7]]


def test_saved_list_has_one_entry_for_each_star():
    saved = load_config("targets")["toi_candidates"]["list"]
    assert len({item["tic_id"] for item in saved}) == len(saved)
    assert [item["toi"] for item in saved] == sorted(item["toi"] for item in saved)


class Answer:
    """A fake answer from the ExoFOP website."""

    def __init__(self, content):
        self.content = content

    def raise_for_status(self):
        """Do nothing: the fake request never fails."""


def test_toi_list_is_saved_once_and_error_pages_are_refused(tmp_path, monkeypatch):
    monkeypatch.setattr(download, "cache_dir", lambda: tmp_path)
    answers = iter([b"<html>busy</html>", b"TIC ID,TOI\n5,1.01\n"])
    session = type("S", (), {"get": lambda *_, **__: Answer(next(answers))})
    monkeypatch.setattr(download, "_session", session)
    with pytest.raises(RuntimeError, match="did not send the TOI list"):
        download.get_toi_table()
    assert download.get_toi_table()["TOI"].tolist() == [1.01]
    # The second reading uses the saved file: there is no third answer.
    assert download.get_toi_table()["TIC ID"].tolist() == [5]


def test_sectors_to_use_follow_the_settings(monkeypatch):
    found = [{"sector": s, "uri": ""} for s in (30, 2, 29, 31, 28)]
    monkeypatch.setattr(download, "find_light_curves", lambda _: found)
    assert download.sectors_to_use(1) == [28, 29, 30]
    assert download.sectors_to_use(1, 2) == [28, 29]
