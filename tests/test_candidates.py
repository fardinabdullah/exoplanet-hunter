"""Tests for the unconfirmed TOIs: selection, comparison and figure."""

import json
from multiprocessing.pool import ThreadPool
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from helpers import fake_curve

from exohunter import candidates, download
from exohunter.candidates import (
    already_published,
    choose,
    compare_star,
    count_fakes,
    folded_points,
    look_at_prediction,
    match_toi,
    predicted_transit,
    similar_recovery,
    time_offset,
)
from exohunter.config import load_config
from exohunter.download import BTJD_OFFSET, Star
from exohunter.fit import select_data
from exohunter.inject import completeness
from exohunter.plots import plot_candidates
from exohunter.report import analyse

SUN = Star(1, 9, 5772, 100, 1.0, 0.05, 1.0, 0.05)
PAPER = {
    "pl_name": "Test b",
    "pl_orbper": 3.001,
    "pl_orbpererr1": 0.002,
    "pl_orbpererr2": -0.003,
    "pl_rade": 10.0,
    "pl_ratror": None,
    "pl_trandur": 2.8,
}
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
    assert chosen["promised"].tolist() == [1.0, 1.0]


def test_toi_list_has_short_names_and_is_sorted(monkeypatch):
    table = pd.DataFrame({name: [2.01, 1.01] for name in candidates.COLUMNS})
    monkeypatch.setattr(candidates, "get_toi_table", lambda: table.assign(Notes=""))
    tois = candidates.toi_list()
    assert list(tois.columns) == list(candidates.COLUMNS.values())
    assert tois["toi"].tolist() == [1.01, 2.01]


def test_injection_stars_come_from_the_saved_injection_test(monkeypatch):
    monkeypatch.setattr(candidates, "resolve_target", lambda name: name)
    monkeypatch.setattr(candidates, "get_star", lambda name: name)
    tests = dict(candidates.injection_stars())
    assert set(tests) == {"TOI-270", "WASP-62"}
    settings = load_config()["inject"]
    shape = len(settings["radius_edges"]) - 1, len(settings["period_edges"]) - 1
    assert {fraction.shape for fraction in tests.values()} == {shape}
    # Planets are easier to find around the smaller star.
    assert tests["TOI-270"].mean() > tests["WASP-62"].mean()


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


def listed_toi(period, t0, depth=1e4, **changes):
    """Return one row of the TOI list; the transit time is 100 orbits earlier."""
    toi = {"toi": 1.01, "tic_id": 1, "chosen": True, "disposition": "PC"}
    toi |= {"period": period, "period_err": 1e-5, "epoch_err": 1e-3}
    toi |= {"epoch": BTJD_OFFSET + t0 - 100 * period, "star_radius": 1.0}
    toi |= {"depth": depth, "depth_err": 100.0, "radius": 10.9, "radius_err": 0.5}
    return toi | {"duration": 2.9, "duration_err": 0.1} | changes


@pytest.fixture(scope="module")
def two_planets():
    """Analyse a fake star with planets at 3.0 and 7.3 days (fast fit)."""
    raw = fake_curve([(3.0, 1.5, 0.12, 0.010), (7.3, 4.0, 0.15, 0.006)])
    result = analyse(raw, SUN)
    assert len(result.planets) == 2
    return result


def test_prediction_gets_worse_with_every_orbit():
    toi = listed_toi(3.0, 1.5)
    assert predicted_transit(toi, 2.0)[0] == pytest.approx(1.5)
    near = predicted_transit(toi, 1.5 - 300)[1]
    assert near == pytest.approx(1e-3)
    assert predicted_transit(toi, 1.5)[1] == pytest.approx(np.hypot(1e-3, 1e-3))


def test_match_needs_the_same_transit_times(two_planets):
    planets = two_planets.planets
    planet, status = match_toi(listed_toi(3.0, 1.5), planets)
    assert status == "found"
    offset, error = time_offset(listed_toi(3.0, 1.45), planet)
    assert offset == pytest.approx(1.2, abs=5 * error)  # 0.05 days late
    # The same period, but the transits are half an orbit away: another signal.
    assert match_toi(listed_toi(3.0, 3.0), planets) == (None, "missed")
    assert match_toi(listed_toi(6.0, 1.5), planets)[1] == "wrong multiple"


def test_every_toi_and_every_extra_signal_gets_a_row(two_planets):
    listed = [listed_toi(3.0, 1.5), listed_toi(5.1, 2.0, toi=1.02, chosen=False)]
    rows, points = compare_star(two_planets, listed, ["passed", "unclear"])
    found, missed, extra = rows
    assert [row["status"] for row in rows] == ["found", "missed", "extra"]
    # The first signal agrees with the fake planet that we made.
    assert found["period"] == pytest.approx(3.0, abs=0.002)
    assert found["depth"] == pytest.approx(1e4, rel=0.05)
    assert abs(found["period_sigma"]) < 4
    assert found["fast_result"] == "passed"
    assert found["check_odd_even_depth"] == "passed"
    assert found["check_neighbouring_stars"] == "unclear"  # no sky data here
    assert found["result"] in ("unclear", "failed")
    assert "neighbouring stars" in found["details"]
    # The second TOI does not exist: there is no dip at its predicted times.
    assert missed["result"] == "not found"
    assert abs(missed["dip_snr"]) < 5 < found["dip_snr"]
    # The other planet is not in the list, but it is still reported.
    assert extra["period"] == pytest.approx(7.3, abs=0.01)
    assert {row["sectors"] for row in rows} == {"1"}
    assert {point["toi"] for point in points} == {1.01, 1.02}


def test_stacked_points_show_the_dip_and_the_model(two_planets):
    planet = two_planets.planets[0]
    table = folded_points(planet.fit.data, planet.signal, planet.fit.best)
    for kind in ("data", "model"):
        part = table[table["kind"] == kind]
        inside, outside = part["hours"].abs() < 0.8, part["hours"].abs() > 1.8
        assert part.loc[inside, "ppm"].mean() == pytest.approx(-1e4, rel=0.05)
        assert part.loc[outside, "ppm"].abs().max() < 1500
    plain = folded_points(select_data(planet.curve, planet.signal), planet.signal)
    assert set(plain["kind"]) == {"data"}


def test_every_signal_gets_the_fast_fit_and_then_the_full_fit(two_planets, monkeypatch):
    calls = []

    def fake_examine(cleaned, signal, others, star, field, mcmc):
        calls.append((signal, others, mcmc))
        return two_planets.planets[0]

    monkeypatch.setattr(candidates, "get_light_curve", lambda _: two_planets.raw)
    monkeypatch.setattr(candidates, "get_star", lambda _: SUN)
    monkeypatch.setattr(candidates, "get_field", lambda *_: None)
    monkeypatch.setattr(candidates, "analyse", lambda *_, **__: two_planets)
    monkeypatch.setattr(candidates, "examine", fake_examine)
    result, fast_results = candidates.analyse_star(1)
    first, second = (planet.signal for planet in two_planets.planets)
    assert calls == [(first, [second], True), (second, [first], True)]
    assert len(result.planets) == len(fast_results) == 2


def test_known_planets_are_recognised_by_their_period(monkeypatch):
    unknown = PAPER | {"pl_name": "Test c", "pl_orbper": None}
    monkeypatch.setattr(candidates, "get_published_planets", lambda _: [unknown, PAPER])
    known = already_published({"tic_id": 1, "period_toi": 3.0})
    assert known["published_name"] == "Test b"
    assert (known["period_published"], known["period_published_err"]) == (3.001, 0.003)
    assert (known["radius_published"], known["radius_published_err"]) == (10.0, None)
    # Extra signals have no TOI values, so we use our own period.
    assert already_published({"tic_id": 1, "period": 3.0}) == known
    assert already_published({"tic_id": 1, "period_toi": 5.1}) == {}


def test_tables_are_built_from_the_saved_files(two_planets, tmp_path, monkeypatch):
    listed = [listed_toi(3.0, 1.5), listed_toi(5.1, 2.0, toi=1.02, chosen=False)]
    rows, points = compare_star(two_planets, listed, ["passed", "passed"])
    path = tmp_path / "TIC_1.json"
    path.write_text(json.dumps({"rows": rows, "points": points}, default=float))
    count = load_config()["candidates"]["fakes"]
    (tmp_path / f"fakes_1.01_{count}.txt").write_text("15")
    monkeypatch.setattr(candidates, "make_jobs", lambda: [(1, listed, path)])
    monkeypatch.setattr(candidates.multiprocessing, "Pool", ThreadPool)
    monkeypatch.setattr(candidates, "get_published_planets", lambda _: [PAPER])
    table, saved_points = candidates.run_all(1)
    assert table["status"].tolist() == ["found", "missed", "extra"]
    assert table["published_name"].fillna("").tolist() == ["Test b", "", ""]
    # Fake planets are hidden only for the TOIs that we chose.
    assert table["fakes_found"].fillna(-1).tolist() == [15, -1, -1]
    assert table["fakes"].fillna(-1).tolist() == [count, -1, -1]
    assert len(saved_points) == len(points)


def test_main_saves_both_tables(tmp_path, monkeypatch):
    tables = pd.DataFrame({"toi": [1.01]}), pd.DataFrame({"hours": [0.5]})
    monkeypatch.setattr(candidates, "run_all", lambda _: tables)
    monkeypatch.setattr(
        candidates, "resolve_path", lambda path: tmp_path / Path(path).name
    )
    monkeypatch.setattr("sys.argv", ["candidates"])
    candidates.main()
    assert (tmp_path / "toi_candidates.csv").read_text().split() == ["toi", "1.01"]
    assert (tmp_path / "toi_transits.csv").read_text().split() == ["hours", "0.5"]


def test_a_finished_star_is_saved_and_not_repeated(two_planets, tmp_path, monkeypatch):
    answers = iter([(two_planets, ["passed", "passed"])])
    monkeypatch.setattr(candidates, "analyse_star", lambda _: next(answers))
    job = (1, [listed_toi(3.0, 1.5)], tmp_path / "TIC_1.json")
    assert candidates.run_star(job) == "TIC 1: 1.01 found, extra extra"
    assert candidates.run_star(job) == "TIC 1: already done"
    saved = json.loads(job[2].read_text(encoding="utf-8"))
    assert len(saved["rows"]) == 2


def test_jobs_hold_all_tois_of_the_chosen_stars(tmp_path, monkeypatch):
    first = load_config("targets")["toi_candidates"]["list"][0]
    rows = [
        {"toi": first["toi"], "tic_id": first["tic_id"]},
        {"toi": first["toi"] + 0.01, "tic_id": first["tic_id"]},
        {"toi": 9999.01, "tic_id": 5},
    ]
    monkeypatch.setattr(candidates, "toi_list", lambda: pd.DataFrame(rows))
    monkeypatch.setattr(candidates, "resolve_path", lambda path: tmp_path / path)
    tic_id, listed, path = candidates.make_jobs()[0]
    assert tic_id == first["tic_id"]
    assert [toi["chosen"] for toi in listed] == [True, False]
    assert path.parent.is_dir()


def test_choice_is_compared_with_the_saved_list(monkeypatch, capsys):
    saved = load_config("targets")["toi_candidates"]["list"]
    table = pd.DataFrame(saved).assign(
        period=1.0, promised=1.0, radius=2.0, sectors=[[1]] * len(saved)
    )
    monkeypatch.setattr(candidates, "toi_list", lambda: None)
    monkeypatch.setattr(candidates, "injection_stars", lambda: [])
    monkeypatch.setattr(candidates, "choose", lambda *_: table)
    candidates.show_choice()
    assert "same as the saved list" in capsys.readouterr().out
    monkeypatch.setattr(candidates, "choose", lambda *_: table[1:])
    candidates.show_choice()
    assert "DIFFERENT" in capsys.readouterr().out


def test_figure_shows_every_chosen_toi_with_its_result(two_planets):
    listed = [listed_toi(3.0, 1.5), listed_toi(5.1, 2.0, toi=2.01)]
    listed.append(listed_toi(7.3, 4.0, toi=3.01, chosen=False))
    rows, points = compare_star(two_planets, listed, ["passed", "passed"])
    table = pd.DataFrame(rows).assign(published_name=["Test b", None, None])
    figure = plot_candidates(table, pd.DataFrame(points))
    panels = [ax for ax in figure.axes if ax.get_visible()]
    names = [ax.get_title(loc="left") for ax in panels]
    assert names == ["TOI 1.01 (3.00 d)", "TOI 2.01 (5.10 d)"]
    assert panels[1].get_title(loc="right") == "not found"
    # Only the first one is a planet that a paper has already confirmed.
    assert [len(ax.texts) for ax in panels] == [1, 0]
    assert "Test b" in panels[0].texts[0].get_text()


def test_targeted_look_allows_for_uncertain_times(two_planets):
    raw, others = two_planets.raw, [two_planets.planets[1].signal]
    late = 0.1  # days; the list is wrong by 2 sigma
    toi = listed_toi(3.0, 1.5 - late, epoch_err=late / 2, period_err=0.0)
    _, dip = look_at_prediction(toi, raw, others)
    assert dip.t0 % 3 == pytest.approx(1.5, abs=0.02)
    assert dip.depth == pytest.approx(0.01, rel=0.05)
    sure = toi | {"epoch_err": 1e-3}
    assert look_at_prediction(sure, raw, others)[1].depth < 0.007


def test_fake_planets_are_found_only_if_the_star_is_quiet():
    toi = listed_toi(3.0, 1.5, depth=5000.0)
    dips = [(3.0, 1.5, 0.12, 0.005)]
    assert count_fakes(toi, fake_curve(dips), SUN, 3) == 3
    assert count_fakes(toi, fake_curve(dips, noise=0.02), SUN, 3) == 0


def test_fake_count_is_saved_and_not_repeated(tmp_path, monkeypatch):
    monkeypatch.setattr(candidates, "get_light_curve", lambda _: None)
    monkeypatch.setattr(candidates, "get_star", lambda _: SUN)
    answers = iter([7])
    monkeypatch.setattr(candidates, "count_fakes", lambda *_: next(answers))
    job = (listed_toi(3.0, 1.5), 20, tmp_path / "fakes.txt")
    for _ in range(2):  # the second time it reads the saved number
        assert candidates.run_fakes(job) == "TOI 1.01: found 7 of 20 fake planets"
