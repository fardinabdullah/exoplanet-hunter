import numpy as np
import pytest

from exohunter import download
from exohunter.download import LightCurve


@pytest.fixture
def cache(tmp_path, monkeypatch):
    monkeypatch.setattr(download, "cache_dir", lambda: tmp_path)
    return tmp_path


def make_curve(n=4, sector=1):
    ones = np.ones(n)
    return LightCurve(
        np.arange(n, dtype=float), ones, ones, ones, np.zeros(n, int), ones * sector
    )


@pytest.mark.parametrize("text", ["TIC 123", "tic123", " 123 "])
def test_tic_numbers_need_no_network(text):
    assert download.resolve_target(text) == 123


def test_only_two_minute_files_are_used_in_sector_order(cache, monkeypatch):
    rows = [
        {"sequence_number": 2, "dataURL": "mast:x-s0002-s_lc.fits"},
        {"sequence_number": 1, "dataURL": "mast:x-s0001-s_lc.fits"},
        {"sequence_number": 1, "dataURL": "mast:x-s0001-a_fast-lc.fits"},
        {"sequence_number": 3, "dataURL": None},
    ]
    monkeypatch.setattr(download, "_mast", lambda *_: {"data": rows})
    found = download.find_light_curves(1)
    assert [item["sector"] for item in found] == [1, 2]
    assert all(item["uri"].endswith("-s_lc.fits") for item in found)


def test_answers_are_cached_but_empty_ones_are_not(cache):
    answers = iter([[], [1], [2]])
    assert download._cached_json("k", lambda: next(answers)) == []
    assert download._cached_json("k", lambda: next(answers)) == [1]
    assert download._cached_json("k", lambda: next(answers)) == [1]


def test_missing_star_values_become_nan(cache, monkeypatch):
    monkeypatch.setattr(
        download, "_mast", lambda *_: {"data": [{"Tmag": 9.7, "rad": None}]}
    )
    star = download.get_star(5)
    assert star.tmag == 9.7
    assert np.isnan(star.radius)


def test_join_and_select():
    both = download.join([make_curve(3, 1), make_curve(2, 2)])
    assert len(both) == 5
    assert len(both.select(both.sector == 2)) == 2


@pytest.mark.parametrize(
    ("sectors", "expected"),
    [
        ([1, 2, 3, 4], [1, 2, 3]),
        ([2, 29, 30, 69], [29, 30]),
        ([2, 29, 69], [2]),
        ([1, 4, 8, 11, 12, 13], [11, 12, 13]),
        ([], []),
    ],
)
def test_sectors_close_in_time_are_chosen(sectors, expected):
    assert download.choose_sectors(sectors, 3, 8) == expected
