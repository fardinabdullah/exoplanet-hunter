"""Tests for the neighbouring-star check, with fake centres of light."""

import numpy as np
import pytest

from exohunter.impostors import same_period
from exohunter.neighbours import (
    Centroids,
    Field,
    Neighbour,
    measure_offset,
    nearby_stars,
)
from exohunter.search import Signal, in_transit
from exohunter.vet import FAIL, PASS, UNCLEAR, check_neighbours


def make_signal(period=2.0, t0=1.0, depth=1e-3, duration=0.1):
    """Return a detected signal with the given shape."""
    values = dict(period=period, t0=t0, duration=duration, depth=depth)
    rest = {f: 0.0 for f in Signal.__dataclass_fields__ if f not in values}
    return Signal(**values, **rest)


def fake_centroids(signal, source, noise=0.005, share=1.0, seed=0, start=0.0):
    """Return a centre of light that moves because a star at ``source`` dims."""
    rng = np.random.default_rng(seed)
    time = start + np.arange(0, 26, 2 / 1440)
    position = rng.normal(0, noise, (2, len(time))) + np.sin(time / 3)
    dim = in_transit(time, signal.period, signal.t0, signal.duration)
    position -= np.outer(source, dim) * signal.depth * share
    return Centroids(time, position, share)


SUSPECT = Neighbour(7, east=0.0, north=-42.0, flux_ratio=0.05)


@pytest.mark.parametrize("source", [(0.0, 0.0), (30.0, -20.0)])
def test_offset_finds_the_dimming_star(source):
    signal = make_signal()
    offset = measure_offset([fake_centroids(signal, source)], signal, [])
    assert np.all(np.abs(offset.position - source) < 4 * offset.error)
    assert np.all(offset.error < 3)


def test_share_of_light_is_corrected():
    signal = make_signal()
    data = fake_centroids(signal, (30.0, 0.0), share=0.6)
    offset = measure_offset([data], signal, [])
    assert offset.position[0] == pytest.approx(30, abs=4 * offset.error[0])


def test_target_passes_and_neighbour_fails():
    signal = make_signal()
    on_target = Field([fake_centroids(signal, (0.0, 0.0))], [SUSPECT])
    assert check_neighbours(on_target, signal, []).status == PASS
    on_neighbour = Field([fake_centroids(signal, (0.0, -42.0))], [SUSPECT])
    check = check_neighbours(on_neighbour, signal, [])
    assert check.status == FAIL
    assert "TIC 7" in check.detail


def test_noisy_data_are_unclear_only_with_a_bright_enough_suspect():
    signal = make_signal()
    noisy = [fake_centroids(signal, (0.0, 0.0), noise=0.5)]
    assert check_neighbours(Field(noisy, [SUSPECT]), signal, []).status == UNCLEAR
    faint = Neighbour(8, 0.0, -42.0, flux_ratio=1e-4)
    assert check_neighbours(Field(noisy, [faint]), signal, []).status == PASS


def test_missing_data_are_unclear():
    signal = make_signal()
    assert check_neighbours(None, signal, []).status == UNCLEAR
    assert check_neighbours(Field([], []), signal, []).status == UNCLEAR


def test_disagreeing_sectors_enlarge_the_error():
    signal = make_signal()
    same = [fake_centroids(signal, (0, 0), seed=s, start=28.0 * s) for s in (0, 1)]
    other = fake_centroids(signal, (40, 0), seed=1, start=28.0)
    agree = measure_offset(same, signal, [])
    disagree = measure_offset([same[0], other], signal, [])
    assert disagree.error[0] > 3 * agree.error[0]


def test_catalogue_positions_follow_moving_stars():
    base = dict(ra=10.0, dec=60.0, Tmag=10.0, pmRA=0, pmDEC=0, disposition=None)
    rows = [
        base | {"ID": "1", "pmDEC": 1000.0},
        base | {"ID": "2", "ra": 10.01, "Tmag": 12.5},
        base | {"ID": "3", "disposition": "DUPLICATE"},
    ]
    stars = nearby_stars(rows, 1, btjd=2_451_545.0 - 2_457_000 + 20 * 365.25)
    assert [s.tic_id for s in stars] == [2]
    assert stars[0].east == pytest.approx(18, abs=0.01)
    assert stars[0].north == pytest.approx(-20, abs=0.01)
    assert stars[0].flux_ratio == pytest.approx(0.1)


def test_only_eclipsing_stars_may_match_half_the_period():
    assert same_period(2.0, 1.0, "impostor")
    assert same_period(1.0, 2.001, "impostor")
    assert not same_period(3.0, 1.0, "impostor")
    assert same_period(5.66, 5.661, "planet")
    assert not same_period(5.66, 11.38, "planet")


def test_other_planets_are_hidden():
    signal, other = make_signal(), make_signal(period=3.3, t0=1.05, depth=5e-3)
    data = fake_centroids(signal, (30.0, 0.0))
    moving = fake_centroids(other, (-40.0, 0.0), noise=0.0)
    mixed = Centroids(data.time, data.position + moving.position, 1.0)
    offset = measure_offset([mixed], signal, [other])
    assert np.all(np.abs(offset.position - (30, 0)) < 4 * offset.error)
