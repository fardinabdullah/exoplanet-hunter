import pytest

from exohunter.fit import transit_depth

SUN_KM = 695_700
JUPITER_KM = 71_492
EARTH_KM = 6_378


def test_jupiter_blocks_about_one_percent_of_sunlight():
    assert transit_depth(JUPITER_KM, SUN_KM) == pytest.approx(0.0106, abs=1e-4)


def test_earth_blocks_about_84_parts_per_million():
    assert transit_depth(EARTH_KM, SUN_KM) == pytest.approx(84e-6, abs=1e-6)


@pytest.mark.parametrize(("planet", "star"), [(0, 1), (-1, 1), (1, 0)])
def test_non_positive_radius_is_rejected(planet, star):
    with pytest.raises(ValueError, match="positive"):
        transit_depth(planet, star)
