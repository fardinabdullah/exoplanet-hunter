"""Check whether a dip comes from the target or from a neighbouring star.

TESS pixels are 21 arcseconds wide, so light from nearby stars mixes with the
target's light. The data files record the centre of light (the centroid) for
every measurement. When one star dims, this centre moves away from that star.
The size and direction of the move tell us where the dimming star is.
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from exohunter.clean import estimate_trend, robust_sigma
from exohunter.config import load_config
from exohunter.download import (
    BTJD_OFFSET,
    download_sector,
    get_neighbour_rows,
)
from exohunter.search import Signal, correlated_noise, in_transit, transit_mask

J2000 = 2_451_545.0


@dataclass(frozen=True)
class Centroids:
    """Centre of light in one sector, in arcseconds (east, north).

    The zero point is arbitrary: only changes matter. ``target_share`` is the
    part of the collected light that comes from the target star.
    """

    time: np.ndarray
    position: np.ndarray
    target_share: float


@dataclass(frozen=True)
class Neighbour:
    """One star close to the target."""

    tic_id: int
    east: float
    north: float
    flux_ratio: float

    @property
    def distance(self) -> float:
        """Return the distance from the target in arcseconds."""
        return float(np.hypot(self.east, self.north))


@dataclass(frozen=True)
class Field:
    """What we need to know about the sky around one target."""

    centroids: list[Centroids]
    neighbours: list[Neighbour]


@dataclass(frozen=True)
class Offset:
    """Position of the dimming star, relative to the centre of light (arcsec)."""

    position: np.ndarray
    error: np.ndarray

    @property
    def distance(self) -> float:
        """Return the length of the offset."""
        return float(np.hypot(*self.position))

    @property
    def sigma(self) -> float:
        """Return how significant the offset is."""
        return float(np.hypot(*(self.position / self.error)))


def read_centroids(path: Path) -> Centroids:
    """Read the centre of light from one SPOC light-curve file."""
    bitmask = load_config()["clean"]["quality_bitmask"]
    with fits.open(path) as hdus:
        data = hdus[1].data
        time = np.array(data["TIME"], dtype=float)
        pixels = np.array([data["MOM_CENTR1"], data["MOM_CENTR2"]], dtype=float)
        good = np.isfinite(time) & np.isfinite(pixels).all(axis=0)
        good &= (np.array(data["QUALITY"], dtype=int) & bitmask) == 0
        # This matrix turns pixels (column, row) into arcseconds (east, north).
        to_sky = WCS(hdus[2].header, naxis=2).pixel_scale_matrix * 3600
        share = hdus[1].header.get("CROWDSAP")
    share = float(share) if share and np.isfinite(share) else 1.0
    return Centroids(time[good], to_sky @ pixels[:, good], share)


def nearby_stars(rows: list[dict], tic_id: int, btjd: float) -> list[Neighbour]:
    """Turn TESS Input Catalog rows into neighbours, nearest first.

    Catalogue positions are for the year 2000. Nearby stars move across the sky
    quickly, so every star is moved to the date of the observation.
    """
    years = (btjd + BTJD_OFFSET - J2000) / 365.25
    target = next(row for row in rows if int(row["ID"]) == tic_id)

    def moved(row: dict) -> np.ndarray:
        east = (row["ra"] - target["ra"]) * np.cos(np.radians(target["dec"]))
        motion = [row.get("pmRA") or 0.0, row.get("pmDEC") or 0.0]
        place = np.array([east, row["dec"] - target["dec"]]) * 3600
        return place + np.array(motion) * years / 1000

    stars = []
    for row in rows:
        # Skip the target and catalogue entries that are not real stars.
        fake = row.get("disposition") in ("DUPLICATE", "ARTIFACT")
        unusable = fake or row.get("Tmag") is None
        if row is target or unusable:
            continue
        east, north = moved(row) - moved(target)
        ratio = 10 ** (-0.4 * (row["Tmag"] - target["Tmag"]))
        stars.append(Neighbour(int(row["ID"]), float(east), float(north), ratio))
    return sorted(stars, key=lambda star: star.distance)


def get_field(tic_id: int, sectors: list[int]) -> Field:
    """Load the centroids of these sectors and the stars around the target."""
    radius = load_config()["neighbours"]["search_radius_arcsec"]
    centroids = [read_centroids(download_sector(tic_id, s)) for s in sectors]
    middle = float(np.mean([c.time.mean() for c in centroids if len(c.time)]))
    stars = nearby_stars(get_neighbour_rows(tic_id, radius), tic_id, middle)
    return Field(centroids, [star for star in stars if star.distance <= radius])


def _sector_offset(
    data: Centroids, signal: Signal, others: list[Signal]
) -> tuple[np.ndarray, np.ndarray] | None:
    """Return the source offset and its error from one sector."""
    settings = load_config()
    time, shape = data.time, (signal.period, signal.t0, signal.duration)
    inside = in_transit(time, *shape, 1.5)
    hidden = transit_mask(time, others, settings["search"]["mask_width"])
    clean = settings["clean"]
    shifts, errors = [], []
    for values in data.position:
        trend = estimate_trend(
            time, values, clean["window_days"], clean["gap_days"], hidden | inside
        )
        flat = values - trend
        good = ~hidden & (np.abs(flat) < 5 * robust_sigma(flat))
        core = good & in_transit(time, *shape, 0.8)
        near = good & ~inside & in_transit(time, *shape, 3.0)
        if min(core.sum(), near.sum()) < 5:
            return None
        away = good & ~inside
        white, beta = correlated_noise(time[away], flat[away], signal.duration)
        shifts.append(flat[core].mean() - flat[near].mean())
        errors.append(white * beta * np.sqrt(1 / core.sum() + 1 / near.sum()))
    # A star at distance x that loses a fraction d of all the light moves the
    # centre by -d * x. The published flux is corrected for the neighbours'
    # light, so we undo that correction to get d.
    lost = signal.depth * data.target_share
    return -np.array(shifts) / lost, np.array(errors) / lost


def measure_offset(
    centroids: list[Centroids], signal: Signal, others: list[Signal]
) -> Offset | None:
    """Combine all sectors into one position for the dimming star.

    When the sectors disagree by more than their errors, the error is enlarged.
    """
    results = [_sector_offset(data, signal, others) for data in centroids]
    results = [r for r in results if r is not None]
    if not results:
        return None
    places = np.array([r[0] for r in results])
    weights = 1 / np.array([r[1] for r in results]) ** 2
    mean = (places * weights).sum(axis=0) / weights.sum(axis=0)
    error = weights.sum(axis=0) ** -0.5
    if len(results) > 1:
        spread = ((places - mean) ** 2 * weights).sum() / (2 * (len(results) - 1))
        error = error * max(1.0, np.sqrt(spread))
    return Offset(mean, error)


def possible_sources(field: Field, signal: Signal, offset: Offset) -> list[Neighbour]:
    """Return the neighbours that could cause the dip, best match first.

    A neighbour must be bright enough: even if it disappeared completely, it
    could not remove more light than it gives. Its direction must also agree with
    the measured offset. Only part of a distant star's light falls in the
    aperture, on the side near that star, so we expect at least one pixel.
    """
    pixel = load_config()["neighbours"]["pixel_arcsec"]
    limit = load_config()["neighbours"]["offset_sigma"]
    found = []
    for star in field.neighbours:
        place = np.array([star.east, star.north])
        if star.flux_ratio < signal.depth or star.distance == 0:
            continue
        direction = place / star.distance
        along = float(offset.position @ direction)
        error = float(np.hypot(*(offset.error * direction)))
        if (min(star.distance, pixel) - along) / error < limit:
            found.append((np.hypot(*((place - offset.position) / offset.error)), star))
    return [star for _, star in sorted(found, key=lambda pair: pair[0])]
