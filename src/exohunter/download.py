"""Download TESS light curves, star properties and published planet values.

Data come from MAST (light curves and the TESS Input Catalog), from the NASA
Exoplanet Archive and from ExoFOP (the list of TESS Objects of Interest). Every
answer is cached on disk, so a second run is offline.
"""

import json
import logging
import re
from collections.abc import Callable
from dataclasses import dataclass, fields
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from requests.adapters import HTTPAdapter
from urllib3.util import Retry

from exohunter.config import load_config, resolve_path

log = logging.getLogger(__name__)

MAST_API = "https://mast.stsci.edu/api/v0/invoke"
MAST_FILES = "https://mast.stsci.edu/api/v0.1/Download/file"
ARCHIVE_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
TOI_LIST = "https://exofop.ipac.caltech.edu/tess/download_toi.php?output=csv"
BTJD_OFFSET = 2_457_000  # TESS time (BTJD) = BJD - 2457000

PLANET_COLUMNS = (
    "pl_name,hostname,tic_id,pl_orbper,pl_orbpererr1,pl_orbpererr2,"
    "pl_rade,pl_radeerr1,pl_radeerr2,pl_ratror,pl_ratrorerr1,pl_ratrorerr2,"
    "pl_ratdor,pl_ratdorerr1,pl_ratdorerr2,pl_imppar,pl_trandur,pl_trandep,"
    "pl_tranmid,tran_flag,st_rad,st_mass,st_teff,sy_tmag"
)


@dataclass(frozen=True)
class LightCurve:
    """Brightness of one star over time. Every array has the same length.

    ``time`` is in BTJD days. ``flux`` is PDCSAP (corrected) and ``sap_flux`` is
    the raw sum of pixels, both in electrons per second.
    """

    time: np.ndarray
    flux: np.ndarray
    flux_err: np.ndarray
    sap_flux: np.ndarray
    quality: np.ndarray
    sector: np.ndarray

    def __len__(self) -> int:
        """Return the number of measurements."""
        return len(self.time)

    def select(self, keep: np.ndarray) -> "LightCurve":
        """Return a new light curve with only the points where ``keep`` is true."""
        return LightCurve(**{f.name: getattr(self, f.name)[keep] for f in fields(self)})


@dataclass(frozen=True)
class Star:
    """Star properties from the TESS Input Catalog, in Sun units and kelvin."""

    tic_id: int
    tmag: float
    teff: float
    teff_err: float
    radius: float
    radius_err: float
    mass: float
    mass_err: float


def _session() -> requests.Session:
    """Return a session that retries when a server is briefly unavailable."""
    retry = Retry(
        total=4,
        backoff_factor=1.5,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=("GET", "POST"),
    )
    session = requests.Session()
    session.mount("https://", HTTPAdapter(max_retries=retry))
    return session


def _settings() -> dict[str, Any]:
    return load_config()["download"]


def cache_dir() -> Path:
    """Return the folder where downloads are kept, creating it if needed."""
    path = resolve_path(_settings()["cache_dir"])
    path.mkdir(parents=True, exist_ok=True)
    return path


def _cached_json(key: str, fetch: Callable[[], Any]) -> Any:
    """Return a saved answer for ``key``, or fetch it once and save it.

    Empty answers are not saved, because new data may appear later.
    """
    path = cache_dir() / "queries" / f"{key}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    value = fetch()
    if not value:
        return value
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(value, indent=1), encoding="utf-8")
    return value


def _mast(service: str, params: dict[str, Any]) -> dict[str, Any]:
    """Send one query to MAST and return its JSON answer."""
    request = {"service": service, "params": params, "format": "json"}
    response = _session().post(
        MAST_API,
        data={"request": json.dumps(request)},
        timeout=_settings()["timeout_seconds"],
    )
    response.raise_for_status()
    answer = response.json()
    if answer.get("status") == "ERROR":
        raise RuntimeError(f"MAST error: {answer.get('msg')}")
    return answer


def resolve_target(name: str) -> int:
    """Return the TIC number of a star given as ``TIC 123``, ``123`` or a name."""
    match = re.fullmatch(r"\s*(?:TIC\s*)?(\d+)\s*", name, flags=re.IGNORECASE)
    if match:
        return int(match.group(1))

    def fetch() -> int:
        found = _mast("Mast.Name.Lookup", {"input": name, "format": "json"})
        places = found.get("resolvedCoordinate") or []
        if not places:
            raise ValueError(f"No star called {name!r} was found.")
        near = _mast(
            "Mast.Catalogs.Tic.Cone",
            {"ra": places[0]["ra"], "dec": places[0]["decl"], "radius": 0.005},
        )["data"]
        stars = [row for row in near if row.get("Tmag") is not None]
        if not stars:
            raise ValueError(f"No TIC star was found at the position of {name!r}.")
        return int(min(stars, key=lambda row: row["Tmag"])["ID"])

    key = re.sub(r"[^a-z0-9]+", "-", name.lower()).strip("-")
    return _cached_json(f"name_{key}", fetch)


def get_star(tic_id: int) -> Star:
    """Return the star's properties from the TESS Input Catalog.

    Missing values are returned as NaN.
    """

    def fetch() -> dict[str, Any]:
        rows = _mast(
            "Mast.Catalogs.Filtered.Tic",
            {
                "columns": "*",
                "filters": [{"paramName": "ID", "values": [str(tic_id)]}],
            },
        )["data"]
        if not rows:
            raise ValueError(f"TIC {tic_id} is not in the TESS Input Catalog.")
        return rows[0]

    row = _cached_json(f"tic_{tic_id}", fetch)

    def number(column: str) -> float:
        value = row.get(column)
        return float("nan") if value is None else float(value)

    return Star(
        tic_id=tic_id,
        tmag=number("Tmag"),
        teff=number("Teff"),
        teff_err=number("e_Teff"),
        radius=number("rad"),
        radius_err=number("e_rad"),
        mass=number("mass"),
        mass_err=number("e_mass"),
    )


def find_light_curves(tic_id: int) -> list[dict[str, Any]]:
    """Return the sector and file address of each 2-minute SPOC light curve."""

    def fetch() -> list[dict[str, Any]]:
        filters = {
            "obs_collection": ["TESS"],
            "provenance_name": ["SPOC"],
            "dataproduct_type": ["timeseries"],
            "target_name": [str(tic_id)],
        }
        rows = _mast(
            "Mast.Caom.Filtered",
            {
                "columns": "sequence_number,t_exptime,dataURL",
                "filters": [{"paramName": k, "values": v} for k, v in filters.items()],
            },
        )["data"]
        # Files ending in "-s_lc.fits" are 2-minute data ("fast-lc" is 20 s).
        found = {
            row["sequence_number"]: row["dataURL"]
            for row in rows
            if (row["dataURL"] or "").endswith("-s_lc.fits")
        }
        return [{"sector": s, "uri": found[s]} for s in sorted(found)]

    return _cached_json(f"sectors_{tic_id}", fetch)


def _save(path: Path, content: bytes) -> Path:
    """Save a download under a temporary name first, so a broken one is never used."""
    path.parent.mkdir(exist_ok=True)
    partial = path.with_suffix(".part")
    partial.write_bytes(content)
    partial.replace(path)
    return path


def _download_file(uri: str) -> Path:
    """Download one file into the cache unless it is already there."""
    path = cache_dir() / "lightcurves" / uri.rsplit("/", 1)[-1]
    if path.exists():
        return path
    log.info("downloading %s", path.name)
    response = _session().get(
        MAST_FILES, params={"uri": uri}, timeout=_settings()["timeout_seconds"]
    )
    response.raise_for_status()
    return _save(path, response.content)


def read_light_curve(path: Path) -> LightCurve:
    """Read one SPOC light-curve FITS file without changing any value."""
    with fits.open(path) as hdus:
        data, sector = hdus[1].data, hdus[0].header["SECTOR"]
        return LightCurve(
            time=np.array(data["TIME"], dtype=float),
            flux=np.array(data["PDCSAP_FLUX"], dtype=float),
            flux_err=np.array(data["PDCSAP_FLUX_ERR"], dtype=float),
            sap_flux=np.array(data["SAP_FLUX"], dtype=float),
            quality=np.array(data["QUALITY"], dtype=int),
            sector=np.full(len(data), sector, dtype=int),
        )


def join(curves: list[LightCurve]) -> LightCurve:
    """Join several light curves into one, in the order given."""
    return LightCurve(
        **{
            f.name: np.concatenate([getattr(curve, f.name) for curve in curves])
            for f in fields(LightCurve)
        }
    )


def choose_sectors(sectors: list[int], count: int, max_span: int) -> list[int]:
    """Choose up to ``count`` sectors that are close together in time.

    Sectors years apart need a very fine and slow period search, so all chosen
    sectors lie within ``max_span`` sector numbers. More sectors are better, then
    a shorter span, then earlier ones.
    """
    for size in range(min(count, len(sectors)), 0, -1):
        groups = [sectors[i : i + size] for i in range(len(sectors) - size + 1)]
        best = min(groups, key=lambda g: (g[-1] - g[0], g[0]))
        if best[-1] - best[0] <= max_span:
            return best
    return []


def sectors_to_use(tic_id: int, max_sectors: int | None = None) -> list[int]:
    """Return the sectors that the pipeline reads for this star."""
    settings = _settings()
    available = sorted(item["sector"] for item in find_light_curves(tic_id))
    count = max_sectors or settings["max_sectors"]
    return choose_sectors(available, count, settings["max_sector_span"])


def get_light_curve(tic_id: int, max_sectors: int | None = None) -> LightCurve:
    """Download and join up to ``max_sectors`` sectors that are close in time."""
    chosen = sectors_to_use(tic_id, max_sectors)
    if not chosen:
        raise ValueError(f"TIC {tic_id} has no 2-minute SPOC light curve.")
    return join([read_light_curve(download_sector(tic_id, s)) for s in chosen])


def download_sector(tic_id: int, sector: int) -> Path:
    """Return the light-curve file of one sector, downloading it if needed."""
    for item in find_light_curves(tic_id):
        if item["sector"] == sector:
            return _download_file(item["uri"])
    raise ValueError(f"TIC {tic_id} has no 2-minute light curve in sector {sector}.")


def get_neighbour_rows(tic_id: int, radius_arcsec: float) -> list[dict[str, Any]]:
    """Return the TESS Input Catalog rows around a star, including the star.

    The search is a little wider than asked, because stars move over the years.
    """
    columns = ("ID", "ra", "dec", "pmRA", "pmDEC", "Tmag", "disposition")

    def fetch() -> list[dict[str, Any]]:
        star = _cached_json(f"tic_{tic_id}", lambda: None)
        radius = (radius_arcsec + 60) / 3600
        place = {"ra": star["ra"], "dec": star["dec"], "radius": radius}
        rows = _mast("Mast.Catalogs.Tic.Cone", place)["data"]
        return [{name: row.get(name) for name in columns} for row in rows]

    get_star(tic_id)  # makes sure that the star's position is saved
    return _cached_json(f"near_{tic_id}_{radius_arcsec:.0f}", fetch)


def get_published_planets(tic_id: int) -> list[dict[str, Any]]:
    """Return published values for a star's planets, sorted by period.

    These come from the Exoplanet Archive's composite table. It mixes papers to
    fill gaps, so one planet's values may not all come from the same study.
    """

    def fetch() -> list[dict[str, Any]]:
        query = (
            f"select {PLANET_COLUMNS} from pscomppars "
            f"where tic_id='TIC {int(tic_id)}' order by pl_orbper"
        )
        response = _session().get(
            ARCHIVE_TAP,
            params={"query": query, "format": "json"},
            timeout=_settings()["timeout_seconds"],
        )
        response.raise_for_status()
        return response.json()

    return _cached_json(f"planets_{tic_id}", fetch)


def get_toi_table() -> pd.DataFrame:
    """Return the public list of TESS Objects of Interest (TOIs) from ExoFOP.

    The list changes often. The first download (about 4 MB) is kept, so that a
    result can be repeated. Delete ``data/exofop_toi.csv`` to get a newer list.
    """
    path = cache_dir() / "exofop_toi.csv"
    if not path.exists():
        response = _session().get(TOI_LIST, timeout=_settings()["timeout_seconds"])
        response.raise_for_status()
        if not response.content.startswith(b"TIC ID"):
            raise RuntimeError("ExoFOP did not send the TOI list. Please try later.")
        _save(path, response.content)
    return pd.read_csv(path, low_memory=False)
