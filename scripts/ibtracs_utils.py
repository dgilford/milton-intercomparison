"""Read one storm from IBTrACS, and find its lifetime maximum intensity and landfall."""
from __future__ import annotations

import datetime as dt
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Optional

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import xarray as xr

from scripts.constants import KTS_TO_MS, LANDFALL_TIME_UTC, LMI_TIME_UTC

MILTON_IBTRACS_NC = REPO_ROOT / "data/inputs/observations/IBTrACS.NA.v04r01.nc"


@dataclass(frozen=True)
class IbtracsTrack:
    storm_index: int
    storm_name: str
    season: Optional[int]
    time: list[dt.datetime]
    lat: np.ndarray
    lon: np.ndarray
    usa_wind_kts: np.ndarray
    usa_pres_mb: Optional[np.ndarray]
    landfall_flag: Optional[np.ndarray]
    dist2land_km: Optional[np.ndarray]


@dataclass(frozen=True)
class TrackPoint:
    time: dt.datetime
    lat: float
    lon: float
    wind_kts: float


def open_ibtracs_dataset(nc_path: str):
    return xr.open_dataset(nc_path)


def _decode_fixed_width_strings(arr: np.ndarray) -> list[str]:
    """
    Decode a 2D fixed-width char array (N, L) into N strings.

    Works for arrays returned by xarray for IBTrACS variables like `name` and `iso_time`.
    """
    arr = np.asarray(arr)
    if arr.dtype.kind == "S":
        arr = np.char.decode(arr, "utf-8")
    return ["".join(row).strip() for row in arr]


def _parse_iso_time_2d(iso_time_2d: np.ndarray) -> list[dt.datetime | None]:
    rows = _decode_fixed_width_strings(np.asarray(iso_time_2d))
    out: list[dt.datetime | None] = []
    for s in rows:
        ss = s.strip()
        if not ss:
            out.append(None)
            continue
        out.append(dt.datetime.strptime(ss, "%Y-%m-%d %H:%M:%S"))
    return out


def _first_index(xs: Iterable[bool]) -> Optional[int]:
    for i, v in enumerate(xs):
        if v:
            return i
    return None


def find_storm_index(ds, *, storm_name: str, season: Optional[int] = None) -> int:
    """
    Find the storm index in an IBTrACS dataset.

    Prefers matching by season if provided; otherwise matches by name only.
    """
    raw_name = np.asarray(ds["name"].values)  # (storm, char128)
    names = [s.upper() for s in _decode_fixed_width_strings(raw_name)]
    target = storm_name.strip().upper()

    if season is not None and "season" in ds:
        seasons = np.asarray(ds["season"].values, dtype=int)
        idx = _first_index((yr == season and target in nm) for nm, yr in zip(names, seasons))
        if idx is not None:
            return idx

    idx = _first_index((target in nm) for nm in names)
    if idx is None:
        raise ValueError(f"Storm {storm_name!r} not found in IBTrACS dataset")
    return idx


def load_ibtracs_track(
    nc_path: str,
    *,
    storm_name: str,
    season: Optional[int] = 2024,
    prefer_usa_coords: bool = True,
) -> IbtracsTrack:
    """
    Load a single storm’s track from IBTrACS NetCDF.

    - Time axis: uses `iso_time` (decoded to Python datetimes).
    - Coordinates: prefers `usa_lat`/`usa_lon` if `prefer_usa_coords=True`, else uses merged `lat`/`lon`.
    - Intensity: uses `usa_wind` (kts), optionally `usa_pres` (mb).
    """
    ds = open_ibtracs_dataset(nc_path)
    idx = find_storm_index(ds, storm_name=storm_name, season=season)

    if prefer_usa_coords and ("usa_lat" in ds.variables) and ("usa_lon" in ds.variables):
        lat_var = "usa_lat"
        lon_var = "usa_lon"
    else:
        lat_var = "lat"
        lon_var = "lon"

    times = _parse_iso_time_2d(np.asarray(ds["iso_time"].isel(storm=idx).values))
    lat = np.asarray(ds[lat_var].isel(storm=idx).values, dtype=float)
    lon = np.asarray(ds[lon_var].isel(storm=idx).values, dtype=float)
    wind = np.asarray(ds["usa_wind"].isel(storm=idx).values, dtype=float)

    pres = None
    if "usa_pres" in ds.variables:
        pres = np.asarray(ds["usa_pres"].isel(storm=idx).values, dtype=float)

    landfall = None
    if "landfall" in ds.variables:
        landfall = np.asarray(ds["landfall"].isel(storm=idx).values, dtype=float)

    dist2land = None
    if "dist2land" in ds.variables:
        dist2land = np.asarray(ds["dist2land"].isel(storm=idx).values, dtype=float)

    ok = (
        np.isfinite(lat)
        & np.isfinite(lon)
        & np.isfinite(wind)
        & (lat > -900)
        & (lon > -900)
        & (wind > -900)
        & np.array([t is not None for t in times], dtype=bool)
    )

    time_out = [t for t, keep in zip(times, ok) if keep]  # type: ignore[misc]
    lat_out = lat[ok]
    lon_out = lon[ok]
    wind_out = wind[ok]
    pres_out = pres[ok] if pres is not None else None
    landfall_out = landfall[ok] if landfall is not None else None
    dist2land_out = dist2land[ok] if dist2land is not None else None

    season_val: Optional[int] = None
    if "season" in ds.variables:
        try:
            season_val = int(np.asarray(ds["season"].isel(storm=idx).values))
        except Exception:
            season_val = season

    return IbtracsTrack(
        storm_index=idx,
        storm_name=storm_name.strip().upper(),
        season=season_val,
        time=time_out,
        lat=lat_out,
        lon=lon_out,
        usa_wind_kts=wind_out,
        usa_pres_mb=pres_out,
        landfall_flag=landfall_out,
        dist2land_km=dist2land_out,
    )


def observed_intensity_ms(nc_path: Path = MILTON_IBTRACS_NC) -> dict[str, float]:
    """Milton's observed maximum sustained wind (m/s) at the two comparison times, keyed ``"LMI"`` and ``"Landfall"``.

    IBTrACS (USA agency) wind at ``LMI_TIME_UTC`` and ``LANDFALL_TIME_UTC`` (``scripts/constants.py``), not the maximum
    of the track: the intra-6-hourly points hold a higher peak (155 kt at 20 UTC 7 Oct) than the 6-hourly LMI every
    method is compared at (150 kt). Raises unless the track has exactly one finite value at each time.
    """
    track, rows = _comparison_rows(nc_path)
    out: dict[str, float] = {}
    for name, i in rows.items():
        wind_ms = float(track.usa_wind_kts[i]) * KTS_TO_MS
        if not np.isfinite(wind_ms):
            raise RuntimeError(f"IBTrACS intensity at the {name} time is NaN")
        out[name] = wind_ms
    return out


def observed_position_deg(nc_path: Path = MILTON_IBTRACS_NC) -> dict[str, tuple[float, float]]:
    """Milton's observed position (lat °N, lon °E) at the two comparison times, keyed ``"LMI"`` and ``"Landfall"``.

    Rounded to 0.01°, which only removes the noise of IBTrACS's single-precision storage (27.3 is stored as 27.299999).
    """
    track, rows = _comparison_rows(nc_path)
    out: dict[str, tuple[float, float]] = {}
    for name, i in rows.items():
        lat, lon = float(track.lat[i]), float(track.lon[i])
        if not (np.isfinite(lat) and np.isfinite(lon)):
            raise RuntimeError(f"IBTrACS position at the {name} time is NaN")
        out[name] = (round(lat, 2), round(lon, 2))
    return out


def _comparison_rows(nc_path: Path) -> tuple[IbtracsTrack, dict[str, int]]:
    """Milton's IBTrACS track and the index of its one row at each comparison time."""
    track = load_ibtracs_track(str(nc_path), storm_name="MILTON", season=2024)
    times = [t.replace(tzinfo=None) for t in track.time]
    rows: dict[str, int] = {}
    for name, when in (("LMI", LMI_TIME_UTC), ("Landfall", LANDFALL_TIME_UTC)):
        hits = [i for i, t in enumerate(times) if t == when]
        if len(hits) != 1:
            raise RuntimeError(f"IBTrACS has {len(hits)} rows at {when} (need exactly 1)")
        rows[name] = hits[0]
    return track, rows
