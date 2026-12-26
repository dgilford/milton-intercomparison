"""
Central registry of WRF ensemble input files for the Milton intercomparison.

One input set is registered:

- ``WRF_DEFAULT`` — the **spectral-nudged** hindcast/hist-nat ensembles
  (``data/inputs/wrf/``, normalized into ``data/intermediate/wrf/``): per-member Vmax and SLP, with
  per-member lat/lon from the delivered tracks (``data/inputs/wrf/wrf_member_tracks.xlsx``),
  merged in by the normalizer. These are the authoritative WRF inputs for the intercomparison
  table, everything downstream of it, and every position-based product (Fig. 1, the
  landfall geometry and the track-offset diagnostics).

Scripts and notebooks should import paths from here rather than hard-coding them.
"""

from __future__ import annotations

import csv
import datetime as dt
import hashlib
from dataclasses import dataclass
from pathlib import Path

from scripts.constants import LANDFALL_TIME_UTC

REPO_ROOT = Path(__file__).resolve().parents[1]


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _norm_header(h: str) -> str:
    return h.strip().rstrip("_")


def csv_has_member_positions(path: Path) -> bool:
    """True if the normalized WRF CSV carries per-member ``E{m}_lat``/``E{m}_lon`` columns."""
    path = Path(path)
    if not path.exists():
        return False
    with path.open(newline="") as f:
        header = next(csv.reader(f), [])
    norm = {_norm_header(h) for h in header}
    return "E1_lat" in norm and "E1_lon" in norm


def find_duplicate_tracks(lat: dict[int, list[float]], lon: dict[int, list[float]]) -> list[tuple[int, int]]:
    """
    Member pairs ``(a, b)`` with ``a < b`` whose lat and lon are identical at every time step.

    All members share the initial position, so a pair only counts if it matches at *every* step. A full-track match
    between members whose winds differ means one member's positions were copied into another's in the file, not
    physics.
    """
    members = sorted(lat)
    return [
        (a, b)
        for i, a in enumerate(members)
        for b in members[i + 1:]
        if list(lat[a]) == list(lat[b]) and list(lon[a]) == list(lon[b])
    ]


def duplicate_track_members(path: Path) -> set[int]:
    """
    Members of a normalized WRF CSV whose positions duplicate a lower-numbered member's track.

    Position-based diagnostics drop these members. **Assumption:** the lower-numbered member of a duplicated pair
    carries the genuine track (the higher one received a copy); nothing in the delivery confirms which.
    """
    path = Path(path)
    if not csv_has_member_positions(path):
        return set()
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return set()
    cols = {_norm_header(h): h for h in rows[0]}
    lat: dict[int, list[float]] = {}
    lon: dict[int, list[float]] = {}
    m = 1
    while f"E{m}_lat" in cols and f"E{m}_lon" in cols:
        lat[m] = [float(r[cols[f"E{m}_lat"]]) for r in rows]
        lon[m] = [float(r[cols[f"E{m}_lon"]]) for r in rows]
        m += 1
    return {b for _, b in find_duplicate_tracks(lat, lon)}


@dataclass(frozen=True)
class WrfInputSet:
    key: str
    label: str
    hindcast_csv: Path
    histnat_csv: Path
    description: str
    # Per-member coastline-crossing table (columns ensemble, member, landfall_date_time_utc); None = no crossings,
    # so the landfall sample falls back to the fixed cross-method 00Z 10 Oct step.
    crossing_table: Path | None = None

    @property
    def has_positions(self) -> bool:
        return csv_has_member_positions(self.hindcast_csv) and csv_has_member_positions(self.histnat_csv)

    @property
    def exists(self) -> bool:
        return self.hindcast_csv.exists() and self.histnat_csv.exists()

    def sha256(self) -> dict[str, str]:
        return {
            str(self.hindcast_csv.relative_to(REPO_ROOT)): sha256_of(self.hindcast_csv),
            str(self.histnat_csv.relative_to(REPO_ROOT)): sha256_of(self.histnat_csv),
        }

    def source_string(self) -> str:
        return f"{self.hindcast_csv.relative_to(REPO_ROOT)}; {self.histnat_csv.relative_to(REPO_ROOT)}"


WRF_DEFAULT = WrfInputSet(
    key="default",
    label="WRF",
    hindcast_csv=REPO_ROOT / "data/intermediate/wrf/hindcast_Milton_nudged.csv",
    histnat_csv=REPO_ROOT / "data/intermediate/wrf/histnat_Milton_nudged.csv",
    description=(
        "Spectral-nudged WRF ensembles. Horizontal winds spectrally nudged (above model "
        "level 20, first 27 h) to reduce track drift, each run toward its own met_em inputs (ERA5 for the "
        "hindcast, perturbed for hist-nat); potential temperature not nudged (gt = 0); hurricane-scale "
        "structure free. Normalized from "
        "data/inputs/wrf/wrf_member_intensity_{historical,histnat}.csv by "
        "scripts/normalize_wrf_spectral_nudging.py."
    ),
    crossing_table=REPO_ROOT / "data/inputs/wrf/wrf_member_interpolated_landfall.csv",
)

WRF_INPUT_SETS: dict[str, WrfInputSet] = {WRF_DEFAULT.key: WRF_DEFAULT}


_CROSSING_ENSEMBLE = {"hindcast": "Hindcast", "histnat": "Hist-nat"}


LANDFALL_00Z = LANDFALL_TIME_UTC                   # the cross-method landfall step
LANDFALL_RULES = ("fixed_00z", "prior_6h_own_crossing")


def landfall_sample_times(input_set: WrfInputSet, scenario: str, rule: str = "fixed_00z") -> dict[int, dt.datetime]:
    """
    Per-member WRF landfall sample time.

    ``rule="fixed_00z"`` (the WRF landfall definition): every member
    at 00Z 10 Oct, the step every other method uses. The difference is then between ensemble means at one time, so it
    does not depend on following single members through time, which the delivered per-member winds do not support
    (they have no 3-hourly persistence).

    ``rule="prior_6h_own_crossing"`` (a sensitivity): each member's
    last 6-hourly output at or before its own coastline crossing, from the WRF team's interpolated crossings
    (``input_set.crossing_table``). With the delivered table that is 00Z 10 Oct for every member except hist-nat E5
    (crossing 23:29Z 9 Oct, sampled 18Z 9 Oct) and hist-nat E4 (06:34Z, sampled 06Z 10 Oct).

    ``scenario`` is ``"hindcast"`` or ``"histnat"``.
    """
    if rule not in LANDFALL_RULES:
        raise ValueError(f"unknown WRF landfall rule {rule!r}; expected one of {LANDFALL_RULES}")
    if rule == "fixed_00z":
        return {m: LANDFALL_00Z for m in range(1, 11)}
    if input_set.crossing_table is None:
        raise ValueError(f"{input_set.label} has no crossing table, so rule {rule!r} is undefined")
    want = _CROSSING_ENSEMBLE[scenario]
    out: dict[int, dt.datetime] = {}
    with Path(input_set.crossing_table).open(newline="") as f:
        for row in csv.DictReader(f):
            if row["ensemble"].strip() != want:
                continue
            t = dt.datetime.strptime(row["landfall_date_time_utc"].strip(), "%Y-%m-%d %H:%M")
            floor = dt.datetime(t.year, t.month, t.day, (t.hour // 6) * 6)
            out[int(row["member"].strip().lstrip("E"))] = floor
    if not out:
        raise RuntimeError(f"No {want} rows in {input_set.crossing_table}")
    return out


def wrf_track_input_set() -> WrfInputSet:
    """
    Input set to use for per-member track positions.

    Returns ``WRF_DEFAULT``, whose normalized files carry lat/lon; raises if a delivery
    without positions replaces them.
    """
    if not WRF_DEFAULT.has_positions:
        raise RuntimeError(f"{WRF_DEFAULT.hindcast_csv} has no per-member lat/lon; rerun the normalizer with tracks")
    return WRF_DEFAULT


# Output folder of the WRF robustness diagnostics, by input-set key.
WRF_STRESS_TEST_OUTDIRS: dict[str, Path] = {
    "default": REPO_ROOT / "data/outputs/wrf/stress_tests",
}

__all__ = [
    "REPO_ROOT",
    "WrfInputSet",
    "WRF_DEFAULT",
    "WRF_INPUT_SETS",
    "WRF_STRESS_TEST_OUTDIRS",
    "csv_has_member_positions",
    "LANDFALL_00Z",
    "LANDFALL_RULES",
    "landfall_sample_times",
    "sha256_of",
    "wrf_track_input_set",
]
