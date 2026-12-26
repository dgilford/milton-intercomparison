#!/usr/bin/env python3
"""
Where each WRF member is when its landfall wind is sampled, and how the WRF landfall ΔVmax depends on the alignment.

The WRF landfall definition samples every member at 00Z 10 Oct (``landfall_sample_times`` in
``scripts/wrf_inputs.py``). Hist-nat members cross the coast later, so several are still 140-180 km
offshore then. This script measures that and compares the alternatives:

1. **Geometry**, per member: lead time (crossing minus sample), distance from the sampled center to the crossing point
   and to the nearest Florida mainland coast, translation speed, and distance / (speed x lead), which is ~1 if the
   offshore distance is only translation.
2. **Crossing check**: the WRF team's crossing times against an independent crossing of the same 3-hourly tracks with
   the Natural Earth 10 m coastline, barrier islands included (as the WRF team's table; see
   ``scripts/wrf_interpolated_landfall_variant.py``). Distances to the coast use the mainland only.
3. **Alternative landfall samples**: last 6-hourly step before crossing, last 3-hourly step, the crossing itself, and equal lead times
   for every member (crossing minus L hours), each with the equal-weight synthesis it implies.
4. **Grid phase**: the 6-hourly rule with its grid shifted by 1-5 h.
5. **Timing share**: how much of the difference at the crossing already exists at 00Z 10 Oct, and how much is added
   afterwards because hist-nat members cross later.

**What each alignment holds fixed.** A common clock time (or window) compares both ensembles in the same large-scale
environment, with hist-nat farther from the coast. Equal lead time and equal distance hold the position relative to the
coast fixed but sample hist-nat later, so later arrival (more decay time) enters the difference; ``clock_offset_h``
reports by how much.

**Assumptions.** Linear interpolation between 3-hourly outputs. At leads shorter than a member's distance to its last
3-hourly ocean step the interpolation uses the next, post-crossing step, so overland decay leaks in;
``n_members_using_post_crossing_step`` counts those members (it is 0 for every lead >= 3 h).
Estimator: unpaired difference of ensemble means, SE = sqrt(s_h^2/n_h + s_n^2/n_n).

Outputs (``data/outputs/wrf/``):
  wrf_landfall_geometry_members.csv   one row per member
  wrf_landfall_geometry_rules.csv     one row per landfall sampling rule
  wrf_landfall_geometry_summary.json  ensemble summaries, crossing check, inputs

Usage:
  python scripts/wrf_landfall_geometry.py
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as sps

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.constants import KTS_TO_MS, LANDFALL_TIME_UTC  # noqa: E402
from scripts.method_metadata import PRIMARY_METHODS  # noqa: E402
from scripts.wrf_inputs import WRF_DEFAULT, landfall_sample_times, sha256_of  # noqa: E402
from scripts.wrf_track_offset_diagnostics import haversine_km, read  # noqa: E402

OUT_DIR = REPO_ROOT / "data/outputs/wrf"
AUTH_CSV = REPO_ROOT / "data/outputs/synthesis/authoritative_records.csv"
ENSEMBLES = {"Hindcast": "hindcast", "Hist-nat": "histnat"}
FLORIDA_BOX = (-88.0, 24.4, -79.8, 31.0)          # lon/lat window the mainland polygon is cut from
CROSSING_SEARCH_START = dt.datetime(2024, 10, 9, 12)
EQUAL_LEADS_H = (0, 1, 2, 3, 4, 5, 6)
EQUAL_DISTANCES_KM = (100, 200)                    # last time each member is farther than this from the mainland
COMMON_WINDOWS_H = (6, 12, 18, 24)                 # hourly means ending at 00Z 10 Oct
LANDFALL_GMT = 0.8                                 # WRF ΔGMT (°C), checked against the authoritative table
HOUR = dt.timedelta(hours=1)


def florida_land():
    """Florida land from Natural Earth 10 m, barrier islands included (cartopy downloads it once)."""
    import cartopy.io.shapereader as shpreader
    from shapely.geometry import box
    from shapely.ops import unary_union

    window = box(*FLORIDA_BOX)
    geoms = shpreader.Reader(shpreader.natural_earth("10m", "physical", "land")).geometries()
    return unary_union([g.intersection(window) for g in geoms if g.intersects(window)])


def florida_mainland():
    """The mainland polygon of ``florida_land()``, without the islands."""
    return max(florida_land().geoms, key=lambda g: g.area)


def coast_distance_km(land, lat: float, lon: float) -> float:
    """Distance to the nearest coast (km), negative inland. Longitudes are scaled by cos(lat) to find the point."""
    from shapely.affinity import scale
    from shapely.geometry import Point
    from shapely.ops import nearest_points

    f = np.cos(np.radians(lat))
    p = Point(lon * f, lat)
    local = scale(land, xfact=f, origin=(0, 0))
    q = nearest_points(local.boundary, p)[0]
    d = float(haversine_km(lat, lon, q.y, q.x / f))
    return -d if local.contains(p) else d


def natural_earth_crossing(land, times, lat, lon) -> dt.datetime | None:
    """First ocean->land crossing on the straight 3-hourly track segments, for the given land geometry."""
    from shapely.geometry import LineString, Point

    for i in range(len(times) - 1):
        if times[i] < CROSSING_SEARCH_START or land.contains(Point(lon[i], lat[i])):
            continue
        seg = LineString([(lon[i], lat[i]), (lon[i + 1], lat[i + 1])])
        hit = seg.intersection(land)
        if hit.is_empty:
            continue
        parts = hit.geoms if hasattr(hit, "geoms") else [hit]
        frac = min(Point(seg.coords[0]).distance(Point(*xy)) for g in parts for xy in g.coords) / seg.length
        return times[i] + frac * (times[i + 1] - times[i])
    return None


class Member:
    """One member's 3-hourly series with its crossing time."""

    def __init__(self, times, series, crossing: dt.datetime):
        self.times, self.crossing = times, crossing
        self.lat, self.lon, self.v = series["lat"], series["lon"], series["wind"] * KTS_TO_MS
        self.hours = np.array([(t - times[0]) / HOUR for t in times])
        self.last_ocean = max(t for t in times if t <= crossing)

    def at(self, t: dt.datetime) -> tuple[float, float, float]:
        h = (t - self.times[0]) / HOUR
        return tuple(float(np.interp(h, self.hours, x)) for x in (self.v, self.lat, self.lon))

    def translation_ms(self) -> float:
        """Speed over the 3-hourly step that contains the crossing."""
        i = self.times.index(self.last_ocean)
        return float(haversine_km(self.lat[i], self.lon[i], self.lat[i + 1], self.lon[i + 1])) / 3 / 3.6


def floor_to_grid(t: dt.datetime, step_h: int, phase_h: int = 0) -> dt.datetime:
    origin = dt.datetime(2024, 10, 1) + phase_h * HOUR
    return origin + ((t - origin) // (step_h * HOUR)) * step_h * HOUR


def synthesis_with_wrf(wrf_per_c: float) -> dict[str, float]:
    """Equal-weight k = 5 landfall synthesis (t4) with the WRF value replaced."""
    auth = pd.read_csv(AUTH_CSV).set_index("method").loc[PRIMARY_METHODS]
    if not np.isclose(auth.gmt_change_c["WRF"], LANDFALL_GMT):
        raise ValueError("WRF ΔGMT in the authoritative table is not 0.8 °C")
    y = auth.landfall_mean_ms / auth.gmt_change_c
    y["WRF"] = wrf_per_c
    mean, se = y.mean(), y.std(ddof=1) / np.sqrt(len(y))
    t = sps.t(len(y) - 1)
    return {"ew_mean": mean, "ew_lo95": mean - t.ppf(0.975) * se, "ew_hi95": mean + t.ppf(0.975) * se,
            "ew_p_positive": float(t.cdf(mean / se))}


def time_at_distance(land, x: Member, km: float) -> dt.datetime:
    """Last 15-minute track point before the crossing that is farther than ``km`` from the mainland."""
    t = x.crossing
    while coast_distance_km(land, *x.at(t)[1:]) <= km:
        t -= HOUR / 4
    return t


def rule_row(name: str, members: dict[str, dict[int, Member]], pick, window_h: int = 0) -> dict:
    """Sample every member at ``pick(ensemble, number, member)`` and difference the ensembles.

    With ``window_h`` the sample is the mean of hourly winds over that many hours ending at the picked time.
    """
    v, lead, clock, post = {}, {}, {}, 0
    for ens, group in members.items():
        when = {m: pick(ens, m, x) for m, x in group.items()}
        v[ens] = np.array([np.mean([group[m].at(when[m] - h * HOUR)[0] for h in range(window_h + 1)]) for m in group])
        clock[ens] = np.mean([(when[m] - LANDFALL_TIME_UTC) / HOUR for m in group])
        lead[ens] = np.mean([(group[m].crossing - when[m]) / HOUR for m in group])
        post += sum(group[m].last_ocean < when[m] for m in group)
    h, n = v["hindcast"], v["histnat"]
    delta, se = h.mean() - n.mean(), np.hypot(h.std(ddof=1) / h.size ** 0.5, n.std(ddof=1) / n.size ** 0.5)
    return {"rule": name, "hindcast_mean_lead_h": lead["hindcast"], "histnat_mean_lead_h": lead["histnat"],
            "clock_offset_h": clock["histnat"] - clock["hindcast"],
            "n_members_using_post_crossing_step": post, "hindcast_mean_ms": h.mean(), "histnat_mean_ms": n.mean(),
            "delta_ms": delta, "se_ms": se, "welch_p": float(sps.ttest_ind(h, n, equal_var=False).pvalue),
            "delta_per_c": delta / LANDFALL_GMT, "se_per_c": se / LANDFALL_GMT, **synthesis_with_wrf(delta / LANDFALL_GMT)}


def main() -> None:
    argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    land, with_islands = florida_mainland(), florida_land()
    with WRF_DEFAULT.crossing_table.open(newline="") as f:
        table = list(csv.DictReader(f))
    tracks = {"hindcast": read(WRF_DEFAULT.hindcast_csv), "histnat": read(WRF_DEFAULT.histnat_csv)}
    sample = {ens: landfall_sample_times(WRF_DEFAULT, ens) for ens in tracks}
    prior6h = {ens: landfall_sample_times(WRF_DEFAULT, ens, "prior_6h_own_crossing") for ens in tracks}

    members: dict[str, dict[int, Member]] = {ens: {} for ens in tracks}
    rows = []
    for r in table:
        ens, m = ENSEMBLES[r["ensemble"].strip()], int(r["member"].strip().lstrip("E"))
        times, series = tracks[ens]
        x = Member(times, series[m], dt.datetime.strptime(r["landfall_date_time_utc"].strip(), "%Y-%m-%d %H:%M"))
        members[ens][m] = x
        t6, own = sample[ens][m], natural_earth_crossing(with_islands, times, x.lat, x.lon)
        v6, la6, lo6 = x.at(t6)
        v3, la3, lo3 = x.at(x.last_ocean)
        lead = (x.crossing - t6) / HOUR
        to_crossing = float(haversine_km(la6, lo6, float(r["latitude"]), float(r["longitude"])))
        rows.append({
            "ensemble": ens, "member": f"E{m}", "crossing_utc": x.crossing, "crossing_natural_earth_utc": own.replace(microsecond=0),
            "crossing_difference_min": (own - x.crossing) / HOUR * 60, "sample_utc": t6, "lead_h": lead,
            "sample_lat": la6, "sample_lon": lo6, "distance_to_coast_km": coast_distance_km(land, la6, lo6),
            "distance_to_crossing_km": to_crossing, "translation_ms": x.translation_ms(),
            "distance_over_speed_x_lead": to_crossing / (x.translation_ms() * 3.6 * lead),
            "last_3h_step_utc": x.last_ocean, "last_3h_distance_to_coast_km": coast_distance_km(land, la3, lo3),
            "vmax_sample_ms": v6, "vmax_last_3h_step_ms": v3, "vmax_crossing_ms": x.at(x.crossing)[0],
            "weakening_last_6h_ms_per_h": (x.at(x.crossing - 6 * HOUR)[0] - x.at(x.crossing)[0]) / 6})
    df = pd.DataFrame(rows)

    rules = [rule_row("fixed 00Z 10 Oct (paper)", members, lambda e, m, x: sample[e][m]),
             rule_row("last 6-hourly step before crossing", members, lambda e, m, x: prior6h[e][m]),
             rule_row("last 3-hourly step before crossing", members, lambda e, m, x: x.last_ocean)]
    rules += [rule_row("crossing" if not lead else f"crossing minus {lead} h", members,
                       lambda e, m, x, lead=lead: x.crossing - lead * HOUR) for lead in EQUAL_LEADS_H]
    rules += [rule_row(f"{km} km from the coast", members, lambda e, m, x, km=km: time_at_distance(land, x, km)) for km in EQUAL_DISTANCES_KM]
    rules += [rule_row(f"mean of {w} h ending 00Z 10 Oct", members, lambda e, m, x: LANDFALL_TIME_UTC, window_h=w) for w in COMMON_WINDOWS_H]
    rules += [rule_row(f"6-hourly grid shifted by {p} h", members,
                       lambda e, m, x, p=p: floor_to_grid(x.crossing, 6, p)) for p in range(1, 6)]
    R = pd.DataFrame(rules)
    auth = pd.read_csv(AUTH_CSV).set_index("method").loc["WRF"]
    if not np.allclose([R.delta_ms[0], R.se_ms[0]], [auth.landfall_mean_ms, auth.landfall_sigma_ms], atol=1e-6):
        raise ValueError("the paper rule does not reproduce the authoritative WRF landfall value")

    timing = {}
    for ens, group in members.items():
        change = np.mean([x.at(x.crossing)[0] - x.at(LANDFALL_TIME_UTC)[0] for x in group.values()])
        hours = np.mean([(x.crossing - LANDFALL_TIME_UTC) / HOUR for x in group.values()])
        timing[ens] = {"mean_hours_00z_to_crossing": hours, "mean_change_ms": change, "change_ms_per_h": change / hours}
    at_00z, at_crossing = (float(R.delta_ms[R.rule == r].iloc[0]) for r in ("fixed 00Z 10 Oct (paper)", "crossing"))

    far = df[df.distance_to_coast_km > 100]
    cols = ["lead_h", "distance_to_coast_km", "distance_to_crossing_km", "translation_ms", "weakening_last_6h_ms_per_h"]
    summary = {
        "generator": "scripts/wrf_landfall_geometry.py",
        "inputs_sha256": {**WRF_DEFAULT.sha256(), str(WRF_DEFAULT.crossing_table.relative_to(REPO_ROOT)): sha256_of(WRF_DEFAULT.crossing_table)},
        "ensemble_means": df.groupby("ensemble")[cols].mean().round(3).to_dict("index"),
        "members_sampled_over_100km_offshore": [f"{e} {m}" for e, m in zip(far.ensemble, far.member)],
        "corr_lead_vs_distance_to_crossing": float(np.corrcoef(df.lead_h, df.distance_to_crossing_km)[0, 1]),
        "max_abs_crossing_difference_min": float(df.crossing_difference_min.abs().max()),
        "timing_share_of_crossing_delta": {**timing, "delta_at_00z_ms": at_00z, "delta_at_crossing_ms": at_crossing,
                                           "added_after_00z_ms": at_crossing - at_00z},
        "n_crossing_after_00z_10oct": {e: int((g.crossing_utc > LANDFALL_TIME_UTC).sum()) for e, g in df.groupby("ensemble")},
        "n_crossing_after_03z_10oct": {e: int((g.crossing_utc > LANDFALL_TIME_UTC + 3 * HOUR).sum()) for e, g in df.groupby("ensemble")},
    }
    df.to_csv(OUT_DIR / "wrf_landfall_geometry_members.csv", index=False, float_format="%.4f")
    R.to_csv(OUT_DIR / "wrf_landfall_geometry_rules.csv", index=False, float_format="%.6f")
    (OUT_DIR / "wrf_landfall_geometry_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(df[["ensemble", "member", "crossing_utc", "lead_h", "distance_to_coast_km", "distance_over_speed_x_lead", "crossing_difference_min"]].round(2).to_string(index=False))
    print(R.drop(columns=["hindcast_mean_ms", "histnat_mean_ms"]).round(3).to_string(index=False))
    print(json.dumps({k: v for k, v in summary.items() if k != "inputs_sha256"}, indent=1))


if __name__ == "__main__":
    main()
