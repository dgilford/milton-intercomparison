#!/usr/bin/env python3
"""
WRF interpolated-landfall sensitivity (Milton), from the WRF team's per-member coastline-crossing table.

The WRF team located each member's ocean->land crossing between two 3-hourly outputs from the signed
distance of the storm center to the coastline, then linearly interpolated the crossing time, position and 10-m Vmax
with the same fraction. The table for the revised tracks is transcribed verbatim in
``data/inputs/wrf/wrf_member_interpolated_landfall.csv``.

This is a **storm-relative** landfall estimand: each member is sampled at its own crossing time (hindcast
00:30-01:53Z, hist-nat 23:29Z 9 Oct-06:34Z 10 Oct). The authoritative WRF landfall samples every member at 00Z 10 Oct
(``landfall_sample_times`` in ``scripts/wrf_inputs.py``); this script only writes a sensitivity
variant. Hist-nat crosses about 2 h later, so over half of its difference is later arrival
(``scripts/wrf_landfall_geometry.py``).

Validation (the script aborts if either fails):
  * every tabulated wind is reproduced by interpolating the authoritative 3-hourly nudged CSVs
    (``scripts/wrf_inputs.py`` WRF_DEFAULT) at the tabulated crossing fraction, to within WIND_TOL_KT;
  * likewise every position, to within POS_TOL_DEG, except for members whose in-repo positions duplicate
    another member's (``duplicate_track_members``). Those positions are copies, so only the wind is
    checked and the member is marked ``position_validated: false``.

  * every crossing is recomputed independently of the table: the first intersection of the straight 3-hourly track
    segment with the Natural Earth 10 m coastline (barrier islands included, search from 12Z 9 Oct). Time, position
    and wind must agree to within CROSS_TOL_MIN, CROSS_TOL_KM and CROSS_TOL_MS.

Two things the recomputation settles:
  * the table's crossings are on the **first land touched, barrier islands included**; the mainland alone gives
    crossings up to 29 min later for the members that meet an island first (``alternatives.mainland_coast``);
  * the interpolation fraction is the distance to the coast **along the track**, over the segment length. The
    supplement's f = d1 / (d1 - d2) reproduces the table only with along-track distances; with shortest distances to the
    coast it does not (``alternatives.shortest_distance_fraction``).

The delivered single-member winds do not evolve like single storms (no 3-hourly persistence), and this
estimand follows single members. ``label_free_delta_ms`` removes that dependence: the mean over all pairs of one member's
crossing time and another member's wind, i.e. the expectation when member labels are shuffled. It is close to the headline,
so arrival times and the ensemble-mean weakening set the value.

With the revised tracks no member is a duplicate, every position validates, and the drop-duplicates
sub-variant equals the headline.

Estimator: unpaired difference of ensemble means, SE = sqrt(s_h^2/n_h + s_n^2/n_n), knots -> m/s via KTS_TO_MS.

Outputs:
  data/outputs/wrf/wrf_interpolated_landfall_nudged.json   (summary + per-member validation)
  data/outputs/wrf/wrf_interpolated_landfall_si_table.csv  (the supplement's table, SI units, with the check)
  data/outputs/synthesis/sensitivity/authoritative_records_wrf_landfall_interpolated.csv  (with --write-authoritative-variant)

Usage:
  python scripts/wrf_interpolated_landfall_variant.py
  python scripts/wrf_interpolated_landfall_variant.py --write-authoritative-variant
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.constants import KTS_TO_MS, LANDFALL_TIME_UTC  # noqa: E402
from scripts.wrf_inputs import WRF_DEFAULT, duplicate_track_members, sha256_of  # noqa: E402
from scripts.wrf_landfall_geometry import (  # noqa: E402
    CROSSING_SEARCH_START, LANDFALL_GMT, coast_distance_km, florida_land, florida_mainland, natural_earth_crossing)
from scripts.wrf_track_offset_diagnostics import haversine_km  # noqa: E402

TABLE = REPO_ROOT / "data/inputs/wrf/wrf_member_interpolated_landfall.csv"
OUT_JSON = REPO_ROOT / "data/outputs/wrf/wrf_interpolated_landfall_nudged.json"
AUTH_CSV = REPO_ROOT / "data/outputs/synthesis/authoritative_records.csv"
SI_TABLE_CSV = REPO_ROOT / "data/outputs/wrf/wrf_interpolated_landfall_si_table.csv"
VARIANT_CSV = REPO_ROOT / "data/outputs/synthesis/sensitivity/authoritative_records_wrf_landfall_interpolated.csv"

WIND_TOL_KT = 0.1   # table is rounded to 0.01 kt; observed max |diff| is ~0.04 kt
POS_TOL_DEG = 0.01  # table is rounded to 1e-4 deg
CROSS_TOL_MIN = 0.51  # the table's times are rounded to the minute
CROSS_TOL_KM = 0.02
CROSS_TOL_MS = 0.01
STEP = dt.timedelta(hours=3)
SCENARIO = {"Hindcast": "hindcast", "Hist-nat": "histnat"}


def _rel(p: Path) -> str:
    return str(Path(p).resolve().relative_to(REPO_ROOT))


def read_track_csv(path: Path) -> tuple[list[dt.datetime], dict[str, list[float]]]:
    with Path(path).open(newline="") as f:
        rows = list(csv.DictReader(f))
    times = [dt.datetime.strptime(r["datetime"].strip(), "%m/%d/%Y %H:%M") for r in rows]
    cols = {k.strip(): k for k in rows[0]}
    data = {k: [float(r[raw]) if r[raw].strip() else float("nan") for r in rows] for k, raw in cols.items() if k != "datetime"}
    return times, data


def interp_at(times: list[dt.datetime], series: list[float], t: dt.datetime) -> tuple[float, float]:
    """Linear interpolation of a 3-hourly series at t; returns (value, fraction)."""
    t0 = max(x for x in times if x <= t)
    i = times.index(t0)
    if t0 == t:
        return series[i], 0.0
    if i + 1 >= len(times) or times[i + 1] - t0 != STEP:
        raise ValueError(f"no 3-hourly bracket for {t}")
    frac = (t - t0) / STEP
    return series[i] + frac * (series[i + 1] - series[i]), frac


def mean_se(x: np.ndarray) -> tuple[float, float, float]:
    x = np.asarray(x, dtype=float)
    return float(x.mean()), float(x.std(ddof=1)), float(x.std(ddof=1) / np.sqrt(x.size))


def delta(h: np.ndarray, n: np.ndarray) -> dict[str, float]:
    mh, sh, seh = mean_se(h)
    mn, sn, sen = mean_se(n)
    d = (mh - mn) * KTS_TO_MS
    se = float(np.hypot(seh, sen)) * KTS_TO_MS
    return {
        "n_hindcast": int(h.size), "n_histnat": int(n.size),
        "hindcast_mean_ms": mh * KTS_TO_MS, "hindcast_sd_ms": sh * KTS_TO_MS,
        "histnat_mean_ms": mn * KTS_TO_MS, "histnat_sd_ms": sn * KTS_TO_MS,
        "delta_ms": d, "delta_se_ms": se,
    }


def shortest_distance_crossing(land, times, lat, lon, t_cross: dt.datetime) -> dt.datetime:
    """Crossing time if f = d1 / (d1 - d2) used the shortest (signed) distances to the coast, on the same segment."""
    i = times.index(max(x for x in times if x <= t_cross))
    d1, d2 = (coast_distance_km(land, lat[j], lon[j]) for j in (i, i + 1))
    if d1 > 0 > d2:
        return times[i] + d1 / (d1 - d2) * STEP
    raise ValueError(f"segment at {times[i]} does not go from ocean to land")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--write-authoritative-variant", action="store_true")
    args = ap.parse_args()

    with TABLE.open(newline="") as f:
        table = list(csv.DictReader(f))
    tracks = {s: read_track_csv(p) for s, p in (("hindcast", WRF_DEFAULT.hindcast_csv), ("histnat", WRF_DEFAULT.histnat_csv))}
    dups = {s: duplicate_track_members(p) for s, p in (("hindcast", WRF_DEFAULT.hindcast_csv), ("histnat", WRF_DEFAULT.histnat_csv))}

    land, mainland = florida_land(), florida_mainland()
    members, alt = [], {"mainland_coast": {}, "shortest_distance_fraction": {}}
    check = {"time_min": 0.0, "position_km": 0.0, "wind_ms": 0.0}
    worst = {"wind_kt": 0.0, "pos_deg": 0.0}
    for r in table:
        scen = SCENARIO[r["ensemble"]]
        m = r["member"]
        t = dt.datetime.strptime(r["landfall_date_time_utc"], "%Y-%m-%d %H:%M")
        times, data = tracks[scen]
        w, frac = interp_at(times, data[f"{m}_wind"], t)
        la, _ = interp_at(times, data[f"{m}_lat"], t)
        lo, _ = interp_at(times, data[f"{m}_lon"], t)
        dw = float(r["vmax_10m_kt"]) - w
        dp = max(abs(float(r["latitude"]) - la), abs(float(r["longitude"]) - lo))
        dup = int(m[1:]) in dups[scen]
        worst["wind_kt"] = max(worst["wind_kt"], abs(dw))
        if not dup:
            worst["pos_deg"] = max(worst["pos_deg"], dp)
        if abs(dw) > WIND_TOL_KT or (dp > POS_TOL_DEG and not dup):
            raise SystemExit(f"{scen} {m}: table does not reproduce from {_rel(WRF_DEFAULT.hindcast_csv if scen == 'hindcast' else WRF_DEFAULT.histnat_csv)} "
                             f"(wind diff {dw:+.3f} kt, position diff {dp:.4f} deg)")
        lat, lon = data[f"{m}_lat"], data[f"{m}_lon"]
        own = natural_earth_crossing(land, times, lat, lon)
        own_kt, own_la, own_lo = (interp_at(times, data[f"{m}_{k}"], own)[0] for k in ("wind", "lat", "lon"))
        diff = {"time_min": abs((own - t).total_seconds()) / 60,
                "position_km": float(haversine_km(own_la, own_lo, float(r["latitude"]), float(r["longitude"]))),
                "wind_ms": abs(own_kt - float(r["vmax_10m_kt"])) * KTS_TO_MS}
        if not dup and (diff["time_min"] > CROSS_TOL_MIN or diff["position_km"] > CROSS_TOL_KM or diff["wind_ms"] > CROSS_TOL_MS):
            raise SystemExit(f"{scen} {m}: the independent coastline crossing disagrees with the table: {diff}")
        check = {k: max(check[k], diff[k]) for k in check}
        for name, when in (("mainland_coast", natural_earth_crossing(mainland, times, lat, lon)),
                           ("shortest_distance_fraction", shortest_distance_crossing(land, times, lat, lon, own))):
            alt[name][(scen, m)] = ((when - own).total_seconds() / 60, interp_at(times, data[f"{m}_wind"], when)[0])
        members.append({
            "experiment": scen, "member": m, "crossing_time_utc": t.isoformat(sep=" "), "fraction": round(frac, 4),
            "lat": float(r["latitude"]), "lon": float(r["longitude"]), "vmax_kt": float(r["vmax_10m_kt"]),
            "reproduced_vmax_kt": round(w, 4), "recomputed_crossing_utc": own.replace(microsecond=0).isoformat(sep=" "),
            "recomputed_lat": round(own_la, 4), "recomputed_lon": round(own_lo, 4), "recomputed_vmax_kt": round(own_kt, 4),
            "vmax_00z_kt": interp_at(times, data[f"{m}_wind"], LANDFALL_TIME_UTC)[0], "duplicate_track": dup, "position_validated": not dup,
        })

    vh = np.array([x["vmax_kt"] for x in members if x["experiment"] == "hindcast"])
    vn = np.array([x["vmax_kt"] for x in members if x["experiment"] == "histnat"])
    vn_nodup = np.array([x["vmax_kt"] for x in members if x["experiment"] == "histnat" and not x["duplicate_track"]])
    headline = delta(vh, vn)
    nodup = delta(vh, vn_nodup)

    def both(values) -> dict[str, float]:
        return delta(*(np.array([v for (s, _), v in values.items() if s == scen]) for scen in ("hindcast", "histnat")))

    recomputed = both({(x["experiment"], x["member"]): x["recomputed_vmax_kt"] for x in members})
    at_00z = both({(x["experiment"], x["member"]): x["vmax_00z_kt"] for x in members})
    alternatives = {name: {**both({k: v[1] for k, v in d.items()}), "max_abs_time_shift_min": max(abs(v[0]) for v in d.values())}
                    for name, d in alt.items()}

    label_free = {}
    for scen, (times, data) in tracks.items():
        when = [dt.datetime.strptime(x["crossing_time_utc"], "%Y-%m-%d %H:%M:%S") for x in members if x["experiment"] == scen]
        winds = [data[f"{x['member']}_wind"] for x in members if x["experiment"] == scen]
        label_free[scen] = float(np.mean([interp_at(times, w, t)[0] for t in when for w in winds])) * KTS_TO_MS

    out = {
        "generator": "scripts/wrf_interpolated_landfall_variant.py",
        "estimand": "storm-relative landfall: each member's interpolated 10-m Vmax at its own coastline crossing (WRF team method)",
        "estimator": "unpaired difference of ensemble means (hindcast - hist-nat), SE propagated; m/s",
        "inputs": {
            "table": _rel(TABLE), "table_sha256": sha256_of(TABLE),
            "hindcast_csv": _rel(WRF_DEFAULT.hindcast_csv), "histnat_csv": _rel(WRF_DEFAULT.histnat_csv),
        },
        "validation": {"max_abs_wind_diff_kt": worst["wind_kt"], "max_abs_position_diff_deg": worst["pos_deg"],
                       "independent_crossing_max_abs_diff": check,
                       "independent_crossing": "first intersection of the 3-hourly track segments with Natural Earth 10 m land, "
                                               f"islands included, from {CROSSING_SEARCH_START:%HZ %-d %b}",
                       "wind_tol_kt": WIND_TOL_KT, "position_tol_deg": POS_TOL_DEG, "passed": True,
                       "position_not_validated": [f"{x['experiment']} {x['member']}" for x in members if not x["position_validated"]]},
        "duplicate_track_members": {k: sorted(f"E{m}" for m in v) for k, v in dups.items()},
        "headline_all_members": headline,
        "headline_per_c": {"delta": headline["delta_ms"] / LANDFALL_GMT, "se": headline["delta_se_ms"] / LANDFALL_GMT},
        "recomputed_all_members": recomputed,
        "fixed_00z_all_members": at_00z,
        "label_free_delta_ms": label_free["hindcast"] - label_free["histnat"],
        "alternatives": alternatives,
        "sensitivity_drop_duplicate_track_members": nodup,
        "members": members,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    with SI_TABLE_CSV.open("w", newline="", encoding="utf-8") as f:
        wtr = csv.writer(f)
        wtr.writerow(["Ensemble", "Member", "Landfall (UTC)", "Latitude (°N)", "Longitude (°W)", "Vmax at crossing (m/s)",
                      "Vmax at crossing, recomputed (m/s)", "Vmax at 00 UTC 10 Oct. (m/s)"])
        columns = (headline, recomputed, at_00z)
        for scen, name in (("hindcast", "Historical"), ("histnat", "Hist-nat")):
            rows = [x for x in members if x["experiment"] == scen]
            when = [dt.datetime.strptime(x["crossing_time_utc"], "%Y-%m-%d %H:%M:%S") for x in rows]
            for x, t in zip(rows, when):
                wtr.writerow([name, x["member"], f"{t:%-d %b. %H:%M}", f"{x['lat']:.2f}", f"{-x['lon']:.2f}",
                              *(f"{x[k] * KTS_TO_MS:.2f}" for k in ("vmax_kt", "recomputed_vmax_kt", "vmax_00z_kt"))])
            mean_time = LANDFALL_TIME_UTC + sum((t - LANDFALL_TIME_UTC for t in when), dt.timedelta()) / len(when) + dt.timedelta(seconds=30)  # rounds to the minute
            wtr.writerow([name, "Mean ± s.d.", f"{mean_time:%-d %b. %H:%M}", "", "",
                          *(f"{c[f'{scen}_mean_ms']:.2f} ± {c[f'{scen}_sd_ms']:.2f}" for c in columns)])
        wtr.writerow(["Difference", "± SE", "", "", "", *(f"{c['delta_ms']:.2f} ± {c['delta_se_ms']:.2f}" for c in columns)])
    print(f"Independent coastline crossing agrees: max |dt| {check['time_min']:.2f} min, |dx| {check['position_km'] * 1000:.0f} m, "
          f"|dV| {check['wind_ms']:.4f} m/s -> {_rel(SI_TABLE_CSV)}")
    print(f"  member labels shuffled (expectation): {out['label_free_delta_ms']:.2f} m/s")
    for name, a in alternatives.items():
        print(f"  {name}: {a['delta_ms']:.2f} ± {a['delta_se_ms']:.2f} m/s (max time shift {a['max_abs_time_shift_min']:.0f} min)")
    print(f"Validation passed (max |dwind| {worst['wind_kt']:.3f} kt, max |dpos| {worst['pos_deg']:.4f} deg)")
    print(f"Interpolated landfall delta: {headline['delta_ms']:.2f} ± {headline['delta_se_ms']:.2f} m/s "
          f"(drop dup-track members: {nodup['delta_ms']:.2f} ± {nodup['delta_se_ms']:.2f}) -> {_rel(OUT_JSON)}")

    if args.write_authoritative_variant:
        with AUTH_CSV.open(newline="") as f:
            rdr = csv.DictReader(f)
            fields = list(rdr.fieldnames or [])
            rows = list(rdr)
        hit = [r for r in rows if r["method"] == "WRF"]
        if len(hit) != 1:
            raise SystemExit(f"expected one WRF row in {AUTH_CSV}, found {len(hit)}")
        r = hit[0]
        r["landfall_mean_ms"] = repr(headline["delta_ms"])
        r["landfall_sigma_ms"] = repr(headline["delta_se_ms"])
        r["notes"] = ("SENSITIVITY VARIANT (not authoritative): WRF landfall replaced by the storm-relative interpolated "
                      f"coastline-crossing Vmax (WRF team table, {_rel(TABLE)}); unpaired difference of means, SE propagated. "
                      f"Original: {r['notes']}")
        VARIANT_CSV.parent.mkdir(parents=True, exist_ok=True)
        with VARIANT_CSV.open("w", newline="") as f:
            wtr = csv.DictWriter(f, fieldnames=fields)
            wtr.writeheader()
            wtr.writerows(rows)
        print(f"Wrote {_rel(VARIANT_CSV)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
