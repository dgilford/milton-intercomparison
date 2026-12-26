#!/usr/bin/env python3
"""
Normalize the delivered spectral-nudged WRF ensemble CSVs into the repo's WRF track-CSV schema.

Inputs (kept verbatim as delivered by the WRF team, 2026-09):
  data/inputs/wrf/wrf_member_intensity_historical.csv
  data/inputs/wrf/wrf_member_intensity_histnat.csv

  Delivered schema: ``time, E1 vmax, E1 slp, ..., E10 vmax, E10 slp, vmax mean, slp mean`` plus trailing
  empty columns and ~300 trailing empty rows. Winds are in knots, SLP in hPa, 3-hourly from
  2024-10-06 18:00 to 2024-10-10 18:00 UTC.

Track inputs (the revised tracks, the positions of record):
  data/inputs/wrf/wrf_member_tracks.xlsx, sheets ``Hindcast`` and ``Histnat``

  Schema: ``time, E1_lat, E1_lon, ..., E10_lat, E10_lon, ensemble_mean_lat, ensemble_mean_lon``; ``time`` is an
  Excel serial date. Rows are aligned onto the intensity timesteps **by timestamp**; any mismatch aborts. The
  delivered ensemble-mean columns are ignored and the mean is recomputed from the members.
  Members whose positions are identical at every step (one member's positions copied into another's) are flagged in
  the manifest under ``track_file.duplicate_member_tracks`` and written through unchanged; this workbook has none.

Outputs (the authoritative WRF inputs; see scripts/wrf_inputs.py):
  data/intermediate/wrf/hindcast_Milton_nudged.csv
  data/intermediate/wrf/histnat_Milton_nudged.csv
  data/intermediate/wrf/normalization_manifest.json

  Output schema is the repo's WRF track-CSV schema, which every WRF reader parses:
  ``datetime, E1_wind..E10_wind, ensemble_mean_wind, E1_mslp..E10_mslp, ensemble_mean_mslp`` and, if the
  delivery carries positions (embedded ``E{m} lat``/``E{m} lon`` columns or the track workbook above),
  ``E{m}_lat, E{m}_lon,
  ensemble_mean_lat, ensemble_mean_lon``. Position columns are omitted entirely when absent so readers can
  detect "no positions" from the header.

Usage:
  python scripts/normalize_wrf_spectral_nudging.py
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import re
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.wrf_inputs import WRF_DEFAULT, find_duplicate_tracks, sha256_of  # noqa: E402
from scripts.xlsx_utils import read_xlsx_sheet  # noqa: E402

SOURCES = {
    "hindcast": REPO_ROOT / "data/inputs/wrf/wrf_member_intensity_historical.csv",
    "histnat": REPO_ROOT / "data/inputs/wrf/wrf_member_intensity_histnat.csv",
}
OUTPUTS = {
    "hindcast": WRF_DEFAULT.hindcast_csv,
    "histnat": WRF_DEFAULT.histnat_csv,
}
# Revised nudged tracks, sheets Hindcast and Histnat.
TRACK_WORKBOOK = REPO_ROOT / "data/inputs/wrf/wrf_member_tracks.xlsx"
TRACK_SOURCES = {"hindcast": (TRACK_WORKBOOK, "Hindcast"), "histnat": (TRACK_WORKBOOK, "Histnat")}
EXCEL_EPOCH = dt.datetime(1899, 12, 30)
MANIFEST = REPO_ROOT / "data/intermediate/wrf/normalization_manifest.json"

MEMBERS = list(range(1, 11))
DATETIME_FMT = "%m/%d/%Y %H:%M"
# Sanity bounds for a knots-valued Milton peak (IBTrACS LMI = 150 kt). Catches an m/s delivery.
PEAK_KT_BOUNDS = (100.0, 200.0)

_MEMBER_COL = re.compile(r"^E(?P<m>\d+)\s*(?P<var>vmax|slp|lat|lon)$", re.IGNORECASE)


def _parse_time(s: str) -> dt.datetime:
    return dt.datetime.strptime(s.strip(), DATETIME_FMT)


def read_delivered(path: Path) -> tuple[list[dt.datetime], dict[str, dict[int, list[float]]], dict[str, list[float]]]:
    """Return (times, per_member[var][m] -> values, ensemble_mean[var] -> values)."""
    with path.open(newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        rows = [r for r in reader]

    col_index: dict[tuple[str, int], int] = {}
    mean_index: dict[str, int] = {}
    time_idx = None
    for i, h in enumerate(header):
        hs = h.strip()
        if not hs:
            continue
        if hs.lower() == "time":
            time_idx = i
            continue
        m = _MEMBER_COL.match(hs)
        if m:
            col_index[(m.group("var").lower(), int(m.group("m")))] = i
            continue
        mm = re.match(r"^(vmax|slp|lat|lon)\s+mean$", hs, re.IGNORECASE)
        if mm:
            mean_index[mm.group(1).lower()] = i
            continue
        raise ValueError(f"Unrecognized column {h!r} in {path}")
    if time_idx is None:
        raise ValueError(f"No 'time' column in {path}")

    variables = sorted({v for v, _ in col_index})
    for v in variables:
        missing = [m for m in MEMBERS if (v, m) not in col_index]
        if missing:
            raise ValueError(f"{path}: variable {v!r} missing members {missing}")

    times: list[dt.datetime] = []
    per_member: dict[str, dict[int, list[float]]] = {v: {m: [] for m in MEMBERS} for v in variables}
    ens_mean: dict[str, list[float]] = {v: [] for v in mean_index}
    for r in rows:
        if time_idx >= len(r) or not r[time_idx].strip():
            continue  # trailing empty rows
        times.append(_parse_time(r[time_idx]))
        for v in variables:
            for m in MEMBERS:
                cell = r[col_index[(v, m)]].strip()
                per_member[v][m].append(float(cell) if cell else float("nan"))
        for v, i in mean_index.items():
            cell = r[i].strip() if i < len(r) else ""
            ens_mean[v].append(float(cell) if cell else float("nan"))

    if len(times) != len(set(times)):
        raise ValueError(f"{path}: duplicate timestamps")
    if any(b <= a for a, b in zip(times, times[1:])):
        raise ValueError(f"{path}: timestamps not strictly increasing")
    return times, per_member, ens_mean


def read_track_sheet(path: Path, sheet: str, times: list[dt.datetime]) -> dict[str, dict[int, list[float]]]:
    """
    Read per-member positions from a ``time, E{m}_lat, E{m}_lon, ...`` sheet and align them to ``times``.

    ``time`` is an Excel serial date, rounded to the minute. The sheet's timestamps must equal the intensity
    timesteps exactly (same set, same order), so a shifted or truncated sheet aborts rather than misaligning.
    """
    rows = [r for r in read_xlsx_sheet(path, sheet) if any((c or "").strip() for c in r)]
    header = [h.strip() for h in rows[0]]
    col = {h: i for i, h in enumerate(header)}
    if "time" not in col:
        raise ValueError(f"{path}[{sheet}]: no time column")
    sheet_times = [EXCEL_EPOCH + dt.timedelta(minutes=round(float(r[col["time"]]) * 1440)) for r in rows[1:]]
    if sheet_times != list(times):
        extra = sorted(set(sheet_times) ^ set(times))
        raise ValueError(f"{path}[{sheet}]: timestamps do not match the intensity file "
                         f"({len(sheet_times)} vs {len(times)} rows; symmetric difference {extra[:4]})")
    out: dict[str, dict[int, list[float]]] = {"lat": {}, "lon": {}}
    for m in MEMBERS:
        for v in ("lat", "lon"):
            i = col.get(f"E{m}_{v}")
            if i is None:
                raise ValueError(f"{path}[{sheet}]: missing column E{m}_{v}")
            vals = [float(r[i]) if i < len(r) and (r[i] or "").strip() else float("nan") for r in rows[1:]]
            if not np.all(np.isfinite(vals)):
                raise ValueError(f"{path}[{sheet}]: non-finite E{m}_{v}")
            out[v][m] = vals
    lat = np.asarray([out["lat"][m] for m in MEMBERS]); lon = np.asarray([out["lon"][m] for m in MEMBERS])
    if not (lat.min() > 15 and lat.max() < 40 and lon.min() > -100 and lon.max() < -70):
        raise ValueError(f"{path}[{sheet}]: positions outside the Gulf/western Atlantic sanity box")
    return out


def _fmt(x: float) -> str:
    return "" if not np.isfinite(x) else repr(float(x))


def write_normalized(
    out_path: Path,
    times: list[dt.datetime],
    per_member: dict[str, dict[int, list[float]]],
    ens_mean: dict[str, list[float]],
) -> list[str]:
    # Output variable naming follows the repo's WRF track-CSV schema.
    var_out = {"vmax": "wind", "slp": "mslp", "lat": "lat", "lon": "lon"}
    order = [v for v in ("vmax", "slp", "lat", "lon") if v in per_member]

    fieldnames = ["datetime"]
    for v in order:
        fieldnames += [f"E{m}_{var_out[v]}" for m in MEMBERS] + [f"ensemble_mean_{var_out[v]}"]

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(fieldnames)
        for i, t in enumerate(times):
            row = [t.strftime(DATETIME_FMT)]
            for v in order:
                vals = [per_member[v][m][i] for m in MEMBERS]
                row += [_fmt(x) for x in vals]
                if v in ens_mean and np.isfinite(ens_mean[v][i]):
                    row.append(_fmt(ens_mean[v][i]))  # delivered ensemble mean, verbatim
                else:
                    row.append(_fmt(float(np.nanmean(vals))))
            w.writerow(row)
    return fieldnames


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.parse_args()

    manifest: dict[str, object] = {
        "generator": "scripts/normalize_wrf_spectral_nudging.py",
        "units": {"wind": "kt", "mslp": "hPa", "lat": "deg_north", "lon": "deg_east"},
        "files": {},
    }
    for scenario, src in SOURCES.items():
        if not src.exists():
            raise FileNotFoundError(src)
        times, per_member, ens_mean = read_delivered(src)

        track_src, track_sheet = TRACK_SOURCES[scenario]
        track_info: dict[str, object] = {"source": None}
        if track_src.exists():
            if "lat" in per_member or "lon" in per_member:
                raise ValueError(f"{src} already carries positions; remove TRACK_SOURCES[{scenario!r}] or the columns")
            tracks = read_track_sheet(track_src, track_sheet, times)
            per_member["lat"] = tracks["lat"]
            per_member["lon"] = tracks["lon"]
            dups = find_duplicate_tracks(tracks["lat"], tracks["lon"])
            track_info = {
                "source": str(track_src.relative_to(REPO_ROOT)),
                "sheet": track_sheet,
                "source_sha256": sha256_of(track_src),
                "alignment": "by timestamp (Excel serial time column) onto the intensity timesteps; exact match required",
                # Flagged, not fixed: the delivered positions are written through verbatim. Position-based
                # diagnostics drop the higher-numbered member via scripts.wrf_inputs.duplicate_track_members().
                "duplicate_member_tracks": [[f"E{a}", f"E{b}"] for a, b in dups],
            }
            for a, b in dups:
                print(f"WARNING {scenario}: E{a} and E{b} have identical positions at every step ({track_src.name}[{track_sheet}]); "
                      f"flagged in the manifest, positions left as delivered")

        peaks = np.asarray([np.nanmax(per_member["vmax"][m]) for m in MEMBERS], dtype=float)
        if not (PEAK_KT_BOUNDS[0] <= float(np.nanmin(peaks)) and float(np.nanmax(peaks)) <= PEAK_KT_BOUNDS[1]):
            raise ValueError(f"{src}: per-member peak Vmax {peaks} outside knots sanity bounds {PEAK_KT_BOUNDS}")

        mean_check = {}
        for v in ens_mean:
            delivered = np.asarray(ens_mean[v], dtype=float)
            recomputed = np.asarray([np.nanmean([per_member[v][m][i] for m in MEMBERS]) for i in range(len(times))])
            mean_check[v] = {"max_abs_diff_delivered_minus_recomputed": float(np.nanmax(np.abs(delivered - recomputed)))}

        out = OUTPUTS[scenario]
        fieldnames = write_normalized(out, times, per_member, ens_mean)
        manifest["files"][scenario] = {
            "source": str(src.relative_to(REPO_ROOT)),
            "source_sha256": sha256_of(src),
            "output": str(out.relative_to(REPO_ROOT)),
            "output_sha256": sha256_of(out),
            "n_times": len(times),
            "time_start_utc": times[0].isoformat(sep=" "),
            "time_end_utc": times[-1].isoformat(sep=" "),
            "members": MEMBERS,
            "variables": sorted(per_member),
            "positions_present": "lat" in per_member and "lon" in per_member,
            "track_file": track_info,
            "columns": fieldnames,
            "per_member_peak_vmax_kt": {f"E{m}": float(p) for m, p in zip(MEMBERS, peaks)},
            "ensemble_mean_column_check": mean_check,
        }
        print(f"{scenario}: {len(times)} times, variables={sorted(per_member)}, positions={'lat' in per_member} -> {out.relative_to(REPO_ROOT)}")

    MANIFEST.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(f"Wrote {MANIFEST.relative_to(REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
