"""Collect every method's result into one table: ΔVmax (m/s, ±1σ) at LMI and landfall, with the warming it refers to.

``build_records()`` reads each method's own output, calculates the WRF estimate from the member winds (unpaired difference
of ensemble means), and stops if any input or value is missing. ``write_authoritative_files()`` writes the table that every
later step reads, data/outputs/synthesis/authoritative_records.{csv,json}. Run it with build_authoritative_intercomparison.py.
"""
from __future__ import annotations

import csv
import datetime as dt
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.constants import KTS_TO_MS, LANDFALL_TIME_UTC
from scripts.method_metadata import CLIMAMETER_CATALOG_VARIANTS, CSI_TCS_METHOD, PRIMARY_METHODS
from scripts.csi_tcs_outputs import load_milton_headline_from_outputs
from scripts.io_utils import read_csv_rows, read_json, sha256_file, write_json
from scripts.stats_utils import mean_sd_se
from scripts.wrf_inputs import LANDFALL_RULES, WRF_DEFAULT, WRF_INPUT_SETS, landfall_sample_times


@dataclass(frozen=True)
class IntercomparisonRecord:
    method: str
    gmt_change_c: float | None
    lmi_mean_ms: float | None
    lmi_sigma_ms: float | None
    landfall_mean_ms: float | None
    landfall_sigma_ms: float | None
    source: str
    source_sha256: str | None
    notes: str | None = None


def _rel(path: Path) -> str:
    """Repo-relative path for the records."""
    try:
        return str(Path(path).resolve().relative_to(REPO_ROOT))
    except ValueError:
        return str(path)


def _read_wrf_csv(path: Path) -> tuple[list[dt.datetime], dict[int, np.ndarray]]:
    """
    Minimal reader for the normalized WRF ensemble CSVs (schema `datetime, E{m}_wind, ...`).

    Default inputs are the spectral-nudged ensembles registered in `scripts/wrf_inputs.py`
    (`WRF_DEFAULT`).

    Returns: (times, wind_kt_by_member) where member ids are 1..10. Raises if any member is missing a wind: the
    ensemble means would otherwise be taken over fewer members without notice.
    """
    def _norm_header(h: str) -> str:
        return h.strip().rstrip("_")

    def _parse_datetime(s: str) -> dt.datetime:
        return dt.datetime.strptime(s.strip(), "%m/%d/%Y %H:%M")

    with path.open(newline="") as f:
        reader = csv.DictReader(f)
        raw_headers = reader.fieldnames or []
        header_map = {raw: _norm_header(raw) for raw in raw_headers}
        member_ids = list(range(1, 11))

        times: list[dt.datetime] = []
        wind: dict[int, list[float]] = {m: [] for m in member_ids}

        def get(row: dict[str, str], key: str) -> str | None:
            for raw, norm in header_map.items():
                if norm == key:
                    return row.get(raw)
            return None

        for row in reader:
            t_raw = (get(row, "datetime") or "").strip()
            if not t_raw:
                continue
            times.append(_parse_datetime(t_raw))
            for m in member_ids:
                v = get(row, f"E{m}_wind") or get(row, f"E{m}_wind_kt")
                wind[m].append(float(v) if v not in (None, "") else float("nan"))

    wind_arr = {m: np.asarray(vals, dtype=float) for m, vals in wind.items()}
    incomplete = [f"E{m}" for m, v in wind_arr.items() if v.size == 0 or not np.isfinite(v).all()]
    if incomplete:
        raise ValueError(f"{path}: missing winds for {', '.join(incomplete)}; all 10 members are needed at every time")
    return times, wind_arr


def _wrf_notes_prefix_for(hindcast_csv: Path) -> str:
    """Notes prefix for the WRF row, derived from which registered input set the CSV belongs to."""
    target = Path(hindcast_csv).resolve()
    if target == WRF_DEFAULT.hindcast_csv.resolve():
        return "Spectral-nudged WRF ensembles (2026-09 delivery). "
    return f"WRF ensembles from {Path(hindcast_csv).name} (unregistered input set). "


def _require_inputs(paths: dict[Path, str]) -> None:
    """Raise if an input is missing. ``paths`` maps each file to the script that writes it."""
    missing = [f"{p} (from {made_by})" for p, made_by in paths.items() if not Path(p).exists()]
    if missing:
        raise FileNotFoundError("The method table needs every method's result. Missing: " + "; ".join(missing))


EXPECTED_METHODS = (*PRIMARY_METHODS, *CLIMAMETER_CATALOG_VARIANTS, "SLP-based analog (absolute)")


def _check_complete(records: list[IntercomparisonRecord]) -> None:
    """Raise if a method is missing or duplicated, or a record lacks a number or a ΔGMT, so that a gap cannot reach
    the synthesis as a blank."""
    names = [r.method for r in records]
    missing = [m for m in EXPECTED_METHODS if m not in names]
    extra = sorted({m for m in names if names.count(m) > 1 or m not in EXPECTED_METHODS})
    if missing or extra:
        raise ValueError(f"Method table must hold one row per method in {list(EXPECTED_METHODS)}; "
                         f"missing {missing}, duplicated or unexpected {extra}")
    fields = ("gmt_change_c", "lmi_mean_ms", "lmi_sigma_ms", "landfall_mean_ms", "landfall_sigma_ms")
    gaps = [f"{r.method}: {name}" for r in records for name in fields
            if getattr(r, name) is None or not math.isfinite(getattr(r, name))]
    if gaps:
        raise ValueError("Incomplete method table: " + "; ".join(gaps))


def _delta_gmt_by_method(scaling_path: Path) -> dict[str, float | None]:
    """ΔGMT_m (°C) of each method listed in scaling_assumptions.json."""
    scaling = read_json(scaling_path)
    sections = (scaling.get("delta_gmt_by_method") or {}) if isinstance(scaling, dict) else {}
    return {method: None if (sec or {}).get("delta_gmt") is None else float(sec["delta_gmt"]) for method, sec in sections.items()}


def _csi_record(export_csv: Path, delta_gmt: dict[str, float | None]) -> IntercomparisonRecord:
    """CSI: TCs: the center and σ of its headline bundle, from its export table."""
    csi = load_milton_headline_from_outputs(export_csv=export_csv, method_key=CSI_TCS_METHOD)
    return IntercomparisonRecord(
        method=csi.method_key,
        gmt_change_c=delta_gmt.get(csi.method_key),
        lmi_mean_ms=csi.lmi_center_ms,
        lmi_sigma_ms=csi.lmi_sigma_ms,
        landfall_mean_ms=csi.landfall_center_ms,
        landfall_sigma_ms=csi.landfall_sigma_ms,
        source=_rel(export_csv),
        source_sha256=sha256_file(export_csv),
        notes=f"CSI: TCs Primary/headline bundle={csi.bundle}; center={csi.lmi_center_type}",
    )


IRIS_SUMMARY_BY_MODE = {
    "return_period": "return_period_summaries",   # IRIS's own estimand (default)
    "anchor_box": "anchor_box_summaries",         # our extra lat/lon conditioning: sensitivity only
    "realized_points": "csv_summaries",
}


def _iris_record(summary_json: Path, mode: str, delta_gmt: dict[str, float | None]) -> IntercomparisonRecord:
    """IRIS: ΔVmax (factual minus counterfactual) and its σ under one of the summaries of iris_summary.py."""
    if mode not in IRIS_SUMMARY_BY_MODE:
        raise ValueError(f"Unknown iris_mode: {mode!r}")
    src = read_json(summary_json).get(IRIS_SUMMARY_BY_MODE[mode]) or {}

    def delta(event: str, key: str) -> float | None:
        v = ((src.get(event) or {}).get("delta_factual_minus_counterfactual") or {}).get(key)
        return None if v is None else float(v)

    return IntercomparisonRecord(
        method="IRIS",
        gmt_change_c=delta_gmt.get("IRIS"),
        lmi_mean_ms=delta("vmax_lmi", "mean"),
        lmi_sigma_ms=delta("vmax_lmi", "se"),
        landfall_mean_ms=delta("vmax_landfall", "mean"),
        landfall_sigma_ms=delta("vmax_landfall", "se"),
        source=_rel(summary_json),
        source_sha256=sha256_file(summary_json),
        notes=(f"IRIS mode={mode}; " + ("same-return-period ΔVmax; sigma = PI-trend 1σ as delivered (see return_period_summaries.*.sigma_components_ms)"
                                        if mode == "return_period" else "sigma is propagated SE from summary JSON")),
    )


def _catalog_records(summary_csv: Path, records_json: Path) -> list[IntercomparisonRecord]:
    """The four track catalogs (IBTrACS, CHAZ, MIT-Open, SEAS5-20C): absolute ΔVmax with each catalog's own ΔGMT.

    Landfall and ΔGMT come from the summary table, LMI from the records file (both written by track_based_variants.py).
    """
    lmi_by_method = {r["method"].strip(): (r["lmi_mean_ms"], r["lmi_sigma_ms"]) for r in read_json(records_json)}

    def number(row: dict[str, str], key: str) -> float | None:
        return float(row[key]) if row.get(key) not in (None, "") else None

    out = []
    for r in read_csv_rows(summary_csv):
        method = (r.get("method") or "").strip()
        if not method:
            continue
        lmi_mean, lmi_sigma = lmi_by_method.get(method, (None, None))
        out.append(
            IntercomparisonRecord(
                method=method,
                gmt_change_c=number(r, "gmt_change_c"),
                lmi_mean_ms=float(lmi_mean) if lmi_mean is not None else None,
                lmi_sigma_ms=float(lmi_sigma) if lmi_sigma is not None else None,
                landfall_mean_ms=number(r, "delta_wind_ms"),
                landfall_sigma_ms=number(r, "sigma_ms"),
                source=_rel(summary_csv),
                source_sha256=sha256_file(summary_csv),
                notes="ClimaMeter catalog variant; landfall from variant_summary.csv and LMI from variant_records.json (default synoptic LMI_ref_6h). Sigma derived from ~68% CI width in scripts/track_based_variants.py",
            )
        )
    return out


def _analog_records(components_csv: Path, slp_delta_gmt: float | None, scaling_path: Path) -> list[IntercomparisonRecord]:
    """The two analog methods, and the SLP-based analog once more as an absolute change.

    Both are stored per °C with ``gmt_change_c = 1``, so later steps read them as already normalized. The absolute row
    multiplies the SLP-based values by that method's ΔGMT, for comparisons of absolute changes.
    """
    by_method = {(r.get("method") or "").strip(): r for r in read_csv_rows(components_csv) if (r.get("method") or "").strip()}
    columns = {"lmi_mean_ms": "lmi_mean_ms_per_c", "lmi_sigma_ms": "lmi_sigma_ms_per_c",
               "landfall_mean_ms": "landfall_mean_ms_per_c", "landfall_sigma_ms": "landfall_sigma_ms_per_c"}

    def per_c(method: str, scale: float = 1.0) -> dict[str, float | None]:
        values = {field: (by_method[method].get(column) or "").strip() for field, column in columns.items()}
        return {field: None if v == "" else float(v) * scale for field, v in values.items()}

    source = {"source": _rel(components_csv), "source_sha256": sha256_file(components_csv)}
    out = []
    for method in ["SLP-based analog", "Track-based analog"]:
        if not by_method.get(method):
            raise ValueError(f"{_rel(components_csv)} has no {method!r} row; rerun scripts/analog_records.py")
        out.append(IntercomparisonRecord(method=method, gmt_change_c=1.0, **per_c(method), **source,
                                         notes="Stored as per-°C values (gmt_change_c=1)."))
    if not slp_delta_gmt:
        raise ValueError(f"{_rel(scaling_path)} has no ΔGMT for 'SLP-based analog'")
    out.append(IntercomparisonRecord(
        method="SLP-based analog (absolute)", gmt_change_c=float(slp_delta_gmt),
        **per_c("SLP-based analog", scale=float(slp_delta_gmt)), **source,
        notes=f"Absolute ΔVmax reconstructed as (per-°C * ΔGMT) using ΔGMT={slp_delta_gmt}."))
    return out


def _wrf_record(
    *,
    hindcast_csv: Path,
    histnat_csv: Path,
    label: str,
    notes_prefix: str,
    delta_gmt: float | None,
    landfall_time_utc: dt.datetime,
    landfall_rule: str,
) -> IntercomparisonRecord:
    """WRF: hindcast minus hist-nat, as the unpaired difference of ensemble means with the two SEs added in quadrature.

    LMI: each member's maximum wind over the run. Landfall: every member at ``landfall_time_utc`` (rule
    ``"fixed_00z"``), or each member at its last 6-hourly step at or before its own coastline crossing (rule
    ``"prior_6h_own_crossing"``, a sensitivity).
    """
    hind_times, hind_wind = _read_wrf_csv(hindcast_csv)
    nat_times, nat_wind = _read_wrf_csv(histnat_csv)
    members = sorted(set(hind_wind) & set(nat_wind))
    if not members:
        raise RuntimeError("No overlapping WRF members found in hindcast/histnat CSVs.")

    hind_lmi_mu, _, hind_lmi_se = mean_sd_se(np.asarray([np.nanmax(hind_wind[m]) for m in members], dtype=float))
    nat_lmi_mu, _, nat_lmi_se = mean_sd_se(np.asarray([np.nanmax(nat_wind[m]) for m in members], dtype=float))

    # Per-member landfall times are needed only for the sensitivity rule, and exist only for a registered input set.
    wrf_set = next((s for s in WRF_INPUT_SETS.values() if s.hindcast_csv.resolve() == Path(hindcast_csv).resolve()), None)
    own_times = {"hindcast": None, "histnat": None}
    if landfall_rule == "prior_6h_own_crossing" and wrf_set is not None:
        own_times = {k: landfall_sample_times(wrf_set, k, landfall_rule) for k in own_times}

    def landfall_winds(times, wind, scenario):
        winds = []
        for m in members:
            t = landfall_time_utc if own_times[scenario] is None else own_times[scenario][m]
            if t not in times:
                raise RuntimeError(f"WRF {scenario} E{m} landfall sample {t} is not an output time")
            winds.append(wind[m][times.index(t)])
        return np.asarray(winds, dtype=float)

    hind_lf_mu, _, hind_lf_se = mean_sd_se(landfall_winds(hind_times, hind_wind, "hindcast"))
    nat_lf_mu, _, nat_lf_se = mean_sd_se(landfall_winds(nat_times, nat_wind, "histnat"))
    if own_times["hindcast"] is None:
        lf_note = f"landfall time={landfall_time_utc.isoformat(' ')}Z for every member."
    else:
        moved = [f"{k} E{m} {t:%HZ %d %b}" for k in ("hindcast", "histnat") for m, t in sorted(own_times[k].items())
                 if t != landfall_time_utc]
        lf_note = ("landfall = each member's last 6-hourly step at or before its own coastline crossing "
                   f"({_rel(wrf_set.crossing_table)}); members not at "
                   f"{landfall_time_utc:%HZ %d %b}: {', '.join(moved) or 'none'}.")

    return IntercomparisonRecord(
        method=label,
        gmt_change_c=delta_gmt,
        lmi_mean_ms=(hind_lmi_mu - nat_lmi_mu) * KTS_TO_MS,
        lmi_sigma_ms=math.sqrt(hind_lmi_se**2 + nat_lmi_se**2) * KTS_TO_MS,
        landfall_mean_ms=(hind_lf_mu - nat_lf_mu) * KTS_TO_MS,
        landfall_sigma_ms=math.sqrt(hind_lf_se**2 + nat_lf_se**2) * KTS_TO_MS,
        source=f"{_rel(hindcast_csv)}; {_rel(histnat_csv)}",
        source_sha256=f"{sha256_file(hindcast_csv)}; {sha256_file(histnat_csv)}",
        notes=f"{notes_prefix}Unpaired difference-of-means; sigma is SE propagated; {lf_note}",
    )


def build_records(
    *,
    scaling_path: Path = REPO_ROOT / "data/inputs/synthesis/scaling_assumptions.json",
    csi_export_csv: Path = REPO_ROOT / "data/outputs/csi_tcs/milton_intercomparison_export.csv",
    iris_summary_json: Path = REPO_ROOT / "data/outputs/iris/milton_iris_inputs_summary.json",
    analog_components_csv: Path = REPO_ROOT / "data/intermediate/synthesis/analog_components_per_c.csv",
    catalog_summary_csv: Path = REPO_ROOT / "data/intermediate/track_based/variant_summary.csv",
    catalog_records_json: Path = REPO_ROOT / "data/intermediate/track_based/variant_records.json",
    wrf_hindcast_csv: Path = WRF_DEFAULT.hindcast_csv,
    wrf_histnat_csv: Path = WRF_DEFAULT.histnat_csv,
    wrf_label: str = WRF_DEFAULT.label,
    wrf_notes_prefix: str | None = None,
    iris_mode: str = "return_period",
    wrf_prelandfall_time_utc: dt.datetime = LANDFALL_TIME_UTC,
    wrf_landfall_rule: str = "fixed_00z",
) -> list[IntercomparisonRecord]:
    """One record per method (m/s, ±1σ), read from the per-method results. Raises if an input or a value is missing.

    The rows are written in the order built here: CSI: TCs, IRIS, the four track catalogs, the two analog methods, the
    SLP-based analog as an absolute change, WRF.

    ``wrf_landfall_rule``: ``"fixed_00z"`` (default) samples every WRF member at
    ``wrf_prelandfall_time_utc``, the cross-method 00Z 10 Oct step. ``"prior_6h_own_crossing"`` (a sensitivity)
    samples each member at its last 6-hourly output at or before its own
    coastline crossing (``scripts.wrf_inputs.landfall_sample_times``).
    """
    if wrf_landfall_rule not in LANDFALL_RULES:
        raise ValueError(f"unknown wrf_landfall_rule {wrf_landfall_rule!r}")
    if wrf_notes_prefix is None:
        wrf_notes_prefix = _wrf_notes_prefix_for(Path(wrf_hindcast_csv))
    delta_gmt = _delta_gmt_by_method(scaling_path)
    _require_inputs({
        csi_export_csv: "scripts/csi_tcs/export_milton_intercomparison_csv.py",
        iris_summary_json: "scripts/iris_summary.py",
        catalog_records_json: "scripts/track_based_variants.py",
        catalog_summary_csv: "scripts/track_based_variants.py",
        analog_components_csv: "scripts/analog_records.py",
        wrf_hindcast_csv: "scripts/normalize_wrf_spectral_nudging.py",
        wrf_histnat_csv: "scripts/normalize_wrf_spectral_nudging.py",
    })
    records = [
        _csi_record(csi_export_csv, delta_gmt),
        _iris_record(iris_summary_json, iris_mode, delta_gmt),
        *_catalog_records(catalog_summary_csv, catalog_records_json),
        *_analog_records(analog_components_csv, delta_gmt.get("SLP-based analog"), scaling_path),
        _wrf_record(
            hindcast_csv=wrf_hindcast_csv,
            histnat_csv=wrf_histnat_csv,
            label=wrf_label,
            notes_prefix=wrf_notes_prefix,
            delta_gmt=delta_gmt.get("WRF"),
            landfall_time_utc=wrf_prelandfall_time_utc,
            landfall_rule=wrf_landfall_rule,
        ),
    ]
    _check_complete(records)
    return records


def write_authoritative_files(
    *,
    out_json: Path = REPO_ROOT / "data/outputs/synthesis/authoritative_records.json",
    out_csv: Path = REPO_ROOT / "data/outputs/synthesis/authoritative_records.csv",
    **kwargs: Any,
) -> tuple[Path, Path]:
    """Build the records and write them as JSON and CSV."""
    records = build_records(**kwargs)

    payload = {
        "records": [
            {
                "method": r.method,
                "gmt_change_c": r.gmt_change_c,
                "lmi_mean_ms": r.lmi_mean_ms,
                "lmi_sigma_ms": r.lmi_sigma_ms,
                "landfall_mean_ms": r.landfall_mean_ms,
                "landfall_sigma_ms": r.landfall_sigma_ms,
                "source": r.source,
                "source_sha256": r.source_sha256,
                "notes": r.notes,
            }
            for r in records
        ],
    }

    write_json(out_json, payload)

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "method",
                "gmt_change_c",
                "lmi_mean_ms",
                "lmi_sigma_ms",
                "landfall_mean_ms",
                "landfall_sigma_ms",
                "source",
                "source_sha256",
                "notes",
            ],
            lineterminator="\n",
        )
        w.writeheader()
        for r in payload["records"]:
            w.writerow(r)

    return out_json, out_csv
