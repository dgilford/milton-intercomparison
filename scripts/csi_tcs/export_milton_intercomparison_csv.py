#!/usr/bin/env python3
"""Export the CSI: TCs results to one CSV, with the inputs and file hashes behind each row.

Reads the Monte Carlo outputs of the primary run (LMI at 18Z, from 6-hourly data) and the sensitivity run (20Z); writes
data/outputs/csi_tcs/milton_intercomparison_export.csv, which the method table reads.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np

from legacy_paths import normalize_repo_path
from path_safety import ensure_within_dir


REPO_ROOT = Path(__file__).resolve().parents[2]
METHOD_NAME = "CSI: TCs"


def _read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def _norm_text(value: object) -> str | None:
    if value is None:
        return None
    s = str(value).strip()
    if not s:
        return None
    if s.lower() == "nan":
        return None
    return s


def _as_float(value: object) -> float | None:
    if value is None:
        return None
    if isinstance(value, str):
        v = value.strip()
        if not v or v.lower() == "nan":
            return None
        try:
            return float(v)
        except ValueError:
            return None
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        v = float(value)
        return v if math.isfinite(v) else None
    return None


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _summary(x: np.ndarray) -> dict[str, float]:
    """Mean, sample standard deviation, median, 95 % range and share above zero."""
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        raise ValueError("No finite samples")
    sigma = float(np.std(x, ddof=1)) if x.size > 1 else 0.0
    return {
        "n": float(x.size),
        "mean": float(np.mean(x)),
        "sigma": sigma,
        "median": float(np.quantile(x, 0.5)),
        "p02p5": float(np.quantile(x, 0.025)),
        "p97p5": float(np.quantile(x, 0.975)),
        "p_gt_0": float(np.mean(x > 0)),
    }


def _require_array(rows: list[dict[str, str]], *, key: str) -> np.ndarray:
    """Finite values of one column; raises if there are none."""
    vals: list[float] = []
    for r in rows:
        v = _as_float(r.get(key))
        if v is None:
            continue
        vals.append(float(v))
    if not vals:
        raise ValueError(f"No finite values for column {key!r}")
    return np.asarray(vals, dtype=float)


def _filter_rows(
    rows: list[dict[str, str]],
    *,
    event: str,
    scenario: str,
    decay_mode: str | None,
) -> list[dict[str, str]]:
    """Sample rows of one event, scenario and decay mode."""
    out: list[dict[str, str]] = []
    for r in rows:
        if _norm_text(r.get("event")) != event:
            continue
        if _norm_text(r.get("scenario")) != scenario:
            continue
        if _norm_text(r.get("decay_mode")) != _norm_text(decay_mode):
            continue
        out.append(r)
    return out


def _bundle_name_from_dir(outdir: Path) -> str:
    name = outdir.name
    if name.startswith("milton_"):
        return name[len("milton_") :]
    return name


def _bundle_role(bundle_name: str) -> str:
    """'primary' for the 6-hourly run used in the paper, 'sensitivity' otherwise."""
    if bundle_name == "synoptic":
        return "primary"
    return "sensitivity"


def _event_label(event: str) -> str:
    if event == "lmi":
        return "LMI"
    if event == "landfall_pre00Z":
        return "Landfall"
    return event


def _event_definition(cfg: dict[str, Any], *, event: str) -> str:
    """Which intensity maximum or landfall time the event uses."""
    if event == "lmi":
        lmi_def = _norm_text(cfg.get("metadata", {}).get("lmi_definition"))
        if lmi_def == "synoptic-6-hourly":
            return "LMI_ref_6h"
        if lmi_def == "intra-6-hourly":
            return "LMI_ref"
        return lmi_def or "LMI"
    if event == "landfall_pre00Z":
        return "Landfall_ref_ibtracs_overwater"
    return event


def _get_event_cfg(cfg: dict[str, Any], *, event: str) -> dict[str, Any]:
    events = cfg.get("events", [])
    if not isinstance(events, list):
        raise TypeError("config_snapshot.json: expected 'events' to be a list")
    for ev in events:
        if isinstance(ev, dict) and ev.get("event") == event:
            return ev
    raise KeyError(f"Event {event!r} not found in config_snapshot.json")


def _get_lmi_scenario_cfg(cfg: dict[str, Any], *, scenario: str) -> dict[str, Any]:
    lmi = _get_event_cfg(cfg, event="lmi")
    scenarios = lmi.get("scenarios", [])
    if not isinstance(scenarios, list):
        raise TypeError("config_snapshot.json: expected lmi.scenarios to be a list")
    for s in scenarios:
        if isinstance(s, dict) and s.get("scenario") == scenario:
            return s
    raise KeyError(f"Scenario {scenario!r} not found under lmi.scenarios")


def export_csv(*, out_path: Path, bundle_dirs: list[Path]) -> None:
    """Write one row per run, event, scenario and decay mode."""
    out_path = ensure_within_dir(out_path, REPO_ROOT)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    rows_out: list[dict[str, object]] = []

    for bundle_dir in bundle_dirs:
        bundle_dir = bundle_dir.resolve()
        cfg_path = bundle_dir / "config_snapshot.json"
        summary_path = bundle_dir / "dai_summary.csv"
        samples_path = bundle_dir / "dai_samples.csv"

        cfg = json.loads(cfg_path.read_text())
        summary_rows = _read_csv_rows(summary_path)
        samples_rows = _read_csv_rows(samples_path)

        storm_id = _norm_text(cfg.get("storm_id")) or "Milton_2024"
        ibtracs_sid = _norm_text(cfg.get("metadata", {}).get("milton_sid"))
        seed = _as_float(cfg.get("seed"))
        n_samples = _as_float(cfg.get("n_samples"))
        nu_cap = _as_float(cfg.get("nu_superintensity_cap"))
        allow_direct_dsst = bool(cfg.get("allow_direct_dsst")) if "allow_direct_dsst" in cfg else None

        lmi_point = cfg.get("metadata", {}).get("lmi_point", {}) if isinstance(cfg.get("metadata", {}), dict) else {}
        lmi_time_utc = _norm_text(lmi_point.get("time"))
        lmi_lat = _as_float(lmi_point.get("lat"))
        lmi_lon = _as_float(lmi_point.get("lon"))
        lmi_wind_speed_kn = _as_float(lmi_point.get("wind_speed_kn"))

        bundle_name = _bundle_name_from_dir(bundle_dir)
        bundle_role = _bundle_role(bundle_name)

        cfg_sha = _sha256(cfg_path)
        summary_sha = _sha256(summary_path)
        samples_sha = _sha256(samples_path)

        for sr in summary_rows:
            event = _norm_text(sr.get("event"))
            scenario = _norm_text(sr.get("scenario"))
            scenario_type = _norm_text(sr.get("scenario_type"))
            event_type = _norm_text(sr.get("event_type"))
            decay_mode = _norm_text(sr.get("decay_mode"))

            if event is None or scenario is None:
                continue

            lmi_scen = _get_lmi_scenario_cfg(cfg, scenario=scenario)
            landfall_cfg = _get_event_cfg(cfg, event="landfall_pre00Z")
            lmi_cfg = _get_event_cfg(cfg, event="lmi")

            subset = _filter_rows(samples_rows, event=event, scenario=scenario, decay_mode=decay_mode)
            dai_stats = _summary(_require_array(subset, key="dAI_ms"))

            def _stat_pair(key: str) -> tuple[float | None, float | None]:
                try:
                    s = _summary(_require_array(subset, key=key))
                except ValueError:
                    return None, None
                return float(s["median"]), float(s["sigma"])

            nu_med, nu_sig = _stat_pair("nu")
            alpha_med, alpha_sig = _stat_pair("alpha")
            dsst_mod_med, dsst_mod_sig = _stat_pair("dSST_mod_C")
            dsst_trop_med, dsst_trop_sig = _stat_pair("dSST_tropics_C")
            dsst_eff_med, dsst_eff_sig = _stat_pair("dSST_C")
            sens_med, sens_sig = _stat_pair("sens_ms_per_C")
            dpi_med, dpi_sig = _stat_pair("dPI_ms")
            decay_frac_med, decay_frac_sig = _stat_pair("decay_fraction")

            # The project-level intercomparison expects both mean/σ and quantiles.
            # Keep the original bundle summary (for traceability) and recomputed stats (for sanity checks).
            rows_out.append(
                {
                    "storm_id": storm_id,
                    "ibtracs_sid": ibtracs_sid,
                    "method": METHOD_NAME,
                    "bundle": bundle_name,
                    "bundle_role": bundle_role,
                    "is_primary_bundle": bundle_role == "primary",
                    "event": event,
                    "event_label": _event_label(event),
                    "event_definition": _event_definition(cfg, event=event),
                    "event_time_utc": lmi_time_utc if event == "lmi" else _norm_text(landfall_cfg.get("timestamp_utc")),
                    "event_lat": lmi_lat if event == "lmi" else None,
                    "event_lon": lmi_lon if event == "lmi" else None,
                    "lmi_wind_speed_kn": lmi_wind_speed_kn if event == "lmi" else None,
                    "scenario": scenario,
                    "scenario_type": scenario_type,
                    "event_type": event_type,
                    "decay_mode": decay_mode,
                    "n_samples": n_samples,
                    "seed": seed,
                    "nu_superintensity_cap": nu_cap,
                    "allow_direct_dsst": allow_direct_dsst,
                    "ai_mod_ms": _as_float(lmi_cfg.get("ai_mod_ms")),
                    "pi_mod_ms": _as_float(lmi_cfg.get("pi_mod_ms")),
                    "alpha_mean": _as_float(lmi_scen.get("alpha_mean")),
                    "alpha_sigma": _as_float(lmi_scen.get("alpha_sigma")),
                    "dSST_mod_mean_C": _as_float(lmi_scen.get("dSST_mod_mean_C")),
                    "dSST_mod_sigma_C": _as_float(lmi_scen.get("dSST_mod_sigma_C")),
                    "dSST_tropics_mean_C": _as_float(lmi_scen.get("dSST_tropics_mean_C")),
                    "dSST_tropics_sigma_C": _as_float(lmi_scen.get("dSST_tropics_sigma_C")),
                    "sens_mean_ms_per_C": _as_float(lmi_scen.get("sens_mean_ms_per_C")),
                    "sens_sigma_ms_per_C": _as_float(lmi_scen.get("sens_sigma_ms_per_C")),
                    "decay_fraction_mean": _as_float(landfall_cfg.get("decay_fraction_mean")),
                    "decay_fraction_sigma": _as_float(landfall_cfg.get("decay_fraction_sigma")),
                    "dai_summary_mean_ms": _as_float(sr.get("dAI_mean_ms")),
                    "dai_summary_sigma_ms": _as_float(sr.get("dAI_sigma_ms")),
                    "dai_summary_median_ms": _as_float(sr.get("dAI_median_ms")),
                    "dai_summary_p02p5_ms": _as_float(sr.get("dAI_p02p5_ms")),
                    "dai_summary_p97p5_ms": _as_float(sr.get("dAI_p97p5_ms")),
                    "dai_sample_mean_ms": dai_stats["mean"],
                    "dai_sample_sigma_ms": dai_stats["sigma"],
                    "dai_sample_median_ms": dai_stats["median"],
                    "dai_sample_p02p5_ms": dai_stats["p02p5"],
                    "dai_sample_p97p5_ms": dai_stats["p97p5"],
                    "dai_sample_p_gt_0": dai_stats["p_gt_0"],
                    "nu_sample_median": nu_med,
                    "nu_sample_sigma": nu_sig,
                    "alpha_sample_median": alpha_med,
                    "alpha_sample_sigma": alpha_sig,
                    "dSST_mod_sample_median_C": dsst_mod_med,
                    "dSST_mod_sample_sigma_C": dsst_mod_sig,
                    "dSST_tropics_sample_median_C": dsst_trop_med,
                    "dSST_tropics_sample_sigma_C": dsst_trop_sig,
                    "dSST_eff_sample_median_C": dsst_eff_med,
                    "dSST_eff_sample_sigma_C": dsst_eff_sig,
                    "sens_sample_median_ms_per_C": sens_med,
                    "sens_sample_sigma_ms_per_C": sens_sig,
                    "dPI_sample_median_ms": dpi_med,
                    "dPI_sample_sigma_ms": dpi_sig,
                    "decay_fraction_sample_median": decay_frac_med,
                    "decay_fraction_sample_sigma": decay_frac_sig,
                    "is_recommended_for_intercomparison": (
                        bundle_role == "primary"
                        and scenario == "nonlocal_damped_modern"
                        and (
                            (event == "lmi" and decay_mode is None)
                            or (event == "landfall_pre00Z" and decay_mode == "sampled")
                        )
                    ),
                    "bundle_config_snapshot_path": str(normalize_repo_path(cfg_path.relative_to(REPO_ROOT))),
                    "bundle_config_snapshot_sha256": cfg_sha,
                    "bundle_dai_summary_path": str(normalize_repo_path(summary_path.relative_to(REPO_ROOT))),
                    "bundle_dai_summary_sha256": summary_sha,
                    "bundle_dai_samples_path": str(normalize_repo_path(samples_path.relative_to(REPO_ROOT))),
                    "bundle_dai_samples_sha256": samples_sha,
                }
            )

            # Basic sanity check: bundle summary should match recomputed sample stats to within rounding.
            summary_med = _as_float(sr.get("dAI_median_ms"))
            if summary_med is not None and abs(summary_med - float(dai_stats["median"])) > 1e-6:
                print(
                    f"warning: {bundle_dir.name} {event} {scenario} {decay_mode or 'none'}: "
                    f"summary median {summary_med} != sample median {dai_stats['median']}",
                    file=sys.stderr,
                )

    # Stable column order: define once so downstream imports don't drift.
    fieldnames = list(rows_out[0].keys()) if rows_out else []
    with out_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows_out:
            w.writerow(r)


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Export a single CSV with CSI: TCs Milton (2024) dAI summaries + key inputs, "
            "tailored for the tcAI intercomparison ingest."
        )
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=REPO_ROOT / "data/outputs/csi_tcs/milton_intercomparison_export.csv",
        help="Output CSV path (default: data/outputs/csi_tcs/milton_intercomparison_export.csv).",
    )
    parser.add_argument(
        "--bundle",
        type=Path,
        action="append",
        default=[],
        help="Bundle output dir (repeatable). Default: data/intermediate/csi_tcs/synoptic.",
    )
    args = parser.parse_args()

    bundle_dirs = args.bundle or [
        REPO_ROOT / "data/intermediate/csi_tcs/synoptic",
    ]
    export_csv(out_path=args.out, bundle_dirs=bundle_dirs)
    print(f"Wrote {normalize_repo_path(args.out)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
