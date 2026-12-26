#!/usr/bin/env python3
"""
Build the per-°C records of the two analog methods (track-based and SLP-based).

- **Track-based analog (B25; Bourdin et al. 2025)**: one record, the equal-weight Gaussian mixture of the two
  statistical track generators, CHAZ and MIT-Open. IBTrACS and SEAS5-20C stay in the components table for the
  standalone supplement figure only.
  Equal-weight mixture, moment-matched:  mean = average(means);  var = average(sigmas^2 + means^2) - mean^2.
- **SLP-based analog**: per °C = absolute output / ΔGMT, written to slp_based_per_c.json.

Also writes an absolute-units companion for the track-based record (``track_based_absolute.json``): the same
mixture over the components' absolute ΔVmax at their common ΔGMT (CHAZ and MIT-Open share their periods).
"""

from __future__ import annotations

import csv
import json
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.constants import KMH_TO_MS
from scripts.hadcrut5 import delta_gmt as hadcrut5_delta_gmt
from scripts.track_based_variants import LMI_DEFINITION


ERA5_ABSOLUTE_PATH = Path("data/inputs/slp_based/slp_based_absolute.json")  # absolute ΔVmax (km/h)
ERA5_PER_C_PATH = Path("data/intermediate/slp_based/slp_based_per_c.json")  # derived here: absolute / ΔGMT
VARIANT_RECORDS_PATH = Path("data/intermediate/track_based/variant_records.json")

OUT_RECORD_PATH = Path("data/intermediate/track_based/track_based_record.json")
OUT_SUMMARY_CSV_PATH = Path("data/intermediate/synthesis/analog_components_per_c.csv")   # name kept: read by build_records()
OUT_ABSOLUTE_PATH = Path("data/intermediate/track_based/track_based_absolute.json")
SCALING_PATH = Path("data/inputs/synthesis/scaling_assumptions.json")

SLP_BASED_METHOD = "SLP-based analog"
TRACK_BASED_METHOD = "Track-based analog"
TRACK_BASED_COMPONENTS = ("CHAZ", "MIT-Open")


@dataclass(frozen=True)
class EstimatePerC:
    method: str
    lmi_mean: float | None
    lmi_sigma: float | None
    landfall_mean: float | None
    landfall_sigma: float | None


def _combine_mixture(means: Iterable[float], sigmas: Iterable[float]) -> tuple[float, float]:
    means_list = list(means)
    sigmas_list = list(sigmas)
    if len(means_list) != len(sigmas_list) or not means_list:
        raise ValueError("Need non-empty equal-length means/sigmas.")

    mu = sum(means_list) / len(means_list)
    second_moment = sum((s**2 + m**2) for m, s in zip(means_list, sigmas_list)) / len(means_list)
    var = max(0.0, second_moment - mu**2)
    return mu, math.sqrt(var)


def _to_float(x: object) -> float | None:
    """A table cell as a number; None if it is empty or not a number."""
    try:
        return float(str(x).strip())
    except ValueError:
        return None


def _era5_periods(r: dict) -> tuple[tuple[int, int], tuple[int, int]]:
    """(factual, counterfactual) inclusive year ranges from the ERA5 record's "periods" ("1987-2023" style)."""
    def span(s: str) -> tuple[int, int]:
        a, b = (int(x) for x in str(s).split("-"))
        return a, b
    return span(r["periods"]["factual"]), span(r["periods"]["counterfactual"])


def _era5_delta_gmt() -> float:
    """The SLP-based analog's ΔGMT as used: scaling_assumptions.json's value, which must equal HadCRUT5 over its own
    periods rounded to 0.1 °C, as for the track catalogs (the ClimaMeter team's delivered 0.59 °C is kept as
    run.gmt_change_c_delivered). Raises if the two disagree."""
    used = float(json.loads(SCALING_PATH.read_text())["delta_gmt_by_method"][SLP_BASED_METHOD]["delta_gmt"])
    hadcrut5 = round(_era5_delta_gmt_unrounded(), 1)
    if abs(used - hadcrut5) > 1e-9:
        raise ValueError(f"{SCALING_PATH} has SLP-based analog ΔGMT {used} but HadCRUT5 over its periods rounds to {hadcrut5}")
    return used


def _era5_delta_gmt_unrounded() -> float:
    return hadcrut5_delta_gmt(*_era5_periods(json.loads(ERA5_ABSOLUTE_PATH.read_text())))


def _load_era5_per_c() -> EstimatePerC:
    """SLP-based analog per °C = its absolute output (km/h → m/s) / ΔGMT from scaling_assumptions.json.

    The input holds the absolute wind change; the per-°C value is calculated here. It is also written to
    ERA5_PER_C_PATH, a record kept with the method's results (no later step reads it).
    """
    r = json.loads(ERA5_ABSOLUTE_PATH.read_text())
    delta_gmt = _era5_delta_gmt()

    def per_c(key: str) -> float | None:
        v = _to_float(r.get(key))
        return None if v is None else v * KMH_TO_MS / delta_gmt

    est = EstimatePerC(
        method=str(r.get("method") or SLP_BASED_METHOD),
        lmi_mean=per_c("lmi_mean_kmh"),
        lmi_sigma=per_c("lmi_sigma_kmh"),
        landfall_mean=per_c("landfall_mean_kmh"),
        landfall_sigma=per_c("landfall_sigma_kmh"),
    )
    ERA5_PER_C_PATH.write_text(json.dumps({
        "method": est.method,
        "notes": [
            f"Derived by scripts/analog_records.py from {ERA5_ABSOLUTE_PATH} (ClimaMeter's absolute output, "
            f"km/h) divided by ΔGMT = {delta_gmt} °C from {SCALING_PATH}: HadCRUT5 over the record's own periods, "
            f"rounded to 0.1 °C (scripts/hadcrut5.py). Do not edit by hand.",
        ],
        "delta_gmt": delta_gmt,
        "delta_gmt_unrounded_hadcrut5": round(_era5_delta_gmt_unrounded(), 4),
        "delta_gmt_delivered": r.get("run", {}).get("gmt_change_c_delivered"),
        "lmi_mean_ms_per_c": est.lmi_mean,
        "lmi_sigma_ms_per_c": est.lmi_sigma,
        "landfall_mean_ms_per_c": est.landfall_mean,
        "landfall_sigma_ms_per_c": est.landfall_sigma,
    }, indent=2, ensure_ascii=False) + "\n")
    return est


def _load_variant_records_per_c_from(path: Path) -> list[EstimatePerC]:
    if not path.exists():
        return []
    with path.open() as f:
        records = json.load(f)
    out: list[EstimatePerC] = []
    for r in records:
        delta_gmt = r.get("gmt_change_c")
        if delta_gmt in (None, 0):
            continue

        def per_c(v: float | None) -> float | None:
            return None if v is None else float(v) / float(delta_gmt)

        out.append(
            EstimatePerC(
                method=str(r.get("method")),
                lmi_mean=per_c(r.get("lmi_mean_ms")),
                lmi_sigma=per_c(r.get("lmi_sigma_ms")),
                landfall_mean=per_c(r.get("landfall_mean_ms")),
                landfall_sigma=per_c(r.get("landfall_sigma_ms")),
            )
        )
    return out


def main() -> None:
    slp_based = _load_era5_per_c()
    variants_default = _load_variant_records_per_c_from(VARIANT_RECORDS_PATH)

    def _track(components: list[EstimatePerC]) -> list[EstimatePerC]:
        out = [c for c in components if c.method in TRACK_BASED_COMPONENTS]
        if sorted(c.method for c in out) != sorted(TRACK_BASED_COMPONENTS):
            raise RuntimeError(f"Track-based analog needs {TRACK_BASED_COMPONENTS}; found {[c.method for c in out]}")
        return out

    def _mix(components: list[EstimatePerC], when: str) -> tuple[float, float]:
        ms = [getattr(c, f"{when}_mean") for c in components]
        ss = [getattr(c, f"{when}_sigma") for c in components]
        if any(v is None for v in ms + ss):
            raise RuntimeError(f"Missing {when} values in {[c.method for c in components]}")
        return _combine_mixture(ms, ss)

    track = _track(variants_default)
    lmi_mu, lmi_sigma = _mix(track, "lmi")
    lf_mu, lf_sigma = _mix(track, "landfall")

    OUT_RECORD_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_RECORD_PATH.write_text(json.dumps([{
        "method": TRACK_BASED_METHOD,
        "components": list(TRACK_BASED_COMPONENTS),
        # Values are already per-°C, so set ΔGMT=1 to avoid double scaling downstream.
        "gmt_change_c": 1.0,
        "lmi_mean_ms": lmi_mu,
        "lmi_sigma_ms": lmi_sigma,
        # The LMI definition the delivered run is centered on (scripts/track_based_variants.py LMI_TIME).
        "lmi_by_definition": {LMI_DEFINITION: {"mean_ms": lmi_mu, "sigma_ms": lmi_sigma}},
        "landfall_mean_ms": lf_mu,
        "landfall_sigma_ms": lf_sigma,
    }], indent=2, sort_keys=True) + "\n")

    with OUT_SUMMARY_CSV_PATH.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["method", "lmi_mean_ms_per_c", "lmi_sigma_ms_per_c",
                                               "landfall_mean_ms_per_c", "landfall_sigma_ms_per_c"])
        writer.writeheader()
        for c in [slp_based] + variants_default:
            writer.writerow({"method": c.method, "lmi_mean_ms_per_c": c.lmi_mean, "lmi_sigma_ms_per_c": c.lmi_sigma,
                             "landfall_mean_ms_per_c": c.landfall_mean, "landfall_sigma_ms_per_c": c.landfall_sigma})
        writer.writerow({"method": TRACK_BASED_METHOD, "lmi_mean_ms_per_c": lmi_mu, "lmi_sigma_ms_per_c": lmi_sigma,
                         "landfall_mean_ms_per_c": lf_mu, "landfall_sigma_ms_per_c": lf_sigma})

    _write_absolute(VARIANT_RECORDS_PATH)

    print(f"Wrote {ERA5_PER_C_PATH}")
    print(f"Wrote {OUT_RECORD_PATH}")
    print(f"Wrote {OUT_SUMMARY_CSV_PATH}")
    print(f"Wrote {OUT_ABSOLUTE_PATH}")


def _write_absolute(variants_path: Path) -> None:
    """Equal-weight mixture of the track-based components' absolute ΔVmax, at their common ΔGMT."""
    comps = []
    for r in json.loads(variants_path.read_text()):
        if r.get("method") not in TRACK_BASED_COMPONENTS:
            continue
        comps.append({"method": r["method"], "gmt_change_c": float(r["gmt_change_c"]),
                      **{f"{w}_{s}_ms": float(r[f"{w}_{s}_ms"]) for w in ("lmi", "landfall") for s in ("mean", "sigma")}})
    gmts = {c["gmt_change_c"] for c in comps}
    if len(gmts) != 1:
        raise RuntimeError(f"Track-based components must share one ΔGMT; got {sorted(gmts)}")
    out = {"method": TRACK_BASED_METHOD + " (absolute)", "gmt_change_c": gmts.pop(),
           "note": "Equal-weight mixture of CHAZ and MIT-Open absolute ΔVmax at their common ΔGMT; equals the per-°C "
                   "record times ΔGMT.",
           "components": comps}
    for w in ("lmi", "landfall"):
        out[f"{w}_mean_ms"], out[f"{w}_sigma_ms"] = _combine_mixture([c[f"{w}_mean_ms"] for c in comps],
                                                                     [c[f"{w}_sigma_ms"] for c in comps])
    OUT_ABSOLUTE_PATH.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    import argparse

    argparse.ArgumentParser(description=(__doc__ or "").strip().splitlines()[0]).parse_args()
    main()
