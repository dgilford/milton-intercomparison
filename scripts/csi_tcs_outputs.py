"""Read the CSI: TCs export, and pick the two rows (LMI and landfall) used in the comparison."""
from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from scripts.method_metadata import CSI_TCS_METHOD


def _to_bool(v: object) -> bool:
    if isinstance(v, bool):
        return v
    s = str(v).strip().lower()
    if s in {"true", "t", "1", "yes", "y"}:
        return True
    if s in {"false", "f", "0", "no", "n", ""}:
        return False
    raise ValueError(f"Unrecognized bool value: {v!r}")


def _to_float(v: object) -> float | None:
    if v is None:
        return None
    s = str(v).strip()
    if s == "" or s.lower() in {"nan", "none"}:
        return None
    return float(s)


def read_intercomparison_export(path: Path) -> list[dict[str, Any]]:
    """
    Read `data/outputs/csi_tcs/milton_intercomparison_export.csv`.

    Returns a list of dict rows with basic type conversions applied for common fields.
    """
    with path.open(newline="") as f:
        reader = csv.DictReader(f)
        rows: list[dict[str, Any]] = []
        for r in reader:
            out: dict[str, Any] = dict(r)
            if "is_recommended_for_intercomparison" in out:
                out["is_recommended_for_intercomparison"] = _to_bool(out["is_recommended_for_intercomparison"])
            for k in [
                "dai_sample_median_ms",
                "dai_sample_sigma_ms",
                "dai_sample_mean_ms",
                "dai_sample_p02p5_ms",
                "dai_sample_p97p5_ms",
                "dai_sample_p_gt_0",
            ]:
                if k in out:
                    out[k] = _to_float(out[k])
            rows.append(out)
    return rows


@dataclass(frozen=True)
class CsiTcsHeadline:
    export_csv: Path
    method_key: str
    bundle: str
    lmi_center_ms: float
    lmi_sigma_ms: float
    landfall_center_ms: float
    landfall_sigma_ms: float
    lmi_center_type: str
    landfall_center_type: str


def load_milton_headline_from_outputs(
    *,
    export_csv: Path = Path("data/outputs/csi_tcs/milton_intercomparison_export.csv"),
    method_key: str = CSI_TCS_METHOD,
) -> CsiTcsHeadline:
    """
    Load the CSI: TCs Primary/headline (synoptic) values for the intercomparison.

    This selects rows where:
    - method == "CSI: TCs"
    - is_recommended_for_intercomparison == True
    and then maps:
    - LMI: event == "lmi"
    - Landfall: event == "landfall_pre00Z" with sampled decay

    The central value is the Monte Carlo sample *mean*, so that every method's
    center is a mean and pairs with the sample 1-sigma spread in `*_sigma_ms` (the CSI: TCs report quotes
    the median).
    """
    rows = read_intercomparison_export(export_csv)
    rec = [r for r in rows if r.get("method") == "CSI: TCs" and r.get("is_recommended_for_intercomparison") is True]

    def _pick(event: str) -> dict[str, Any]:
        sub = [r for r in rec if r.get("event") == event]
        if len(sub) != 1:
            raise ValueError(
                f"Expected exactly 1 recommended CSI: TCs row for event={event!r} in {export_csv}; found {len(sub)}"
            )
        return sub[0]

    lmi = _pick("lmi")
    lf = _pick("landfall_pre00Z")

    lmi_center = lmi.get("dai_sample_mean_ms")
    lmi_sigma = lmi.get("dai_sample_sigma_ms")
    lf_center = lf.get("dai_sample_mean_ms")
    lf_sigma = lf.get("dai_sample_sigma_ms")
    if None in {lmi_center, lmi_sigma, lf_center, lf_sigma}:
        raise ValueError(f"Missing required CSI: TCs summary columns in {export_csv}")

    return CsiTcsHeadline(
        export_csv=export_csv,
        method_key=method_key,
        bundle=str(lmi.get("bundle") or "synoptic"),
        lmi_center_ms=float(lmi_center),
        lmi_sigma_ms=float(lmi_sigma),
        landfall_center_ms=float(lf_center),
        landfall_sigma_ms=float(lf_sigma),
        lmi_center_type="mean",
        landfall_center_type="mean",
    )

