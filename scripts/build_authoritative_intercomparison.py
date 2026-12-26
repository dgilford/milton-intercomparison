#!/usr/bin/env python3
"""Write the method table, data/outputs/synthesis/authoritative_records.{csv,json} (see authoritative_intercomparison.py)."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.authoritative_intercomparison import write_authoritative_files  # noqa: E402
from scripts.wrf_inputs import WRF_DEFAULT  # noqa: E402

AUTHORITATIVE_JSON = REPO_ROOT / "data/outputs/synthesis/authoritative_records.json"
AUTHORITATIVE_CSV = REPO_ROOT / "data/outputs/synthesis/authoritative_records.csv"
# Sensitivity-variant tables are never inputs of the synthesis; they are written to their own folder.
LANDFALL_PRIOR6H_STEM = REPO_ROOT / "data/outputs/synthesis/sensitivity/authoritative_records_wrf_landfall_prior6h"


def main() -> None:
    ap = argparse.ArgumentParser(description="Build the method table (authoritative records) from each method's results.")
    ap.add_argument(
        "--iris-mode",
        default="return_period",
        choices=["return_period", "anchor_box", "realized_points"],
        help="Which IRIS summary to use: return_period (IRIS's own same-return-period estimand; default), "
             "anchor_box (our extra lat/lon conditioning; sensitivity) or realized_points (mean difference, whole set).",
    )
    ap.add_argument(
        "--wrf-landfall",
        default="00z",
        choices=["00z", "prior6h"],
        help="WRF landfall sample. '00z' (default): every member at the cross-method 00Z 10 Oct step. "
        "'prior6h': each member's last 6-hourly step at or before its own coastline crossing (a sensitivity); "
        "writes the sensitivity table data/outputs/synthesis/sensitivity/authoritative_records_wrf_landfall_prior6h.*",
    )
    ap.add_argument("--out-json", type=Path, default=None)
    ap.add_argument("--out-csv", type=Path, default=None)
    args = ap.parse_args()

    wrf = WRF_DEFAULT   # spectral-nudged
    if args.wrf_landfall == "prior6h":
        out_json = args.out_json or LANDFALL_PRIOR6H_STEM.with_suffix(".json")
        out_csv = args.out_csv or LANDFALL_PRIOR6H_STEM.with_suffix(".csv")
        for p in (out_json, out_csv):
            if p.resolve() in (AUTHORITATIVE_JSON.resolve(), AUTHORITATIVE_CSV.resolve()):
                raise SystemExit(f"--wrf-landfall prior6h must not overwrite the authoritative table ({p})")
    else:
        out_json = args.out_json or AUTHORITATIVE_JSON
        out_csv = args.out_csv or AUTHORITATIVE_CSV

    # The WRF row keeps the method id "WRF" under either landfall rule, so the synthesis reads it as the WRF method;
    # its notes record the rule.
    out_json, out_csv = write_authoritative_files(
        iris_mode=args.iris_mode,
        out_json=out_json,
        out_csv=out_csv,
        wrf_hindcast_csv=wrf.hindcast_csv,
        wrf_histnat_csv=wrf.histnat_csv,
        wrf_landfall_rule="fixed_00z" if args.wrf_landfall == "00z" else "prior_6h_own_crossing",
    )
    print(f"Wrote {out_json}")
    print(f"Wrote {out_csv}")


if __name__ == "__main__":
    main()
