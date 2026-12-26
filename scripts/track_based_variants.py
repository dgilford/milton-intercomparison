#!/usr/bin/env python3
"""
Per-catalog track-based analog results (ΔVmax, factual − counterfactual) from the ClimaMeter team's delivered analog CSVs.

Source: the delivered analog CSVs, LMI centered at 18Z 7 Oct and landfall at 00Z 10 Oct (`data/inputs/track_based/`;
`tc_track_analogues` package).
Every value is computed here from the analog CSVs: the difference of the F and CF mean wind (m/s) and its 68 %
pooled-variance two-sample t interval, the estimator of the delivered notebooks (it reproduces their printed values exactly).
σ is the larger half-width of that interval. Per °C divides by the catalog's ΔGMT: HadCRUT5 over its own periods,
rounded to 0.1 °C (`scripts/hadcrut5.py`; docs/CONVENTIONS.md).

- Landfall: analogs centered on the IBTrACS 00Z 10 Oct position (`LANDFALL_TIME`), the cross-method landfall.
- LMI: analogs centered on the IBTrACS 18Z 7 Oct position (`LMI_TIME`), the cross-method LMI reference. The delivery
  also holds a run centered on the 20Z 7 Oct intra-6-hourly peak, which is not used.

Writes `data/intermediate/track_based/variant_summary.csv` (landfall, absolute and per °C, with analog counts) and
`data/intermediate/track_based/variant_records.json` (LMI and landfall per catalog, absolute; read by `scripts/analog_records.py`).
"""

from __future__ import annotations

import csv
import json
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as t_dist

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.constants import LANDFALL_TIME_UTC, LMI_TIME_UTC
from scripts.hadcrut5 import delta_gmt as hadcrut5_delta_gmt
from scripts.method_metadata import TRACK_BASED_METHOD


# ΔGMT is reported, and used everywhere downstream, rounded to the nearest tenth of a degree
# (docs/CONVENTIONS.md). Each catalog's ΔGMT is HadCRUT5 over its own
# periods (scripts/hadcrut5.py), kept unrounded as `gmt_change_c_unrounded`.
GMT_CHANGE_DECIMALS = 1
# (factual, counterfactual) periods per catalog key, inclusive years (docs/CONVENTIONS.md, "Warming per method").
CATALOG_PERIODS = {
    "IBTrACS": ((1985, 2019), (1950, 1984)),
    "CHAZ": ((1985, 2019), (1950, 1984)),
    "MIT": ((1985, 2019), (1950, 1984)),
    "SEAS520C": ((1956, 2010), (1901, 1955)),
}

SCALING_PATH = REPO_ROOT / "data/inputs/synthesis/scaling_assumptions.json"   # states the periods and ΔGMT the paper prints
TRACK_BASED_DIR = Path("data/intermediate/track_based")
SUMMARY_CSV_PATH = TRACK_BASED_DIR / "variant_summary.csv"
RECORDS_JSON_PATH = TRACK_BASED_DIR / "variant_records.json"

DELIVERY_DIR = Path("data/inputs/track_based")
LMI_TIME = LMI_TIME_UTC.isoformat()       # IBTrACS 18Z 7 Oct, the cross-method LMI reference (150 kt, 21.7N 91.3W)
LMI_DEFINITION = "LMI_ref_6h"             # label used by analog_records.py: the 6-hourly LMI reference
LANDFALL_TIME = LANDFALL_TIME_UTC.isoformat()   # IBTrACS 00Z 10 Oct (105 kt, 27.3N 82.7W)
WIND_COL = "wind"                         # m/s in every catalog of the delivery

EXPECTED_KEYS = ("IBTrACS", "CHAZ", "MIT", "SEAS520C")
FILE_KEY = {"IBTrACS": "ibtracs", "CHAZ": "chaz", "MIT": "mit_open", "SEAS520C": "seas5_20c"}
METHOD_NAME_BY_KEY = {"IBTrACS": "IBTrACS", "CHAZ": "CHAZ", "MIT": "MIT-Open", "SEAS520C": "SEAS5-20C"}
CI_LEVEL = 0.68


@dataclass(frozen=True)
class PeriodDifference:
    """F − CF mean wind of one catalog at one time, with its 68 % t interval (m/s)."""
    n_cf: int
    n_f: int
    delta_ms: float
    ci_low_ms: float
    ci_high_ms: float

    @property
    def sigma_ms(self) -> float:
        return max(self.delta_ms - self.ci_low_ms, self.ci_high_ms - self.delta_ms)


def analog_csv(key: str, time_iso: str) -> Path:
    """Delivered analog CSV of catalog `key` for the run centered on `time_iso` (LMI_TIME or LANDFALL_TIME)."""
    stage = {LMI_TIME: "lmi", LANDFALL_TIME: "landfall"}[time_iso]
    return DELIVERY_DIR / f"track_based_analogs_{FILE_KEY[key]}_{stage}.csv"


def period_difference(csv_path: Path) -> PeriodDifference:
    """F − CF difference of mean wind and its pooled-variance t interval (scipy `ttest_ind(...).confidence_interval`,
    written out because the att env's scipy 1.7 lacks it). Raises on a missing file, column or empty period."""
    df = pd.read_csv(csv_path)
    for col in ("period", WIND_COL):
        if col not in df.columns:
            raise RuntimeError(f"Missing {col!r} column in {csv_path}")
    f = df.loc[df["period"] == "F", WIND_COL]
    cf = df.loc[df["period"] == "CF", WIND_COL]
    if len(f) == 0 or len(cf) == 0 or f.isna().any() or cf.isna().any():
        raise RuntimeError(f"Empty F/CF sample or missing winds in {csv_path}")
    n1, n2 = len(f), len(cf)
    dof = n1 + n2 - 2
    sp2 = ((n1 - 1) * f.var(ddof=1) + (n2 - 1) * cf.var(ddof=1)) / dof
    half = float(t_dist.ppf(0.5 + CI_LEVEL / 2, dof) * np.sqrt(sp2 * (1.0 / n1 + 1.0 / n2)))
    delta = float(f.mean() - cf.mean())
    return PeriodDifference(n_cf=n2, n_f=n1, delta_ms=delta, ci_low_ms=delta - half, ci_high_ms=delta + half)


def check_scaling_file(gmt_by_key: dict[str, float]) -> None:
    """Raise unless scaling_assumptions.json states the periods and ΔGMT used here, for each catalog and for the method.

    The scaling file is what a reader is pointed to for each method's warming (the paper's Tables 1 and S2); the values
    used are HadCRUT5 over ``CATALOG_PERIODS``. The track-based analog's own entry must equal CHAZ's and MIT-Open's.
    """
    stated = json.loads(SCALING_PATH.read_text())["delta_gmt_by_method"]

    def expect(name: str, key: str) -> None:
        factual, counterfactual = CATALOG_PERIODS[key]
        periods = {"factual": f"{factual[0]}-{factual[1]}", "counterfactual": f"{counterfactual[0]}-{counterfactual[1]}"}
        entry = stated[name]
        if entry.get("periods") != periods or entry.get("delta_gmt") != gmt_by_key[key]:
            raise ValueError(f"{SCALING_PATH.name} states {entry.get('periods')} and ΔGMT {entry.get('delta_gmt')} for "
                             f"{name!r}; this script uses {periods} and {gmt_by_key[key]} (HadCRUT5, rounded)")

    for key in EXPECTED_KEYS:
        expect(METHOD_NAME_BY_KEY[key], key)
    for key in ("CHAZ", "MIT"):            # the two catalogs of the track-based analog
        expect(TRACK_BASED_METHOD, key)


def main() -> None:
    rows, records = [], []
    for key in EXPECTED_KEYS:
        lf = period_difference(analog_csv(key, LANDFALL_TIME))
        lmi = period_difference(analog_csv(key, LMI_TIME))
        unrounded = hadcrut5_delta_gmt(*CATALOG_PERIODS[key])
        gmt = round(unrounded, GMT_CHANGE_DECIMALS)
        method = METHOD_NAME_BY_KEY[key]
        rows.append({
            "catalogue_key": key, "method": method, "n_cf": lf.n_cf, "n_f": lf.n_f,
            "delta_wind_ms": lf.delta_ms, "ci_low_ms": lf.ci_low_ms, "ci_high_ms": lf.ci_high_ms, "sigma_ms": lf.sigma_ms,
            "gmt_change_c": gmt, "gmt_change_c_unrounded": unrounded,
            "delta_wind_ms_per_c": lf.delta_ms / gmt, "ci_low_ms_per_c": lf.ci_low_ms / gmt,
            "ci_high_ms_per_c": lf.ci_high_ms / gmt, "sigma_ms_per_c": lf.sigma_ms / gmt,
        })
        records.append({
            "method": method, "gmt_change_c": gmt,
            "lmi_mean_ms": lmi.delta_ms, "lmi_sigma_ms": lmi.sigma_ms, "lmi_time_utc": LMI_TIME,
            "landfall_mean_ms": lf.delta_ms, "landfall_sigma_ms": lf.sigma_ms, "landfall_time_utc": LANDFALL_TIME,
        })

    check_scaling_file({row["catalogue_key"]: row["gmt_change_c"] for row in rows})

    # variant_summary.csv keeps its schema (landfall only) for downstream readers.
    SUMMARY_CSV_PATH.parent.mkdir(parents=True, exist_ok=True)
    with SUMMARY_CSV_PATH.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    RECORDS_JSON_PATH.write_text(json.dumps(records, indent=2, sort_keys=True) + "\n")
    print(f"Wrote {SUMMARY_CSV_PATH}")
    print(f"Wrote {RECORDS_JSON_PATH} (LMI {LMI_TIME}, landfall {LANDFALL_TIME})")


if __name__ == "__main__":
    import argparse

    argparse.ArgumentParser(description=(__doc__ or "").strip().splitlines()[0]).parse_args()
    main()
