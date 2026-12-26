#!/usr/bin/env python3
"""The Discussion's literature comparison: the equal-weight synthesis at LMI beside Knutson et al. (2020), in % per °C.

- Knutson et al. (2020), BAMS 101(3):E303–E322, doi:10.1175/BAMS-D-18-0194.1: projected change in global-average
  lifetime-maximum surface wind for 2 °C of future warming relative to present day, rescaled linearly to 1 °C (the
  paper's own convention).
- This study: the equal-weight synthesis at LMI (m/s per °C) as a % of Milton's observed IBTrACS intensity at LMI.

The Knutson values are hard-coded from the paper (pages in `source_location`). `scripts/in_text_numbers.py` checks
both rows against the manuscript.

Output: data/outputs/synthesis/literature_benchmarks.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.ibtracs_utils import observed_intensity_ms

SUMMARY_CSV = REPO_ROOT / "data/outputs/synthesis/meta_analysis/small_sample_summary.csv"
OUT_CSV = REPO_ROOT / "data/outputs/synthesis/literature_benchmarks.csv"

KNUTSON_DGMT_C = 2.0  # "a 2°C anthropogenic global warming ... compared to present day" (E305)
KNUTSON_INTENSITY_PCT = (5.0, 1.0, 10.0)  # median (min, max) of 15 scaled global estimates (E309; E303; E316–E317)


def knutson_row() -> dict:
    med, lo, hi = KNUTSON_INTENSITY_PCT
    return dict(
        row_id="knutson2020_intensity",
        source="Knutson et al. (2020)",
        metric="Global-average TC lifetime-maximum surface wind (higher-resolution studies)",
        warming_reference="+2 C of future warming compared to present day (CMIP5: relative to 1986-2005)",
        published=f"+{med:g} % ({lo:g}-{hi:g} %) per 2 C",
        pct_per_c=med / KNUTSON_DGMT_C, pct_per_c_lo=lo / KNUTSON_DGMT_C, pct_per_c_hi=hi / KNUTSON_DGMT_C,
        interval_meaning="min-max of 15 scaled estimates (not a percentile range)",
        source_location="BAMS 101:E303-E322, E309 (Fig. 3 text), E305 (2 C vs present day), E303 and E316-E317",
        notes="Projected population mean over all TCs, rescaled linearly from 2 C; not one storm.",
    )


def synthesis_row() -> dict:
    sel = pd.read_csv(SUMMARY_CSV).query("timestamp == 'LMI' and estimator == 'Equal_weight_t'")
    if len(sel) != 1:
        raise RuntimeError(f"{SUMMARY_CSV.name} has {len(sel)} Equal_weight_t rows for LMI (need 1)")
    r = sel.iloc[0]
    v = observed_intensity_ms()["LMI"]
    to_pct = lambda y: 100.0 * float(y) / v  # noqa: E731
    return dict(
        row_id="synthesis_lmi",
        source="This study: equal-weight synthesis (k = 5)",
        metric=f"Milton Vmax change at LMI, % of observed Vmax ({v:.2f} m/s)",
        warming_reference="pre-industrial -> 2024, per C of attributable GMT change",
        published=f"{r['mu_synthesis_hat']:.2f} [{r['lo95']:.2f}, {r['hi95']:.2f}] m/s per C",
        pct_per_c=to_pct(r["mu_synthesis_hat"]), pct_per_c_lo=to_pct(r["lo95"]), pct_per_c_hi=to_pct(r["hi95"]),
        interval_meaning="95 % t4 interval from the spread of the five y_m",
        source_location=f"{SUMMARY_CSV.relative_to(REPO_ROOT)} (Equal_weight_t); observed Vmax from IBTrACS (scripts/ibtracs_utils.py)",
        notes="",
    )


def build() -> pd.DataFrame:
    return pd.DataFrame([synthesis_row(), knutson_row()])


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--out", type=Path, default=OUT_CSV)
    args = p.parse_args()
    df = build()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out, index=False)
    with pd.option_context("display.width", 200, "display.float_format", "{:.2f}".format):
        print(df[["row_id", "pct_per_c", "pct_per_c_lo", "pct_per_c_hi"]].to_string(index=False))
    print(f"wrote {args.out.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
