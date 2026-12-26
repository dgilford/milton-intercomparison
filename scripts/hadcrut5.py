"""HadCRUT5 global-mean surface temperature: ΔGMT between two periods.

Source: HadCRUT.5.0.2.0 analysis, global annual summary series (Morice et al. 2021), copied into the repo at
``data/inputs/observations/`` (downloaded 2026-12-04 from the Met Office Hadley Centre; download link in README.md).
Used for the ΔGMT of the track catalogs and of the SLP-based analog: ΔGMT_m = mean anomaly over the factual
period minus mean anomaly over the counterfactual period, both inclusive annual means.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
HADCRUT5_ANNUAL_CSV = REPO_ROOT / "data/inputs/observations/HadCRUT.5.0.2.0.analysis.summary_series.global.annual.csv"


def annual_series(path: Path = HADCRUT5_ANNUAL_CSV) -> pd.Series:
    """Global annual anomaly (°C, relative to 1961–1990) indexed by year."""
    df = pd.read_csv(path)
    return df.set_index("Time")["Anomaly (deg C)"].astype(float)


def delta_gmt(factual: tuple[int, int], counterfactual: tuple[int, int], path: Path = HADCRUT5_ANNUAL_CSV) -> float:
    """Mean HadCRUT5 anomaly over ``factual`` (inclusive years) minus that over ``counterfactual``."""
    s = annual_series(path)
    for a, b in (factual, counterfactual):
        if a not in s.index or b not in s.index:
            raise ValueError(f"HadCRUT5 series does not cover {a}–{b}")
    return float(s.loc[factual[0]:factual[1]].mean() - s.loc[counterfactual[0]:counterfactual[1]].mean())
