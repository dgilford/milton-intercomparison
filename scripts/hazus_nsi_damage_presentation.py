#!/usr/bin/env python3
"""Hazus-NSI damage model: attributable damage at +1.3 °C, by method.

Writes the method values used in Fig. 3 (data/outputs/hazus_nsi/hazus_nsi_damage_presentation_summary.csv) and a table of
the settings behind them. The sampling and the summary columns are in damage_attribution.py.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Final

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.constants import ASSUMED_GMT_WARMING_C
from scripts.damage_attribution import (
    AUTH_CSV,
    CSI_SAMPLES_CSV,
    DV_N_SAMPLES,
    DV_SEED,
    landfall_per_c_samples_by_method,
    method_damage,
    read_method_table,
    write_csv,
)
from scripts.hazus_nsi import LOSS_CURVE_CSV, LossModel, load_loss_model
from scripts.ibtracs_utils import observed_intensity_ms

DEFAULT_OUT_SUMMARY: Final = REPO_ROOT / "data/outputs/hazus_nsi/hazus_nsi_damage_presentation_summary.csv"
DEFAULT_OUT_ASSUMPTIONS: Final = REPO_ROOT / "data/intermediate/hazus_nsi/hazus_nsi_damage_presentation_assumptions.csv"

NOTES: Final = {
    "empirical_samples": "CSI: TCs synoptic headline landfall distribution normalized to m/s per °C, then rescaled to the common +{warming:g}°C assumption.",
    "normal_on_per_c": "Authoritative landfall mean and 1σ converted to m/s per °C using ΔGMT={delta_gmt:g}, then rescaled to the common +{warming:g}°C assumption.",
}


def build_summary(
    *,
    loss_model: LossModel,
    authoritative_csv: Path,
    csi_samples_csv: Path,
    assumed_warming_c: float,
    observed_landfall_ms: float,
    n_samples: int,
    seed: int,
) -> pd.DataFrame:
    """One row per method: its landfall ΔVmax samples and the Hazus-NSI damage they imply at ``assumed_warming_c``."""
    table = read_method_table(authoritative_csv)
    samples = landfall_per_c_samples_by_method(table=table, csi_samples_csv=csi_samples_csv, n_samples=n_samples, seed=seed)
    rows = []
    for method, (dv_per_c, source_kind, delta_gmt) in samples.items():
        d = method_damage(method=method, dv_per_c_samples=dv_per_c, source_kind=source_kind, model=loss_model,
                          assumed_warming_c=assumed_warming_c, observed_landfall_ms=observed_landfall_ms)
        rows.append({
            **d.identity,
            "hazus_nsi_base_total_billion_usd": float(loss_model.baseline_damage_billion_usd),
            **d.wind,
            **d.damage,
            "fraction_samples_outside_hazus_table": float(np.mean(d.outside)),
            "n_samples": d.n_samples,
            "notes": NOTES[source_kind].format(delta_gmt=delta_gmt, warming=assumed_warming_c),
        })
    return pd.DataFrame(rows)


def assumptions_table(*, loss_model: LossModel, assumed_warming_c: float, observed_landfall_ms: float, summary_csv: Path) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"item": "Current scope", "value": "Hazus-NSI landfall-only loss scaling"},
            {"item": "Normalization convention", "value": f"All methods converted to m/s per °C, then evaluated at +{assumed_warming_c:g}°C GMT warming"},
            {"item": "Event definition", "value": "Landfall / standardized pre-landfall comparison unless otherwise noted"},
            {"item": "Assumed GMT warming (°C)", "value": float(assumed_warming_c)},
            {"item": "Observed landfall wind (m/s)", "value": float(observed_landfall_ms)},
            {"item": "Base total loss (B$)", "value": float(loss_model.baseline_damage_billion_usd)},
            {"item": "Loss model", "value": "Hazus-NSI, interpolated in " + str(LOSS_CURVE_CSV.relative_to(REPO_ROOT))},
            {"item": "Primary summary CSV", "value": str(summary_csv.relative_to(REPO_ROOT))},
        ]
    )


def main() -> None:
    ap = argparse.ArgumentParser(description="Attributable damage at +1.3 °C under the Hazus-NSI model, by method.")
    ap.add_argument("--loss-curve-csv", type=Path, default=LOSS_CURVE_CSV, help="Tabulated Hazus-NSI loss model")
    ap.add_argument("--authoritative-csv", type=Path, default=AUTH_CSV, help="Method table")
    ap.add_argument("--csi-samples-csv", type=Path, default=CSI_SAMPLES_CSV, help="CSI: TCs Monte Carlo draws")
    ap.add_argument("--assumed-warming-c", type=float, default=ASSUMED_GMT_WARMING_C, help="Warming at which damage is reported (°C)")
    ap.add_argument("--n-samples", type=int, default=DV_N_SAMPLES, help="Normal draws per method (use the same value for IRIS-DM)")
    ap.add_argument("--seed", type=int, default=DV_SEED, help="Seed of the Normal draws (use the same value for IRIS-DM)")
    ap.add_argument("--out-summary", type=Path, default=DEFAULT_OUT_SUMMARY)
    ap.add_argument("--out-assumptions", type=Path, default=DEFAULT_OUT_ASSUMPTIONS)
    args = ap.parse_args()

    loss_model = load_loss_model(args.loss_curve_csv)
    observed_landfall_ms = observed_intensity_ms()["Landfall"]
    summary = build_summary(
        loss_model=loss_model,
        authoritative_csv=args.authoritative_csv,
        csi_samples_csv=args.csi_samples_csv,
        assumed_warming_c=args.assumed_warming_c,
        observed_landfall_ms=observed_landfall_ms,
        n_samples=args.n_samples,
        seed=args.seed,
    )
    write_csv(args.out_summary, summary)
    write_csv(args.out_assumptions, assumptions_table(
        loss_model=loss_model, assumed_warming_c=args.assumed_warming_c,
        observed_landfall_ms=observed_landfall_ms, summary_csv=args.out_summary))
    print(f"Wrote {args.out_summary}")
    print(f"Wrote {args.out_assumptions}")


if __name__ == "__main__":
    main()
