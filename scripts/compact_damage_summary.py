#!/usr/bin/env python3
"""Attributable damage at +1.3 °C in one table: both damage models, each method and the equal-weight synthesis.

Reads the method table, the two damage models and their presentation summaries; writes
data/outputs/synthesis/{compact_damage_summary,synthesis_damage}_1p3c.csv. The synthesis rows feed Figs. 3 and S18.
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
from scripts.damage_attribution import AUTH_CSV, check_same_wind_samples, method_row, read_method_table, write_csv
from scripts.hazus_nsi import LOSS_CURVE_CSV, load_loss_model
from scripts.ibtracs_utils import observed_intensity_ms
from scripts.iris_dm import load_iris_dm
from scripts.method_metadata import PRIMARY_METHODS, method_label

DEFAULT_HAZUS_NSI_SUMMARY_CSV: Final = REPO_ROOT / "data/outputs/hazus_nsi/hazus_nsi_damage_presentation_summary.csv"
DEFAULT_IRIS_FIT_JSON: Final = REPO_ROOT / "data/outputs/iris_dm/iris_dm_fit.json"
DEFAULT_IRIS_SUMMARY_CSV: Final = REPO_ROOT / "data/outputs/iris_dm/iris_dm_presentation_summary.csv"
DEFAULT_OUT_CSV: Final = REPO_ROOT / "data/outputs/synthesis/compact_damage_summary_1p3c.csv"


def build_compact_damage_summary(
    *,
    authoritative_csv: Path,
    hazus_nsi_loss_curve_csv: Path,
    hazus_nsi_summary_csv: Path,
    iris_fit_json: Path,
    iris_summary_csv: Path,
    assumed_warming_c: float,
    iris_extrapolation: str = "sigmoid",
) -> pd.DataFrame:
    """One row per method: damage at its mean ΔVmax under both models, with the p16 to p84 range of each model's samples."""
    table = read_method_table(authoritative_csv)
    hazus_nsi_model = load_loss_model(hazus_nsi_loss_curve_csv)
    iris_dm = load_iris_dm(iris_fit_json, extrapolation=iris_extrapolation)
    hazus_nsi_summary = read_method_table(hazus_nsi_summary_csv).set_index("method")
    iris_summary = read_method_table(iris_summary_csv).set_index("method")
    observed_landfall_ms = observed_intensity_ms()["Landfall"]

    rows: list[dict[str, float | str]] = []
    for method in PRIMARY_METHODS:
        r = method_row(table, method)
        dv_mean_ms = float(r["landfall_mean_ms"]) / float(r["gmt_change_c"]) * float(assumed_warming_c)
        dv_sigma_ms = float(r["landfall_sigma_ms"]) / float(r["gmt_change_c"]) * float(assumed_warming_c)
        at_mean = {"dv_abs_ms": np.asarray([dv_mean_ms], dtype=float), "observed_landfall_ms": float(observed_landfall_ms)}
        _, hazus_attr, _, _, hazus_outside = hazus_nsi_model.counterfactual_from_dv(**at_mean)
        _, iris_attr, iris_attr_pct, iris_percent_dv, iris_outside = iris_dm.counterfactual_from_dv(**at_mean)
        hazus_row = hazus_nsi_summary.loc[method]
        iris_row = iris_summary.loc[method]
        check_same_wind_samples(hazus_row, iris_row, method=method)

        rows.append(
            {
                "method": method,
                "label": method_label(method),
                "assumed_gmt_warming_c": float(assumed_warming_c),
                "observed_landfall_v_ms": float(observed_landfall_ms),
                "dv_mean_ms_at_1p3c": dv_mean_ms,
                "dv_sigma_ms_at_1p3c": dv_sigma_ms,
                "wind_change_1p3c_mean_pm_sigma_ms": f"{dv_mean_ms:.2f} ± {dv_sigma_ms:.2f}",
                "hazus_nsi_damage_central_definition": "D(mean ΔVmax)",
                "hazus_nsi_attributable_damage_central_billion_usd": float(hazus_attr[0]),
                "hazus_nsi_attributable_damage_p16_billion_usd": float(hazus_row["attributable_damage_p16_billion_usd"]),
                "hazus_nsi_attributable_damage_p84_billion_usd": float(hazus_row["attributable_damage_p84_billion_usd"]),
                "hazus_nsi_mean_outside_hazus_table": bool(hazus_outside[0]),
                "hazus_nsi_fraction_samples_outside_hazus_table": float(hazus_row["fraction_samples_outside_hazus_table"]),
                "hazus_nsi_attributable_damage_central_range_billion_usd": (
                    f"{float(hazus_attr[0]):.1f} "
                    f"({float(hazus_row['attributable_damage_p16_billion_usd']):.1f} to {float(hazus_row['attributable_damage_p84_billion_usd']):.1f})"
                ),
                "iris_dm_damage_central_definition": "D(mean ΔVmax)",
                "iris_dm_attributable_damage_central_billion_usd": float(iris_attr[0]),
                "iris_dm_attributable_damage_p16_billion_usd": float(iris_row["attributable_damage_p16_billion_usd"]),
                "iris_dm_attributable_damage_p84_billion_usd": float(iris_row["attributable_damage_p84_billion_usd"]),
                "iris_dm_attributable_damage_central_range_billion_usd": (
                    f"{float(iris_attr[0]):.1f} "
                    f"({float(iris_row['attributable_damage_p16_billion_usd']):.1f} to {float(iris_row['attributable_damage_p84_billion_usd']):.1f})"
                ),
                "iris_dm_counterfactual_percent_dv_at_mean": float(iris_percent_dv[0]),
                "iris_dm_attributable_fraction_pct_at_mean": float(iris_attr_pct[0]),
                "iris_dm_extrapolation_mode": iris_dm.extrapolation,
                "iris_dm_mean_outside_digitized_domain": bool(iris_outside[0]),
                "iris_dm_extrapolation_sigma_at_mean_billion_usd": float(iris_dm.extrapolation_sigma_billion_usd(iris_percent_dv)[0]),
                "iris_dm_fraction_samples_outside_digitized_domain": float(iris_row["fraction_samples_outside_digitized_domain"]),
            }
        )
    return pd.DataFrame(rows)


DEFAULT_SMALL_SAMPLE_CSV: Final = REPO_ROOT / "data/outputs/synthesis/meta_analysis/small_sample_summary.csv"
DEFAULT_SYNTHESIS_OUT_CSV: Final = REPO_ROOT / "data/outputs/synthesis/synthesis_damage_1p3c.csv"
SYNTHESIS_ESTIMATOR: Final = "Equal_weight_t"   # k = 5 equal weight, the main-text synthesis (docs/CONVENTIONS.md)


def build_synthesis_damage(
    *,
    small_sample_csv: Path,
    hazus_nsi_loss_curve_csv: Path,
    iris_fit_json: Path,
    assumed_warming_c: float,
    iris_extrapolation: str = "sigmoid",
    n_samples: int = 200_000,
    seed: int = 20261123,
) -> pd.DataFrame:
    """Attributable damage of the synthesis (equal weight, landfall) under both damage models at +assumed_warming_c.

    ΔVmax per °C is drawn from the synthesis's own sampling distribution, mu_synthesis_hat + se · t(k − 1), the
    distribution behind its 95 % interval, then scaled to +assumed_warming_c and pushed through each damage model
    (IRIS-DM: tabulated curve with emulator noise beyond ±20 %; Hazus-NSI: the tabulated model, interpolated).
    """
    from scipy import stats

    ss = pd.read_csv(small_sample_csv)
    r = ss[(ss.timestamp == "Landfall") & (ss.estimator == SYNTHESIS_ESTIMATOR)].iloc[0]
    k = int(r["k"])
    rng = np.random.default_rng(seed)
    dv_per_c = float(r["mu_synthesis_hat"]) + float(r["se"]) * stats.t(k - 1).rvs(size=n_samples, random_state=rng)
    dv_abs = dv_per_c * float(assumed_warming_c)
    observed_landfall_ms = observed_intensity_ms()["Landfall"]

    hazus_nsi_model = load_loss_model(hazus_nsi_loss_curve_csv)
    iris_dm = load_iris_dm(iris_fit_json, extrapolation=iris_extrapolation)
    q = lambda x, p: float(np.nanquantile(x, p))  # noqa: E731
    rows = []
    for name, model, model_rng in (("Hazus-NSI", hazus_nsi_model, None), ("IRIS-DM", iris_dm, np.random.default_rng(seed + 1))):
        _, attr, pct, _, outside = model.counterfactual_from_dv(dv_abs_ms=dv_abs, observed_landfall_ms=observed_landfall_ms, rng=model_rng)
        rows.append({
            "estimator": SYNTHESIS_ESTIMATOR, "damage_model": name, "assumed_gmt_warming_c": float(assumed_warming_c),
            "observed_landfall_v_ms": float(observed_landfall_ms), "baseline_damage_billion_usd": float(model.baseline_damage_billion_usd),
            "dv_per_c_central": float(r["mu_synthesis_hat"]), "dv_per_c_se": float(r["se"]), "t_df": k - 1,
            "damage_change_median_pct": q(pct, 0.5), "damage_change_p02p5_pct": q(pct, 0.025),
            "damage_change_p16_pct": q(pct, 0.16), "damage_change_p84_pct": q(pct, 0.84), "damage_change_p97p5_pct": q(pct, 0.975),
            "attributable_damage_median_billion_usd": q(attr, 0.5), "attributable_damage_p02p5_billion_usd": q(attr, 0.025),
            "attributable_damage_p97p5_billion_usd": q(attr, 0.975), "n_samples": int(n_samples),
            "fraction_samples_outside_iris_curve_domain": float(np.mean(outside)) if name == "IRIS-DM" else np.nan,
            "fraction_samples_outside_hazus_table": float(np.mean(outside)) if name == "Hazus-NSI" else np.nan,
        })
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Build a compact +1.3°C landfall damage summary table aligned to the main bar plot wind statistics."
    )
    ap.add_argument("--authoritative-csv", type=Path, default=AUTH_CSV)
    ap.add_argument("--hazus-nsi-loss-curve-csv", type=Path, default=LOSS_CURVE_CSV)
    ap.add_argument("--hazus-nsi-summary-csv", type=Path, default=DEFAULT_HAZUS_NSI_SUMMARY_CSV)
    ap.add_argument("--iris-fit-json", type=Path, default=DEFAULT_IRIS_FIT_JSON)
    ap.add_argument("--iris-summary-csv", type=Path, default=DEFAULT_IRIS_SUMMARY_CSV)
    ap.add_argument("--assumed-warming-c", type=float, default=ASSUMED_GMT_WARMING_C)
    ap.add_argument("--out-csv", type=Path, default=DEFAULT_OUT_CSV)
    ap.add_argument("--small-sample-csv", type=Path, default=DEFAULT_SMALL_SAMPLE_CSV)
    ap.add_argument("--synthesis-out-csv", type=Path, default=DEFAULT_SYNTHESIS_OUT_CSV)
    ap.add_argument("--iris-extrapolation", choices=["sigmoid", "clip"], default="sigmoid",
                    help="IRIS curve evaluation beyond the trusted ±20%% curve domain (must match the IRIS presentation run)")
    args = ap.parse_args()

    out = build_compact_damage_summary(
        authoritative_csv=args.authoritative_csv,
        hazus_nsi_loss_curve_csv=args.hazus_nsi_loss_curve_csv,
        hazus_nsi_summary_csv=args.hazus_nsi_summary_csv,
        iris_fit_json=args.iris_fit_json,
        iris_summary_csv=args.iris_summary_csv,
        assumed_warming_c=args.assumed_warming_c,
        iris_extrapolation=args.iris_extrapolation,
    )
    write_csv(args.out_csv, out)
    print(f"Wrote {args.out_csv}")
    syn = build_synthesis_damage(small_sample_csv=args.small_sample_csv, hazus_nsi_loss_curve_csv=args.hazus_nsi_loss_curve_csv,
                                 iris_fit_json=args.iris_fit_json, assumed_warming_c=args.assumed_warming_c,
                                 iris_extrapolation=args.iris_extrapolation)
    write_csv(args.synthesis_out_csv, syn)
    print(f"Wrote {args.synthesis_out_csv}")
    for _, s in syn.iterrows():
        print(f"  synthesis, {s.damage_model}: {s.damage_change_median_pct:.1f} % [{s.damage_change_p02p5_pct:.1f}, {s.damage_change_p97p5_pct:.1f}]")


if __name__ == "__main__":
    main()
