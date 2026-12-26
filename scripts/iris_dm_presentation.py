#!/usr/bin/env python3
"""IRIS-DM: attributable damage at +1.3 °C, by method, and a comparison with IRIS's own baselines and the Hazus-NSI model.

Each method's landfall ΔVmax (per °C, sampled from its mean and σ, or the CSI: TCs draws) is scaled to +1.3 °C and passed
through the IRIS-DM curve (iris_dm.py); the sampling and the summary columns are in damage_attribution.py. Writes the
method values used in Fig. 3 (data/outputs/iris_dm/iris_dm_presentation_summary.csv) and three supporting tables.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Final

import matplotlib.pyplot as plt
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
from scripts.iris_dm import IrisDM, load_iris_dm
from scripts.stats_utils import sample_summary


DEFAULT_FIT_JSON: Final = REPO_ROOT / "data/outputs/iris_dm/iris_dm_fit.json"
DEFAULT_IRIS_SUMMARY_JSON: Final = REPO_ROOT / "data/outputs/iris/milton_iris_inputs_summary.json"

DEFAULT_OUT_SUMMARY: Final = REPO_ROOT / "data/outputs/iris_dm/iris_dm_presentation_summary.csv"
DEFAULT_OUT_INFERENCE: Final = REPO_ROOT / "data/intermediate/iris_dm/iris_dm_baseline_inference.csv"
DEFAULT_OUT_SENSITIVITY: Final = REPO_ROOT / "data/intermediate/iris_dm/iris_dm_vs_hazus_nsi_sensitivity.csv"
DEFAULT_OUT_ASSUMPTIONS: Final = REPO_ROOT / "data/intermediate/iris_dm/iris_dm_assumptions.csv"
DEFAULT_OUT_SENSITIVITY_FIG: Final = REPO_ROOT / "figures/Milton_AttributableDamages_IRISDM_vs_HazusNSI_BaselineSensitivity.pdf"

IRIS_DELIVERED_PREINDUSTRIAL_DAMAGE_BILLION_USD: Final = 14.3
IRIS_DELIVERED_ATTRIBUTABLE_FRACTION_PCT: Final = 42.0


NOTES: Final = {
    "empirical_samples": "CSI: TCs sampled landfall distribution normalized to m/s per °C, then evaluated at +{warming:g}°C.",
    "normal_on_per_c": "Authoritative landfall mean and 1σ converted to m/s per °C using ΔGMT={delta_gmt:g}, then evaluated at +{warming:g}°C.",
}


def build_summary(
    *,
    damage_model: IrisDM,
    authoritative_csv: Path,
    csi_samples_csv: Path,
    assumed_warming_c: float,
    observed_landfall_ms: float,
    n_samples: int,
    seed: int,
) -> pd.DataFrame:
    """One row per method: its landfall ΔVmax samples and the IRIS-DM damage they imply at ``assumed_warming_c``."""
    table = read_method_table(authoritative_csv)
    samples = landfall_per_c_samples_by_method(table=table, csi_samples_csv=csi_samples_csv, n_samples=n_samples, seed=seed)
    rows = []
    for i, (method, (dv_per_c, source_kind, delta_gmt)) in enumerate(samples.items()):
        # The ΔVmax samples are the ones Hazus-NSI is given. The emulator noise beyond the curve has its own generator per method.
        d = method_damage(method=method, dv_per_c_samples=dv_per_c, source_kind=source_kind, model=damage_model,
                          assumed_warming_c=assumed_warming_c, observed_landfall_ms=observed_landfall_ms,
                          model_rng=np.random.default_rng(seed + 10_000 + i))
        percent_dv = sample_summary(d.percent_dv)
        rows.append({
            **d.identity,
            "iris_dm_baseline_damage_billion_usd": float(damage_model.baseline_damage_billion_usd),
            **d.wind,
            "counterfactual_percent_dv_mean": percent_dv["mean"],
            "counterfactual_percent_dv_sigma": percent_dv["sigma"],
            **d.damage,
            "n_samples": d.n_samples,
            "iris_dm_extrapolation_mode": damage_model.extrapolation,
            "fraction_samples_outside_digitized_domain": float(np.mean(d.outside)),
            "mean_dv_outside_digitized_domain": bool(damage_model.outside_domain(percent_dv["mean"])),
            "extrapolation_sigma_at_mean_billion_usd": float(damage_model.extrapolation_sigma_billion_usd(percent_dv["mean"])),
            "notes": NOTES[source_kind].format(delta_gmt=delta_gmt, warming=assumed_warming_c),
        })
    return pd.DataFrame(rows)


def _load_iris_native_baselines(summary_json: Path, *, observed_landfall_ms: float, assumed_warming_c: float) -> pd.DataFrame:
    payload = json.loads(summary_json.read_text())
    rows: list[dict[str, Any]] = []
    for name, container, label in [
        ("IRIS authoritative same-return-period", "return_period_summaries", "Authoritative same-RP"),
        ("IRIS anchor-box (sensitivity)", "anchor_box_summaries", "Anchor-box (sensitivity)"),
        ("IRIS realized points", "csv_summaries", "Realized-point mean"),
    ]:
        delta = (((payload.get(container) or {}).get("vmax_landfall") or {}).get("delta_factual_minus_counterfactual") or {})
        dv_abs_ms = float(delta["mean"])
        percent_dv = -100.0 * dv_abs_ms / float(observed_landfall_ms)
        rows.append(
            {
                "baseline_case": name,
                "display_label": label,
                "source": f"{container}.vmax_landfall.delta_factual_minus_counterfactual",
                "dv_abs_ms": dv_abs_ms,
                "dv_sigma_ms": float(delta.get("se")) if delta.get("se") is not None else np.nan,
                "dv_per_c_ms": dv_abs_ms / float(assumed_warming_c),
                "counterfactual_percent_dv": percent_dv,
            }
        )
    return pd.DataFrame(rows)


def _iris_delivered_implied_row(*, damage_model: IrisDM, observed_landfall_ms: float, assumed_warming_c: float) -> dict[str, Any]:
    percent_dv = float(damage_model.inverse_percent_dv(IRIS_DELIVERED_PREINDUSTRIAL_DAMAGE_BILLION_USD))
    dv_abs_ms = -percent_dv * float(observed_landfall_ms) / 100.0
    return {
        "baseline_case": "IRIS-DM delivered headline implied",
        "display_label": "IRIS-DM headline implied",
        "source": "Delivered IRIS-DM headline + fitted IRIS-DM curve inverse",
        "dv_abs_ms": dv_abs_ms,
        "dv_sigma_ms": np.nan,
        "dv_per_c_ms": dv_abs_ms / float(assumed_warming_c),
        "counterfactual_percent_dv": percent_dv,
    }


def _apply_iris_dm(df: pd.DataFrame, *, damage_model: IrisDM, observed_landfall_ms: float) -> pd.DataFrame:
    out = df.copy()
    cf, attr, pct, pct_dv, outside = damage_model.counterfactual_from_dv(
        dv_abs_ms=out["dv_abs_ms"].to_numpy(dtype=float), observed_landfall_ms=observed_landfall_ms)
    out["damage_model"] = "IRIS-DM"
    out["outside_digitized_domain"] = outside
    out["baseline_damage_billion_usd"] = float(damage_model.baseline_damage_billion_usd)
    out["counterfactual_damage_billion_usd"] = cf
    out["attributable_damage_billion_usd"] = attr
    out["attributable_fraction_pct"] = pct
    out["counterfactual_percent_dv"] = pct_dv
    return out


def _apply_hazus_nsi_model(df: pd.DataFrame, *, hazus_nsi_model: LossModel, observed_landfall_ms: float) -> pd.DataFrame:
    """The same baselines under Hazus-NSI. ``outside_digitized_domain`` describes the IRIS-DM curve and stays empty."""
    out = df.copy()
    cf, attr, pct, _, _ = hazus_nsi_model.counterfactual_from_dv(
        dv_abs_ms=out["dv_abs_ms"].to_numpy(dtype=float), observed_landfall_ms=observed_landfall_ms)
    out["damage_model"] = "Hazus-NSI"
    out["baseline_damage_billion_usd"] = float(hazus_nsi_model.baseline_damage_billion_usd)
    out["counterfactual_damage_billion_usd"] = cf
    out["attributable_damage_billion_usd"] = attr
    out["attributable_fraction_pct"] = pct
    return out


def _plot_model_sensitivity(df: pd.DataFrame, *, outpath: Path) -> None:
    outpath.parent.mkdir(parents=True, exist_ok=True)
    display_order = [
        "Authoritative same-RP",
        "Anchor-box (sensitivity)",
        "Realized-point mean",
        "IRIS-DM headline implied",
    ]
    model_order = ["IRIS-DM", "Hazus-NSI"]
    pivot = (
        df.pivot(index="display_label", columns="damage_model", values="attributable_damage_billion_usd")
        .reindex(display_order)
        .reindex(columns=model_order)
    )

    fig, ax = plt.subplots(figsize=(8.8, 5.2))
    xs = np.arange(len(pivot), dtype=float)
    width = 0.36
    ax.bar(xs - width / 2.0, pivot["IRIS-DM"], width=width, color="slategrey", edgecolor="white", linewidth=0.8, label="IRIS-DM")
    ax.bar(xs + width / 2.0, pivot["Hazus-NSI"], width=width, color="#9A6324", edgecolor="white", linewidth=0.8, label="Hazus-NSI")
    ax.set_xticks(xs)
    ax.set_xticklabels(pivot.index.tolist(), rotation=15, ha="right")
    ax.set_ylabel("Attributable damage (B$)")
    ax.set_title("Damage-model sensitivity for IRIS landfall baselines")
    ax.grid(axis="y", color="0.9")
    ax.set_axisbelow(True)
    ax.legend(frameon=True)
    fig.tight_layout()
    fig.savefig(outpath, dpi=250)
    plt.close(fig)


def assumptions_table(
    *,
    assumed_warming_c: float,
    observed_landfall_ms: float,
    summary_csv: Path,
    inference_csv: Path,
    sensitivity_csv: Path,
    damage_model: IrisDM,
) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"item": "Current scope", "value": "IRIS-DM reconstruction and landfall-only propagation"},
            {"item": "Trusted curve domain (% ΔVmax)", "value": f"{damage_model.domain_percent[0]:g} to {damage_model.domain_percent[1]:g}"},
            {"item": "Evaluation beyond trusted curve domain", "value": damage_model.describe_extrapolation()},
            {"item": "Normalization convention", "value": f"All methods converted to m/s per °C, then evaluated at +{assumed_warming_c:g}°C GMT warming"},
            {"item": "Primary baseline", "value": "Authoritative intercomparison CSV (IRIS same-return-period landfall row)"},
            {"item": "IRIS-DM delivered headline", "value": "Observed 24.9 B, pre-industrial 14.3 B, attributable fraction 42%"},
            {"item": "Observed landfall wind (m/s)", "value": float(observed_landfall_ms)},
            {"item": "Assumed GMT warming (°C)", "value": float(assumed_warming_c)},
            {"item": "Primary summary CSV", "value": str(summary_csv.relative_to(REPO_ROOT))},
            {"item": "Baseline inference CSV", "value": str(inference_csv.relative_to(REPO_ROOT))},
            {"item": "IRIS-DM vs Hazus-NSI sensitivity CSV", "value": str(sensitivity_csv.relative_to(REPO_ROOT))},
        ]
    )


def main() -> None:
    ap = argparse.ArgumentParser(description="Attributable damage at +1.3 °C under IRIS-DM, by method, and the baseline comparisons.")
    ap.add_argument("--fit-json", type=Path, default=DEFAULT_FIT_JSON, help="IRIS-DM fit JSON")
    ap.add_argument("--authoritative-csv", type=Path, default=AUTH_CSV, help="Method table")
    ap.add_argument("--iris-summary-json", type=Path, default=DEFAULT_IRIS_SUMMARY_JSON, help="IRIS summary JSON")
    ap.add_argument("--hazus-nsi-loss-curve-csv", type=Path, default=LOSS_CURVE_CSV, help="Tabulated Hazus-NSI loss model")
    ap.add_argument("--csi-samples-csv", type=Path, default=CSI_SAMPLES_CSV, help="CSI: TCs Monte Carlo draws")
    ap.add_argument("--n-samples", type=int, default=DV_N_SAMPLES, help="Normal draws per method (use the same value for Hazus-NSI)")
    ap.add_argument("--seed", type=int, default=DV_SEED, help="Seed of the Normal draws (use the same value for Hazus-NSI)")
    ap.add_argument("--assumed-warming-c", type=float, default=ASSUMED_GMT_WARMING_C, help="Shared GMT warming assumption")
    ap.add_argument("--out-summary", type=Path, default=DEFAULT_OUT_SUMMARY, help="Primary summary CSV")
    ap.add_argument("--out-inference", type=Path, default=DEFAULT_OUT_INFERENCE, help="Baseline inference CSV")
    ap.add_argument("--out-sensitivity", type=Path, default=DEFAULT_OUT_SENSITIVITY, help="IRIS-DM vs Hazus-NSI sensitivity CSV")
    ap.add_argument("--out-assumptions", type=Path, default=DEFAULT_OUT_ASSUMPTIONS, help="Assumptions CSV")
    ap.add_argument("--out-sensitivity-fig", type=Path, default=DEFAULT_OUT_SENSITIVITY_FIG, help="Model sensitivity figure")
    ap.add_argument("--extrapolation", choices=["sigmoid", "clip"], default="sigmoid",
                    help="How to evaluate beyond the trusted curve domain (±20%%, the IRIS team's tabulated curve; see scripts/iris_dm.py)")
    args = ap.parse_args()

    damage_model = load_iris_dm(args.fit_json, extrapolation=args.extrapolation)
    hazus_nsi_model = load_loss_model(args.hazus_nsi_loss_curve_csv)
    observed_landfall_ms = observed_intensity_ms()["Landfall"]

    summary = build_summary(
        damage_model=damage_model,
        authoritative_csv=args.authoritative_csv,
        csi_samples_csv=args.csi_samples_csv,
        assumed_warming_c=args.assumed_warming_c,
        observed_landfall_ms=observed_landfall_ms,
        n_samples=args.n_samples,
        seed=args.seed,
    )
    write_csv(args.out_summary, summary)

    # IRIS's own landfall changes (three definitions) and the one implied by its delivered headline, under both models.
    baselines = pd.concat(
        [
            _load_iris_native_baselines(args.iris_summary_json, observed_landfall_ms=observed_landfall_ms, assumed_warming_c=args.assumed_warming_c),
            pd.DataFrame([_iris_delivered_implied_row(damage_model=damage_model, observed_landfall_ms=observed_landfall_ms, assumed_warming_c=args.assumed_warming_c)]),
        ],
        ignore_index=True,
    )
    under_iris_dm = _apply_iris_dm(baselines, damage_model=damage_model, observed_landfall_ms=observed_landfall_ms)
    under_hazus_nsi = _apply_hazus_nsi_model(baselines, hazus_nsi_model=hazus_nsi_model, observed_landfall_ms=observed_landfall_ms)

    inference = under_iris_dm.copy()
    inference["counterfactual_damage_minus_iris_delivered_preindustrial_billion_usd"] = (
        inference["counterfactual_damage_billion_usd"] - IRIS_DELIVERED_PREINDUSTRIAL_DAMAGE_BILLION_USD
    )
    inference["attributable_fraction_minus_iris_delivered_pct_points"] = (
        inference["attributable_fraction_pct"] - IRIS_DELIVERED_ATTRIBUTABLE_FRACTION_PCT
    )
    write_csv(args.out_inference, inference)

    sensitivity = pd.concat([under_iris_dm, under_hazus_nsi], ignore_index=True)
    write_csv(args.out_sensitivity, sensitivity)
    _plot_model_sensitivity(sensitivity, outpath=args.out_sensitivity_fig)

    write_csv(args.out_assumptions, assumptions_table(
        assumed_warming_c=args.assumed_warming_c,
        observed_landfall_ms=observed_landfall_ms,
        summary_csv=args.out_summary,
        inference_csv=args.out_inference,
        sensitivity_csv=args.out_sensitivity,
        damage_model=damage_model,
    ))

    print(f"Wrote {args.out_summary}")
    print(f"Wrote {args.out_inference}")
    print(f"Wrote {args.out_sensitivity}")
    print(f"Wrote {args.out_assumptions}")
    print(f"Wrote {args.out_sensitivity_fig}")


if __name__ == "__main__":
    main()
