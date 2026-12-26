#!/usr/bin/env python3
"""
Check the Hazus-NSI loss curve against the revised loss table, fit the descriptive power law and draw the loss figure.

The damage chain interpolates ``data/outputs/hazus_nsi/hazus_loss_curve.csv`` (the revised model on a fine wind grid, written by
``scripts/hazus_nsi_loss_rebuild.py``); this script fails unless that curve reproduces the revised table at k = 0 ... 10 %.
The power law (loss ∝ wind_multiplier^p, fitted to k = 0 ... 10 %) is kept only as a description of the curve near the
observed wind (in-text number); no damage calculation uses it (``docs/CONVENTIONS.md``).

Default input: the revised table ``data/outputs/hazus_nsi/hazus_nsi_loss_revised.csv`` written by
``scripts/hazus_nsi_loss_rebuild.py`` (three revisions: manufactured housing included as H, UNKNOWN
assigned MSF1, 25.7 m/s sustained-wind threshold). ``--in-csv data/inputs/hazus_nsi/hazus_nsi_losses_by_material_delivered.csv``
reproduces the fit to the delivered table (C, M, S, W only).
"""
from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Final

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


DEFAULT_INPUT: Final = Path("data/outputs/hazus_nsi/hazus_nsi_loss_revised.csv")
DEFAULT_OUTFIG: Final = Path("figures/hazus_nsi_losses_recreated.pdf")
DEFAULT_OUTJSON: Final = Path("data/intermediate/hazus_nsi/hazus_nsi_loss_model_fit.json")
DEFAULT_LOSS_CURVE: Final = Path("data/outputs/hazus_nsi/hazus_loss_curve.csv")

ALL_MATERIALS: Final[list[str]] = ["C", "H", "M", "S", "W"]  # H (manufactured housing) only in the revised table
REQUIRED_MATERIALS: Final[list[str]] = ["C", "M", "S", "W"]
COLORS: Final[dict[str, str]] = {
    "C": "#4C72B0",  # blue
    "H": "#DD8452",  # orange
    "M": "#7F7F7F",  # gray
    "S": "#8C8C00",  # olive-ish
    "W": "#A32727",  # dark red
}


@dataclass(frozen=True)
class HazusNSILossFit:
    exponent_p: float
    base_total_usd: float
    base_by_material_usd: dict[str, float]

    def loss_multiplier(self, wind_multiplier: np.ndarray) -> np.ndarray:
        wind_multiplier = np.asarray(wind_multiplier, dtype=float)
        return np.power(wind_multiplier, self.exponent_p)


def _parse_wind_multiplier(scenario: str) -> float:
    s = str(scenario).strip()
    if s == "base":
        return 1.0
    if not s.startswith("base-") or not s.endswith("pct"):
        raise ValueError(f"Unrecognized scenario label: {scenario!r}")
    pct_str = s[len("base-") : -len("pct")].strip()
    pct = float(pct_str)
    return 1.0 - pct / 100.0


def materials_in(df: pd.DataFrame) -> list[str]:
    return [m for m in ALL_MATERIALS if m in df.columns]


def load_losses_csv(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    missing = [c for c in (["scenario"] + REQUIRED_MATERIALS) if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns in {path}: {missing}")
    df = df.copy()
    df["scenario"] = df["scenario"].astype(str).str.strip()
    df["wind_multiplier"] = df["scenario"].map(_parse_wind_multiplier)
    df["wind_delta_pct"] = (df["wind_multiplier"] - 1.0) * 100.0
    df["total_usd"] = df[materials_in(df)].sum(axis=1)
    return df.sort_values("wind_multiplier").reset_index(drop=True)


def fit_power_law(df: pd.DataFrame) -> HazusNSILossFit:
    base = df.loc[df["scenario"] == "base"]
    if len(base) != 1:
        raise ValueError("Expected exactly one 'base' row")
    base_total = float(base["total_usd"].iloc[0])
    base_by = {m: float(base[m].iloc[0]) for m in materials_in(df)}

    x = np.log(df["wind_multiplier"].to_numpy(dtype=float))
    y = np.log(df["total_usd"].to_numpy(dtype=float) / base_total)
    mask = np.isfinite(x) & np.isfinite(y) & (np.abs(x) > 0)
    if mask.sum() < 2:
        raise ValueError("Not enough points to fit exponent")
    p = float(np.dot(x[mask], y[mask]) / np.dot(x[mask], x[mask]))
    if not math.isfinite(p):
        raise ValueError("Fit produced non-finite exponent")

    return HazusNSILossFit(exponent_p=p, base_total_usd=base_total, base_by_material_usd=base_by)


def check_loss_curve(df: pd.DataFrame, curve_csv: Path) -> None:
    """Raise unless the loss curve's totals equal the revised table's at every scenario of the table."""
    curve = pd.read_csv(curve_csv)
    totals = curve.set_index(np.round(curve["wind_multiplier"], 6))["total_usd"]
    want = df.set_index(np.round(df["wind_multiplier"], 6))["total_usd"]
    missing = sorted(set(want.index) - set(totals.index))
    if missing:
        raise ValueError(f"{curve_csv} has no rows at wind multipliers {missing}")
    rel = np.abs(totals.loc[want.index].to_numpy() / want.to_numpy() - 1.0)
    if np.max(rel) > 1e-9:
        raise ValueError(f"{curve_csv} disagrees with the revised loss table (max relative difference {np.max(rel):.2e})")


def _format_billions(x_usd: float) -> str:
    return f"${x_usd/1e9:.0f} B"


def plot_recreated_figure(
    *,
    df: pd.DataFrame,
    fit: HazusNSILossFit,
    outpath: Path,
    title: str | None = None,
) -> None:
    outpath.parent.mkdir(parents=True, exist_ok=True)

    mats = materials_in(df)
    base = df.loc[df["scenario"] == "base"].iloc[0]
    base_by = np.array([float(base[m]) for m in mats], dtype=float)
    base_total = float(base["total_usd"])
    shares = base_by / base_total

    fig = plt.figure(figsize=(13.8, 7.2))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.35, 1.0], height_ratios=[1.0, 1.0], wspace=0.25, hspace=0.25)

    ax_a = fig.add_subplot(gs[:, 0])
    ax_a.axis("off")
    ax_a.text(
        0.02,
        0.95,
        "a)",
        transform=ax_a.transAxes,
        fontsize=18,
        va="top",
        ha="left",
    )
    ax_a.text(
        0.02,
        0.80,
        "Vulnerability curves panel not recreated:\nnot included in the provided CSV.",
        transform=ax_a.transAxes,
        fontsize=12,
        va="top",
        ha="left",
        color="0.35",
    )
    ax_a.text(
        0.02,
        0.62,
        f"Power-law fit for total losses (0 to -10 % wind):\nloss ∝ wind_multiplier^{fit.exponent_p:.3f}",
        transform=ax_a.transAxes,
        fontsize=12,
        va="top",
        ha="left",
        color="0.25",
    )

    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.text(0.02, 0.95, "b)", transform=ax_b.transAxes, fontsize=18, va="top", ha="left")
    ax_b.set_aspect("equal")
    wedges, _ = ax_b.pie(
        base_by,
        colors=[COLORS[m] for m in mats],
        startangle=90,
        counterclock=False,
        wedgeprops={"width": 0.55, "edgecolor": "white"},
    )
    if not (len(wedges) == len(mats) == len(shares)):  # zip(strict=True) is py3.10+; att env is py3.9
        raise ValueError(f"length mismatch: wedges={len(wedges)} materials={len(mats)} shares={len(shares)}")
    for w, m, frac in zip(wedges, mats, shares):
        ang = (w.theta2 + w.theta1) / 2.0
        r = 0.78
        x = r * math.cos(math.radians(ang))
        y = r * math.sin(math.radians(ang))
        ax_b.text(
            x,
            y,
            f"{m}\n{frac*100:.0f}%" if frac >= 0.03 else "",
            ha="center",
            va="center",
            fontsize=12,
            color="white",
            fontweight="bold",
        )
    ax_b.text(0, 0, _format_billions(base_total), ha="center", va="center", fontsize=18, fontweight="bold")

    ax_c = fig.add_subplot(gs[1, 1])
    ax_c.text(0.02, 0.98, "c)", transform=ax_c.transAxes, fontsize=18, va="top", ha="left")

    plot_df = df.copy()
    plot_df["label"] = plot_df["wind_delta_pct"].map(lambda v: "Base" if abs(v) < 1e-9 else f"{v:.0f}%")
    xs = np.arange(len(plot_df), dtype=float)

    bottom = np.zeros(len(plot_df), dtype=float)
    for m in mats:
        vals_b = plot_df[m].to_numpy(dtype=float) / 1e9
        ax_c.bar(xs, vals_b, bottom=bottom, color=COLORS[m], edgecolor="white", linewidth=0.5, label=m)
        bottom += vals_b

    ax_c.set_xticks(xs)
    ax_c.set_xticklabels(plot_df["label"].tolist(), rotation=0)
    ax_c.set_ylabel("Total loss (B$)")
    ax_c.set_xlabel("Wind scenario")
    ax_c.legend(loc="upper left", frameon=True)
    ax_c.set_ylim(0, max(70.0, float(bottom.max()) * 1.05))
    ax_c.grid(axis="y", color="0.9", linewidth=1)
    ax_c.set_axisbelow(True)

    if title:
        fig.suptitle(title, y=0.995, fontsize=14)

    fig.tight_layout()
    fig.savefig(outpath, dpi=250)
    plt.close(fig)


def write_fit_json(*, outpath: Path, fit: HazusNSILossFit, source_csv: Path) -> None:
    outpath.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "source_csv": str(source_csv),
        "materials": list(fit.base_by_material_usd),
        "exponent_p": fit.exponent_p,
        "use": "descriptive only (fit to 0 ... 10 % weaker winds); the damage chain interpolates data/outputs/hazus_nsi/hazus_loss_curve.csv",
        "base_total_usd": fit.base_total_usd,
        "base_total_billion_usd": fit.base_total_usd / 1e9,
        "base_by_material_usd": fit.base_by_material_usd,
        "base_by_material_billion_usd": {k: v / 1e9 for k, v in fit.base_by_material_usd.items()},
    }
    outpath.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser(description="Check the Hazus-NSI loss curve, fit the descriptive power law, draw the loss figure.")
    ap.add_argument("--in-csv", type=Path, default=DEFAULT_INPUT, help="Input CSV (default: data/outputs/hazus_nsi/hazus_nsi_loss_revised.csv)")
    ap.add_argument("--out-fig", type=Path, default=DEFAULT_OUTFIG, help="Output PDF figure")
    ap.add_argument("--out-json", type=Path, default=DEFAULT_OUTJSON, help="Output JSON fit summary")
    ap.add_argument("--loss-curve", type=Path, default=DEFAULT_LOSS_CURVE, help="Tabulated Hazus-NSI loss model to check")
    args = ap.parse_args()

    df = load_losses_csv(args.in_csv)
    if args.in_csv == DEFAULT_INPUT:
        check_loss_curve(df, args.loss_curve)
        print(f"{args.loss_curve} reproduces {args.in_csv} at every scenario")
    fit = fit_power_law(df)
    plot_recreated_figure(df=df, fit=fit, outpath=args.out_fig, title=None)
    write_fit_json(outpath=args.out_json, fit=fit, source_csv=args.in_csv)

    print(f"Wrote {args.out_fig}")
    print(f"Wrote {args.out_json}")
    print(f"Fit exponent p = {fit.exponent_p:.6f}")


if __name__ == "__main__":
    main()
