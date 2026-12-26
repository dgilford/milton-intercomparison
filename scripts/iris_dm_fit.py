#!/usr/bin/env python3
"""
Build the IRIS Milton damage-vs-ΔVmax curve used by ``scripts/iris_dm.py``.

Primary source: the IRIS team's tabulated run over −20 % to +20 % ΔVmax at 1 % steps
(``data/inputs/iris_dm/iris_dm_damage_curve.csv``). When that CSV is
present it *is* the interpolation curve, and the baseline damage is its 0 % value.

The delivered ±10 % figure panels are also digitized, as a QC record: the digitized
grid is stored as ``digitized_interpolation_curve`` and its difference from the tabulated values is reported in
``qc``. ``--no-tabulated`` gives the digitized-only fit.
"""
from __future__ import annotations

import argparse
import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Final

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image


ABS_PANEL_DEFAULT: Final = Path("data/inputs/iris_dm/iris_dm_figure_damage_change.png")
PCT_PANEL_DEFAULT: Final = Path("data/inputs/iris_dm/iris_dm_figure_percent_damage_change.png")
DESCRIPTION_DEFAULT: Final = Path("data/inputs/iris_dm/iris_dm_description.pdf")
TABULATED_DEFAULT: Final = Path("data/inputs/iris_dm/iris_dm_damage_curve.csv")

OUT_JSON_DEFAULT: Final = Path("data/outputs/iris_dm/iris_dm_fit.json")
OUT_POINTS_DEFAULT: Final = Path("data/intermediate/iris_dm/iris_dm_digitized_points.csv")
OUT_FIG_DEFAULT: Final = Path("figures/IRIS_DM_DigitizedFit.pdf")

BASELINE_DAMAGE_BILLION_USD: Final = 24.9
PREINDUSTRIAL_DAMAGE_BILLION_USD: Final = 14.3
ATTRIBUTABLE_FRACTION_PCT: Final = 42.0


@dataclass(frozen=True)
class PlotGeometry:
    x_min_percent: float
    x_max_percent: float
    plot_left_px: float
    plot_right_px: float
    plot_top_px: float
    plot_bottom_px: float
    x_grid_px: list[float]
    y_grid_px: list[float]
    y_grid_values: list[float]


def _luminance(rgb: np.ndarray) -> np.ndarray:
    return 0.2126 * rgb[:, :, 0] + 0.7152 * rgb[:, :, 1] + 0.0722 * rgb[:, :, 2]


def _cluster_centers(indices: np.ndarray) -> list[float]:
    if indices.size == 0:
        return []
    groups: list[list[int]] = [[int(indices[0])]]
    for idx in indices[1:]:
        if int(idx) <= groups[-1][-1] + 2:
            groups[-1].append(int(idx))
        else:
            groups.append([int(idx)])
    return [float(np.mean(g)) for g in groups]


def _detect_line_positions(img_rgb: np.ndarray) -> tuple[list[float], list[float]]:
    lum = _luminance(img_rgb)
    dark = lum < 200.0
    row_counts = dark.sum(axis=1)
    col_counts = dark.sum(axis=0)
    row_idx = np.where(row_counts >= 0.65 * float(row_counts.max()))[0]
    col_idx = np.where(col_counts >= 0.65 * float(col_counts.max()))[0]
    return _cluster_centers(row_idx), _cluster_centers(col_idx)


def _geometry_for_panel(panel_name: str, img_rgb: np.ndarray) -> PlotGeometry:
    row_centers, col_centers = _detect_line_positions(img_rgb)
    if len(row_centers) < 7 or len(col_centers) < 11:
        raise ValueError(f"Could not detect enough grid lines for {panel_name}")

    plot_top, plot_bottom = row_centers[0], row_centers[-1]
    plot_left, plot_right = col_centers[0], col_centers[-1]
    x_grid = col_centers[1:-1]

    if panel_name == "absolute_damage":
        y_grid = row_centers[1:-1]
        y_grid_values = [50.0, 40.0, 30.0, 20.0, 10.0]
    elif panel_name == "damage_change_pct":
        y_grid = row_centers[1:-1]
        y_grid_values = [100.0, 75.0, 50.0, 25.0, 0.0, -25.0, -50.0]
    else:
        raise ValueError(f"Unknown panel_name: {panel_name!r}")

    return PlotGeometry(
        x_min_percent=-10.0,
        x_max_percent=10.0,
        plot_left_px=plot_left,
        plot_right_px=plot_right,
        plot_top_px=plot_top,
        plot_bottom_px=plot_bottom,
        x_grid_px=x_grid,
        y_grid_px=y_grid,
        y_grid_values=y_grid_values,
    )


def _blue_mask(img_rgb: np.ndarray) -> np.ndarray:
    r = img_rgb[:, :, 0].astype(int)
    g = img_rgb[:, :, 1].astype(int)
    b = img_rgb[:, :, 2].astype(int)
    return (b > 140) & (g > 80) & (r < 140) & ((b - r) > 40)


def _x_to_percent(x_px: np.ndarray, geom: PlotGeometry) -> np.ndarray:
    x0 = float(geom.x_grid_px[0])
    x1 = float(geom.x_grid_px[-1])
    frac = (np.asarray(x_px, dtype=float) - x0) / (x1 - x0)
    return geom.x_min_percent + frac * (geom.x_max_percent - geom.x_min_percent)


def _digitize_curve(img_rgb: np.ndarray, geom: PlotGeometry) -> pd.DataFrame:
    mask = _blue_mask(img_rgb)
    ys, xs = np.where(mask)
    in_plot = (
        (xs > int(round(geom.plot_left_px)) + 2)
        & (xs < int(round(geom.plot_right_px)) - 2)
        & (ys > int(round(geom.plot_top_px)) + 2)
        & (ys < int(round(geom.plot_bottom_px)) - 2)
    )
    ys = ys[in_plot]
    xs = xs[in_plot]
    if xs.size == 0:
        raise ValueError("No curve pixels found inside plot box")

    df = pd.DataFrame({"x_px": xs.astype(float), "y_px": ys.astype(float)})
    grouped = df.groupby("x_px", as_index=False)["y_px"].median().sort_values("x_px").reset_index(drop=True)
    grouped["x_percent"] = _x_to_percent(grouped["x_px"].to_numpy(dtype=float), geom)
    grouped = grouped.loc[(grouped["x_percent"] >= -10.2) & (grouped["x_percent"] <= 10.2)].copy()
    grouped["x_percent"] = grouped["x_percent"].astype(float)
    return grouped.reset_index(drop=True)


def _raw_value_from_geometry(y_px: np.ndarray, geom: PlotGeometry) -> np.ndarray:
    y_px = np.asarray(y_px, dtype=float)
    y_lines = np.asarray(geom.y_grid_px, dtype=float)
    y_values = np.asarray(geom.y_grid_values, dtype=float)
    return np.interp(y_px, y_lines, y_values)


def _anchor_absolute_curve(df: pd.DataFrame, geom: PlotGeometry) -> tuple[pd.DataFrame, float]:
    out = df.copy()
    out["damage_billion_usd_raw"] = _raw_value_from_geometry(out["y_px"].to_numpy(dtype=float), geom)
    damage_at_zero_raw = float(np.interp(0.0, out["x_percent"], out["damage_billion_usd_raw"]))
    shift = BASELINE_DAMAGE_BILLION_USD - damage_at_zero_raw
    out["damage_billion_usd"] = out["damage_billion_usd_raw"] + shift
    out["damage_billion_usd"] = np.maximum.accumulate(out["damage_billion_usd"].to_numpy(dtype=float))
    out["damage_change_pct_derived"] = 100.0 * (out["damage_billion_usd"] - BASELINE_DAMAGE_BILLION_USD) / BASELINE_DAMAGE_BILLION_USD
    return out, shift


def _attach_percent_values(df: pd.DataFrame, geom: PlotGeometry) -> pd.DataFrame:
    out = df.copy()
    out["damage_change_pct_digitized"] = _raw_value_from_geometry(out["y_px"].to_numpy(dtype=float), geom)
    return out


def _interp_monotone(x_new: np.ndarray, *, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    y_interp = np.interp(x_new, x, y)
    return np.maximum.accumulate(y_interp)


def load_tabulated_curve(path: Path) -> pd.DataFrame:
    """The IRIS team's tabulated curve: columns dVmaxPercent, Damage (B$), dDamagePercent; strictly increasing in both."""
    df = pd.read_csv(path)
    missing = {"dVmaxPercent", "Damage"} - set(df.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)}")
    df = df.sort_values("dVmaxPercent").reset_index(drop=True)
    x = df["dVmaxPercent"].to_numpy(dtype=float)
    y = df["Damage"].to_numpy(dtype=float)
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(y))):
        raise ValueError(f"{path}: non-finite values")
    if not (np.all(np.diff(x) > 0) and np.all(np.diff(y) > 0)):
        raise ValueError(f"{path}: curve must be strictly increasing")
    if not np.any(np.isclose(x, 0.0)):
        raise ValueError(f"{path}: no 0 % row to anchor the baseline")
    return df


def _plot_fit(
    *,
    anchored_abs: pd.DataFrame,
    pct_digitized: pd.DataFrame,
    grid_x: np.ndarray,
    grid_damage: np.ndarray,
    outpath: Path,
    tabulated: pd.DataFrame | None = None,
) -> None:
    outpath.parent.mkdir(parents=True, exist_ok=True)
    derived_pct = 100.0 * (grid_damage - BASELINE_DAMAGE_BILLION_USD) / BASELINE_DAMAGE_BILLION_USD

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8))
    ax = axes[0]
    if tabulated is not None:
        ax.plot(tabulated["dVmaxPercent"], tabulated["Damage"], "o-", color="#d62728", ms=3, linewidth=1.2,
                label="Tabulated (IRIS team; used)")
    ax.plot(grid_x, grid_damage, color="#1f77b4", linewidth=2.2, label="Digitized ±10 % figure (QC only)" if tabulated is not None else "Anchored emulator")
    ax.scatter(
        anchored_abs["x_percent"],
        anchored_abs["damage_billion_usd"],
        color="black",
        s=10,
        alpha=0.75,
        label="Digitized curve",
    )
    ax.axvline(0.0, color="0.85", linewidth=1)
    ax.axhline(BASELINE_DAMAGE_BILLION_USD, color="0.85", linewidth=1)
    ax.set_xlabel("ΔVmax (%)")
    ax.set_ylabel("Damage (B$)")
    ax.set_title("IRIS-DM")
    ax.grid(color="0.9")
    ax.legend(frameon=True, loc="upper left")

    ax = axes[1]
    if tabulated is not None and "dDamagePercent" in tabulated:
        ax.plot(tabulated["dVmaxPercent"], tabulated["dDamagePercent"], "o-", color="#d62728", ms=3, linewidth=1.2,
                label="Tabulated (IRIS team)")
    ax.plot(grid_x, derived_pct, color="#1f77b4", linewidth=2.2, label="Derived from anchored emulator")
    ax.scatter(
        pct_digitized["x_percent"],
        pct_digitized["damage_change_pct_digitized"],
        color="black",
        s=10,
        alpha=0.75,
        label="Digitized check panel",
    )
    ax.axhline(0.0, color="0.85", linewidth=1)
    ax.axvline(0.0, color="0.85", linewidth=1)
    ax.set_xlabel("ΔVmax (%)")
    ax.set_ylabel("ΔDamage (%)")
    ax.set_title("Percent-change consistency check")
    ax.grid(color="0.9")
    ax.legend(frameon=True, loc="upper left")

    fig.tight_layout()
    fig.savefig(outpath, dpi=250)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description="Digitize and fit the staged IRIS Milton damage-model curves.")
    ap.add_argument("--abs-panel", type=Path, default=ABS_PANEL_DEFAULT, help="Absolute-damage PNG")
    ap.add_argument("--pct-panel", type=Path, default=PCT_PANEL_DEFAULT, help="Percent-damage PNG")
    ap.add_argument("--description-pdf", type=Path, default=DESCRIPTION_DEFAULT, help="Method description PDF")
    ap.add_argument("--tabulated-csv", type=Path, default=TABULATED_DEFAULT,
                    help="The IRIS team's tabulated curve (used as the interpolation curve when present)")
    ap.add_argument("--no-tabulated", action="store_true", help="Ignore the tabulated curve (digitized-only fit)")
    ap.add_argument("--out-json", type=Path, default=OUT_JSON_DEFAULT, help="Output fit JSON")
    ap.add_argument("--out-points", type=Path, default=OUT_POINTS_DEFAULT, help="Output digitized points CSV")
    ap.add_argument("--out-fig", type=Path, default=OUT_FIG_DEFAULT, help="Output diagnostic figure")
    args = ap.parse_args()

    abs_img = np.asarray(Image.open(args.abs_panel).convert("RGB"))
    pct_img = np.asarray(Image.open(args.pct_panel).convert("RGB"))

    geom_abs = _geometry_for_panel("absolute_damage", abs_img)
    geom_pct = _geometry_for_panel("damage_change_pct", pct_img)

    abs_digitized = _digitize_curve(abs_img, geom_abs)
    pct_digitized = _attach_percent_values(_digitize_curve(pct_img, geom_pct), geom_pct)
    anchored_abs, vertical_shift = _anchor_absolute_curve(abs_digitized, geom_abs)

    pct_on_abs = np.interp(
        pct_digitized["x_percent"].to_numpy(dtype=float),
        anchored_abs["x_percent"].to_numpy(dtype=float),
        anchored_abs["damage_change_pct_derived"].to_numpy(dtype=float),
    )
    qc_diff = pct_on_abs - pct_digitized["damage_change_pct_digitized"].to_numpy(dtype=float)

    grid_x = np.linspace(-10.0, 10.0, 801)
    grid_damage = _interp_monotone(
        grid_x,
        x=anchored_abs["x_percent"].to_numpy(dtype=float),
        y=anchored_abs["damage_billion_usd"].to_numpy(dtype=float),
    )

    combined_points = pd.concat(
        [
            anchored_abs.assign(panel="absolute_damage"),
            pct_digitized.assign(panel="damage_change_pct"),
        ],
        ignore_index=True,
        sort=False,
    )
    args.out_points.parent.mkdir(parents=True, exist_ok=True)
    combined_points.to_csv(args.out_points, index=False)

    tab = None if args.no_tabulated else (load_tabulated_curve(args.tabulated_csv) if args.tabulated_csv.exists() else None)
    if tab is None:
        curve_x, curve_y = grid_x, grid_damage
        baseline = BASELINE_DAMAGE_BILLION_USD
        curve_source = "digitized ±10 % figure panels"
    else:
        curve_x = tab["dVmaxPercent"].to_numpy(dtype=float)
        curve_y = tab["Damage"].to_numpy(dtype=float)
        baseline = float(curve_y[np.isclose(curve_x, 0.0)][0])
        curve_source = f"tabulated: {args.tabulated_csv}"

    payload = {
        "source_files": {
            "absolute_panel_png": str(args.abs_panel),
            "percent_panel_png": str(args.pct_panel),
            "description_pdf": str(args.description_pdf),
            **({"tabulated_csv": str(args.tabulated_csv)} if tab is not None else {}),
        },
        "interpolation_curve_source": curve_source,
        "baseline_damage_billion_usd": baseline,
        "baseline_damage_billion_usd_delivered_headline": BASELINE_DAMAGE_BILLION_USD,
        "preindustrial_damage_billion_usd_delivered": PREINDUSTRIAL_DAMAGE_BILLION_USD,
        "attributable_fraction_pct_delivered": ATTRIBUTABLE_FRACTION_PCT,
        "absolute_panel_geometry": asdict(geom_abs),
        "percent_panel_geometry": asdict(geom_pct),
        "digitized_points_csv": str(args.out_points),
        "anchoring": {
            "constraint": "damage_billion_usd(0%) = 24.9 B, the delivered headline damage",
            "vertical_shift_billion_usd": vertical_shift,
        },
        "interpolation_curve": {
            "x_percent": curve_x.tolist(),
            "damage_billion_usd": curve_y.tolist(),
        },
        "digitized_interpolation_curve": {
            "x_percent": grid_x.tolist(),
            "damage_billion_usd": grid_damage.tolist(),
        },
        "qc": {
            "percent_panel_rmse_pct_points": float(np.sqrt(np.mean(qc_diff**2))),
            "percent_panel_max_abs_diff_pct_points": float(np.max(np.abs(qc_diff))),
            "damage_at_zero_billion_usd": float(np.interp(0.0, grid_x, grid_damage)),
            "damage_at_minus10pct_billion_usd": float(np.interp(-10.0, grid_x, grid_damage)),
            "damage_at_plus10pct_billion_usd": float(np.interp(10.0, grid_x, grid_damage)),
        },
    }
    if tab is not None:
        # Digitized vs tabulated over the digitized panels' reliable range (±9.5 %) and at its ±10 % ends (gridline artifacts).
        inner = np.abs(curve_x) <= 9.5
        dig_on_tab = np.interp(curve_x, grid_x, grid_damage)
        diff = dig_on_tab - curve_y
        payload["qc"].update({
            "digitized_minus_tabulated_rmse_billion_usd_within_9p5pct": float(np.sqrt(np.mean(diff[inner] ** 2))),
            "digitized_minus_tabulated_max_abs_billion_usd_within_9p5pct": float(np.max(np.abs(diff[inner]))),
            "digitized_minus_tabulated_at_minus10pct_billion_usd": float(diff[np.isclose(curve_x, -10.0)][0]),
            "digitized_minus_tabulated_at_plus10pct_billion_usd": float(diff[np.isclose(curve_x, 10.0)][0]),
        })
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")

    _plot_fit(
        anchored_abs=anchored_abs,
        pct_digitized=pct_digitized,
        grid_x=grid_x,
        grid_damage=grid_damage,
        outpath=args.out_fig,
        tabulated=tab,
    )

    print(f"Wrote {args.out_points}")
    print(f"Wrote {args.out_json}")
    print(f"Wrote {args.out_fig}")
    print(f"QC RMSE against percent panel = {payload['qc']['percent_panel_rmse_pct_points']:.3f} pct-points")
    print(f"Interpolation curve: {curve_source}; baseline {baseline:g} B$")
    if tab is not None:
        print("Digitized − tabulated within ±9.5 %: RMSE "
              f"{payload['qc']['digitized_minus_tabulated_rmse_billion_usd_within_9p5pct']:.3f} B$")


if __name__ == "__main__":
    main()
