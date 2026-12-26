#!/usr/bin/env python3
"""Digitize key Hurricane Milton Hart CPS points from downloaded PNG panels.

The Hart archive available in this repository contains rendered graphics rather
than numeric CPS tables. This script uses a fixed axis calibration from the
published panel ticks and manually reviewed pixel centers for labeled/lifecycle
points through the landfall-adjacent 00Z10OCT marker.
"""

from __future__ import annotations

import csv
import shutil
from dataclasses import dataclass
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]

import matplotlib.pyplot as plt
import pandas as pd


SOURCE_DIR = REPO_ROOT / "data" / "inputs" / "observations" / "hart_cps"
FIG_DIR = REPO_ROOT / "figures" / "phase_diagram"
OUT_CSV = REPO_ROOT / "data" / "inputs" / "observations" / "hart_cps_milton_digitized.csv"
INVENTORY = REPO_ROOT / "docs" / "cps_file_inventory.txt"


@dataclass(frozen=True)
class AxisCalibration:
    x_min_px: float = 139.0
    x_max_px: float = 884.0
    x_min_value: float = -600.0
    x_max_value: float = 300.0
    b_zero_px: float = 577.5
    b_125_px: float = 90.0
    vtu_zero_px: float = 278.0
    vtu_300_px: float = 89.0

    def vtl(self, x_px: float) -> float:
        return self.x_min_value + (x_px - self.x_min_px) * (
            self.x_max_value - self.x_min_value
        ) / (self.x_max_px - self.x_min_px)

    def b(self, y_px: float) -> float:
        return (self.b_zero_px - y_px) * 125.0 / (self.b_zero_px - self.b_125_px)

    def vtu(self, y_px: float) -> float:
        return (self.vtu_zero_px - y_px) * 300.0 / (self.vtu_zero_px - self.vtu_300_px)


CAL = AxisCalibration()


# Pixel centers were selected from the full trajectory panels
# MILTON2024.[a,b].[era5,gfs].31.png. They target the plotted dot centers,
# avoiding overprinted date labels where possible.
POINTS = [
    {
        "source": "ERA5",
        "stage": "early tropical depression",
        "timestamp_utc": "2024-10-06 00:00",
        "time_note": "visible daily label 06; pre-RI reference",
        "a_x_px": 689.0,
        "a_y_px": 570.0,
        "b_x_px": 689.0,
        "b_y_px": 276.0,
    },
    {
        "source": "ERA5",
        "stage": "LMI-adjacent warm-core strengthening",
        "timestamp_utc": "2024-10-07 18:00",
        "time_note": "repo canonical LMI; interpolated visually between daily CPS markers",
        "a_x_px": 727.0,
        "a_y_px": 535.0,
        "b_x_px": 728.0,
        "b_y_px": 232.0,
    },
    {
        "source": "ERA5",
        "stage": "pre-landfall mature hurricane",
        "timestamp_utc": "2024-10-09 00:00",
        "time_note": "visible daily label 09",
        "a_x_px": 742.0,
        "a_y_px": 515.0,
        "b_x_px": 736.0,
        "b_y_px": 214.0,
    },
    {
        "source": "ERA5",
        "stage": "landfall-adjacent asymmetric warm core",
        "timestamp_utc": "2024-10-10 00:00",
        "time_note": "visible daily label 10; matches CSI pre-landfall synoptic anchor",
        "a_x_px": 738.0,
        "a_y_px": 478.0,
        "b_x_px": 737.0,
        "b_y_px": 199.0,
    },
    {
        "source": "GFS",
        "stage": "early tropical depression",
        "timestamp_utc": "2024-10-06 00:00",
        "time_note": "visible daily label 06; pre-RI reference",
        "a_x_px": 677.0,
        "a_y_px": 560.0,
        "b_x_px": 678.0,
        "b_y_px": 280.0,
    },
    {
        "source": "GFS",
        "stage": "LMI-adjacent warm-core strengthening",
        "timestamp_utc": "2024-10-07 18:00",
        "time_note": "repo canonical LMI; interpolated visually between daily CPS markers",
        "a_x_px": 735.0,
        "a_y_px": 520.0,
        "b_x_px": 730.0,
        "b_y_px": 180.0,
    },
    {
        "source": "GFS",
        "stage": "pre-landfall mature hurricane",
        "timestamp_utc": "2024-10-09 00:00",
        "time_note": "visible daily label 09",
        "a_x_px": 718.0,
        "a_y_px": 496.0,
        "b_x_px": 718.0,
        "b_y_px": 158.0,
    },
    {
        "source": "GFS",
        "stage": "landfall-adjacent asymmetric warm core",
        "timestamp_utc": "2024-10-10 00:00",
        "time_note": "visible daily label 10; matches CSI pre-landfall synoptic anchor",
        "a_x_px": 720.0,
        "a_y_px": 483.0,
        "b_x_px": 713.0,
        "b_y_px": 171.0,
    },
]


def rows() -> list[dict[str, object]]:
    out: list[dict[str, object]] = []
    for p in POINTS:
        vtl_a = CAL.vtl(float(p["a_x_px"]))
        vtl_b = CAL.vtl(float(p["b_x_px"]))
        out.append(
            {
                **p,
                "minus_vtl_from_diagram_a": round(vtl_a, 1),
                "minus_vtl_from_diagram_b": round(vtl_b, 1),
                "minus_vtl_mean": round((vtl_a + vtl_b) / 2.0, 1),
                "b_m": round(CAL.b(float(p["a_y_px"])), 1),
                "minus_vtu": round(CAL.vtu(float(p["b_y_px"])), 1),
                "vtl_panel_difference": round(abs(vtl_a - vtl_b), 1),
            }
        )
    return out


def copy_source_panels() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    mapping = {
        "MILTON2024.a.era5.31.png": "milton_cps_era5_diagram_a_full.png",
        "MILTON2024.b.era5.31.png": "milton_cps_era5_diagram_b_full.png",
        "MILTON2024.a.gfs.31.png": "milton_cps_gfs_diagram_a_full.png",
        "MILTON2024.b.gfs.31.png": "milton_cps_gfs_diagram_b_full.png",
    }
    for src, dst in mapping.items():
        shutil.copy2(SOURCE_DIR / src, FIG_DIR / dst)


def make_summary_figure(df: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.8), constrained_layout=True)
    colors = {"ERA5": "#0072B2", "GFS": "#D55E00"}
    markers = {
        "early tropical depression": "o",
        "LMI-adjacent warm-core strengthening": "s",
        "pre-landfall mature hurricane": "^",
        "landfall-adjacent asymmetric warm core": "D",
    }
    for source, sub in df.groupby("source"):
        axes[0].plot(
            sub["minus_vtl_mean"],
            sub["b_m"],
            color=colors[source],
            linewidth=1.4,
            alpha=0.8,
        )
        axes[1].plot(
            sub["minus_vtl_mean"],
            sub["minus_vtu"],
            color=colors[source],
            linewidth=1.4,
            alpha=0.8,
        )
        for _, r in sub.iterrows():
            label = r["timestamp_utc"][5:10]
            for ax, ycol in [(axes[0], "b_m"), (axes[1], "minus_vtu")]:
                ax.scatter(
                    r["minus_vtl_mean"],
                    r[ycol],
                    s=72,
                    marker=markers[r["stage"]],
                    color=colors[source],
                    edgecolor="black",
                    linewidth=0.6,
                    zorder=3,
                )
                ax.text(
                    r["minus_vtl_mean"] + 2,
                    r[ycol] + (2 if ycol == "b_m" else 7),
                    label,
                    fontsize=8,
                    color=colors[source],
                )
    axes[0].axhspan(8, 12, color="0.8", zorder=0)
    axes[0].axvspan(-10, 10, color="0.8", zorder=0)
    axes[1].axhspan(-10, 10, color="0.8", zorder=0)
    axes[1].axvspan(-10, 10, color="0.8", zorder=0)
    axes[0].set_xlabel("-VTL [900-600 hPa thermal wind]")
    axes[0].set_ylabel("B [900-600 hPa thickness asymmetry, m]")
    axes[0].set_title("Symmetry phase space")
    axes[0].set_xlim(0, 160)
    axes[0].set_ylim(-5, 45)
    axes[1].set_xlabel("-VTL [900-600 hPa thermal wind]")
    axes[1].set_ylabel("-VTU [600-300 hPa thermal wind]")
    axes[1].set_title("Thermal-structure phase space")
    axes[1].set_xlim(0, 160)
    axes[1].set_ylim(-20, 210)
    axes[0].legend(
        handles=[
            plt.Line2D([0], [0], color=colors["ERA5"], marker="o", label="ERA5"),
            plt.Line2D([0], [0], color=colors["GFS"], marker="o", label="GFS"),
        ],
        loc="upper left",
        frameon=False,
    )
    fig.suptitle("Digitized Milton CPS evolution through the landfall-adjacent point")
    fig.savefig(FIG_DIR / "milton_cps_digitized_summary.png", dpi=200)
    fig.savefig(FIG_DIR / "milton_cps_digitized_summary.pdf")
    plt.close(fig)


def make_qc_figure(df: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(6.6, 3.8), constrained_layout=True)
    for source, sub in df.groupby("source"):
        ax.bar(
            [f"{source}\n{t[5:10]}" for t in sub["timestamp_utc"]],
            sub["vtl_panel_difference"],
            alpha=0.75,
            label=source,
        )
    ax.set_ylabel("|-VTL(A) - -VTL(B)|")
    ax.set_title("Digitization cross-check from independent CPS panels")
    ax.axhline(10, color="0.35", linestyle="--", linewidth=1)
    ax.text(0.02, 0.92, "10-unit guide", transform=ax.transAxes, fontsize=8)
    ax.tick_params(axis="x", labelsize=8)
    fig.savefig(FIG_DIR / "milton_cps_digitization_qc.png", dpi=200)
    fig.savefig(FIG_DIR / "milton_cps_digitization_qc.pdf")
    plt.close(fig)


def write_csv(df: pd.DataFrame) -> None:
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_CSV, index=False, quoting=csv.QUOTE_MINIMAL)


def write_inventory() -> None:
    pngs = sorted(SOURCE_DIR.glob("MILTON2024.*.png"))
    htmls = sorted(SOURCE_DIR.glob("MILTON2024.*.html"))
    refs = [
        REPO_ROOT / "docs" / "CPS_GUIDANCE.md",
        REPO_ROOT / "data" / "inputs" / "observations" / "ibtracs_milton_6hourly.csv",
        REPO_ROOT / "data" / "inputs" / "observations" / "ibtracs_milton_intra6hourly.csv",
    ]
    lines = [
        "Hurricane Milton (2024) Hart CPS file inventory",
        "================================================",
        "",
        "Primary CPS graphics",
        "--------------------",
        f"- Source directory: {SOURCE_DIR.relative_to(REPO_ROOT)}",
        "- ERA5 Diagram A: MILTON2024.a.era5.1-31.png (-VTL vs B)",
        "- ERA5 Diagram B: MILTON2024.b.era5.1-31.png (-VTL vs -VTU)",
        "- GFS Diagram A: MILTON2024.a.gfs.1-31.png (-VTL vs B)",
        "- GFS Diagram B: MILTON2024.b.gfs.1-31.png (-VTL vs -VTU)",
        f"- PNG count: {len(pngs)} regular frames plus duplicate .png.1 downloads if present",
        f"- HTML animation wrappers: {', '.join(p.name for p in htmls)}",
        "",
        "Digitized products generated by scripts/digitize_milton_cps.py",
        "----------------------------------------------------------------",
        f"- {OUT_CSV.relative_to(REPO_ROOT)}",
        f"- {FIG_DIR.relative_to(REPO_ROOT)}/milton_cps_digitized_summary.png",
        f"- {FIG_DIR.relative_to(REPO_ROOT)}/milton_cps_digitization_qc.png",
        "- figures/phase_diagram/milton_cps_[era5|gfs]_diagram_[a|b]_full.png",
        "",
        "Variable mapping",
        "----------------",
        "- B: 900-600 hPa storm-relative thickness asymmetry, read from Diagram A y-axis.",
        "- -VTL: 900-600 hPa thermal-wind lower-layer phase, read from Diagram A/B x-axes.",
        "- -VTU: 600-300 hPa thermal-wind upper-layer phase, read from Diagram B y-axis.",
        "- Intensity: MSLP color legend on the Hart panels; treated qualitatively here.",
        "- Storm size: mean radius of 925-hPa gale-force wind marker-size legend; treated qualitatively here.",
        "- Timestamps: Hart panels span 12Z04OCT2024 to 00Z12OCT2024 at 6-hourly spacing; daily labels were used for 06/09/10 markers.",
        "",
        "References and project context",
        "------------------------------",
        "- Cited, not in the repo: Hart (2003, Mon. Weather Rev.); the FSU Cyclone Phase Analysis help page;",
        "  the NHC Tropical Cyclone Report for Milton (AL142024).",
    ]
    for ref in refs:
        if ref.exists():
            lines.append(f"- {ref.relative_to(REPO_ROOT)}")
    INVENTORY.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    copy_source_panels()
    df = pd.DataFrame(rows())
    write_csv(df)
    make_summary_figure(df)
    make_qc_figure(df)
    write_inventory()
    print(f"Wrote {OUT_CSV}")
    print(f"Wrote figures in {FIG_DIR}")
    print(f"Wrote {INVENTORY}")
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
