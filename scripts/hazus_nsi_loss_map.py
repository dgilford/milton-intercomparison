#!/usr/bin/env python3
"""
Grid the revised Hazus-NSI structural loss onto a lat/lon grid, and tabulate exposure vs loss by material.

Same building-level calculation as the revised table (``scripts/hazus_loss_model.py``: manufactured-housing label fix,
``UNKNOWN`` assigned, zero loss below 25.7 m/s sustained), but summed per grid cell instead of per material, for every wind scenario k = 0..10 % (wind × (1 − k/100)). The notebook interpolates between scenarios
at the Synthesis ΔVmax, so no attribution number is baked in here. Totals are checked against
``data/outputs/hazus_nsi/hazus_nsi_loss_revised.csv``.

Outputs (data/outputs/hazus_nsi/):
  hazus_nsi_loss_grid.csv                per cell (cell-center lat/lon): buildings, structure value, loss_k00 … loss_k10 (USD)
  hazus_nsi_exposure_by_material.csv     per material: structure value (all mapped, under the footprint, at or above the
                                       damage threshold) and baseline loss (USD)

Inputs (git-ignored, see docs/HAZUS_NSI_MODEL.md): data/inputs/hazus_nsi/hazus_nsi_mapped_buildings.csv, data/inputs/iris/iris_wind_footprint.nc.

Usage:
  python scripts/hazus_nsi_loss_map.py [--cell-deg 0.05]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts import hazus_loss_model as hz  # noqa: E402
from scripts.hazus_nsi_loss_rebuild import BUILDINGS, CURVES_CSV, FOOTPRINT, OUT_DIR, REVISED_CSV  # noqa: E402

PCTS = hz.SCENARIO_PCTS
REVISED_MATERIALS = hz.MATERIALS
V_THRESH_SUSTAINED_MS = hz.DAMAGE_THRESHOLD_SUSTAINED_MS
GRID_CSV = OUT_DIR / "hazus_nsi_loss_grid.csv"
EXPOSURE_CSV = OUT_DIR / "hazus_nsi_exposure_by_material.csv"
REL_TOL = 1e-6


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--cell-deg", type=float, default=0.05, help="grid cell size (degrees)")
    args = ap.parse_args()

    curves = hz.LossCurves.from_csv(CURVES_CSV)
    b, _ = hz.prepare_buildings(hz.load_buildings(BUILDINGS))
    wind = hz.wind_at_buildings(FOOTPRINT, b.x.to_numpy(), b.y.to_numpy())
    sust0 = np.nan_to_num(wind, nan=0.0)
    val = b.val_struct.to_numpy(float)
    loss = np.column_stack([hz.scenario_building_losses(b, wind, curves, k) for k in PCTS])  # buildings x scenarios

    # check against the revised table before writing anything
    rv = pd.read_csv(REVISED_CSV).set_index("scenario")
    for j, k in enumerate(PCTS):
        ref = float(rv.loc["base" if k == 0 else f"base-{k}pct", REVISED_MATERIALS].sum())
        got = float(loss[:, j].sum())
        if abs(got / ref - 1) > REL_TOL:
            raise SystemExit(f"k={k}: gridded total {got:.6e} != revised table {ref:.6e}")

    d = args.cell_deg
    iy = np.floor(b.y.to_numpy() / d).astype(int)
    ix = np.floor(b.x.to_numpy() / d).astype(int)
    cols = [f"loss_k{k:02d}_usd" for k in PCTS]
    g = pd.DataFrame(loss, columns=cols).assign(iy=iy, ix=ix, n_buildings=1, val_struct_usd=val)
    g = g.groupby(["iy", "ix"], as_index=False).sum()
    g.insert(0, "lat", np.round((g.pop("iy") + 0.5) * d, 6))
    g.insert(1, "lon", np.round((g.pop("ix") + 0.5) * d, 6))
    g = g[["lat", "lon", "n_buildings", "val_struct_usd"] + cols]
    g.to_csv(GRID_CSV, index=False, float_format="%.6g")

    under = np.isfinite(wind)
    above = sust0 >= V_THRESH_SUSTAINED_MS
    mats = b.bldgtype.to_numpy()
    ex = pd.DataFrame([{"material": m,
                        "val_struct_usd": val[mats == m].sum(),
                        "val_struct_under_footprint_usd": val[(mats == m) & under].sum(),
                        "val_struct_at_or_above_threshold_usd": val[(mats == m) & above].sum(),
                        "base_loss_usd": loss[mats == m, 0].sum()} for m in REVISED_MATERIALS])
    ex.to_csv(EXPOSURE_CSV, index=False, float_format="%.6g")

    print(f"{len(b):,} buildings, cell {d}° -> {GRID_CSV.relative_to(REPO_ROOT)} ({len(g):,} cells)")
    print(f"totals match {REVISED_CSV.relative_to(REPO_ROOT)} for k = 0..10 (rel. tol {REL_TOL:g})")
    print(ex.assign(**{c: ex[c] / 1e9 for c in ex.columns if c.endswith("usd")}).round(2).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
