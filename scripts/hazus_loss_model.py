#!/usr/bin/env python3
"""
Hazus wind building-loss model for Hurricane Milton (Florida NSI buildings, IRIS wind footprint).

This rebuilds the delivered Hazus-NSI structural-loss calculation (as described in its report, which is not deposited) with three
revisions. Documentation: ``docs/HAZUS_NSI_MODEL.md``.

For every building, and for every wind scenario k = 0, 1, ..., 10 %:

    1. sustained wind   IRIS footprint (1-min sustained, m/s) at the building's nearest grid cell
    2. scenario wind    sustained wind x (1 - k/100)
    3. gust             scenario wind x 1.28                   (1-min sustained -> 3-s gust)
    4. loss ratio       Hazus 6.1 building-loss curve of the building's Hazus type, at that gust
    5. threshold        loss ratio = 0 where the scenario *sustained* wind is below 25.7 m/s
    6. loss (USD)       loss ratio x structure replacement value (``val_struct``)

Losses are then summed by material (``bldgtype``: C, H, M, S, W).

``loss_curve`` runs the same calculation on a fine grid, from a 50 % stronger wind to zero wind in 0.5 % steps
(``CURVE_PCTS``). The damage chain interpolates that table (``data/outputs/hazus_nsi/hazus_loss_curve.csv``); a power law
fitted to k = 0 ... 10 % only describes the curve near the observed wind (``docs/CONVENTIONS.md``).

Before the calculation, two corrections are applied to the building types (``prepare_buildings``):
  * manufactured housing is labeled ``MH94HUD-III`` in the building file but ``MH94HUDIII`` in Hazus;
  * ``UNKNOWN`` buildings get the most frequent Hazus type of their material (MSF1 for masonry).

The module needs only numpy, pandas and xarray (no other repo code), so it can be shared as is together with
``data/outputs/hazus_nsi/hazus_wind_building_loss_curves.csv``. ``scripts/hazus_nsi_loss_rebuild.py`` and
``scripts/hazus_nsi_loss_map.py`` build the repo's tables from it.

Usage (standalone):
    python hazus_loss_model.py --buildings hazus_nsi_mapped_buildings.csv --footprint iris_wind_footprint.nc \\
        --curves hazus_wind_building_loss_curves.csv [--as-delivered] [--out table.csv] [--compare-to ref.csv]
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

GUST_FACTOR = 1.28                    # 1-min sustained -> 3-s gust
DAMAGE_THRESHOLD_SUSTAINED_MS = 25.7  # 50 kt (Emanuel 2011; Eberenz et al. 2021), on 1-min sustained wind
MPH_TO_MS = 0.44704                   # Hazus curves are in mph (own copy, checked by hazus_nsi_loss_rebuild.py)
SCENARIO_PCTS = list(range(0, 11))    # wind reductions k, in %
CURVE_PCTS = [k / 2 for k in range(-100, 201)]  # k = -50 ... 100 % in 0.5 % steps (wind x 1.5 ... 0), for loss_curve
MATERIALS = ["C", "H", "M", "S", "W"]  # concrete, manufactured housing, masonry, steel, wood
TERRAIN_MEAN = 0                       # terrain_id of the mean over the five Hazus terrains (PhysRisk default)

HAZUS_LABEL_FIXES = {"MH94HUD-III": "MH94HUDIII"}  # building-file label -> Hazus label
UNKNOWN_TYPE = "UNKNOWN"


# --------------------------------------------------------------------------------------------------
# Inputs
# --------------------------------------------------------------------------------------------------

class LossCurves:
    """Hazus building-loss ratio (0-1) as a function of 3-s gust (m/s), one curve per Hazus type."""

    def __init__(self, gust_ms: np.ndarray, ratio_by_type: dict[str, np.ndarray]):
        self.gust_ms = gust_ms
        self.ratio_by_type = ratio_by_type

    @classmethod
    def from_csv(cls, path: str | Path, terrain_id: int = TERRAIN_MEAN) -> "LossCurves":
        """Read the curves CSV (one row per Hazus type and terrain, columns WS50 ... WS250 in mph)."""
        df = pd.read_csv(path)
        df = df[df["terrain_id"] == terrain_id].set_index("hazus_type")
        ws_cols = [c for c in df.columns if c.upper().startswith("WS")]
        gust_ms = np.array([float(c[2:]) for c in ws_cols]) * MPH_TO_MS
        return cls(gust_ms, {t: row.to_numpy(float) for t, row in df[ws_cols].iterrows()})

    def has(self, hazus_type: str) -> bool:
        return hazus_type in self.ratio_by_type

    def loss_ratio(self, hazus_type: str, gust_ms: np.ndarray) -> np.ndarray:
        """Linear interpolation; end values are held outside 50-250 mph (as PhysRisk does)."""
        return np.interp(gust_ms, self.gust_ms, self.ratio_by_type[hazus_type])


def load_buildings(path: str | Path) -> pd.DataFrame:
    """NSI buildings: lon (x), lat (y), material (bldgtype), structure value (val_struct, USD), Hazus type."""
    return pd.read_csv(path, usecols=["x", "y", "bldgtype", "val_struct", "hazus_type"])


def wind_at_buildings(footprint_path: str | Path, lon: np.ndarray, lat: np.ndarray) -> np.ndarray:
    """IRIS 1-min sustained wind (m/s) at each building, from the nearest footprint grid cell.

    NaN where the footprint has no wind (it is masked below 17.5 m/s) or the building lies outside the grid.
    """
    ds = xr.open_dataset(footprint_path)
    grid_lat, grid_lon, wind = ds.lat.values, ds.lon.values, ds.wsp.values.astype(float)

    # fractional grid indices of each building on the regular lat/lon grid
    fi = (lat - grid_lat[0]) / (grid_lat[1] - grid_lat[0])
    fj = (lon - grid_lon[0]) / (grid_lon[1] - grid_lon[0])
    inside = (fi >= -0.5) & (fi <= len(grid_lat) - 0.5) & (fj >= -0.5) & (fj <= len(grid_lon) - 0.5)

    i = np.clip(np.rint(fi).astype(int), 0, len(grid_lat) - 1)
    j = np.clip(np.rint(fj).astype(int), 0, len(grid_lon) - 1)
    return np.where(inside, wind[i, j], np.nan)


# --------------------------------------------------------------------------------------------------
# Building-type corrections
# --------------------------------------------------------------------------------------------------

def fix_hazus_labels(buildings: pd.DataFrame, fixes: dict[str, str] = HAZUS_LABEL_FIXES) -> pd.DataFrame:
    """Rename building-file Hazus labels that are spelled differently in the Hazus tables."""
    return buildings.assign(hazus_type=buildings["hazus_type"].replace(fixes))


def assign_unknown_types(buildings: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, str]]:
    """Give ``UNKNOWN`` buildings the most frequent (by count) known Hazus type of the same material."""
    out = buildings.copy()
    unknown = out["hazus_type"] == UNKNOWN_TYPE
    assigned: dict[str, str] = {}
    for material in sorted(out.loc[unknown, "bldgtype"].unique()):
        known = out.loc[(out["bldgtype"] == material) & ~unknown, "hazus_type"]
        if known.empty:
            raise ValueError(f"no known Hazus type for material {material!r} to assign UNKNOWN buildings to")
        assigned[material] = str(known.value_counts().idxmax())
        out.loc[unknown & (out["bldgtype"] == material), "hazus_type"] = assigned[material]
    return out, assigned


def prepare_buildings(buildings: pd.DataFrame, apply_corrections: bool = True) -> tuple[pd.DataFrame, dict[str, str]]:
    """Apply both type corrections. With ``apply_corrections=False`` the building file is used as is."""
    if not apply_corrections:
        return buildings, {}
    return assign_unknown_types(fix_hazus_labels(buildings))


# --------------------------------------------------------------------------------------------------
# Loss calculation
# --------------------------------------------------------------------------------------------------

def building_loss_ratio(gust_ms: np.ndarray, hazus_type: np.ndarray, curves: LossCurves) -> np.ndarray:
    """Loss ratio of each building at its gust. Buildings whose type has no Hazus curve get 0."""
    ratio = np.zeros_like(gust_ms)
    for t, idx in pd.Series(hazus_type).groupby(hazus_type).indices.items():
        if curves.has(t):
            ratio[idx] = curves.loss_ratio(t, gust_ms[idx])
    return ratio


def scenario_building_losses(buildings: pd.DataFrame, sustained_ms: np.ndarray, curves: LossCurves, pct: float,
                             threshold_ms: float | None = DAMAGE_THRESHOLD_SUSTAINED_MS) -> np.ndarray:
    """Structural loss (USD) of every building when the footprint wind is reduced by ``pct`` %.

    ``threshold_ms=None`` drops the damage threshold (only the footprint's own 17.5 m/s mask remains).
    """
    has_wind = np.isfinite(sustained_ms)
    scenario_sustained = np.where(has_wind, sustained_ms, 0.0) * (1 - pct / 100)    # steps 1-2
    gust = scenario_sustained * GUST_FACTOR                                          # step 3
    ratio = building_loss_ratio(gust, buildings["hazus_type"].to_numpy(), curves)    # step 4
    ratio[~has_wind] = 0.0
    if threshold_ms is not None:
        ratio[scenario_sustained < threshold_ms] = 0.0                               # step 5
    return ratio * buildings["val_struct"].to_numpy(float)                           # step 6


def scenario_name(pct: int) -> str:
    return "base" if pct == 0 else f"base-{pct}pct"


def loss_table(buildings: pd.DataFrame, sustained_ms: np.ndarray, curves: LossCurves,
               threshold_ms: float | None = DAMAGE_THRESHOLD_SUSTAINED_MS,
               pcts: list[int] = SCENARIO_PCTS) -> pd.DataFrame:
    """Loss (USD) by material for every scenario, in the format of the delivered table.

    Rows ``base-10pct`` ... ``base-1pct``, ``base``; columns ``scenario`` plus one per material.
    """
    rows = []
    for pct in sorted(pcts, reverse=True):
        loss = scenario_building_losses(buildings, sustained_ms, curves, pct, threshold_ms)
        by_material = pd.Series(loss).groupby(buildings["bldgtype"].to_numpy()).sum()
        rows.append({"scenario": scenario_name(pct), **{m: float(by_material.get(m, 0.0)) for m in MATERIALS}})
    return pd.DataFrame(rows)


def loss_curve(buildings: pd.DataFrame, sustained_ms: np.ndarray, curves: LossCurves,
               threshold_ms: float | None = DAMAGE_THRESHOLD_SUSTAINED_MS,
               pcts: list[float] = CURVE_PCTS) -> pd.DataFrame:
    """Loss (USD) by material and in total on a fine grid of wind changes, ordered by increasing wind.

    Columns ``wind_reduction_pct`` (k; negative = stronger wind), ``wind_multiplier`` (1 - k/100), one per material,
    ``total_usd``. Raises if any gust on the grid exceeds the top of the Hazus curves (250 mph), where the curves would
    only hold their end values.
    """
    has_wind = np.isfinite(sustained_ms)
    top_gust = float(np.max(np.where(has_wind, sustained_ms, 0.0))) * (1 - min(pcts) / 100) * GUST_FACTOR
    if top_gust > curves.gust_ms[-1]:
        raise ValueError(f"grid reaches a {top_gust:.1f} m/s gust, beyond the Hazus curves ({curves.gust_ms[-1]:.1f} m/s)")
    rows = []
    for pct in sorted(pcts, reverse=True):
        loss = scenario_building_losses(buildings, sustained_ms, curves, pct, threshold_ms)
        by_material = pd.Series(loss).groupby(buildings["bldgtype"].to_numpy()).sum()
        rows.append({"wind_reduction_pct": float(pct), "wind_multiplier": 1 - pct / 100,
                     **{m: float(by_material.get(m, 0.0)) for m in MATERIALS}})
    out = pd.DataFrame(rows)
    out["total_usd"] = out[MATERIALS].sum(axis=1)
    return out


def power_law_exponent(pcts: np.ndarray, totals: np.ndarray) -> float:
    """p in total loss ∝ (wind multiplier)^p: least squares through the origin in log-log space.

    ``pcts`` are wind reductions k in % (negative k = wind increase); the k = 0 total is the reference.
    """
    pcts = np.asarray(pcts, dtype=float)
    totals = np.asarray(totals, dtype=float)
    x = np.log(1 - pcts / 100)
    y = np.log(totals / totals[pcts == 0][0])
    use = pcts != 0
    return float(x[use] @ y[use] / (x[use] @ x[use]))


def table_pcts(table: pd.DataFrame) -> np.ndarray:
    """Wind reduction k (%) of each row of a loss table, from its scenario name."""
    return table["scenario"].map(lambda s: 0 if s == "base" else int(s[len("base-"):-len("pct")])).to_numpy()


# --------------------------------------------------------------------------------------------------
# Standalone use
# --------------------------------------------------------------------------------------------------

def run(buildings_csv: str | Path, footprint_nc: str | Path, curves_csv: str | Path,
        revised: bool = True) -> pd.DataFrame:
    """Whole calculation: revised model by default; ``revised=False`` reproduces the delivered table."""
    curves = LossCurves.from_csv(curves_csv)
    buildings = load_buildings(buildings_csv)
    buildings, unknown_assigned = prepare_buildings(buildings, apply_corrections=revised)
    sustained = wind_at_buildings(footprint_nc, buildings["x"].to_numpy(), buildings["y"].to_numpy())

    no_curve = sorted(t for t in buildings["hazus_type"].unique() if not curves.has(t))
    print(f"{len(buildings):,} buildings; {np.isfinite(sustained).mean():.1%} under the wind footprint")
    print(f"Model: {'revised' if revised else 'as delivered'}")
    if unknown_assigned:
        print(f"UNKNOWN buildings assigned, by material: {unknown_assigned}")
    if no_curve:
        print(f"Hazus types with no curve (zero loss): {no_curve}")

    threshold = DAMAGE_THRESHOLD_SUSTAINED_MS if revised else None
    return loss_table(buildings, sustained, curves, threshold_ms=threshold)


def main() -> int:
    ap = argparse.ArgumentParser(description="Hazus wind building-loss model for Hurricane Milton.")
    ap.add_argument("--buildings", required=True, help="NSI building file (hazus_nsi_mapped_buildings.csv)")
    ap.add_argument("--footprint", required=True, help="IRIS wind footprint (iris_wind_footprint.nc)")
    ap.add_argument("--curves", required=True, help="Hazus curves CSV (hazus_wind_building_loss_curves.csv)")
    ap.add_argument("--out", default="milton_losses.csv", help="output table (USD)")
    ap.add_argument("--as-delivered", action="store_true",
                    help="no type corrections and no 25.7 m/s threshold (the original delivered calculation)")
    ap.add_argument("--compare-to", help="a table in the same format to compare against")
    args = ap.parse_args()

    table = run(args.buildings, args.footprint, args.curves, revised=not args.as_delivered)
    table.to_csv(args.out, index=False)
    print(f"Wrote {args.out}")

    billions = table.set_index("scenario")[MATERIALS] / 1e9
    billions["total"] = billions.sum(axis=1)
    print("\nLoss by material (billion USD):")
    print(billions.round(3).to_string())
    p = power_law_exponent(table_pcts(table), billions["total"].to_numpy())
    print(f"\nPower-law exponent p (total loss ∝ wind multiplier^p): {p:.3f}")

    if args.compare_to:
        ref = pd.read_csv(args.compare_to)
        ref = ref.assign(scenario=ref["scenario"].str.strip()).set_index("scenario")
        ours = table.set_index("scenario").loc[ref.index]
        cols = [m for m in MATERIALS if m in ref.columns]
        ratio = ours[cols] / ref[cols]
        ratio["total"] = ours[cols].sum(axis=1) / ref[cols].sum(axis=1)
        print(f"\nRatio to {args.compare_to} (materials in the reference only):")
        print(ratio.round(4).to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
