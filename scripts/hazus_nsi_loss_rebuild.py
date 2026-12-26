#!/usr/bin/env python3
"""
Rebuild the delivered Hazus-NSI Milton structural-loss table and write the revised table the damage chain uses.

The original code is not available. The model itself is ``scripts/hazus_loss_model.py`` (documented in
``docs/HAZUS_NSI_MODEL.md``); this script runs it on the repo's inputs in three stages:

  1. Reproduction check. Three implementation details are not in the Hazus-NSI loss report, so every combination is
     run with the delivered settings (no type corrections, no threshold) and scored against the delivered table
     (``data/inputs/hazus_nsi/hazus_nsi_losses_by_material_delivered.csv``):
       * wind lookup: nearest grid cell vs bilinear;
       * curve terrain: PhysRisk default (mean over terrains) vs open terrain only (TERRAINID 1, z0 = 0.03 m);
       * curve rounding: raw vs 2-decimal (PhysRisk >= 1.10 rounds config points to 2 dp).
     The best variant must be the one the model uses (nearest, terrain mean, raw); the script fails otherwise.
  2. Revision steps. Three revisions to the delivered calculation, applied cumulatively so each step's effect is
     recorded: manufactured housing included (label fix), ``UNKNOWN`` -> most frequent type of its material (MSF1),
     zero loss below 25.7 m/s sustained wind (sustained, not gust).
  3. Revised table: the last step, in the delivered table format. It feeds ``scripts/hazus_nsi_losses.py``.
  4. Loss curve: the revised model from a 50 % stronger wind to zero wind in 0.5 % steps
     (``hazus_loss_model.loss_curve``). The damage chain interpolates it (``scripts/hazus_nsi.py``).

Outputs (data/outputs/hazus_nsi/):
  hazus_wind_building_loss_curves.csv   per (hazus_type, terrain) curve, WS50..WS250 mph (cached; delete to re-extract)
  hazus_nsi_building_types.csv            exposure by Hazus type and material (buildings, structure value, IRIS gust range)
  hazus_nsi_loss_rebuild_variants.csv     every variant x scenario x material, with the delivered value and ratio
  hazus_nsi_loss_rebuild_best.csv         best variant in the delivered table format (+ H with the corrected label)
  hazus_nsi_loss_rebuild_summary.json     variant scores, best variant, revision steps, provenance hashes
  hazus_nsi_loss_revision_steps.csv       loss per scenario and material after each cumulative revision step
  hazus_nsi_loss_revised.csv              revised table in the delivered format (scenario, C, H, M, S, W)
  hazus_loss_curve.csv                  revised model on the fine wind grid: damage-chain input

Inputs (git-ignored; see docs/HAZUS_NSI_MODEL.md): data/inputs/hazus_nsi/hazus_nsi_mapped_buildings.csv,
data/inputs/hazus_nsi/HazusWindDamFunctions_Hazus61.xlsx (only if the curves CSV is missing).

Usage:
  python scripts/hazus_nsi_loss_rebuild.py
"""
from __future__ import annotations

import json
import sys
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts import hazus_loss_model as hz  # noqa: E402
from scripts.constants import MPH_TO_MS  # noqa: E402
from scripts.hazus_curves import extract_curves  # noqa: E402
from scripts.io_utils import sha256_file  # noqa: E402

# hazus_loss_model.py imports nothing from the repo so that it runs on its own, so it keeps its own mph factor.
if hz.MPH_TO_MS != MPH_TO_MS:
    raise RuntimeError(f"hazus_loss_model.MPH_TO_MS = {hz.MPH_TO_MS} differs from scripts/constants.py ({MPH_TO_MS})")

BUILDINGS = REPO_ROOT / "data/inputs/hazus_nsi/hazus_nsi_mapped_buildings.csv"
FOOTPRINT = REPO_ROOT / "data/inputs/iris/iris_wind_footprint.nc"
DELIVERED_TABLE = REPO_ROOT / "data/inputs/hazus_nsi/hazus_nsi_losses_by_material_delivered.csv"
HAZUS_XLSX = REPO_ROOT / "data/inputs/hazus_nsi/HazusWindDamFunctions_Hazus61.xlsx"
OUT_DIR = REPO_ROOT / "data/outputs/hazus_nsi"
CURVES_CSV = OUT_DIR / "hazus_wind_building_loss_curves.csv"
REVISED_CSV = OUT_DIR / "hazus_nsi_loss_revised.csv"
LOSS_CURVE_CSV = OUT_DIR / "hazus_loss_curve.csv"

# Re-exported for scripts/hazus_nsi_loss_map.py and notebooks/figures.ipynb
GUST_FACTOR = hz.GUST_FACTOR
V_THRESH_SUSTAINED_MS = hz.DAMAGE_THRESHOLD_SUSTAINED_MS
CURVE_ALIASES = hz.HAZUS_LABEL_FIXES
REVISED_MATERIALS = hz.MATERIALS
PCTS = hz.SCENARIO_PCTS
power_law_exponent = hz.power_law_exponent

DELIVERED_MATERIALS = ["C", "M", "S", "W"]  # the delivered table; H (manufactured housing) never matched a curve
MODEL_VARIANT = "nearest|terrain=mean|round2=False"  # the choices hazus_loss_model.py makes


def _rel(p: Path) -> str:
    return str(Path(p).resolve().relative_to(REPO_ROOT))


# --------------------------------------------------------------------------------------------------
# Inputs
# --------------------------------------------------------------------------------------------------

def load_curves_csv() -> pd.DataFrame:
    """Curves CSV, extracted from the Hazus workbook on first use."""
    if not CURVES_CSV.exists():
        print("Extracting Hazus building-loss curves (streams ~0.5 GB of XML)...")
        extract_curves(str(HAZUS_XLSX)).to_csv(CURVES_CSV, index=False)
    curves = pd.read_csv(CURVES_CSV)
    print(f"Curves: {curves.hazus_type.nunique()} building types -> {_rel(CURVES_CSV)}")
    return curves


def load_delivered_table() -> pd.DataFrame:
    g = pd.read_csv(DELIVERED_TABLE)
    return g.assign(scenario=g["scenario"].str.strip()).set_index("scenario")


def bilinear_wind_at_buildings(lon: np.ndarray, lat: np.ndarray) -> np.ndarray:
    """Bilinear footprint wind (reproduction-check alternative to the model's nearest cell). NaN if any corner is NaN."""
    ds = xr.open_dataset(FOOTPRINT)
    grid_lat, grid_lon, w = ds.lat.values, ds.lon.values, ds.wsp.values.astype(float)
    fi = (lat - grid_lat[0]) / (grid_lat[1] - grid_lat[0])
    fj = (lon - grid_lon[0]) / (grid_lon[1] - grid_lon[0])
    inside = (fi >= -0.5) & (fi <= len(grid_lat) - 0.5) & (fj >= -0.5) & (fj <= len(grid_lon) - 0.5)
    i0 = np.clip(np.floor(fi).astype(int), 0, len(grid_lat) - 2)
    j0 = np.clip(np.floor(fj).astype(int), 0, len(grid_lon) - 2)
    ti = np.clip(fi - i0, 0, 1)
    tj = np.clip(fj - j0, 0, 1)
    out = ((1 - ti) * (1 - tj) * w[i0, j0] + (1 - ti) * tj * w[i0, j0 + 1]
           + ti * (1 - tj) * w[i0 + 1, j0] + ti * tj * w[i0 + 1, j0 + 1])
    return np.where(inside, out, np.nan)


def building_type_table(b: pd.DataFrame, wind: np.ndarray, curves: pd.DataFrame) -> pd.DataFrame:
    """Exposure per (material, Hazus type): counts, structure value, gust range at the buildings, curve availability."""
    d = b.assign(gust=wind * GUST_FACTOR)
    t = d.groupby(["bldgtype", "hazus_type"]).agg(
        n_buildings=("val_struct", "size"), val_struct_usd=("val_struct", "sum"),
        n_with_wind=("gust", lambda s: int(np.isfinite(s).sum())),
        gust_min_ms=("gust", "min"), gust_max_ms=("gust", "max")).reset_index()
    t["curve_label"] = t.hazus_type.map(lambda s: CURVE_ALIASES.get(s, s))
    t["has_curve"] = t.hazus_type.isin(set(curves.hazus_type))
    t["has_curve_after_alias"] = t.curve_label.isin(set(curves.hazus_type))
    return t


# --------------------------------------------------------------------------------------------------
# Stage 1: reproduction check against the delivered table
# --------------------------------------------------------------------------------------------------

def variant_curves(terrain_id: int, round2: bool) -> hz.LossCurves:
    curves = hz.LossCurves.from_csv(CURVES_CSV, terrain_id=terrain_id)
    if round2:
        curves = hz.LossCurves(curves.gust_ms, {t: np.round(r, 2) for t, r in curves.ratio_by_type.items()})
    return curves


def reproduction_variants(b: pd.DataFrame, winds: dict[str, np.ndarray], delivered: pd.DataFrame) -> pd.DataFrame:
    """Long table: every (wind lookup, terrain, rounding) variant x scenario x material vs the delivered table."""
    rows = []
    for wind_lookup, terrain, round2 in product(winds, (0, 1), (False, True)):
        name = f"{wind_lookup}|terrain={'mean' if terrain == 0 else 'open'}|round2={round2}"
        table = hz.loss_table(b, winds[wind_lookup], variant_curves(terrain, round2), threshold_ms=None)
        table = table.iloc[::-1].assign(pct=lambda t: hz.table_pcts(t))  # k = 0 ... 10
        for _, row in table.iterrows():
            for m in DELIVERED_MATERIALS + ["H"]:
                gv = float(delivered.loc[row.scenario, m]) if m in delivered.columns else np.nan
                rows.append({"variant": name, "wind_lookup": wind_lookup, "terrain": terrain, "round2": round2,
                             "scenario": row.scenario, "pct": int(row.pct), "material": m, "rebuilt_usd": row[m],
                             "delivered_usd": gv, "ratio": row[m] / gv if gv == gv else np.nan})
        print(f"  {name}: done")
    return pd.DataFrame(rows)


def score_variants(variants: pd.DataFrame) -> pd.DataFrame:
    """Mean and max |log ratio| to the delivered table over scenarios and its four materials, best first."""
    d = variants[variants.material.isin(DELIVERED_MATERIALS)].assign(abs_log=lambda x: np.abs(np.log(x.ratio)))
    return d.groupby("variant").agg(max_abs_log_ratio=("abs_log", "max"),
                                    mean_abs_log_ratio=("abs_log", "mean")).sort_values("mean_abs_log_ratio")


def best_variant_table(variants: pd.DataFrame, best: str, h_corrected: pd.DataFrame) -> pd.DataFrame:
    """Best variant in the delivered format, plus manufactured housing computed with the corrected label."""
    bt = variants[variants.variant == best].pivot_table(index=["pct", "scenario"], columns="material",
                                                         values="rebuilt_usd")
    bt = bt.reset_index().sort_values("pct", ascending=False)[["scenario"] + DELIVERED_MATERIALS]
    return bt.merge(h_corrected[["scenario", "H"]].rename(columns={"H": "H_corrected_label"}), on="scenario")


# --------------------------------------------------------------------------------------------------
# Stage 2: revision steps
# --------------------------------------------------------------------------------------------------

def revision_steps(b: pd.DataFrame, wind: np.ndarray, curves: hz.LossCurves):
    """The three revisions, applied cumulatively. Returns (long table, per-step summary, UNKNOWN mapping)."""
    b_fixed = hz.fix_hazus_labels(b)
    b_assigned, unknown_map = hz.assign_unknown_types(b_fixed)
    steps = [
        ("0_reproduction", "best variant, as the delivered table (no H, UNKNOWN zero, 17.5 m/s footprint mask)", b, None),
        ("1_plus_manufactured_housing", "+ MH94HUD-III -> MH94HUDIII", b_fixed, None),
        ("2_plus_unknown_assigned", f"+ UNKNOWN -> {unknown_map}", b_assigned, None),
        ("3_plus_25p7_threshold", f"+ zero loss below {V_THRESH_SUSTAINED_MS} m/s sustained (revised)", b_assigned,
         V_THRESH_SUSTAINED_MS),
    ]
    rows, summary = [], []
    for step, desc, buildings, threshold in steps:
        t = hz.loss_table(buildings, wind, curves, threshold_ms=threshold).iloc[::-1]  # k = 0 ... 10
        t = t.assign(pct=hz.table_pcts(t), total_usd=t[REVISED_MATERIALS].sum(axis=1))
        for _, row in t.iterrows():
            rows.append({"step": step, "description": desc, "scenario": row.scenario, "pct": int(row.pct),
                         **{m: float(row[m]) for m in REVISED_MATERIALS}, "total_usd": float(row.total_usd)})
        summary.append({"step": step, "description": desc,
                        "baseline_total_usd": float(t.loc[t.pct == 0, "total_usd"].iloc[0]),
                        "minus10pct_total_usd": float(t.loc[t.pct == 10, "total_usd"].iloc[0]),
                        "power_law_exponent": power_law_exponent(t.pct.to_numpy(), t.total_usd.to_numpy())})
    return pd.DataFrame(rows), summary, unknown_map


# --------------------------------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------------------------------

def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    curves_df = load_curves_csv()
    delivered = load_delivered_table()
    b = hz.load_buildings(BUILDINGS)
    lon, lat = b.x.to_numpy(), b.y.to_numpy()
    winds = {"nearest": hz.wind_at_buildings(FOOTPRINT, lon, lat), "bilinear": bilinear_wind_at_buildings(lon, lat)}
    wind = winds["nearest"]
    curves = hz.LossCurves.from_csv(CURVES_CSV)

    building_type_table(b, wind, curves_df).to_csv(OUT_DIR / "hazus_nsi_building_types.csv", index=False)

    # Stage 1: reproduction check
    variants = reproduction_variants(b, winds, delivered)
    variants.to_csv(OUT_DIR / "hazus_nsi_loss_rebuild_variants.csv", index=False)
    score = score_variants(variants)
    best = score.index[0]
    if best != MODEL_VARIANT:
        raise SystemExit(f"best reproducing variant is {best}, but hazus_loss_model.py implements {MODEL_VARIANT}")
    h_corrected = hz.loss_table(hz.fix_hazus_labels(b), wind, curves, threshold_ms=None)
    best_variant_table(variants, best, h_corrected).to_csv(OUT_DIR / "hazus_nsi_loss_rebuild_best.csv", index=False)

    # Stages 2-3: revision steps; the last one is the revised table
    steps, step_summary, unknown_map = revision_steps(b, wind, curves)
    steps.to_csv(OUT_DIR / "hazus_nsi_loss_revision_steps.csv", index=False)
    revised = steps[steps.step == steps.step.iloc[-1]].sort_values("pct", ascending=False)
    revised[["scenario"] + REVISED_MATERIALS].to_csv(REVISED_CSV, index=False)

    # Stage 4: the revised model on the fine wind grid
    b_revised, _ = hz.prepare_buildings(b)
    curve = hz.loss_curve(b_revised, wind, curves, threshold_ms=V_THRESH_SUSTAINED_MS)
    at_scenarios = curve.set_index("wind_reduction_pct").loc[[float(k) for k in revised.pct], "total_usd"].to_numpy()
    if not np.allclose(at_scenarios, revised[REVISED_MATERIALS].sum(axis=1).to_numpy(), rtol=1e-12, atol=0):
        raise SystemExit("loss curve does not reproduce the revised table at k = 0 ... 10 %")
    curve.to_csv(LOSS_CURVE_CSV, index=False)

    base = variants[(variants.variant == best) & (variants.pct == 0)].set_index("material")
    h_base = float(h_corrected.loc[h_corrected.scenario == "base", "H"].iloc[0])
    unmatched = sorted(t for t in b.hazus_type.unique() if not curves.has(t))
    summary = {
        "generator": "scripts/hazus_nsi_loss_rebuild.py",
        "model": "scripts/hazus_loss_model.py",
        "gust_factor": GUST_FACTOR,
        "inputs": {_rel(p): sha256_file(p) for p in (BUILDINGS, FOOTPRINT, DELIVERED_TABLE, HAZUS_XLSX)},
        "variant_scores": score.reset_index().to_dict(orient="records"),
        "best_variant": best,
        "best_baseline_by_material": {m: {"rebuilt_usd": float(base.loc[m, "rebuilt_usd"]),
                                          "delivered_usd": float(base.loc[m, "delivered_usd"]),
                                          "ratio": float(base.loc[m, "ratio"])}
                                      for m in DELIVERED_MATERIALS},
        "unmatched_hazus_types_zero_loss": unmatched,
        "manufactured_housing_corrected_label": {
            "alias": CURVE_ALIASES, "baseline_loss_usd": h_base,
            "share_of_hazus_nsi_total": h_base / float(delivered.loc["base", DELIVERED_MATERIALS].sum())},
        "buildings_with_wind_fraction": {k: float(np.isfinite(v).mean()) for k, v in winds.items()},
        "revised": {
            "source": "revisions to the delivered Hazus-NSI calculation (docs/HAZUS_NSI_MODEL.md); threshold on "
                      "sustained wind, not gust",
            "unknown_assigned_to": unknown_map,
            "v_thresh_sustained_ms": V_THRESH_SUSTAINED_MS,
            "buildings_at_or_above_threshold_fraction": float((np.nan_to_num(wind, nan=0.0) >= V_THRESH_SUSTAINED_MS).mean()),
            "steps": step_summary,
            "table_csv": _rel(REVISED_CSV),
        },
        "loss_curve": {
            "csv": _rel(LOSS_CURVE_CSV),
            "wind_reduction_pct_range": [min(hz.CURVE_PCTS), max(hz.CURVE_PCTS)],
            "step_pct": 0.5,
            "note": "revised model; the damage chain interpolates total_usd / total_usd(k = 0)",
        },
    }
    (OUT_DIR / "hazus_nsi_loss_rebuild_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    print(score.to_string())
    print(f"Best: {best}")
    print(json.dumps(summary["best_baseline_by_material"], indent=1))
    for st in step_summary:
        print(f"{st['step']:30s} base {st['baseline_total_usd'] / 1e9:7.2f} B$  -10% {st['minus10pct_total_usd'] / 1e9:7.2f} B$  "
              f"p = {st['power_law_exponent']:.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
