# Hazus-NSI wind building-loss model

The Milton structural-loss calculation applies FEMA Hazus 6.1 wind curves to NSI buildings under the IRIS wind footprint. This repository implements the calculation described in the Hazus-NSI loss report and checks it against the delivered loss table (`data/inputs/hazus_nsi/hazus_nsi_losses_by_material_delivered.csv`). Three revisions to the delivered calculation are applied on top. The revised table (`data/outputs/hazus_nsi/hazus_nsi_loss_revised.csv`) feeds the damage chain.

## Code

| File | Role |
|---|---|
| `scripts/hazus_loss_model.py` | **The model.** One function per step (below). Needs only numpy, pandas and xarray, with no other repo imports, so it also runs standalone |
| `scripts/hazus_nsi_buildings.py` | Rebuilds the mapped-buildings file, including each building's Hazus type, from the public NSI 2022 Florida download; the mapping rule is in its docstring |
| `scripts/hazus_curves.py` | Extracts the curves from `HazusWindDamFunctions_Hazus61.xlsx` into `data/outputs/hazus_nsi/hazus_wind_building_loss_curves.csv` |
| `scripts/hazus_nsi_loss_rebuild.py` | Runs the model on the repo inputs: reproduction check, revision steps, revised table |
| `scripts/hazus_nsi_loss_map.py` | Same per-building losses, summed on 0.05° cells for the paper map |

Standalone run (about 1 min and 1.5 GB of memory for 8.4 M buildings):

```bash
python scripts/hazus_loss_model.py \
    --buildings data/inputs/hazus_nsi/hazus_nsi_mapped_buildings.csv \
    --footprint data/inputs/iris/iris_wind_footprint.nc \
    --curves data/outputs/hazus_nsi/hazus_wind_building_loss_curves.csv \
    --compare-to data/outputs/hazus_nsi/hazus_nsi_loss_revised.csv
```

- `--as-delivered` turns the three revisions off and reproduces the original calculation; compare with `data/inputs/hazus_nsi/hazus_nsi_losses_by_material_delivered.csv`.
- Output tables are in USD, in the delivered table's format: one row per scenario (`base`, `base-1pct` … `base-10pct`), one column per material (C concrete, H manufactured housing, M masonry, S steel, W wood).

## The model

For every building and every scenario k = 0, 1, …, 10 % (`scenario_building_losses`):

1. **Wind at the building:** IRIS footprint (1-min sustained, m/s, 0.01° grid) at the nearest grid cell. No wind (footprint masked below 17.5 m/s, or building outside the grid) → zero loss.
2. **Scenario wind:** sustained wind × (1 − k/100).
3. **Gust:** × 1.28 (1-min sustained → 3-s gust).
4. **Loss ratio:** Hazus building-loss curve of the building's `hazus_type`, interpolated linearly at the gust (end values held outside 50–250 mph, as PhysRisk does). Types with no curve → zero loss.
5. **Damage threshold (revised):** loss ratio = 0 where the scenario *sustained* wind is below 25.7 m/s.
6. **Loss:** loss ratio × `val_struct`, summed by `bldgtype`.

**Curves.** A Hazus type has several wind-characteristic variants (wbID: roof shape, shutters, …) and five terrains. As in PhysRisk's default, the model uses each type's unrounded mean over all of them (`terrain_id` 0 in the CSV). The source is the Hazus "Building Loss" measure (`DamLossDescID` 5).

## Revisions to the delivered calculation

`prepare_buildings` applies the type corrections and `scenario_building_losses` the threshold. They are cumulative (`data/outputs/hazus_nsi/hazus_nsi_loss_revision_steps.csv`):

| Step | Change | Base loss (B$) | −10 % wind (B$) | Exponent p |
|---|---|---|---|---|
| 0 | As delivered (`--as-delivered`) | 69.90 | 31.73 | 7.37 |
| 1 | + manufactured housing: `MH94HUD-III` in the building file is `MH94HUDIII` in Hazus, so it never matched a curve | 70.70 | 32.06 | 7.38 |
| 2 | + `UNKNOWN` buildings (17,918, all masonry) get the most frequent masonry type, MSF1 | 71.35 | 32.33 | 7.39 |
| 3 | + zero loss below 25.7 m/s sustained wind (50 kt; Emanuel 2011, Eberenz et al. 2021). This replaces the footprint's 17.5 m/s mask as the effective threshold | **70.85** | **31.87** | **7.45** |

p is the exponent in total loss ∝ (wind multiplier)^p: a least-squares fit through the origin in log-log space over k = 1…10 %. p only describes the curve near the observed wind. The damage chain interpolates the revised model run from a 50 % stronger wind to zero wind in 0.5 % steps (`loss_curve`, written to `data/outputs/hazus_nsi/hazus_loss_curve.csv`), because the power law departs from the model outside 0…10 % (at a 10 % stronger wind the model gives 1.85× the observed loss, the power law 2.03×). The delivered table gives 69.20 B$ and p = 7.34. Caveat: the `UNKNOWN` buildings average $1.86 M structure value, so they are probably mostly non-residential.

## Agreement with the delivered table

Step 0 matches the delivered table to within 0–1.3 % in total and within 3.1 % per material in every scenario. Three implementation details are not in the report. `hazus_nsi_loss_rebuild.py` sweeps them, and the model uses the best match (the script fails if that changes):

- wind lookup: nearest grid cell (bilinear also tested);
- curves: mean over the five terrains, the PhysRisk default (open terrain only also tested);
- curves unrounded (PhysRisk ≥ 1.10 rounds stored curves to 2 decimals; also tested).

The remaining ~1 % is not resolved. A different PhysRisk version or interpolation detail could explain it.
