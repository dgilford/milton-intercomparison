# Scripts index

`reproduce.sh` runs these scripts in order and then `notebooks/figures.ipynb`, which draws the figures. Scripts marked **Provenance** made a deposited input and are not run by `reproduce.sh`; they need the cited downloads or the CDS (README.md).

Labels:

- **Canonical**: current script-first path for a table, figure, or report used by the project.
- **Diagnostic**: QA, sensitivity, or presentation-support output.
- **Helper**: imported by the other scripts.
- **Sensitivity**: an alternative definition whose result the supplement reports.
- **Provenance**: made a deposited file; not run by `reproduce.sh`.

## Authoritative synthesis

- **Canonical** `build_authoritative_intercomparison.py` - assembles method-specific outputs into `data/outputs/synthesis/authoritative_records.{json,csv}`.
- **Helper** `authoritative_intercomparison.py` - shared logic for authoritative intercomparison records.
- **Canonical** `compact_damage_summary.py` - attributable damage at +1.3 °C in one table (both damage models, each method at its mean ΔVmax) and the damage of the equal-weight synthesis.
- **Canonical** `in_text_numbers.py` - recomputes the numbers the paper quotes in prose and compares each with the printed value → `data/outputs/synthesis/in_text_numbers.csv`; run by `reproduce.sh`.
- **Canonical** `paper_tables.py` - every table of the paper (1, 2, S1–S3) → `paper_figures/tables/`.

## Meta-analysis

- **Canonical** `meta_analysis_gmt_scaled.py` - k = 5 per-°C synthesis: equal weight (main) and modified Knapp–Hartung (supplement); draws its own forest plots.
- **Canonical** `literature_benchmarks.py` - the Discussion's comparison: the equal-weight synthesis at LMI beside Knutson et al. (2020), in % per °C (checked by `in_text_numbers.py`)

## Method-specific processing

- **Canonical** `track_based_variants.py` - per-catalog records and the track-based analog (CHAZ + MIT-Open).
- **Canonical** `analog_records.py` - per-°C records of the SLP-based and track-based analogs.
- **Provenance** `slp_based_era5_maps.py` - rebuilds the SLP-based analog maps (Fig. S10) from ERA5 and the delivered ClimaMeter analog dates: 0.5° event-day fields, present − past composites with a 1000-member permutation test, and a validation against the delivered values → `data/outputs/slp_based/slp_based_era5_maps.nc`, `slp_based_era5_validation.csv` (`--fetch` downloads ERA5 first).
- **Helper** `slp_based_era5_fetch.py` - CDS download for the above (run under a Python with `cdsapi` ≥ 0.7, e.g. the CSI-TCs pixi env; raw files go to the git-ignored `data/inputs/slp_based/era5_raw/`).
- **Canonical** `plot_slp_based_era5_maps.py` - draws Fig. S10 from `slp_based_era5_maps.nc` ; `notebooks/figures.ipynb` calls it for `figS10`, and run alone it writes to `paper_figures/extra/`.
- **Canonical** `iris_summary.py` - summarizes IRIS factual/counterfactual CSVs and optional PI fields.
- **Canonical** `normalize_wrf_spectral_nudging.py` - normalizes the verbatim spectral-nudged WRF delivery (intensity file + separate positions-only track file) into the repo's WRF CSV schema (writes `data/intermediate/wrf/*_Milton_nudged.csv` + manifest).
- **Diagnostic** `wrf_track_offset_diagnostics.py` - nudged WRF hist-nat − hindcast track offset by nudging phase, and storm-centred SST split into imposed and track-induced parts (at member LMI, 18Z 7 Oct, 00Z 10 Oct); drops duplicate-track members.
- **Diagnostic** `wrf_landfall_geometry.py` - distance offshore and lead time of each WRF member at its landfall sample, an independent check of the crossing times, and ΔVmax under alternative sampling rules and equal lead times → `data/outputs/wrf/wrf_landfall_geometry_*`.
- **Sensitivity** `wrf_interpolated_landfall_variant.py` - validates the WRF team's interpolated coastline-crossing table against the 3-hourly CSVs, recomputes every crossing independently, writes the supplement's SI-unit table (`data/outputs/wrf/wrf_interpolated_landfall_si_table.csv`) and writes the storm-relative landfall variant (`--write-authoritative-variant` → `data/outputs/synthesis/sensitivity/authoritative_records_wrf_landfall_interpolated.csv`).

## CSI: TCs integration helpers

- **Helper** `csi_tcs_outputs.py` - parent-project helpers for CSI: TCs outputs.
- **Canonical** `csi_tcs/compute_dai_distributions.py` - CSI: TCs Monte Carlo ΔVmax distributions from `data/inputs/csi_tcs/csi_tcs_config_synoptic.json` → `data/intermediate/csi_tcs/synoptic/`.
- **Canonical** `csi_tcs/export_milton_intercomparison_csv.py` - the CSI: TCs rows of the method table → `data/outputs/csi_tcs/milton_intercomparison_export.csv`.
- **Helper** `csi_tcs/path_safety.py`, `csi_tcs/legacy_paths.py` - path helpers for the two scripts above.

## Damage and impacts

- **Canonical** `hazus_nsi_losses.py` - checks the tabulated loss curve (`data/outputs/hazus_nsi/hazus_loss_curve.csv`) against the revised rebuilt table (`data/outputs/hazus_nsi/hazus_nsi_loss_revised.csv`), fits the descriptive power law and draws the loss-by-material panels.
- **Helper** `hazus_loss_model.py` - the Hazus wind building-loss model (IRIS footprint → gust → Hazus curve → loss by material), one function per step; also runs standalone (`--as-delivered` reproduces the delivered calculation); see `docs/HAZUS_NSI_MODEL.md`.
- **Provenance** `hazus_curves.py` - extracts the Hazus 6.1 building-loss curves from PhysRisk's workbook into `data/outputs/hazus_nsi/hazus_wind_building_loss_curves.csv`.
- **Provenance** `hazus_nsi_buildings.py` - rebuilds the Hazus-NSI mapped-buildings file (NSI 2022 Florida plus a Hazus type per building) from the public NSI download.
- **Provenance** `hazus_nsi_loss_rebuild.py` - runs `hazus_loss_model.py` on the repo inputs: scores implementation variants against the delivered Hazus-NSI table, records the three revisions step by step, and writes the revised table and the loss curve the damage chain interpolates; reports the manufactured-housing loss that a label mismatch dropped from the delivered table.
- **Provenance** `hazus_nsi_loss_map.py` - grids the revised building-level loss (0.05° cells, every wind-reduction scenario) and tabulates exposure vs loss by material, for the paper's loss map and exposure panel.
- **Helper** `hazus_nsi.py` - the Hazus-NSI loss model (`LossModel`), interpolated in `data/outputs/hazus_nsi/hazus_loss_curve.csv`; it has the same interface as the IRIS-DM model in `iris_dm.py`.
- **Helper** `damage_attribution.py` - what the three damage steps share: each method's landfall ΔVmax samples and the summary of the damage they imply under either model. The samples are drawn in one place with one seed, so both damage models are given the same ones; `compact_damage_summary.py` raises if their summaries disagree on them.
- **Canonical** `hazus_nsi_damage_presentation.py` - attributable damage at +1.3 °C under Hazus-NSI, by method (Fig. 3).
- **Helper** `iris_dm.py` - the IRIS-DM model (`IrisDM`): the tabulated ±20 % curve and the emulator beyond it.
- **Provenance** `iris_dm_fit.py` - writes the IRIS-DM curve from IRIS's tabulated ±20 % curve (and digitizes IRIS's ±10 % figure as a check).
- **Canonical** `iris_dm_presentation.py` - attributable damage at +1.3 °C under IRIS-DM, by method (Fig. 3), and IRIS's own baselines under both damage models.
- **Canonical** `iris_dm_extrapolation_check.py` - IRIS-DM curve forms beyond IRIS's tabulated ±20 %, and the emulator's in-sample and hold-out error; run by `reproduce.sh`.

## Hart CPS context

- **Provenance** `digitize_milton_cps.py` - digitizes key Milton CPS points from Hart graphics and writes supporting figures.

## Boundary conditions, tracks, and utilities

- **Helper** `ibtracs_utils.py` - reads one storm from IBTrACS; `observed_intensity_ms()` gives Milton's observed wind at the two comparison times.
- **Helper** `hadcrut5.py` - HadCRUT5 ΔGMT between two periods (catalog and SLP-based analog ΔGMT; `docs/CONVENTIONS.md`).
- **Helper** `constants.py` - unit conversions, the two comparison times (LMI and landfall, UTC) and the warming at which damage is reported.
- **Helper** `wrf_inputs.py` - registry of WRF input sets (`WRF_DEFAULT` = spectral-nudged), track-source resolution, and output directories. Import paths from here; do not hard-code WRF CSV paths.
- **Helper** `method_metadata.py` - shared method ordering, labels, colors, markers, and per-degree scaling helper.
- **Helper** `io_utils.py` - shared JSON/CSV/SHA-256 helpers.
- **Helper** `stats_utils.py` - shared finite-sample summary, SE, probability, and nearest-time helpers.
- **Helper** `xlsx_utils.py` - minimal XLSX table reader and SHA-256 helper.

