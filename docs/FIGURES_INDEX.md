# Figures and tables index

Every figure in the paper is drawn by `notebooks/figures.ipynb`, one section per figure, and saved as `paper_figures/{pdf,png}/fig<N>.*`. The notebook only draws: every number it plots is computed by a script that `reproduce.sh` runs first. The tables are written by `scripts/paper_tables.py` as `paper_figures/tables/table<N>.{csv,md}`.

## Figures

| Figure | Content | Inputs (script that writes them) |
|---|---|---|
| `fig1` | Tracks, LMI and landfall points, and each method's sampling region | IBTrACS; WRF tracks (`scripts/normalize_wrf_spectral_nudging.py`); IRIS events (`data/inputs/iris/`); WRF ΔSST |
| `fig2` | Attributable intensity change per °C, by method and synthesis | `data/outputs/synthesis/authoritative_records.csv` (`scripts/build_authoritative_intercomparison.py`); `data/outputs/synthesis/meta_analysis/small_sample_summary.csv` (`scripts/meta_analysis_gmt_scaled.py`) |
| `fig3` | Attributable share of damage at +1.3 °C, by method and damage model | `data/outputs/iris_dm/iris_dm_presentation_summary.csv`, `data/outputs/hazus_nsi/hazus_nsi_damage_presentation_summary.csv`, `data/outputs/synthesis/synthesis_damage_1p3c.csv` (`scripts/iris_dm_presentation.py`, `scripts/hazus_nsi_damage_presentation.py`, `scripts/compact_damage_summary.py`) |
| `figS1` | Hart cyclone phase space, ERA5 and GFS | `data/inputs/observations/hart_cps_milton_digitized.csv` (`scripts/digitize_milton_cps.py`; `docs/CPS_GUIDANCE.md`) |
| `figS2` | How each method works (schematic) | None |
| `figS3` | ΔSST imposed in WRF | `data/inputs/wrf/wrf_delta_sst_historical_minus_histnat.nc` |
| `figS4` | ΔT500 imposed in WRF at initialization | `data/inputs/wrf/wrf_free_running_t500_*.nc` |
| `figS5` | WRF member and observed intensity | `data/intermediate/wrf/*_Milton_nudged.csv`; IBTrACS |
| `figS6` | CSI: TCs attributable ΔSST, damped by nonlocal warming | `data/inputs/csi_tcs/csi_tcs_forcing_maps_lmi.nc` |
| `figS7` | CSI: TCs attributable ΔPI | `data/inputs/csi_tcs/csi_tcs_forcing_maps_lmi.nc` |
| `figS8` | CSI: TCs decay to landfall | `data/inputs/csi_tcs/csi_tcs_config_synoptic.json`, `data/inputs/csi_tcs/csi_tcs_decay_parameters.json`, `data/outputs/csi_tcs/milton_intercomparison_export.csv` |
| `figS9` | ΔPI imposed in IRIS | `data/inputs/iris/iris_pi_{factual,counterfactual}.nc` |
| `figS10` | SLP-based analog maps | `data/outputs/slp_based/slp_based_era5_maps.nc` (`scripts/slp_based_era5_maps.py`); drawn by `draw_slp_based_era5_maps()` in `scripts/plot_slp_based_era5_maps.py` |
| `figS11` | Track-based analog positions at landfall | `data/inputs/track_based/track_based_analogs_*_landfall.csv` |
| `figS12` | Track catalogs, individually and combined | `data/intermediate/track_based/variant_summary.csv`, `variant_records.json` (`scripts/track_based_variants.py`) |
| `figS13` | Synthesis: equal weight and modified Knapp–Hartung | `data/outputs/synthesis/meta_analysis/` (`scripts/meta_analysis_gmt_scaled.py`) |
| `figS14` | Wind footprint used by the damage models | `data/inputs/iris/iris_wind_footprint.nc` |
| `figS15` | Hazus-NSI damage model: loss curves by material, exposure and loss shares, loss vs wind reduction | `data/outputs/hazus_nsi/` loss curves, building types, exposure and revised loss table (`scripts/hazus_curves.py`, `scripts/hazus_nsi_loss_rebuild.py`, `scripts/hazus_nsi_loss_map.py`) |
| `figS16` | IRIS-DM: tabulated curve, fit and extrapolation forms | `data/outputs/iris_dm/iris_dm_fit.json`, `iris_dm_extrapolation_forms.csv` (`scripts/iris_dm_fit.py`, `scripts/iris_dm_extrapolation_check.py`) |
| `figS17` | Baseline and attributable Hazus-NSI loss per 0.05° cell | `data/outputs/hazus_nsi/hazus_nsi_loss_grid.csv` (`scripts/hazus_nsi_loss_map.py`), `data/outputs/synthesis/synthesis_damage_1p3c.csv`, the IRIS footprint |
| `figS18` | Damage response of both damage models | `data/outputs/hazus_nsi/hazus_loss_curve.csv`, `hazus_nsi_loss_revised.csv`, `data/outputs/iris_dm/iris_dm_fit.json` |

## Tables

| Table | Content |
|---|---|
| `table1` | The methods: conditioning, attributable warming (ΔGMT) and averaging periods |
| `table2` | ΔVmax per °C [95 %] by method and synthesis, at LMI and landfall; the change at +1.3 °C as a percentage of the observed intensity (77.2 / 54.0 m/s). Unrounded values, the modified-KH weights and P(>0) are in `table2_numbers.csv` |
| `tableS1` | WRF landfall time, position and intensity per member (`scripts/wrf_interpolated_landfall_variant.py`) |
| `tableS2` | As Table 1, for the individual track catalogs |
| `tableS3` | Synthesis notation with each quantity's value at LMI and landfall (`docs/META_ANALYSIS_GMT_SCALED.md`) |

## Map overlays (for captions)

- **Colors** follow Fig. 2: IRIS slate gray, SLP-based analog dark red, track-based analog pale red; WRF historical burnt orange and hist-nat purple. WRF member circles are at 00Z 10 Oct.
- **IRIS event selection** (gray dash-dot circle): landfall within 200 km (great circle) of 27.3°N 82.7°W, the 00Z 10 Oct IBTrACS position (`SELECTION_CENTRE` in `scripts/iris_summary.py`).
- **SLP-based analog search domains** (dark-red boxes, read from `data/inputs/slp_based/slp_based_absolute.json`): LMI 96–86°W, 17–26°N on 7 Oct (dotted) and landfall 88–78°W, 23–31°N on 10 Oct (solid).
- **Track-based analog search radii** (dashed circles): 300 km for CHAZ, MIT-Open and SEAS5-20C and 1000 km for IBTrACS, centered on the IBTrACS 18Z 7 Oct LMI (21.7°N 91.3°W) and 00Z 10 Oct landfall (27.3°N 82.7°W) positions.
