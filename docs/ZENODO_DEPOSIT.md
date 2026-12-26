# Zenodo data deposit

This repository holds code and documentation only. The data the paper's tables, figures and numbers depend on are in the paper's Zenodo deposit ([doi:10.5281/zenodo.25245263](https://doi.org/10.5281/zenodo.25245263)), with the same relative paths as here. Data that can be downloaded from a cited source are cited instead. The deposit's `SHA256SUMS` lists every file with its SHA-256; check a download with `sha256sum -c SHA256SUMS`.

The deposit and this repository's code together reproduce every table and figure (`README.md`). The deposit holds what `reproduce.sh` reads, plus the outputs it writes, so each output can be compared with a fresh run.

## Layout

`data/` has three tiers, each split by method (`wrf`, `csi_tcs`, `iris`, `iris_dm`, `hazus_nsi`, `slp_based`, `track_based`, plus `observations` and `synthesis`):

- `data/inputs/`: what the method groups delivered, what we extracted or digitized from cited sources, and the few values we set by hand. Delivered files are renamed for what they contain; there is one version of each.
- `data/intermediate/`: written by one script and read by another.
- `data/outputs/`: what the paper's tables, figures and in-text numbers read.

## Inputs

| Path | Source | Contents |
|---|---|---|
| `data/inputs/wrf/wrf_member_intensity_{historical,histnat}.csv` | WRF team | Per-member 3-hourly Vmax (kt) of the spectral-nudged ensembles. The pressure columns (`E* slp`) are not verified and not used |
| `data/inputs/wrf/wrf_member_tracks.xlsx` | WRF team | Per-member positions, sheets `Hindcast` and `Histnat` |
| `data/inputs/wrf/wrf_member_interpolated_landfall.csv` | WRF team | Per-member interpolated coastline crossings |
| `data/inputs/wrf/wrf_delta_sst_historical_minus_histnat.nc` | WRF team | Imposed ΔSST |
| `data/inputs/wrf/wrf_sst_{historical,histnat}.nc` | WRF team | Initial SST of each experiment, for the track-offset diagnostic |
| `data/inputs/wrf/wrf_free_running_t500_{historical,histnat}_e{01..10}.nc` | WRF team | Per-member 500 hPa temperature of the free-running runs, carrying the CMIP6 boundary conditions |
| `data/inputs/csi_tcs/csi_tcs_decay_parameters.json` | CSI: TCs | κ decay parameters, converted without change from the system's `parms_kappa_alg.npy` so that no reader loads a pickle (the `csi_tcs_config_*.json` parameter files are in this repository) |
| `data/inputs/csi_tcs/csi_tcs_forcing_maps_lmi.nc`, `…_checks.json` | CSI: TCs | ΔSST and ΔPI forcing maps at the LMI |
| `data/inputs/iris/iris_events_{factual,counterfactual}.csv` | IRIS | Central event sets |
| `data/inputs/iris/iris_events_{factual,counterfactual}_pi_{plus,minus}1sigma.csv` | IRIS | ±1σ PI-trend event sets |
| `data/inputs/iris/iris_pi_{factual,counterfactual}.nc` | IRIS | Potential-intensity fields |
| `data/inputs/iris/iris_wind_footprint.nc` | IRIS | Wind footprint |
| `data/inputs/iris_dm/iris_dm_damage_curve.csv` | IRIS-DM | Tabulated damage curve over ±20 % ΔVmax |
| `data/inputs/hazus_nsi/hazus_nsi_losses_by_material_delivered.csv` | Hazus-NSI | Delivered loss table (reproduction target) |
| `data/inputs/slp_based/slp_based_analog_dates.csv` | SLP-based analog | Analog dates, the input to our current-ERA5 reproduction |
| `data/inputs/slp_based/slp_based_results_delivered.csv` | SLP-based analog | Delivered values (validation target) |
| `data/inputs/slp_based/slp_based_absolute.json` | ours | Absolute ΔVmax of our current-ERA5 reproduction |
| `data/inputs/track_based/track_based_analogs_{chaz,mit_open,ibtracs,seas5_20c}_{lmi,landfall}.csv` | Track-based analog | Analogs per catalog at LMI (18 UTC 7 Oct) and landfall (00 UTC 10 Oct) |
| `data/inputs/observations/ibtracs_milton_{6hourly,intra6hourly}.csv` | ours, from IBTrACS | Milton's track |
| `data/inputs/observations/hart_cps_milton_digitized.csv` | ours, from the FSU CPS archive | Digitized cyclone phase-space values |
| `data/inputs/synthesis/scaling_assumptions.json` | ours | ΔGMT per method |

## Intermediates and outputs

| Path | Contents |
|---|---|
| `data/intermediate/wrf/` | Normalized nudged ensemble (`{hindcast,histnat}_Milton_nudged.csv`) and its `normalization_manifest.json` |
| `data/outputs/wrf/` | The WRF diagnostics the paper quotes: track offset and SST along track, interpolated landfall, landfall geometry |
| `data/intermediate/csi_tcs/synoptic/` | CSI: TCs Monte Carlo samples and summaries |
| `data/outputs/csi_tcs/milton_intercomparison_export.csv` | CSI: TCs export to the method table |
| `data/outputs/iris/milton_iris_inputs_summary.json` | IRIS summary |
| `data/intermediate/iris_dm/`, `data/outputs/iris_dm/` | IRIS-DM curve fit, emulator, hold-out error and damage summary |
| `data/intermediate/hazus_nsi/`, `data/outputs/hazus_nsi/` | Hazus-NSI revised loss table, the tabulated loss curve the damage chain interpolates (`hazus_loss_curve.csv`), loss-model checks, building types, our extract of the Hazus 6.1 curves with the PhysRisk license that covers it, damage summary |
| `data/intermediate/slp_based/`, `data/outputs/slp_based/` | Per-°C record; current-ERA5 fields and validation against the delivered values |
| `data/intermediate/track_based/` | Track-based analog record and per-catalog variants |
| `data/intermediate/synthesis/` | Analog components per °C |
| `data/outputs/synthesis/` | Method table (`authoritative_records.*`), in-text numbers, literature benchmarks, damage synthesis |
| `data/outputs/synthesis/meta_analysis/` | Equal-weight and modified Knapp–Hartung summaries and their inputs |

## Cited, not deposited

| Local path | Source |
|---|---|
| `data/inputs/observations/IBTrACS.NA.v04r01.nc` | NOAA NCEI IBTrACS v04r01 (Knapp et al. 2010; data DOI 10.25921/82ty-9e16). The file is reissued, so results can shift slightly with the download date |
| `data/inputs/observations/HadCRUT.5.0.2.0.analysis.summary_series.global.annual.csv` | HadCRUT 5.0.2.0 (Morice et al. 2021) |
| `data/inputs/slp_based/era5_raw/` | ERA5 (Hersbach et al. 2020) via the Copernicus Climate Data Store; `scripts/slp_based_era5_fetch.py` downloads it |
| `data/inputs/hazus_nsi/hazus_nsi_mapped_buildings.csv` | USACE National Structure Inventory 2022, Florida; `scripts/hazus_nsi_buildings.py` downloads it and rebuilds the file, Hazus building types included |
| `data/inputs/hazus_nsi/HazusWindDamFunctions_Hazus61.xlsx` | FEMA Hazus 6.1 wind damage functions, obtained from OS-Climate PhysRisk; our extract is deposited |
| `data/inputs/observations/hart_cps/` | FSU cyclone phase-space archive (Hart 2003); the digitized values are deposited |

`reproduce.sh` needs only the first two (`README.md`). The others are inputs to the provenance scripts listed in `scripts/README.md`.

## License and attribution

The deposit is released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), the same license as the code in this repository (`LICENSE`). Files derived from third-party data carry the notices below, which also apply when you redistribute them.

| Source | Deposited files derived from it | Terms and notice |
|---|---|---|
| ERA5 (Hersbach et al. 2020), Copernicus Climate Change Service | `data/outputs/slp_based/slp_based_era5_maps.nc` and the SLP-based values computed from it (`data/inputs/slp_based/slp_based_absolute.json`, `data/intermediate/slp_based/`); the ΔPI fields in `data/inputs/csi_tcs/csi_tcs_forcing_maps_lmi.nc` | Contains modified Copernicus Climate Change Service information (2026). Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains. |
| HadCRUT 5.0.2.0 (Morice et al. 2021), Met Office Hadley Centre | The ΔGMT values in `data/inputs/synthesis/scaling_assumptions.json` and the track-based records | HadCRUT.5.0.2.0 data were obtained from https://www.metoffice.gov.uk/hadobs/hadcrut5 on 4 December 2026 and are © British Crown Copyright, Met Office 2020, provided under an Open Government Licence (v3). |
| IBTrACS v04r01 (Knapp et al. 2010; doi:10.25921/82ty-9e16), NOAA NCEI | `data/inputs/observations/ibtracs_milton_{6hourly,intra6hourly}.csv` | U.S. Government work; please cite Knapp et al. (2010) and the dataset DOI. |
| National Structure Inventory 2022, U.S. Army Corps of Engineers | The Hazus-NSI loss tables and building types in `data/outputs/hazus_nsi/` | U.S. Government data; please cite the NSI 2022 release. |
| FEMA Hazus 6.1 wind damage functions (FEMA), obtained from OS-Climate PhysRisk | `data/outputs/hazus_nsi/hazus_wind_building_loss_curves.csv`, `hazus_loss_curve.csv` | The damage functions are FEMA's Hazus 6.1 (U.S. Government work); please cite FEMA Hazus 6.1. They were taken from OS-Climate PhysRisk, which is licensed under the [Apache License 2.0](https://www.apache.org/licenses/LICENSE-2.0); a copy of that license, which applies to these two files only, is deposited as `data/outputs/hazus_nsi/LICENSE_PhysRisk_Apache-2.0.txt`. |
| FSU cyclone phase-space archive (Hart 2003) | `data/inputs/observations/hart_cps_milton_digitized.csv` | Values digitized from the archive's Milton diagrams with the author's permission; please cite Hart (2003). |

## Not deposited

Outputs of diagnostics that the paper does not use, superseded versions of delivered files, presentation material from the groups, and internal working files.
