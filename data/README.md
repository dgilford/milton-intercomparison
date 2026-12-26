# Data

`data/` holds every input, intermediate and output of the analysis. **Git tracks no data here**, only these READMEs and
the CSI: TCs parameter configs (`inputs/csi_tcs/csi_tcs_config_*.json`). The data come from the paper's Zenodo deposit and
from cited sources (`docs/ZENODO_DEPOSIT.md`); `reproduce.sh` regenerates every intermediate and output from the inputs.

## Tiers

- `inputs/<method>/`: what each method group delivered, what we extracted or digitized from cited sources, and the few
  values we set by hand. There is one version of each file, named for what it contains. Each folder's README lists its
  files with their SHA-256.
- `intermediate/<method>/`: written by one script and read by another.
- `outputs/<method>/`: read by the paper's tables, figures and in-text numbers.

## By method

| Method | `inputs/` | `intermediate/` | `outputs/` |
|---|---|---|---|
| `wrf` | Per-member intensities, positions and interpolated landfall; ΔSST, SST and T500 fields | Normalized nudged ensemble (`scripts/normalize_wrf_spectral_nudging.py`; paths registered in `scripts/wrf_inputs.py`) | Diagnostics the paper quotes: track offset, SST along track, landfall geometry, interpolated landfall (`docs/WRF_METHODOLOGY_MILTON.md`) |
| `csi_tcs` | Parameter configs, κ decay parameters, ΔSST/ΔPI forcing maps at the LMI | Monte Carlo samples and summaries (`synoptic/`) | Export to the method table |
| `iris` | Event sets (central and ±1σ PI trend), potential-intensity fields, wind footprint | | IRIS summary (`scripts/iris_summary.py`) |
| `iris_dm` | Tabulated damage curve | Emulator, baseline inference, IRIS-DM vs Hazus-NSI sensitivity | Curve fit, extrapolation forms, damage summary |
| `hazus_nsi` | Delivered loss table; NSI buildings and Hazus 6.1 workbook (cited) | Loss-model fit, damage assumptions | Revised loss table, tabulated loss curve, building types, exposure, damage summary (`docs/HAZUS_NSI_MODEL.md`) |
| `slp_based` | Analog dates, delivered results, our absolute values | Per-°C record | Current-ERA5 fields and validation (`scripts/slp_based_era5_maps.py`) |
| `track_based` | Analogs per catalog at LMI and landfall | Per-catalog variants, CHAZ + MIT-Open record (`scripts/track_based_variants.py`, `scripts/analog_records.py`) | |
| `observations` | Milton's IBTrACS track, digitized cyclone phase-space values; cited IBTrACS, HadCRUT5 and FSU phase-space images | | |
| `synthesis` | ΔGMT per method | Analog components per °C | Method table (`authoritative_records.*`), meta-analysis, in-text numbers, literature benchmarks, damage synthesis |
