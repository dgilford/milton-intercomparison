# Conventions

The conventions behind every table, figure and number in the paper. Each row gives the convention, its value and the reason for it. The synthesis notation is in `docs/META_ANALYSIS_GMT_SCALED.md` ("Notation").

## Reference times and positions

| Convention | Value | Why |
|---|---|---|
| Lifetime maximum intensity (LMI) | 150 kt at 18:00 UTC 7 Oct 2024, 21.70°N 91.30°W (IBTrACS 6-hourly) | The 6-hourly best-track maximum, which every method can resolve |
| Landfall | 00:00 UTC 10 Oct 2024, the last 6-hourly time before landfall: WRF, CSI: TCs and IRIS sample it, and the track-based analogs are centered on its position. The SLP-based analog uses the 10 Oct daily mean | A near-identical definition across methods. The SLP-based analog's ERA5 inputs are daily |
| Observed landfall | 00:30 UTC 10 Oct 2024 near Siesta Key, Florida, as a category 3 hurricane (NHC) | Reported for context; no method samples it |
| Times | UTC | |

## Units and uncertainty

| Convention | Value | Why |
|---|---|---|
| Wind speed | m/s; knots × 0.514444, km/h ÷ 3.6 (`scripts/constants.py`) | One unit across methods |
| ΔVmax sign | Factual − counterfactual (2024 climate minus a cooler one); positive means climate change made Milton stronger | |
| Data products | Center ± 1σ | |
| Paper text and figures | 95 % intervals: y_m ± 1.96 s_m per method; the central 95 % interval of a t₄ distribution for the synthesis | |
| Center | The mean for every method, CSI: TCs' Monte Carlo mean included | One kind of center across methods |
| What σ covers | Not the same for each method: WRF σ is a sampling SE only; IRIS σ is its potential-intensity-trend ±1σ; CSI: TCs σ includes parametric uncertainty; the track-based σ includes the spread between its two catalogs | Each group's uncertainty is used as delivered, converted only to ±1σ. Details in `docs/META_ANALYSIS_GMT_SCALED.md` |

## Warming per method (ΔGMT)

Each method's ΔVmax is divided by the warming it refers to, rounded to the nearest 0.1 °C. ΔGMT is treated as exact, and ΔVmax is assumed linear in it.

| Method | ΔGMT (°C) | Basis |
|---|---|---|
| WRF | 0.8 | CMIP6 multi-model-mean GMST, historical minus hist-nat, 1995–2014 (Bercos-Hickey et al. 2022). The forcing omits warming after 2014, so the per-°C value assumes linearity |
| CSI: TCs | 1.3 | 2024 HadCRUT5 trend value relative to 1850–1899 (1.279 °C), on the attribution system's 0.1 °C grid |
| IRIS | 1.3 | Compares potential intensity in 2024 with pre-industrial (1850–1900); same warming as CSI: TCs |
| Track-based analog | 0.5 | HadCRUT5, 1985–2019 minus 1950–1984 (0.531 °C), the periods of its two catalogs, CHAZ and MIT-Open (`scripts/hadcrut5.py`). Each catalog's ΔVmax is divided by it before the two are mixed, so the method table stores this row per °C (`gmt_change_c` = 1). The supplement's other catalogs: IBTrACS the same periods and value; SEAS5-20C 1956–2010 minus 1901–1955 (0.393 → 0.4) |
| SLP-based analog | 0.6 | HadCRUT5, 1987–2023 minus 1950–1986 (0.591 °C) |

## Method definitions

| Method | Convention | Why |
|---|---|---|
| WRF | Spectrally nudged ensembles, 10 members each. LMI: each member's maximum, then the difference of ensemble means. Landfall: every member at 00:00 UTC 10 Oct, the difference of ensemble means. Unpaired, with the two SEs combined | A difference of ensemble means at a fixed time does not depend on following single members through time, which the per-member output does not support (no 3-hourly persistence) |
| CSI: TCs | Monte Carlo mean and s.d. of the synoptic bundle built from `data/inputs/csi_tcs/csi_tcs_config_synoptic.json` | The config is the source of truth for the parameter set |
| IRIS | Return-period estimand: the 2024 return period of the observed intensity, read off as a pre-industrial return value; ΔVmax = RV_2024 − RV_preindustrial. Events land within 200 km of 27.3°N 82.7°W | IRIS's own attribution estimand |
| Track-based analog | Equal-weight mixture of the CHAZ and MIT-Open catalogs, used in the synthesis as its moment-matched Normal (variance = within + between catalogs). IBTrACS and SEAS5-20C appear only in a supplementary figure | The two synthetic-storm catalogs, over the same periods |
| SLP-based analog | Our reproduction of the ClimaMeter analysis with current ERA5 (the delivered analog dates); σ is the ClimaMeter resampling s.d.: two independent sets of 30 days drawn without replacement from the pooled 60, differenced | The current ERA5 release for both periods |

## Synthesis

| Convention | Value | Why |
|---|---|---|
| Headline | Equal-weight mean of the five methods with a t₄ 95 % interval from their spread, and P(>0) | The methods' σ are not comparable constructs, so they are not used as weights |
| Supplement | Modified Knapp–Hartung | Uses the σ, for comparison |
| P(>0) | Assumes zero error correlation between methods | |
| Order of results | Landfall first, then LMI | Landfall is the impact-relevant time and the most comparable definition |

## Damage

| Convention | Value | Why |
|---|---|---|
| Model names | Hazus-NSI and IRIS-DM | |
| Damage change | (D_obs − D_cf) / D_obs; bounded above by +100 %, not below | Below −100 % means a stronger counterfactual storm doing more than twice the observed damage, which is physical |
| IRIS-DM curve | IRIS's tabulated curve over ±20 % ΔVmax; beyond that (Monte Carlo tails only), a sigmoid emulator fitted to it, flagged in the outputs | Every method mean lies inside the tabulated range |
| Hazus-NSI | Losses interpolated in the tabulated loss model (`data/outputs/hazus_nsi/hazus_loss_curve.csv`); manufactured housing included, unknown building types as MSF1, zero loss below 25.7 m/s sustained wind (`docs/HAZUS_NSI_MODEL.md`) | The power-law exponent (≈ 7.5) is a description over 0 to 10 % weaker winds, not the damage model |
