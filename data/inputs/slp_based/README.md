# SLP-based analog inputs

The SLP-based analog matches ERA5 sea-level-pressure patterns (ClimaMeter). The SLP-based analog team delivers the
analog dates and its results; we recompute the analysis with current ERA5 on those dates.

| File | Contents | In the deposit | SHA-256 |
|---|---|---|---|
| `slp_based_analog_dates.csv` | Event day plus 30 past (1950–1986) and 30 present (1987–2023) analog dates per case (LMI 7 Oct; landfall 10 Oct, main; landfall 9 Oct, sensitivity), with the domain SLP minimum, the domain maximum of daily-mean 10 m wind and the 10 m wind at the target grid point (m/s). Read by `scripts/slp_based_era5_fetch.py` and `scripts/slp_based_era5_maps.py` | yes | `9d95134c96f63b5dbd0977ae0476b2f7bf259a00ffda46d515ee4e893d34351d` |
| `slp_based_results_delivered.csv` | Delivered past/present composites at the target point, the change, the resampling s.d., null 2.5/97.5 % percentiles and significance. Its per-°C columns use 0.62 °C; only the absolute values are used, as the validation target | yes | `071d180cb8cd1ff96b247d4b46fbaed65cd60b624a82d7986818950779bd240f` |
| `slp_based_absolute.json` | Ours: absolute ΔVmax (km/h) at the target points of the current-ERA5 reproduction (`scripts/slp_based_era5_maps.py`), with the delivered values beside it | yes | `f0c9f5f6350ec03e86692a32383e08610fa8af34603084135f71ed47cf47a0a1` |

ERA5 downloads from the Copernicus Climate Data Store go to the git-ignored `era5_raw/` here (cited, not deposited;
`scripts/slp_based_era5_fetch.py`).

## Settings

- ERA5 daily-mean sea-level pressure for the analog search; daily-mean 10 m wind for the composites.
- 30 analogs per period, at least 7 days apart, August–November; past 1950–1986, present 1987–2023.
- **LMI:** analog search on 7 Oct 2024 over 96°W–86°W, 17°N–26°N.
- **Landfall:** 10 Oct 2024 over 88°W–78°W, 23°N–31°N (main). The 9 Oct daily mean is a sensitivity test, since 00 UTC
  landfall falls between the two days.
- ΔVmax is read at the ERA5 grid point nearest to the target point.
- **σ** is the standard ClimaMeter resampling s.d.: two sets of 30 days drawn independently from the pooled 60,
  1000 times with a fixed seed, chosen so that it matches the procedure's exact s.d. to 3 decimals in m/s/°C.
  `climameter_resampling_null` in `scripts/slp_based_era5_maps.py` implements it.
- **Warming between the periods:** 0.59 °C as delivered (stored as `gmt_change_c_delivered`). We divide by HadCRUT5 over
  the same periods, 0.591 → 0.6 °C (`docs/CONVENTIONS.md`).

## Why we recompute with current ERA5

The delivered analysis reads ERA5 from the KNMI Climate Explorer archive, which before 1979 most likely holds the
preliminary ERA5 back extension (too-intense tropical cyclones), and ERA5T for 2024. `scripts/slp_based_era5_maps.py`
recomputes it with current ERA5 on the delivered analog dates:

- 2 × 2 block means of ERA5 0.25° (the x.375/x.875° grid points), 24-hourly UTC daily-mean SLP, and 10 m wind as the
  mean speed at 00, 03, …, 21 UTC.
- Every 1979–2023 value in the analog CSV reproduces to its rounding. The 1950–1978 values do not (SLP minima up to
  10 hPa deeper, mostly on tropical-cyclone days), and the 2024 event-day values differ slightly. Details:
  `data/outputs/slp_based/slp_based_era5_validation*.csv`.

| ΔVmax, absolute (m/s, mean ± 1σ) | LMI (7 Oct) | Landfall (10 Oct) | Landfall (9 Oct) |
|---|---|---|---|
| Delivered | +0.086 ± 0.422 | +0.406 ± 0.337 | −0.004 ± 0.369 |
| Current-ERA5 reproduction (used) | +0.036 ± 0.444 | +0.457 ± 0.349 | +0.233 ± 0.329 |

Per °C (÷ 0.6) the reproduction is LMI 0.06 ± 0.74 and landfall 0.76 ± 0.58 m/s/°C. The ClimaMeter code is to be
released with the forthcoming ClimaMeter paper.
