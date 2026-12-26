# Track-based analog inputs

Delivered by the track-based analog team. The analogs are selected with the `tc_track_analogues` package (to be
released), with fixed catalogs, periods, exclusion radii (IBTrACS 1000 km; CHAZ, MIT-Open, SEAS5-20C 300 km) and a 3°
maximum analog distance. They are raw: no temperature normalization (ΔGMT is applied by
`scripts/track_based_variants.py`).

| File | Contents | In the deposit | SHA-256 |
|---|---|---|---|
| `track_based_analogs_chaz_lmi.csv` | Analogs of the LMI, centered on the IBTrACS 18 UTC 7 Oct position (21.7N, 91.3W), CHAZ catalog | yes | `c316fdccf38a86ebbe80d524dfcdacfa144d401f88175cdacaf9d92ff8ab58f1` |
| `track_based_analogs_chaz_landfall.csv` | Analogs of landfall, centered on the IBTrACS 00 UTC 10 Oct position (27.3N, 82.7W), CHAZ catalog | yes | `f567124ff443df3e128ae8d6e74fc3b08df9fa5288e9ba0b49bb8723ea537d91` |
| `track_based_analogs_mit_open_lmi.csv` | Analogs of the LMI, centered on the IBTrACS 18 UTC 7 Oct position (21.7N, 91.3W), MIT-Open catalog | yes | `8f1f9ad8fa2015a450e0ae75d236f2cfcc894c5673bc8807b55615e831074716` |
| `track_based_analogs_mit_open_landfall.csv` | Analogs of landfall, centered on the IBTrACS 00 UTC 10 Oct position (27.3N, 82.7W), MIT-Open catalog | yes | `dafea50d818ce6c883abe84698e1dbecf61f453e6a422e258a76076dde2bef5f` |
| `track_based_analogs_ibtracs_lmi.csv` | Analogs of the LMI, centered on the IBTrACS 18 UTC 7 Oct position (21.7N, 91.3W), IBTrACS catalog | yes | `35f01ed8c3ed994babb3092c2417fd04b12e2115f52c9a7afee195bae507a4f8` |
| `track_based_analogs_ibtracs_landfall.csv` | Analogs of landfall, centered on the IBTrACS 00 UTC 10 Oct position (27.3N, 82.7W), IBTrACS catalog | yes | `a0c8b7b9d573b73e1c44d19453d7244adbe16c13ca8a88bfa7ab1399ee7d4666` |
| `track_based_analogs_seas5_20c_lmi.csv` | Analogs of the LMI, centered on the IBTrACS 18 UTC 7 Oct position (21.7N, 91.3W), SEAS5-20C catalog | yes | `1e8608c785d4f3069281fc618a89726edcd15eb30fd11e59e26b2ccca2dfb782` |
| `track_based_analogs_seas5_20c_landfall.csv` | Analogs of landfall, centered on the IBTrACS 00 UTC 10 Oct position (27.3N, 82.7W), SEAS5-20C catalog | yes | `a899dd96d275a207adea052825d5ff6927b79e222a194a1b725ea4a6b569e75c` |

Columns: `wind` in m/s, `dist2target` in km, `period` F = 1985–2019 (SEAS5-20C 1956–2010) or CF = 1950–1984
(SEAS5-20C 1901–1955). Every analog's `dist2target` equals its great-circle distance to the center.

- **Method inputs:** CHAZ and MIT-Open, combined with equal weight. IBTrACS and SEAS5-20C appear only in the four-catalog
  supplement figure.
- **Check:** `scripts/track_based_variants.py` reproduces the Δwind and 68 % intervals the team's analysis prints for all
  four catalogs at the LMI (e.g. CHAZ −1.949 [−3.378, −0.519] m/s), to floating-point precision.
