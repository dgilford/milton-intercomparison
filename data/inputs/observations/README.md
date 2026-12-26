# Observations

| File | Contents | In the deposit | SHA-256 |
|---|---|---|---|
| `ibtracs_milton_6hourly.csv` | Ours: Milton's track (time, position, USA wind in kt, pressure) extracted from IBTrACS v04r01, 6-hourly and with the intermediate fixes | yes | `aac9f3fe1ffc880402bfd470553801456974f3e692e2fadbe62a4547337bbb6a` |
| `ibtracs_milton_intra6hourly.csv` | ″ | yes | `37faa9dd62c8b18cdc5ddcfd7c2c297bc037660371aee28ef4a889b1ca304181` |
| `hart_cps_milton_digitized.csv` | Ours: cyclone phase-space values (−VTL, B, −VTU) digitized from the FSU phase-space images by `scripts/digitize_milton_cps.py` (`docs/CPS_GUIDANCE.md`) | yes | `6a3f4604b6a2729474e823af36a2d6a81ab76cc5c006473beaacc9aa1d30212f` |

## Cited, not deposited

| Save as | Source |
|---|---|
| `IBTrACS.NA.v04r01.nc` | NOAA NCEI IBTrACS v04r01, North Atlantic (Knapp et al. 2010) |
| `HadCRUT.5.0.2.0.analysis.summary_series.global.annual.csv` | HadCRUT 5.0.2.0 (Morice et al. 2021) |
| `hart_cps/` | FSU cyclone phase-space archive (Hart 2003), ERA5 and GFS Diagrams A and B |

`reproduce.sh` needs only the first two; download links are in `README.md`.
