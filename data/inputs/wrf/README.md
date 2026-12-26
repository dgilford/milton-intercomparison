# WRF inputs

Delivered by the WRF team. Spectral-nudged hindcast (`historical`) and hist-nat ensembles of 10 members each; the
experiment is described in the paper's methods and supplement.

| File | Contents | In the deposit | SHA-256 |
|---|---|---|---|
| `wrf_member_intensity_historical.csv` | Per-member 3-hourly Vmax (kt) and pressure, hindcast. The pressure columns (`E* slp`) are not verified and not used | yes | `b8cf0d6ad49b405b7853e3ccfa9e2073a2b6f2958c52da1669d69d559ac7e941` |
| `wrf_member_intensity_histnat.csv` | ″ | yes | `638d58e324b2f3060c98f813655e384b6f3381118a17ac84513d138aa438c66a` |
| `wrf_member_tracks.xlsx` | Per-member positions, sheets `Hindcast` and `Histnat`, Excel-serial time column. Cell values as delivered; the workbook's author fields are cleared | yes | `c8d740e8fb9e8d66ce3524913e944bac2577711c7328554674dcc5968a4b4a4d` |
| `wrf_member_interpolated_landfall.csv` | Per-member interpolated coastline crossing (time, lat/lon, 10 m Vmax in kt), transcribed from a table in the delivery | yes | `cb7c549bbdd3b149098268c4818b57392270b4b2f0a9b920028ae967f1dc0fac` |
| `wrf_delta_sst_historical_minus_histnat.nc` | Imposed ΔSST on the WRF grid (`DELTA_SST = original - modified`, hindcast − hist-nat) | yes | `fb24092b45a0b7bbbefdd17fd1d502fd88ac35a7a2fbe0bd1780520e1b2acd87` |
| `wrf_sst_historical.nc` | Initial SST of each experiment | yes | `c67464ee138fec4b2d9ffdfab3a6ba4cafe93507457e9ce3b653a9aace143853` |
| `wrf_sst_histnat.nc` | ″ | yes | `01895de61854ddcddd1ef3f8e23c8f77a625068e8ddadb49f18128f4807de566` |
| `wrf_free_running_t500_historical_e01.nc` | Per-member 3-hourly 500 hPa temperature of the free-running runs; carries the imposed boundary perturbation | yes | `77ced1c66aeebe1fde88d6f7eff96a393bf6fe8095feffcf64e65c307abd9fb9` |
| `wrf_free_running_t500_historical_e02.nc` | ″ | yes | `86671d83a639d8d4c69016233132f1e9bf5656135e922a9778982d499229c86a` |
| `wrf_free_running_t500_historical_e03.nc` | ″ | yes | `e518dba1fc5ba3b00409b5fb5bdae866c285289f9b2d41a1d212c990f2614b87` |
| `wrf_free_running_t500_historical_e04.nc` | ″ | yes | `ea9f2d72ec174f32cf6fbdb759931b8b923a65bb8e3e994cf004bf6a353eb7bf` |
| `wrf_free_running_t500_historical_e05.nc` | ″ | yes | `6421cd06e12fccf284bbc6686aeb07af986292d328a26ec2023c96eecf686ce9` |
| `wrf_free_running_t500_historical_e06.nc` | ″ | yes | `96c14ae69232b25d7fc0c3b5a4a0eb9bbe1dc4c60adb08a3c98ef906f9f50326` |
| `wrf_free_running_t500_historical_e07.nc` | ″ | yes | `d3976f9f6673f91dce9a399f2499dd95c67dc778d0747ba83b9ed72225d26c74` |
| `wrf_free_running_t500_historical_e08.nc` | ″ | yes | `ff6b781eba40b1468b50924388e10759c5e945db5917d25765030bed463c04e3` |
| `wrf_free_running_t500_historical_e09.nc` | ″ | yes | `61bc9d021ca1fe6920ef653d21f1d1b9f66b16699abb5b281e4c5ae5f7f0d058` |
| `wrf_free_running_t500_historical_e10.nc` | ″ | yes | `61bc9d021ca1fe6920ef653d21f1d1b9f66b16699abb5b281e4c5ae5f7f0d058` |
| `wrf_free_running_t500_histnat_e01.nc` | ″ | yes | `b01e8dc210ec06a18d45dc5355224ac4cda0ba3a5bafcaf77c8798b6b91a91b1` |
| `wrf_free_running_t500_histnat_e02.nc` | ″ | yes | `2c081c223d99a205d09cc344159e399e6846e0289357e4696fc2808656a5530a` |
| `wrf_free_running_t500_histnat_e03.nc` | ″ | yes | `bb1eb2a7dae4ceebeacd8a4500186da2f07fe3e40624ff82286038619a2fd181` |
| `wrf_free_running_t500_histnat_e04.nc` | ″ | yes | `f8fca9aed3a0675a0e3ed2d3d595b206a16b2a80e36188d7416817b4a4df0b3e` |
| `wrf_free_running_t500_histnat_e05.nc` | ″ | yes | `216b0c464fe26e613ac5580a2d93b3bff3b9f5d054b03a16fb98fc0b9bdea9bd` |
| `wrf_free_running_t500_histnat_e06.nc` | ″ | yes | `808c877475d9f056748fb80933776014c104b188f425555674aa0094eb9b75d9` |
| `wrf_free_running_t500_histnat_e07.nc` | ″ | yes | `be1b652156a807e615ea5eadb77a35a288ec919a5b1b5397b6ab3fc178f7ea7c` |
| `wrf_free_running_t500_histnat_e08.nc` | ″ | yes | `f4aebf1fbd21179b79b9c9e4cc3c71c1dde84bdb2c9993450f2a997df731259a` |
| `wrf_free_running_t500_histnat_e09.nc` | ″ | yes | `e960477fb329ce40ba9ea6cee6eeb6d354c0b6423f7acea26cb94e6f0d15cebc` |
| `wrf_free_running_t500_histnat_e10.nc` | ″ | yes | `428a5cf3431a7ba6598253406248a9e1b105608b981fcec7c18cafb1bcd3a76a` |

`scripts/normalize_wrf_spectral_nudging.py` aligns intensities and positions by timestamp and writes the normalized
ensemble to `data/intermediate/wrf/`. All 20 rows of the interpolated-landfall table reproduce from it (winds ≤ 0.055 kt,
positions ≤ 0.002°).

`wrf_free_running_t500_historical_e09.nc` and `_e10.nc` are byte-identical as delivered. The imposed perturbation (the
t = 0 field and the outermost grid row, the prescribed lateral boundary) is identical across members, so the
boundary-condition figure does not depend on it; only member-interior T500 does.

## Run configuration, as stated by the WRF team

1. **Met_em winds:** no anthropogenic perturbation is applied to the U and V wind components of the hist-nat
   meteorological inputs. A statement, not a file diff.
2. **Physics:** MYJ / Eta / Noah.
3. **Ensemble generation:** members of a climate state share one initial condition; diversity comes from the
   stochastic kinetic-energy backscatter scheme (SKEBS), with a different seed per member.
4. **SST:** prescribed and updated every 6 h; no ocean coupling, so no storm-induced cooling or cold-wake feedback.
