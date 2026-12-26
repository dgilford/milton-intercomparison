# CSI: TCs inputs

| File | Contents | In the deposit | SHA-256 |
|---|---|---|---|
| `csi_tcs_config_synoptic.json` | Parameter set of the primary (synoptic, 6-hourly) run. Tracked in this repository | no | `3b7f0ceca123c4c03e44ea320961c42138143cfe446855081b89c75476c7c040` |
| `csi_tcs_config_example.json` | Example of the config schema. Tracked in this repository | no | `31eaa9105a08eea947ddd5c568fedcd3585bf202ca974496dacb7e0512b40769` |
| `csi_tcs_decay_parameters.json` | κ decay parameters by basin, converted without change from the CSI: TCs system's `parms_kappa_alg.npy` so that no reader loads a pickle | yes | `b193217ed77ede9347e709d2fc4f181b7a60fdce63aca7451865035eb78059e7` |
| `csi_tcs_forcing_maps_lmi.nc` | ΔSST and ΔPI forcing maps around the LMI on the 0.25° OISST grid, computed by the CSI: TCs system from its SST and PI stores | yes | `5fe8f8d2c5dc7ca13f2d36e804ca5686a53392a449143e4338b6d5aa33c65206` |
| `csi_tcs_forcing_maps_lmi_checks.json` | Check of the maps against the point values at the LMI cell | yes | `382c84e5bf778c2bc8f5f2fa99ec985e815abed2c27f59ea6235c6d18f24d925` |

The forcing maps are deposited as inputs because the CSI: TCs stores they are computed from are not public.
