# Hazus-NSI inputs

| File | Contents | In the deposit | SHA-256 |
|---|---|---|---|
| `hazus_nsi_losses_by_material_delivered.csv` | Delivered losses (USD) by building material (C, M, S, W) for the observed winds and winds 1 % to 10 % weaker in 1 % steps. The reproduction target of `scripts/hazus_nsi_loss_rebuild.py` | yes | `bbf915c578714e01bdcaf43595748f0b9b031fb5b782561dc21a63a69f843af3` |
| `hazus_nsi_mapped_buildings.csv` | Cited: the USACE National Structure Inventory 2022, Florida, row for row, with a Hazus wind building type per row. `scripts/hazus_nsi_buildings.py` downloads the NSI and rebuilds it | no (cited) | `7eed9b62bdd58f7fa9c098b1c3ee459219d9855b7c83761a097b77a72a4ce745` |
| `HazusWindDamFunctions_Hazus61.xlsx` | Cited: FEMA Hazus 6.1 wind damage functions, as distributed with OS-Climate PhysRisk. Our extract (`scripts/hazus_curves.py`) is deposited | no (cited) | `0fe93bbdc5d4ae3a3eace7f8147436ad63f381175688671aebd769674d1bc353` |

The loss model is described in `docs/HAZUS_NSI_MODEL.md`.
