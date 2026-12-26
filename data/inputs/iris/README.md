# IRIS inputs

Delivered by the IRIS team.

| File | Contents | In the deposit | SHA-256 |
|---|---|---|---|
| `iris_events_factual.csv` | Milton-like synthetic storms in the 2024 (factual) and pre-industrial (counterfactual) climates: Vmax (m/s) and position at LMI and landfall, synthetic year | yes | `abc7a1da785343a9c13aa8e80a0b4ebc4d525fdb9cced52f613caad0c59e190d` |
| `iris_events_counterfactual.csv` | ″ | yes | `a9b624fc8a80a995701ea14c033175709458dd0d6c07aab58e2fcb5dfdece08b` |
| `iris_events_factual_pi_plus1sigma.csv` | The same with the potential-intensity trend at its ±1σ bounds; half the Δ spread between them is IRIS's σ | yes | `298c0ac7fd17140434f07a0730c2ffda3b5e124d4a80a7597ce0ac4baf02d5bd` |
| `iris_events_factual_pi_minus1sigma.csv` | ″ | yes | `f0382b6e7b8830973cf20d8ad460d2b0f8c7c3d758366ecebb700f1fc30a3c72` |
| `iris_events_counterfactual_pi_plus1sigma.csv` | ″ | yes | `f049734c041f385dd40ac83616eb5d07cc806fccb60ac91ac5614450c4394d29` |
| `iris_events_counterfactual_pi_minus1sigma.csv` | ″ | yes | `757f48d30e33aeefb972c594f910be792a7bfe0901c2c17129c1d43724aecebc` |
| `iris_pi_factual.nc` | Monthly potential-intensity fields, 0.5° global, factual and counterfactual | yes | `52b4af4cbb359eeec9d8d3327bc72e53d3853144e25261c84cc9e5339770d5a9` |
| `iris_pi_counterfactual.nc` | ″ | yes | `95dfc78f6b68036734d998d449cbb24c3bf3108fea4a5534abbfc83e50051bad` |
| `iris_wind_footprint.nc` | Wind footprint of Milton (`wsp`), the input to the Hazus-NSI loss model | yes | `dc63b430aeb7b1b369055eb975e54de468db62fa3daf62d5c6bf60fa31d1c562` |

`scripts/iris_summary.py` reads the event sets and writes `data/outputs/iris/milton_iris_inputs_summary.json`.
