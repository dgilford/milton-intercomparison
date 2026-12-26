"""Hazus-NSI loss model: Milton's total loss as a function of the counterfactual landfall wind.

The loss is interpolated in the model run on a fine wind grid (data/outputs/hazus_nsi/hazus_loss_curve.csv, written by
hazus_nsi_loss_rebuild.py: wind x 1.5 ... 0 in 0.5 % steps), not computed from a power law fitted to 0 ... 10 % weaker
winds (docs/CONVENTIONS.md). ``LossModel`` and ``IrisDM`` (iris_dm.py) share ``baseline_damage_billion_usd`` and
``counterfactual_from_dv()``, which is what damage_attribution.py and the three damage steps call.
"""
from __future__ import annotations

import dataclasses
import math
from pathlib import Path
from typing import Final

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
LOSS_CURVE_CSV: Final = REPO_ROOT / "data/outputs/hazus_nsi/hazus_loss_curve.csv"


@dataclasses.dataclass(frozen=True)
class LossModel:
    """Hazus-NSI total loss relative to the observed-wind loss, as a function of the counterfactual wind multiplier.

    Linear interpolation of the tabulated model. Multipliers above the table (a counterfactual more than 50 % stronger;
    only far tails of the Monte Carlo) continue the last step's log-log slope and are flagged by ``outside_table``.
    A negative multiplier (counterfactual wind below zero) gives NaN.
    """
    wind_multiplier: np.ndarray  # increasing, 0 ... 1.5
    loss_ratio: np.ndarray       # total loss / total loss at the observed wind
    base_total_usd: float

    def loss_multiplier(self, wind_multiplier: np.ndarray) -> np.ndarray:
        w = np.asarray(wind_multiplier, dtype=float)
        x, y = self.wind_multiplier, self.loss_ratio
        out = np.interp(w, x, y)
        above = self.outside_table(w)
        if np.any(above):
            slope = math.log(y[-1] / y[-2]) / math.log(x[-1] / x[-2])
            out = np.where(above, y[-1] * np.power(np.where(above, w, 1.0) / x[-1], slope), out)
        return np.where(w < 0, np.nan, out)

    def outside_table(self, wind_multiplier: np.ndarray) -> np.ndarray:
        """True where the multiplier lies above the tabulated range (NaN gives False)."""
        return np.asarray(wind_multiplier, dtype=float) > self.wind_multiplier[-1]

    @property
    def baseline_damage_billion_usd(self) -> float:
        """Loss at the observed wind (B$): the model's estimate of Milton's damage."""
        return self.base_total_usd / 1e9

    def counterfactual_from_dv(
        self,
        *,
        dv_abs_ms: np.ndarray | float,
        observed_landfall_ms: float,
        rng: np.random.Generator | None = None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Damage of the counterfactual storm, whose landfall wind is the observed one minus ``dv_abs_ms``.

        Returns (counterfactual damage B$, attributable damage B$, attributable share of the observed damage %,
        percent ΔV, mask of the inputs above the table), the same as ``IrisDM.counterfactual_from_dv``. A counterfactual
        wind of zero or less gives NaN. ``rng`` is accepted for that common signature and not used: the table needs no
        emulator beyond its range.
        """
        dv_abs_ms = np.asarray(dv_abs_ms, dtype=float)
        wind_multiplier = 1.0 - dv_abs_ms / float(observed_landfall_ms)
        ok = np.isfinite(wind_multiplier) & (wind_multiplier > 0)
        loss_multiplier = np.full_like(wind_multiplier, np.nan, dtype=float)
        loss_multiplier[ok] = self.loss_multiplier(wind_multiplier[ok])
        baseline = self.base_total_usd / 1e9
        counterfactual_damage_billion = baseline * loss_multiplier
        attributable_damage_billion = baseline - counterfactual_damage_billion
        attributable_fraction_pct = 100.0 * attributable_damage_billion / baseline
        percent_dv = -100.0 * dv_abs_ms / float(observed_landfall_ms)
        return (
            counterfactual_damage_billion,
            attributable_damage_billion,
            attributable_fraction_pct,
            percent_dv,
            self.outside_table(wind_multiplier),
        )


def load_loss_model(path: Path = LOSS_CURVE_CSV) -> LossModel:
    """The tabulated Hazus-NSI loss model, from hazus_nsi_loss_rebuild.py."""
    t = pd.read_csv(path).sort_values("wind_multiplier")
    x = t["wind_multiplier"].to_numpy(dtype=float)
    total = t["total_usd"].to_numpy(dtype=float)
    base = t.loc[np.isclose(t["wind_multiplier"], 1.0, rtol=0, atol=1e-12), "total_usd"]
    if len(base) != 1:
        raise ValueError(f"{path} needs exactly one row at wind_multiplier = 1")
    base_total_usd = float(base.iloc[0])
    if not (np.all(np.isfinite(total)) and np.all(np.diff(x) > 0) and np.all(np.diff(total) >= 0) and base_total_usd > 0):
        raise ValueError(f"{path}: wind multipliers must increase, losses be finite and non-decreasing, the base positive")
    if x[0] != 0.0 or x[-1] <= 1.0:
        raise ValueError(f"{path} must run from zero wind to above the observed wind; found {x[0]} ... {x[-1]}")
    return LossModel(wind_multiplier=x, loss_ratio=total / base_total_usd, base_total_usd=base_total_usd)
