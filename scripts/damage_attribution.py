"""Shared steps of the damage attribution: each method's landfall ΔVmax samples and the damage they imply.

A method's attributable damage is D(observed wind) − D(observed wind − ΔVmax), with ΔVmax its landfall change per °C
scaled to the assumed warming. The two damage models, ``IrisDM`` (iris_dm.py) and ``LossModel``
(hazus_nsi.py), both offer ``baseline_damage_billion_usd`` and ``counterfactual_from_dv()``, so
everything here serves either. Used by hazus_nsi_damage_presentation.py, iris_dm_presentation.py and
compact_damage_summary.py.
"""
from __future__ import annotations

import dataclasses
from pathlib import Path
from typing import Any, Final

import numpy as np
import pandas as pd

from scripts.method_metadata import CSI_TCS_METHOD, PRIMARY_METHODS, method_label
from scripts.stats_utils import sample_summary

REPO_ROOT = Path(__file__).resolve().parents[1]
AUTH_CSV: Final = REPO_ROOT / "data/outputs/synthesis/authoritative_records.csv"
CSI_SAMPLES_CSV: Final = REPO_ROOT / "data/intermediate/csi_tcs/synoptic/dai_samples.csv"

LANDFALL_DEFINITION: Final = "Landfall_ref_ibtracs_overwater"   # label written with every row: 00 UTC 10 Oct
DV_N_SAMPLES: Final = 200_000                                 # Normal draws per method
DV_SEED: Final = 123                                          # seed of those draws, the same for both damage models


def read_method_table(path: Path) -> pd.DataFrame:
    """A table with one row per method (the method table or a damage summary), method ids stripped of spaces."""
    table = pd.read_csv(path)
    table["method"] = table["method"].astype(str).str.strip()
    return table


def method_row(table: pd.DataFrame, method: str) -> pd.Series:
    """The row of ``method``; raises unless the table holds exactly one."""
    rows = table.loc[table["method"] == method]
    if len(rows) != 1:
        raise ValueError(f"Expected exactly one row for {method!r}; found {len(rows)}")
    return rows.iloc[0]


def _landfall_per_c_samples(
    *,
    table: pd.DataFrame,
    method: str,
    csi_samples_csv: Path,
    n_samples: int,
    rng: np.random.Generator,
) -> tuple[np.ndarray, str, float]:
    """Samples of one method's landfall ΔVmax per °C (m/s), how they were made, and the method's ΔGMT.

    CSI: TCs (``"empirical_samples"``): its own Monte Carlo draws at landfall with sampled decay, divided by its ΔGMT;
    ``rng`` is not used. Every other method (``"normal_on_per_c"``): ``n_samples`` draws from a Normal with the mean and
    σ of the method table, per °C.
    """
    row = method_row(table, method)
    delta_gmt = float(row["gmt_change_c"])
    if method == CSI_TCS_METHOD:   # the one method that provides its own Monte Carlo draws
        draws = pd.read_csv(csi_samples_csv)
        landfall = (draws["event"].astype(str).str.strip() == "landfall_pre00Z") & (draws["decay_mode"].astype(str).str.strip() == "sampled")
        return draws.loc[landfall, "dAI_ms"].to_numpy(dtype=float) / delta_gmt, "empirical_samples", delta_gmt
    y_m = float(row["landfall_mean_ms"]) / delta_gmt
    s_m = float(row["landfall_sigma_ms"]) / delta_gmt
    samples = np.full(n_samples, y_m, dtype=float) if s_m <= 0 else rng.normal(loc=y_m, scale=s_m, size=n_samples).astype(float)
    return samples, "normal_on_per_c", delta_gmt


def landfall_per_c_samples_by_method(
    *,
    table: pd.DataFrame,
    csi_samples_csv: Path,
    n_samples: int = DV_N_SAMPLES,
    seed: int = DV_SEED,
) -> dict[str, tuple[np.ndarray, str, float]]:
    """Every method's landfall ΔVmax samples per °C: ``{method: (samples, how they were made, ΔGMT)}``.

    The one place the samples are drawn. Both damage models call it with the same seed and sample size, so each is
    given the same wind samples and their damages differ only through the damage model. One generator serves all
    methods, drawn from in the order of ``PRIMARY_METHODS``.
    """
    rng = np.random.default_rng(seed)
    return {
        method: _landfall_per_c_samples(table=table, method=method, csi_samples_csv=csi_samples_csv, n_samples=n_samples, rng=rng)
        for method in PRIMARY_METHODS
    }


def check_same_wind_samples(first: pd.Series, second: pd.Series, *, method: str) -> None:
    """Raise unless two damage-summary rows of ``method`` were made from the same ΔVmax samples."""
    columns = [c for c in first.index if c in second.index and (c.startswith("dv_") or c == "source_kind")]
    differing = [c for c in columns if first[c] != second[c]]
    if not columns or differing:
        raise ValueError(f"{method}: the two damage models were not given the same ΔVmax samples "
                         f"(columns that differ: {differing or 'none shared'}); rerun both damage steps with one seed and sample size")


@dataclasses.dataclass(frozen=True)
class MethodDamage:
    """One method's damage at the assumed warming under one damage model.

    ``identity``, ``wind`` and ``damage`` are consecutive blocks of summary columns, the same for both models; each
    step puts its model's own columns between and after them. The arrays are per sample.

    The damage change (D_obs - D_cf) / D_obs is bounded above by +100 % (D_cf >= 0) and not below, and no floor is
    applied: under -100 % the counterfactual (stronger) storm does more than twice the observed damage.
    """
    identity: dict[str, Any]    # method, label, definition, source_kind, assumed warming, observed landfall wind
    wind: dict[str, float]      # ΔVmax per °C and at the assumed warming
    damage: dict[str, float]    # baseline, attributable and counterfactual damage (B$), damage change (%)
    percent_dv: np.ndarray      # counterfactual wind relative to observed, % (negative = weaker)
    outside: np.ndarray         # sample lies outside the model's tabulated range
    n_samples: int              # samples with a finite damage


def _stat_columns(stem: str, unit: str, summary: dict[str, float], stats: tuple[str, ...]) -> dict[str, float]:
    return {f"{stem}_{stat}_{unit}": summary[stat] for stat in stats}


def method_damage(
    *,
    method: str,
    dv_per_c_samples: np.ndarray,
    source_kind: str,
    model,
    assumed_warming_c: float,
    observed_landfall_ms: float,
    model_rng: np.random.Generator | None = None,
) -> MethodDamage:
    """Push one method's ΔVmax samples through a damage model and summarize the result.

    ``model_rng`` is passed to the model: IRIS-DM uses it for the emulator noise beyond its tabulated curve.
    """
    dv_per_c_samples = np.asarray(dv_per_c_samples, dtype=float)
    dv_abs_samples = dv_per_c_samples * float(assumed_warming_c)
    counterfactual, attributable, change_pct, percent_dv, outside = model.counterfactual_from_dv(
        dv_abs_ms=dv_abs_samples, observed_landfall_ms=observed_landfall_ms, rng=model_rng)
    attributable_summary = sample_summary(attributable)
    center, band, tails = ("mean", "sigma"), ("median", "p16", "p84"), ("p02p5", "p97p5")
    return MethodDamage(
        identity={
            "method": method,
            "label": method_label(method),
            "definition": LANDFALL_DEFINITION,
            "source_kind": source_kind,
            "assumed_gmt_warming_c": float(assumed_warming_c),
            "observed_landfall_v_ms": float(observed_landfall_ms),
        },
        wind={
            **_stat_columns("dv", "ms_per_c", sample_summary(dv_per_c_samples), center + band),
            **_stat_columns("dv", "ms_at_assumed_warming", sample_summary(dv_abs_samples), center),
        },
        damage={
            "baseline_damage_billion_usd": float(model.baseline_damage_billion_usd),
            **_stat_columns("attributable_damage", "billion_usd", attributable_summary, center + band + tails),
            **_stat_columns("counterfactual_damage", "billion_usd", sample_summary(counterfactual), center + band),
            **_stat_columns("damage_change", "pct", sample_summary(change_pct), center + band + tails),
        },
        percent_dv=percent_dv,
        outside=outside,
        n_samples=int(attributable_summary["n"]),
    )


def write_csv(path: Path, table: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(path, index=False)
