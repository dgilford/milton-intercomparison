#!/usr/bin/env python3
"""
IRIS-DM emulator for Milton.

The curve is the IRIS team's IRIS-DM sensitivity (damage in B$ versus % change in Vmax relative to the
observed best track), written to ``data/outputs/iris_dm/iris_dm_fit.json`` by ``scripts/iris_dm_fit.py``
and never modified here.

**Curve and trusted domain.** The curve is the IRIS team's *tabulated* run over −20 % to
+20 % at 1 % steps (``data/inputs/iris_dm/iris_dm_damage_curve.csv``), interpolated linearly, so
``TRUSTED_DOMAIN_PERCENT`` = ±20 %. Linear interpolation between 1 % points of this convex
curve errs by ≲ 0.1 %.

Evaluation outside the trusted domain (only Monte Carlo tail samples beyond ±20 %) is governed by
``extrapolation``:

* ``"sigmoid"`` (default): continue the curve with a fitted Eberenz-type cubic-sigmoid emulator,
  the functional form the IRIS-DM description gives for the impact function
  (f = u³/(1+u³), u = max(V − V_thresh, 0)/(V_half − V_thresh), V_thresh = 25.7 m/s, V_half = 86 m/s;
  25.7 m/s is the value in the IRIS code, as in Eberenz et al. 2021 / Emanuel 2011; the written description gives 24.7).
  The emulator has two free parameters fitted to the curve — an amplitude A (B$) and an effective
  exposure-weighted wind at 0 % (c, m/s), so V = c·(1 + x/100) — and is matched to the curve at the
  domain edge so the extended curve is continuous. Damage is floored at 0.
* ``"clip"``: evaluate at the nearest domain edge (censors the value).

**Extrapolation error.** The emulator's skill beyond its fitted range is measured by hold-out: refit on
``x >= cut`` for several cuts inside the domain, continuity-match at the cut, predict the curve below
it, and bin the error by distance ``d`` (percentage points) beyond the cut. A linear model
``sigma_extrap(d) = s0 + s1·d`` is fitted to the binned RMS error and stored in ``emulator``. When a random
generator is passed to ``counterfactual_from_dv`` the extrapolated counterfactual damages receive Gaussian noise
with that sigma, so Monte Carlo p16/p84 ranges carry the emulator error; the deterministic central value does not,
but ``extrapolation_sigma_billion_usd`` reports it. In-domain values never receive noise (they are read off the
curve directly).

**Structural (form) error.** The emulator's functional form is itself a choice. ``scripts/
iris_dm_extrapolation_check.py`` evaluates the admissible alternatives (quadratic, exponential, power law in V,
raw and continuity-matched Eberenz sigmoids; the linear form is rejected) and writes them to
``data/outputs/iris_dm/iris_dm_extrapolation_forms.csv``. Their spread grows about linearly with ``d``, so
``sigma_struct(d) = k·d`` is fitted (through the origin) to the across-form SD at the targets beyond the edge and
added in quadrature to the hold-out sigma. k is fitted separately below and above the domain
(``k_low``/``k_high``): the forms diverge far more on the high side, where damage is ~5× larger, and one pooled k
would put a high-side-sized error on the low side. ``structural_forms_csv=None`` in ``load_iris_dm`` drops it.

Either way ``counterfactual_from_dv`` reports which inputs fell outside the trusted domain.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

V_THRESH_MS = 25.7   # IRIS code value; the written model description gives 24.7
V_HALF_MS = 86.0
EXTRAPOLATION_MODES = ("sigmoid", "clip")
TRUSTED_DOMAIN_PERCENT = (-20.0, 20.0)
HOLDOUT_CUTS_PERCENT = (-15.0, -10.0, -5.0, 0.0, 5.0)
HOLDOUT_DISTANCE_BINS = (0.0, 1.0, 2.5, 5.0, 7.5, 10.0, 15.0, 20.0, 25.0)
HOLDOUT_MIN_FIT_POINTS = 10
HOLDOUT_MIN_TEST_POINTS = 3
STRUCTURAL_FORMS_CSV = Path(__file__).resolve().parents[1] / "data/outputs/iris_dm/iris_dm_extrapolation_forms.csv"


def fit_structural_sigma(forms_csv: Path) -> dict | None:
    """k (B$ per percentage point beyond the edge) such that SD across admissible forms ~ k·d, per side."""
    import csv
    from collections import defaultdict
    if not Path(forms_csv).exists():
        return None
    by: dict[tuple[str, float, bool], list[float]] = defaultdict(list)
    with Path(forms_csv).open(newline="") as f:
        for r in csv.DictReader(f):
            if "rejected" in r["form"]:
                continue
            key = (r["target"], float(r["distance_beyond_edge_percent"]), float(r["percent_dv"]) < 0)
            by[key].append(float(r["counterfactual_damage_billion_usd"]))
    out: dict = {}
    for side, low in (("low", True), ("high", False)):
        pts = [(d, float(np.std(v, ddof=1))) for (_, d, lw), v in by.items() if lw == low and d > 0 and len(v) > 1]
        if pts:
            d, sd = np.array(pts).T
            out[f"k_{side}_billion_usd_per_percent"] = float(np.sum(d * sd) / np.sum(d * d))
            out[f"n_targets_{side}"] = int(len(d))
    if not out:
        return None
    return {**out, "n_forms": int(max(len(v) for v in by.values())), "source_csv": str(Path(forms_csv).name),
            "form": "sigma_struct(d) = k_side * d, SD across admissible extrapolation forms, fitted per side "
                    "(below/above the domain); added in quadrature"}


def _sigmoid_damage(x_percent: np.ndarray, amplitude: float, effective_wind_ms: float) -> np.ndarray:
    v = effective_wind_ms * (1.0 + np.asarray(x_percent, dtype=float) / 100.0)
    u = np.maximum(v - V_THRESH_MS, 0.0) / (V_HALF_MS - V_THRESH_MS)
    return amplitude * u**3 / (1.0 + u**3)


def _fit_sigmoid(x: np.ndarray, y: np.ndarray, p0) -> tuple[float, float]:
    from scipy.optimize import curve_fit

    (amp, c), _ = curve_fit(_sigmoid_damage, x, y, p0=p0, maxfev=20000)
    return float(amp), float(c)


def holdout_extrapolation_error(
    x_percent: np.ndarray,
    damage_billion_usd: np.ndarray,
    *,
    cuts: tuple[float, ...] = HOLDOUT_CUTS_PERCENT,
    bins: tuple[float, ...] = HOLDOUT_DISTANCE_BINS,
    edge_margin: float = 0.0,
) -> dict:
    """
    Downward hold-out test of the emulator: for each cut, fit on x >= cut, continuity-match at the cut, predict
    x < cut. Returns the per-point errors pooled over cuts, binned RMS/max error by distance beyond the cut, and a
    linear sigma(d) = s0 + s1·d fitted to the binned RMS (s0 floored at the in-sample RMSE).
    """
    x = np.asarray(x_percent, dtype=float)
    y = np.asarray(damage_billion_usd, dtype=float)
    interior = (x >= x[0] + edge_margin) & (x <= x[-1] - edge_margin)
    xi, yi = x[interior], y[interior]
    p0 = [max(float(y.max()) * 1.5, 1.0), 0.7 * 54.0]
    amp_full, c_full = _fit_sigmoid(xi, yi, p0)
    in_sample_rmse = float(np.sqrt(np.mean((_sigmoid_damage(xi, amp_full, c_full) - yi) ** 2)))

    dists: list[float] = []
    errs: list[float] = []
    per_cut: list[dict[str, float]] = []
    for cut in cuts:
        fit_mask = xi >= cut
        test_mask = xi < cut
        if fit_mask.sum() < HOLDOUT_MIN_FIT_POINTS or test_mask.sum() < HOLDOUT_MIN_TEST_POINTS:
            continue
        amp, c = _fit_sigmoid(xi[fit_mask], yi[fit_mask], [amp_full, c_full])
        y_edge = float(np.interp(cut, x, y))
        offset = y_edge - float(_sigmoid_damage(np.asarray([cut]), amp, c)[0])
        pred = np.maximum(_sigmoid_damage(xi[test_mask], amp, c) + offset, 0.0)
        err = pred - yi[test_mask]
        dist = cut - xi[test_mask]
        dists.extend(dist.tolist())
        errs.extend(err.tolist())
        per_cut.append(
            {
                "cut_percent": float(cut),
                "amplitude_billion_usd": amp,
                "effective_wind_at_zero_ms": c,
                "max_distance_percent": float(dist.max()),
                "rmse_billion_usd": float(np.sqrt(np.mean(err**2))),
                "max_abs_error_billion_usd": float(np.abs(err).max()),
                "mean_error_billion_usd": float(err.mean()),
            }
        )
    d_arr = np.asarray(dists, dtype=float)
    e_arr = np.asarray(errs, dtype=float)
    binned: list[dict[str, float]] = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        m = (d_arr > lo) & (d_arr <= hi)
        if not m.any():
            continue
        binned.append(
            {
                "distance_lo_percent": float(lo),
                "distance_hi_percent": float(hi),
                "distance_mid_percent": float(d_arr[m].mean()),
                "n": int(m.sum()),
                "rms_error_billion_usd": float(np.sqrt(np.mean(e_arr[m] ** 2))),
                "max_abs_error_billion_usd": float(np.abs(e_arr[m]).max()),
                "mean_error_billion_usd": float(e_arr[m].mean()),
            }
        )
    mids = np.asarray([b["distance_mid_percent"] for b in binned], dtype=float)
    rms = np.asarray([b["rms_error_billion_usd"] for b in binned], dtype=float)
    s1, s0 = np.polyfit(mids, rms, 1) if mids.size >= 2 else (0.0, float(rms.mean()) if rms.size else in_sample_rmse)
    s0 = max(float(s0), in_sample_rmse)
    s1 = max(float(s1), 0.0)
    return {
        "in_sample_rmse_billion_usd": in_sample_rmse,
        "cuts_percent": list(cuts),
        "per_cut": per_cut,
        "binned_by_distance": binned,
        "pooled_rmse_billion_usd": float(np.sqrt(np.mean(e_arr**2))) if e_arr.size else float("nan"),
        "pooled_max_abs_error_billion_usd": float(np.abs(e_arr).max()) if e_arr.size else float("nan"),
        "sigma_model": {"s0_billion_usd": s0, "s1_billion_usd_per_percent": s1,
                        "form": "sigma_extrap(d) = s0 + s1 * d, d = percentage points beyond the domain edge"},
    }


def fit_sigmoid_emulator(x_percent: np.ndarray, damage_billion_usd: np.ndarray, *, edge_margin: float = 0.0) -> dict:
    """Least-squares fit of (amplitude, effective wind) to the trusted curve, plus hold-out error.
    ``edge_margin`` (percentage points) trims the ends (for a curve with flat ends, e.g. a digitized one)."""
    x = np.asarray(x_percent, dtype=float)
    y = np.asarray(damage_billion_usd, dtype=float)
    m = (x >= x[0] + edge_margin) & (x <= x[-1] - edge_margin)
    p0 = [max(float(y.max()) * 1.5, 1.0), 0.7 * 54.0]
    amp, c = _fit_sigmoid(x[m], y[m], p0)
    resid = _sigmoid_damage(x[m], amp, c) - y[m]
    holdout = holdout_extrapolation_error(x, y, edge_margin=edge_margin)
    return {
        "amplitude_billion_usd": float(amp),
        "effective_wind_at_zero_ms": float(c),
        "v_thresh_ms": V_THRESH_MS,
        "v_half_ms": V_HALF_MS,
        "fit_rmse_billion_usd": float(np.sqrt(np.mean(resid**2))),
        "fit_max_abs_residual_billion_usd": float(np.abs(resid).max()),
        "fit_x_min_percent": float(x[m].min()),
        "fit_x_max_percent": float(x[m].max()),
        "holdout": holdout,
    }


@dataclass(frozen=True)
class IrisDM:
    baseline_damage_billion_usd: float
    x_percent: np.ndarray
    damage_billion_usd: np.ndarray
    source_json: str | None = None
    extrapolation: str = "sigmoid"
    emulator: dict | None = field(default=None, compare=False)
    structural: dict | None = field(default=None, compare=False)
    trusted_domain_percent: tuple[float, float] = TRUSTED_DOMAIN_PERCENT

    def __post_init__(self) -> None:
        x = np.asarray(self.x_percent, dtype=float)
        y = np.asarray(self.damage_billion_usd, dtype=float)
        if x.ndim != 1 or y.ndim != 1 or x.size != y.size:
            raise ValueError("x_percent and damage_billion_usd must be same-length 1D arrays")
        if x.size < 2:
            raise ValueError("Need at least two curve points")
        if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)):
            raise ValueError("Non-finite values in IRIS-DM curve")
        if not np.all(np.diff(x) > 0):
            raise ValueError("x_percent must be strictly increasing")
        if not np.all(np.diff(y) >= 0):
            raise ValueError("damage_billion_usd must be monotone non-decreasing")
        if self.extrapolation not in EXTRAPOLATION_MODES:
            raise ValueError(f"extrapolation must be one of {EXTRAPOLATION_MODES}, got {self.extrapolation!r}")
        if self.extrapolation == "sigmoid" and self.emulator is None:
            lo, hi = self.domain_percent
            keep = (x >= lo) & (x <= hi)
            object.__setattr__(self, "emulator", fit_sigmoid_emulator(x[keep], y[keep]))

    # --- domain -----------------------------------------------------------------------------------------------
    @property
    def domain_percent(self) -> tuple[float, float]:
        """Trusted domain: the curve's range intersected with ``trusted_domain_percent``."""
        tlo, thi = self.trusted_domain_percent
        return max(float(self.x_percent[0]), float(tlo)), min(float(self.x_percent[-1]), float(thi))

    def outside_domain(self, percent_dv: np.ndarray | float) -> np.ndarray:
        x = np.asarray(percent_dv, dtype=float)
        lo, hi = self.domain_percent
        return (x < lo) | (x > hi)

    def distance_beyond_domain(self, percent_dv: np.ndarray | float) -> np.ndarray:
        x = np.asarray(percent_dv, dtype=float)
        lo, hi = self.domain_percent
        return np.maximum(lo - x, 0.0) + np.maximum(x - hi, 0.0)

    def extrapolation_sigma_billion_usd(self, percent_dv: np.ndarray | float) -> np.ndarray:
        """Extrapolation error (1σ, B$): hold-out emulator error, plus the structural (form) term in quadrature
        when present; zero inside the trusted domain or in clip mode."""
        d = self.distance_beyond_domain(percent_dv)
        if self.extrapolation == "clip" or self.emulator is None:
            return np.zeros_like(d)
        sm = self.emulator["holdout"]["sigma_model"]
        emu = sm["s0_billion_usd"] + sm["s1_billion_usd_per_percent"] * d
        st = self.structural or {}
        low = np.asarray(percent_dv, dtype=float) < self.domain_percent[0]
        k = np.where(low, st.get("k_low_billion_usd_per_percent", 0.0), st.get("k_high_billion_usd_per_percent", 0.0))
        return np.where(d > 0, np.hypot(emu, k * d), 0.0)

    # --- evaluation -------------------------------------------------------------------------------------------
    def evaluate_damage_billion_usd(self, percent_dv: np.ndarray | float) -> np.ndarray:
        x = np.asarray(percent_dv, dtype=float)
        lo, hi = self.domain_percent
        xp = np.clip(x, lo, hi)
        y = np.interp(xp, self.x_percent, self.damage_billion_usd)
        if self.extrapolation == "clip":
            return y
        assert self.emulator is not None
        amp = self.emulator["amplitude_billion_usd"]
        c = self.emulator["effective_wind_at_zero_ms"]
        out = np.array(y, dtype=float, copy=True)
        below = x < lo
        above = x > hi
        y_lo = float(np.interp(lo, self.x_percent, self.damage_billion_usd))
        y_hi = float(np.interp(hi, self.x_percent, self.damage_billion_usd))
        if np.any(below):
            offset = y_lo - float(_sigmoid_damage(np.asarray([lo]), amp, c)[0])
            out[below] = np.maximum(_sigmoid_damage(x[below], amp, c) + offset, 0.0)
        if np.any(above):
            offset = y_hi - float(_sigmoid_damage(np.asarray([hi]), amp, c)[0])
            out[above] = _sigmoid_damage(x[above], amp, c) + offset
        return out

    def counterfactual_from_dv(
        self,
        *,
        dv_abs_ms: np.ndarray | float,
        observed_landfall_ms: float,
        rng: np.random.Generator | None = None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        Returns (counterfactual damage B$, attributable damage B$, attributable fraction %, percent ΔV,
        mask of the inputs outside the trusted domain). With ``rng``, extrapolated counterfactual damages receive Gaussian
        emulator-error noise (``extrapolation_sigma_billion_usd``), floored at 0.
        """
        dv_abs_ms = np.asarray(dv_abs_ms, dtype=float)
        percent_dv = -100.0 * dv_abs_ms / float(observed_landfall_ms)
        counterfactual_damage_billion = np.array(self.evaluate_damage_billion_usd(percent_dv), dtype=float, copy=True)
        outside = self.outside_domain(percent_dv)
        if rng is not None and self.extrapolation == "sigmoid" and np.any(outside):
            sig = self.extrapolation_sigma_billion_usd(percent_dv)
            noise = rng.standard_normal(counterfactual_damage_billion.shape) * sig
            counterfactual_damage_billion = np.maximum(counterfactual_damage_billion + noise, 0.0)
        attributable_damage_billion = self.baseline_damage_billion_usd - counterfactual_damage_billion
        attributable_fraction_pct = 100.0 * attributable_damage_billion / float(self.baseline_damage_billion_usd)
        return (
            counterfactual_damage_billion,
            attributable_damage_billion,
            attributable_fraction_pct,
            percent_dv,
            outside,
        )

    def inverse_percent_dv(self, target_damage_billion_usd: float) -> float:
        lo, hi = self.domain_percent
        xg = np.linspace(lo, hi, 2001)
        yg = self.evaluate_damage_billion_usd(xg)
        target = float(np.clip(target_damage_billion_usd, float(yg[0]), float(yg[-1])))
        return float(np.interp(target, yg, xg))

    def describe_extrapolation(self) -> str:
        lo, hi = self.domain_percent
        if self.extrapolation == "clip":
            return f"clip to trusted curve domain [{lo:g}%, {hi:g}%] (censored outside)"
        e = self.emulator or {}
        sm = (e.get("holdout") or {}).get("sigma_model") or {}
        return (
            f"Eberenz cubic-sigmoid emulator beyond the trusted curve domain [{lo:g}%, {hi:g}%]: "
            f"A={e.get('amplitude_billion_usd', float('nan')):.1f} B$, effective wind at 0%={e.get('effective_wind_at_zero_ms', float('nan')):.2f} m/s, "
            f"V_thresh={V_THRESH_MS} m/s, V_half={V_HALF_MS} m/s, in-domain fit RMSE={e.get('fit_rmse_billion_usd', float('nan')):.2f} B$; "
            "continuity-matched at the domain edge; hold-out extrapolation error "
            f"sigma(d) = {sm.get('s0_billion_usd', float('nan')):.3f} + {sm.get('s1_billion_usd_per_percent', float('nan')):.3f}·d B$ "
            "(d = percentage points beyond the edge)"
            + (", plus structural spread across extrapolation forms "
               f"{self.structural.get('k_low_billion_usd_per_percent', float('nan')):.3f}·d B$ below / "
               f"{self.structural.get('k_high_billion_usd_per_percent', float('nan')):.3f}·d B$ above, "
               "in quadrature" if self.structural else "")
            + ", applied as Gaussian noise to extrapolated Monte Carlo samples"
        )


def load_iris_dm(path: Path, *, extrapolation: str = "sigmoid",
                           structural_forms_csv: Path | None = STRUCTURAL_FORMS_CSV) -> IrisDM:
    payload = json.loads(path.read_text())
    curve = payload.get("interpolation_curve") or {}
    x = np.asarray(curve.get("x_percent"), dtype=float)
    y = np.asarray(curve.get("damage_billion_usd"), dtype=float)
    baseline = float(payload["baseline_damage_billion_usd"])
    source_json = str(path)
    return IrisDM(
        baseline_damage_billion_usd=baseline,
        x_percent=x,
        damage_billion_usd=y,
        source_json=source_json,
        extrapolation=extrapolation,
        structural=fit_structural_sigma(structural_forms_csv) if structural_forms_csv else None,
    )
