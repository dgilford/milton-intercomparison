"""IRIS estimate: ΔVmax at equal return period, from the Milton-like storm sets under 2024 and pre-industrial climates.

ΔVmax is the observed intensity minus the pre-industrial intensity with the same return period. Its σ is half the spread
between the sets run with IRIS's ±1σ potential-intensity trend. Plain mean differences, values near Milton's position and
potential intensity at the storm points are also stored, for context. Writes data/outputs/iris/milton_iris_inputs_summary.json.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import xarray as xr

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.constants import KTS_TO_MS
from scripts.ibtracs_utils import observed_intensity_ms, observed_position_deg
from scripts.io_utils import sha256_file


@dataclass(frozen=True)
class SeriesSummary:
    n: int
    mean: float
    std: float
    se: float
    q05: float
    q50: float
    q95: float
    min: float
    max: float


def _read_csv_columns(path: Path, *, required: set[str]) -> dict[str, list[float]]:
    import csv

    with path.open(newline="") as f:
        reader = csv.DictReader(f)
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise KeyError(f"Missing columns in {path}: {sorted(missing)}")
        keys = set(required) | ({"year"} & set(reader.fieldnames or []))   # "year" is optional
        out: dict[str, list[float]] = {k: [] for k in keys}
        for row in reader:
            for k in keys:
                out[k].append(float(row[k]))
    return out


def _quantile(sorted_values: list[float], q: float) -> float:
    if not sorted_values:
        raise ValueError("No values")
    if not (0.0 <= q <= 1.0):
        raise ValueError(f"q must be in [0,1]; got {q}")
    if len(sorted_values) == 1:
        return sorted_values[0]
    pos = q * (len(sorted_values) - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return sorted_values[lo]
    w = pos - lo
    return (1 - w) * sorted_values[lo] + w * sorted_values[hi]


def _summarize(values: list[float]) -> SeriesSummary:
    if not values:
        raise ValueError("No values")
    n = len(values)
    mean = sum(values) / n
    if n == 1:
        std = 0.0
    else:
        var = sum((x - mean) ** 2 for x in values) / (n - 1)
        std = math.sqrt(var)
    se = std / math.sqrt(n) if n else float("nan")
    sv = sorted(values)
    return SeriesSummary(
        n=n,
        mean=mean,
        std=std,
        se=se,
        q05=_quantile(sv, 0.05),
        q50=_quantile(sv, 0.50),
        q95=_quantile(sv, 0.95),
        min=sv[0],
        max=sv[-1],
    )


def _mean_diff(a: SeriesSummary, b: SeriesSummary) -> dict[str, float]:
    """a − b: the difference of means with its standard error, and the differences of quantiles."""
    # Treat (a - b) as independent samples: Var(mean_a - mean_b) = se_a^2 + se_b^2.
    return {
        "mean": a.mean - b.mean,
        "se": math.sqrt(a.se**2 + b.se**2),
        "q05_diff": a.q05 - b.q05,
        "q50_diff": a.q50 - b.q50,
        "q95_diff": a.q95 - b.q95,
    }


def _open_pi(path: Path, *, min_valid: float, max_valid: float) -> xr.DataArray:
    """Potential intensity field, with values outside the valid range masked."""
    ds = xr.open_dataset(path)
    try:
        var = list(ds.data_vars)[0]
        da = ds[var]
        da = da.where((da >= min_valid) & (da <= max_valid))
        da.name = "pi"
        return da
    finally:
        ds.close()


def _sample_pi_nearest(da: xr.DataArray, *, month: int, lats: list[float], lons: list[float]) -> list[float]:
    """Potential intensity at the grid cell nearest each point."""
    sub = da.sel(month=month)
    pts = sub.sel(latitude=xr.DataArray(lats, dims="sample"), longitude=xr.DataArray(lons, dims="sample"), method="nearest")
    vals = pts.values.tolist()
    return [float(v) for v in vals if v == v]  # drop NaNs


# IRIS's own attribution estimand: the delivered event sets are already the
# "Milton-like" TCs (landfall within 200 km of Milton) from 100,000 simulated years per climate. Take the 2024 return
# period (RP) of the observed intensity in the 2024 set, read the pre-industrial return value (RV) at that RP, and
# report ΔVmax = RV_2024 − RV_preind. No further conditioning.
# Event definition (data/inputs/iris/):
# observed intensities are the cross-method 6-hourly IBTrACS values (LMI 150 kt at 18Z 7 Oct; landfall 105 kt at
# 00Z 10 Oct), and the sets hold every IRIS TC whose landfall is within 200 km (great circle) of 27.3N 82.7W (the same
# 00Z 10 Oct position), with no intensity threshold (IRIS storms end at ~17.5 m/s).
IRIS_N_YEARS = 100_000
# Read from IBTrACS at the two comparison times, and rounded to 0.01 m/s because the IRIS event winds are tabulated
# to 0.01 m/s (150 kt = 77.1666 -> 77.17; 105 kt = 54.0166 -> 54.02).
_OBSERVED_MS = observed_intensity_ms()
IRIS_RV_2024_MS = {"vmax_landfall": round(_OBSERVED_MS["Landfall"], 2), "vmax_lmi": round(_OBSERVED_MS["LMI"], 2)}
# σ of the IRIS ΔVmax is IRIS's own uncertainty as delivered: half the spread of Δ
# between the +1σ and −1σ PI-trend event sets (the ±1σ interval is asymmetric, so both sides are stored).
# observed_rv is a sensitivity only, never in σ: the observed return value is itself uncertain, RV ~ N(RV, 10 kt), and
# Δ is recomputed per draw. Catalog sampling, selection definition, run-to-run and N-year subsampling terms are not
# added to σ.
SELECTION_CENTRE = observed_position_deg()["Landfall"]   # IBTrACS position at 00Z 10 Oct (27.3N, 82.7W)
SELECTION_RADIUS_KM = 200.0
OBS_RV_SIGMA_MS = 10 * KTS_TO_MS         # assumed best-track intensity uncertainty, ~10 kt (order of magnitude; source to verify)
N_OBS_RV_DRAWS = 2000


def same_return_period_delta(factual: list[float], counterfactual: list[float], *, rv_2024: float,
                             n_years: int) -> dict[str, Any]:
    """IRIS same-return-period ΔVmax. The pre-industrial RV is the value with the same exceedance count (rank)."""
    f = sorted((v for v in factual if not math.isnan(v)), reverse=True)
    c = sorted((v for v in counterfactual if not math.isnan(v)), reverse=True)
    n = sum(1 for v in f if v >= rv_2024)
    if n == 0 or n > len(c):
        raise ValueError(f"RV {rv_2024} gives {n} exceedances; cannot evaluate the pre-industrial RV")
    rv_pre = c[n - 1]
    n_pre_at_rv = sum(1 for v in c if v >= rv_2024)
    delta = rv_2024 - rv_pre
    return {
        "rv_2024_ms": rv_2024,
        "n_exceed_2024": n,
        "rp_2024_yr": n_years / n,
        "rv_preind_at_rp_ms": rv_pre,
        "rp_preind_at_rv_2024_yr": (n_years / n_pre_at_rv) if n_pre_at_rv else None,
        "likelihood_ratio_at_rv_2024": (n / n_pre_at_rv) if n_pre_at_rv else None,
        "delta_factual_minus_counterfactual": {"mean": delta, "se": None},  # σ set by build_summary from iris_sigma()
    }


def iris_sigma(factual: dict[str, list[float]], counterfactual: dict[str, list[float]], metric: str, *, rv_2024: float,
               n_years: int, pi_sets: dict[str, dict[str, dict[str, list[float]]]], seed: int = 20261123) -> dict[str, Any]:
    """1σ (m/s) of the IRIS same-return-period ΔVmax from the ±1σ PI-trend sets, plus the observed-RV sensitivity."""
    import numpy as np

    def delta(f, c, rv):
        try:
            return same_return_period_delta(list(f), list(c), rv_2024=rv, n_years=n_years)[
                "delta_factual_minus_counterfactual"]["mean"]
        except ValueError:
            return float("nan")

    d_plus = delta(pi_sets["+1sig"]["factual"][metric], pi_sets["+1sig"]["counterfactual"][metric], rv_2024)
    d_minus = delta(pi_sets["-1sig"]["factual"][metric], pi_sets["-1sig"]["counterfactual"][metric], rv_2024)
    rng = np.random.default_rng(seed)
    f, c = np.asarray(factual[metric], float), np.asarray(counterfactual[metric], float)
    obs = [delta(f, c, r) for r in rng.normal(rv_2024, OBS_RV_SIGMA_MS, N_OBS_RV_DRAWS)]
    return {
        "pi_trend": (d_plus - d_minus) / 2,
        "pi_trend_delta_plus1sig": d_plus,
        "pi_trend_delta_minus1sig": d_minus,
        "pi_trend_basis": "half-spread of Δ between the delivered ±1σ PI-trend event sets",
        "observed_rv_sensitivity": float(np.nanstd(obs, ddof=1)),
        "observed_rv_basis": f"SD of Δ over RV ~ N(RV, {OBS_RV_SIGMA_MS:.2f} m/s = 10 kt); sensitivity only, not in σ",
    }


def build_summary(
    *,
    factual_csv: Path,
    counterfactual_csv: Path,
    pi_factual_nc: Path | None,
    pi_counterfactual_nc: Path | None,
    month: int,
    pi_min_valid: float,
    pi_max_valid: float,
    vmax_units: str | None,
    pi_units: str | None,
    lmi_anchor: tuple[float, float] | None,
    landfall_anchor: tuple[float, float] | None,
    lmi_anchor_window_deg: float | None,
    landfall_anchor_window_deg: float | None,
    n_years: int = IRIS_N_YEARS,
    rv_2024_ms: dict[str, float] | None = None,
    pi_trend_csvs: dict[str, dict[str, Path]] | None = None,
) -> dict[str, Any]:
    """All IRIS summaries as one dictionary; the paper uses ``return_period_summaries``."""
    required = {
        "vmax_landfall",
        "lat_landfall",
        "lon_landfall",
        "vmax_lmi",
        "lat_lmi",
        "lon_lmi",
    }
    factual = _read_csv_columns(factual_csv, required=required)
    counterfactual = _read_csv_columns(counterfactual_csv, required=required)
    if not pi_trend_csvs:
        raise ValueError("IRIS σ needs the IRIS ±1σ PI-trend event sets (pi_trend_csvs); there is no fallback")
    pi_sets = {side: {sc: _read_csv_columns(path, required=required) for sc, path in d.items()}
               for side, d in pi_trend_csvs.items()}

    out: dict[str, Any] = {
        "inputs": {
            "factual_csv": str(factual_csv),
            "factual_csv_sha256": sha256_file(factual_csv),
            "counterfactual_csv": str(counterfactual_csv),
            "counterfactual_csv_sha256": sha256_file(counterfactual_csv),
            "pi_factual_nc": str(pi_factual_nc) if pi_factual_nc else None,
            "pi_factual_nc_sha256": sha256_file(pi_factual_nc) if pi_factual_nc else None,
            "pi_counterfactual_nc": str(pi_counterfactual_nc) if pi_counterfactual_nc else None,
            "pi_counterfactual_nc_sha256": sha256_file(pi_counterfactual_nc) if pi_counterfactual_nc else None,
            "pi_trend_csvs": {side: {sc: {"path": str(path), "sha256": sha256_file(path)} for sc, path in d.items()}
                              for side, d in (pi_trend_csvs or {}).items()} or None,
        },
        "units": {
            "vmax": vmax_units,
            "pi": pi_units,
            "lat": "degrees_north",
            "lon": "degrees_east",
        },
        "csv_schema": sorted(required),
        "csv_summaries": {},
        "pi_month": month,
        "pi_valid_range": [pi_min_valid, pi_max_valid],
        "pi_summaries": None,
        "anchor_box_summaries": None,
        "return_period_summaries": None,
        "notes": [
            "CSV quantiles are computed within each scenario; q*_diff are simple differences of same-quantile values (not a paired distribution).",
            "Mean-difference uncertainty uses independent-sample SE propagation: se_delta = sqrt(se_factual^2 + se_counterfactual^2).",
        ],
    }

    for metric in ["vmax_landfall", "vmax_lmi", "lat_landfall", "lon_landfall", "lat_lmi", "lon_lmi"]:
        s_f = _summarize(factual[metric])
        s_c = _summarize(counterfactual[metric])
        out["csv_summaries"][metric] = {
            "factual": asdict(s_f),
            "counterfactual": asdict(s_c),
            "delta_factual_minus_counterfactual": _mean_diff(s_f, s_c),
        }

    rvs = rv_2024_ms or IRIS_RV_2024_MS
    out["return_period_summaries"] = {
        "method": "IRIS same-return-period ΔVmax (Sparks & Toumi): RV_2024 minus the "
                  "pre-industrial RV at the 2024 RP of RV_2024, over the delivered Milton-like sets (no further conditioning)",
        "n_years": n_years,
        "sigma_basis": ("1σ = IRIS's own PI-trend uncertainty as delivered: half the spread of Δ between the IRIS ±1σ "
                        "PI-trend event sets. observed_rv_sensitivity (RV ± 10 kt) is reported, "
                        "not in σ; see sigma_components_ms"),
        "event_definition": {"rv_2024_ms": dict(rvs), "selection_centre": list(SELECTION_CENTRE),
                             "selection_radius_km": SELECTION_RADIUS_KM, "intensity_threshold": None},
        **{m: same_return_period_delta(factual[m], counterfactual[m], rv_2024=rvs[m], n_years=n_years)
           for m in ("vmax_landfall", "vmax_lmi")},
    }
    for m in ("vmax_landfall", "vmax_lmi"):
        comp = iris_sigma(factual, counterfactual, m, rv_2024=rvs[m], n_years=n_years, pi_sets=pi_sets)
        rp = out["return_period_summaries"][m]
        rp["sigma_components_ms"] = comp
        rp["delta_factual_minus_counterfactual"]["se"] = comp["pi_trend"]   # the IRIS σ is its PI-trend term alone

    def _anchor_filter(
        vals: list[float],
        lats: list[float],
        lons: list[float],
        *,
        anchor: tuple[float, float],
        window_deg: float,
    ) -> list[float]:
        lat0, lon0 = anchor
        kept: list[float] = []
        for v, la, lo in zip(vals, lats, lons):
            if abs(la - lat0) <= window_deg and abs(lo - lon0) <= window_deg:
                kept.append(v)
        return kept

    if (
        lmi_anchor
        and landfall_anchor
        and lmi_anchor_window_deg is not None
        and landfall_anchor_window_deg is not None
        and lmi_anchor_window_deg > 0
        and landfall_anchor_window_deg > 0
    ):
        lmi_v_f = _anchor_filter(
            factual["vmax_lmi"],
            factual["lat_lmi"],
            factual["lon_lmi"],
            anchor=lmi_anchor,
            window_deg=lmi_anchor_window_deg,
        )
        lmi_v_c = _anchor_filter(
            counterfactual["vmax_lmi"],
            counterfactual["lat_lmi"],
            counterfactual["lon_lmi"],
            anchor=lmi_anchor,
            window_deg=lmi_anchor_window_deg,
        )
        lf_v_f = _anchor_filter(
            factual["vmax_landfall"],
            factual["lat_landfall"],
            factual["lon_landfall"],
            anchor=landfall_anchor,
            window_deg=landfall_anchor_window_deg,
        )
        lf_v_c = _anchor_filter(
            counterfactual["vmax_landfall"],
            counterfactual["lat_landfall"],
            counterfactual["lon_landfall"],
            anchor=landfall_anchor,
            window_deg=landfall_anchor_window_deg,
        )

        out["anchor_box_summaries"] = {
            "lmi_anchor": {"lat": lmi_anchor[0], "lon": lmi_anchor[1], "window_deg": lmi_anchor_window_deg},
            "landfall_anchor": {
                "lat": landfall_anchor[0],
                "lon": landfall_anchor[1],
                "window_deg": landfall_anchor_window_deg,
            },
            "vmax_lmi": {
                "factual": asdict(_summarize(lmi_v_f)) if lmi_v_f else None,
                "counterfactual": asdict(_summarize(lmi_v_c)) if lmi_v_c else None,
            },
            "vmax_landfall": {
                "factual": asdict(_summarize(lf_v_f)) if lf_v_f else None,
                "counterfactual": asdict(_summarize(lf_v_c)) if lf_v_c else None,
            },
        }
        if out["anchor_box_summaries"]["vmax_lmi"]["factual"] and out["anchor_box_summaries"]["vmax_lmi"]["counterfactual"]:
            a = SeriesSummary(**out["anchor_box_summaries"]["vmax_lmi"]["factual"])
            b = SeriesSummary(**out["anchor_box_summaries"]["vmax_lmi"]["counterfactual"])
            out["anchor_box_summaries"]["vmax_lmi"]["delta_factual_minus_counterfactual"] = _mean_diff(a, b)
        if (
            out["anchor_box_summaries"]["vmax_landfall"]["factual"]
            and out["anchor_box_summaries"]["vmax_landfall"]["counterfactual"]
        ):
            a = SeriesSummary(**out["anchor_box_summaries"]["vmax_landfall"]["factual"])
            b = SeriesSummary(**out["anchor_box_summaries"]["vmax_landfall"]["counterfactual"])
            out["anchor_box_summaries"]["vmax_landfall"]["delta_factual_minus_counterfactual"] = _mean_diff(a, b)

    if pi_factual_nc and pi_counterfactual_nc:
        pi_f = _open_pi(pi_factual_nc, min_valid=pi_min_valid, max_valid=pi_max_valid)
        pi_c = _open_pi(pi_counterfactual_nc, min_valid=pi_min_valid, max_valid=pi_max_valid)
        lmi_pi_f = _sample_pi_nearest(pi_f, month=month, lats=factual["lat_lmi"], lons=factual["lon_lmi"])
        lmi_pi_c = _sample_pi_nearest(pi_c, month=month, lats=counterfactual["lat_lmi"], lons=counterfactual["lon_lmi"])
        landfall_pi_f = _sample_pi_nearest(pi_f, month=month, lats=factual["lat_landfall"], lons=factual["lon_landfall"])
        landfall_pi_c = _sample_pi_nearest(pi_c, month=month, lats=counterfactual["lat_landfall"], lons=counterfactual["lon_landfall"])

        out["pi_summaries"] = {
            "lmi_pi_at_lmi_points": {
                "factual": asdict(_summarize(lmi_pi_f)) if lmi_pi_f else None,
                "counterfactual": asdict(_summarize(lmi_pi_c)) if lmi_pi_c else None,
            },
            "landfall_pi_at_landfall_points": {
                "factual": asdict(_summarize(landfall_pi_f)) if landfall_pi_f else None,
                "counterfactual": asdict(_summarize(landfall_pi_c)) if landfall_pi_c else None,
            },
        }

        if out["pi_summaries"]["lmi_pi_at_lmi_points"]["factual"] and out["pi_summaries"]["lmi_pi_at_lmi_points"]["counterfactual"]:
            a = SeriesSummary(**out["pi_summaries"]["lmi_pi_at_lmi_points"]["factual"])
            b = SeriesSummary(**out["pi_summaries"]["lmi_pi_at_lmi_points"]["counterfactual"])
            out["pi_summaries"]["lmi_pi_at_lmi_points"]["delta_factual_minus_counterfactual"] = _mean_diff(a, b)

        if (
            out["pi_summaries"]["landfall_pi_at_landfall_points"]["factual"]
            and out["pi_summaries"]["landfall_pi_at_landfall_points"]["counterfactual"]
        ):
            a = SeriesSummary(**out["pi_summaries"]["landfall_pi_at_landfall_points"]["factual"])
            b = SeriesSummary(**out["pi_summaries"]["landfall_pi_at_landfall_points"]["counterfactual"])
            out["pi_summaries"]["landfall_pi_at_landfall_points"]["delta_factual_minus_counterfactual"] = _mean_diff(a, b)

    return out


def main() -> int:
    p = argparse.ArgumentParser(description="Summarize IRIS Milton CSV + PI inputs into a single JSON artifact.")
    # IRIS event sets on the cross-method event definition
    d = Path("data/inputs/iris")
    p.add_argument("--factual-csv", type=Path, default=d / "iris_events_factual.csv")
    p.add_argument("--counterfactual-csv", type=Path, default=d / "iris_events_counterfactual.csv")
    p.add_argument("--pi-trend-dir", type=Path, default=d,
                   help="Folder with iris_events_{factual,counterfactual}_pi_{plus,minus}1sigma.csv (required: they set IRIS's σ).")
    p.add_argument("--pi-factual-nc", type=Path, default=Path("data/inputs/iris/iris_pi_factual.nc"))
    p.add_argument("--pi-counterfactual-nc", type=Path, default=Path("data/inputs/iris/iris_pi_counterfactual.nc"))
    p.add_argument("--month", type=int, default=10, help="Month index (1-12) for PI sampling.")
    p.add_argument("--pi-min-valid", type=float, default=0.0)
    p.add_argument("--pi-max-valid", type=float, default=120.0)
    p.add_argument("--vmax-units", type=str, default=None, help="e.g. 'm/s' or 'kt' (stored as metadata only).")
    p.add_argument("--pi-units", type=str, default=None, help="e.g. 'm/s' (stored as metadata only).")
    p.add_argument("--anchor-lmi-lat", type=float, default=21.70)
    p.add_argument("--anchor-lmi-lon", type=float, default=-91.30)
    p.add_argument("--anchor-landfall-lat", type=float, default=26.80)
    p.add_argument("--anchor-landfall-lon", type=float, default=-83.30)
    p.add_argument(
        "--anchor-lmi-window-deg",
        type=float,
        default=2.5,
        help="If >0, compute an anchor-box summary around the narrative LMI point using +/- window_deg in lat/lon.",
    )
    p.add_argument(
        "--anchor-landfall-window-deg",
        type=float,
        default=0.25,
        help="If >0, compute an anchor-box summary around the narrative landfall point using +/- window_deg in lat/lon.",
    )
    p.add_argument("--n-years", type=int, default=IRIS_N_YEARS, help="Simulated years per climate (return periods).")
    p.add_argument("--rv-landfall", type=float, default=IRIS_RV_2024_MS["vmax_landfall"], help="Observed 2024 landfall RV (m/s).")
    p.add_argument("--rv-lmi", type=float, default=IRIS_RV_2024_MS["vmax_lmi"], help="Observed 2024 LMI RV (m/s).")
    p.add_argument("--out", type=Path, default=Path("data/outputs/iris/milton_iris_inputs_summary.json"))
    args = p.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)

    summary = build_summary(
        factual_csv=args.factual_csv,
        counterfactual_csv=args.counterfactual_csv,
        pi_factual_nc=args.pi_factual_nc if args.pi_factual_nc.exists() else None,
        pi_counterfactual_nc=args.pi_counterfactual_nc if args.pi_counterfactual_nc.exists() else None,
        month=args.month,
        pi_min_valid=args.pi_min_valid,
        pi_max_valid=args.pi_max_valid,
        vmax_units=args.vmax_units,
        pi_units=args.pi_units,
        lmi_anchor=(args.anchor_lmi_lat, args.anchor_lmi_lon),
        landfall_anchor=(args.anchor_landfall_lat, args.anchor_landfall_lon),
        lmi_anchor_window_deg=args.anchor_lmi_window_deg,
        landfall_anchor_window_deg=args.anchor_landfall_window_deg,
        n_years=args.n_years,
        rv_2024_ms={"vmax_landfall": args.rv_landfall, "vmax_lmi": args.rv_lmi},
        pi_trend_csvs={side: {"factual": args.pi_trend_dir / f"iris_events_factual_pi_{tag}.csv",
                              "counterfactual": args.pi_trend_dir / f"iris_events_counterfactual_pi_{tag}.csv"}
                       for side, tag in (("+1sig", "plus1sigma"), ("-1sig", "minus1sigma"))},
    )

    args.out.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")

    vmax_landfall = summary["csv_summaries"]["vmax_landfall"]["delta_factual_minus_counterfactual"]
    vmax_lmi = summary["csv_summaries"]["vmax_lmi"]["delta_factual_minus_counterfactual"]
    print(f"Wrote {args.out}")
    print(
        "ΔVmax (factual - counterfactual): "
        f"landfall mean={vmax_landfall['mean']:.3f} (se={vmax_landfall['se']:.3f}); "
        f"LMI mean={vmax_lmi['mean']:.3f} (se={vmax_lmi['se']:.3f})"
    )
    rp = summary["return_period_summaries"]
    for m, lab in (("vmax_landfall", "landfall"), ("vmax_lmi", "LMI")):
        r = rp[m]
        print(f"IRIS same-RP ΔVmax {lab}: RV2024 {r['rv_2024_ms']} m/s -> RP {r['rp_2024_yr']:.1f} yr; "
              f"pre-ind RV {r['rv_preind_at_rp_ms']:.2f}; Δ = {r['delta_factual_minus_counterfactual']['mean']:.2f} "
              f"± {r['delta_factual_minus_counterfactual']['se']:.2f} m/s  ["
              + ", ".join(f"{k} {v:.2f}" for k, v in r["sigma_components_ms"].items() if isinstance(v, float)) + "]")
    if summary.get("pi_summaries") and summary["pi_summaries"].get("lmi_pi_at_lmi_points", {}).get(
        "delta_factual_minus_counterfactual"
    ):
        dpi = summary["pi_summaries"]["lmi_pi_at_lmi_points"]["delta_factual_minus_counterfactual"]
        print(f"ΔPI at LMI points (month={args.month}): mean={dpi['mean']:.3f} (se={dpi['se']:.3f})")
    if summary.get("anchor_box_summaries") and summary["anchor_box_summaries"].get("vmax_landfall", {}).get(
        "delta_factual_minus_counterfactual"
    ):
        dlf = summary["anchor_box_summaries"]["vmax_landfall"]["delta_factual_minus_counterfactual"]
        dL = summary["anchor_box_summaries"]["vmax_lmi"]["delta_factual_minus_counterfactual"]
        print(
            "Anchor-box ΔVmax (factual - counterfactual): "
            f"landfall mean={dlf['mean']:.3f} (se={dlf['se']:.3f}); "
            f"LMI mean={dL['mean']:.3f} (se={dL['se']:.3f})"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
