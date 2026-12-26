#!/usr/bin/env python3
"""Every table of the paper: Tables 1 and 2, and Tables S1 to S3 of the supplement.

Reads the outputs of the pipeline and calculates no new result (s_y in Table S3 is ŝ_EW·√k). Each table is written to
``paper_figures/tables/`` as ``<name>.csv`` and ``<name>.md``; Table 2 also as ``table2_numbers.csv``, unrounded and with
the modified-KH weights and P(>0).

  table1    approaches: classification, ΔGMT and averaging periods
  table2    attributable intensity change by approach, and the two syntheses
  tableS1   WRF landfall time, position and intensity per member (``scripts/wrf_interpolated_landfall_variant.py``)
  tableS2   as Table 1, for the individual track catalogs
  tableS3   notation of the synthesis, with each quantity's value at LMI and landfall

Run after ``build_authoritative_intercomparison.py``, ``meta_analysis_gmt_scaled.py`` and
``wrf_interpolated_landfall_variant.py`` (``reproduce.sh`` has the order).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as sps

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
from scripts.constants import ASSUMED_GMT_WARMING_C, Z95
from scripts.ibtracs_utils import observed_intensity_ms
from scripts.method_metadata import (CSI_TCS_METHOD, IRIS_METHOD, PRIMARY_METHODS, SLP_BASED_METHOD, TRACK_BASED_METHOD,
                                     WRF_METHOD)
from scripts.track_based_variants import CATALOG_PERIODS

OUT_DIR = REPO_ROOT / "paper_figures/tables"
WHENS = ("LMI", "Landfall")   # the two comparison times (scripts/constants.py)
SYNTHESES = {"Equal-weighting synthesis": "Equal_weight_t", "Modified KH synthesis (sensitivity)": "DL_HKSJ_mod"}
LABELS = {WRF_METHOD: "WRF", CSI_TCS_METHOD: "CSI: TCs", IRIS_METHOD: "IRIS",
          TRACK_BASED_METHOD: "Track-based analogs combined", SLP_BASED_METHOD: "SLP-based analog"}
MINUS = str.maketrans("-", "−")


def _span(p) -> str:
    return f"{p[0]}–{p[1]}"


def _catalog_gmt() -> pd.Series:
    """ΔGMT (°C) of each track catalog, by display name."""
    return pd.read_csv(REPO_ROOT / "data/intermediate/track_based/variant_summary.csv").set_index("method").gmt_change_c


def _method_gmt() -> dict[str, float]:
    """ΔGMT (°C) of each pooled method. Not from the method table: it stores the analogs already per °C (ΔGMT = 1)."""
    scaling = json.loads((REPO_ROOT / "data/inputs/synthesis/scaling_assumptions.json").read_text())["delta_gmt_by_method"]
    cat = _catalog_gmt()
    if cat["CHAZ"] != cat["MIT-Open"] or CATALOG_PERIODS["CHAZ"] != CATALOG_PERIODS["MIT"]:
        raise ValueError("CHAZ and MIT-Open no longer share a ΔGMT and periods; the tables give one value for both")
    return {**{m: float(scaling[m]["delta_gmt"]) for m in (WRF_METHOD, CSI_TCS_METHOD, IRIS_METHOD, SLP_BASED_METHOD)},
            TRACK_BASED_METHOD: float(cat["CHAZ"])}


def table1() -> pd.DataFrame:
    """Approaches: conditioning classification, ΔGMT and averaging periods."""
    era5 = json.loads((REPO_ROOT / "data/inputs/slp_based/slp_based_absolute.json").read_text())["periods"]
    gmt = _method_gmt()
    rows = [   # classification and the first three periods are study design, not outputs
        ("WRF", "Hybrid pseudo-global warming–storyline", gmt[WRF_METHOD], "CMIP6 historical vs. hist-nat, averaged over 1995–2014"),
        ("CSI: TCs", "Hybrid probabilistic–storyline", gmt[CSI_TCS_METHOD], "2024 (linear trend, extrapolated) vs. pre-industrial (1850–1899)"),
        ("IRIS", "Hybrid probabilistic–storyline", gmt[IRIS_METHOD], "2024 vs. pre-industrial (1850–1900)"),
        ("SLP-based (ERA5)", "Analog", gmt[SLP_BASED_METHOD], f"{era5['factual']} vs. {era5['counterfactual']}".replace("-", "–")),
        ("Track-based (CHAZ, MIT-Open)", "Analog", gmt[TRACK_BASED_METHOD], " vs. ".join(map(_span, CATALOG_PERIODS["CHAZ"]))),
    ]
    return _approach_table(rows)


def table_s2() -> pd.DataFrame:
    """As Table 1, for the individual track catalogs, grouped by shared periods."""
    cat = _catalog_gmt()
    if cat[["IBTrACS", "CHAZ", "MIT-Open"]].nunique() != 1 or len({CATALOG_PERIODS[k] for k in ("IBTrACS", "CHAZ", "MIT")}) != 1:
        raise ValueError("IBTrACS, CHAZ and MIT-Open no longer share a ΔGMT and periods; split their row in Table S2")
    return _approach_table([
        ("Track-based analogs (IBTrACS, CHAZ, MIT-Open)", "Analog", cat["IBTrACS"], " vs. ".join(map(_span, CATALOG_PERIODS["IBTrACS"]))),
        ("Track-based analogs (SEAS5-20C)", "Analog", cat["SEAS5-20C"], " vs. ".join(map(_span, CATALOG_PERIODS["SEAS520C"]))),
    ])


def _approach_table(rows) -> pd.DataFrame:
    t = pd.DataFrame(rows, columns=["Approach", "Conditioning classification", "Attributable GMT warming",
                                    "GMT averaging periods (factual vs. counterfactual)"])
    t["Attributable GMT warming"] = t["Attributable GMT warming"].map(lambda v: f"+{v:.1f} °C")
    return t


def table2(auth: pd.DataFrame, syn: pd.DataFrame, inputs: dict[str, pd.DataFrame]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(formatted, unrounded): per-°C change and % of observed at +ASSUMED_GMT_WARMING_C, with 95 % intervals."""
    v_obs = observed_intensity_ms()
    order = [WRF_METHOD, CSI_TCS_METHOD, IRIS_METHOD, TRACK_BASED_METHOD, SLP_BASED_METHOD]
    if set(order) != set(PRIMARY_METHODS):
        raise ValueError(f"Table 2 lists {order}, the synthesis pools {PRIMARY_METHODS}")
    fmt = lambda c, lo, hi, d: f"{c:.{d}f} [{lo:.{d}f}, {hi:.{d}f}]".translate(MINUS)
    txt, num = [], []
    for name in [*order, *SYNTHESES]:
        rt = {"Approach": LABELS.get(name, name)}
        rn = dict(rt)
        for tag in WHENS:
            w = p = np.nan
            if name in SYNTHESES:
                r = syn.loc[(tag, SYNTHESES[name])]
                c, lo, hi, p = r.mu_synthesis_hat, r.lo95, r.hi95, r.p_positive
            else:
                r, m = auth.loc[name], inputs[tag].loc[name]
                c, s = r[f"{tag.lower()}_mean_ms"] / r.gmt_change_c, r[f"{tag.lower()}_sigma_ms"] / r.gmt_change_c
                lo, hi, w = c - Z95 * s, c + Z95 * s, m.w_star_mod_kh
                if not np.allclose([m.y_m, m.s_m], [c, s], atol=1e-6):
                    raise ValueError(f"{name} {tag}: the synthesis used other values than the method table; "
                                     "rerun scripts/meta_analysis_gmt_scaled.py")
            k = 100 * ASSUMED_GMT_WARMING_C / v_obs[tag]   # m/s per °C → % of observed at the assumed warming
            rt[f"{tag}: y_m (m s⁻¹ °C⁻¹)"] = fmt(c, lo, hi, 2)
            rt[f"{tag}: % ΔVmax at +{ASSUMED_GMT_WARMING_C:g} °C"] = fmt(c * k, lo * k, hi * k, 1)
            rn.update({f"{tag}_y": c, f"{tag}_lo95": lo, f"{tag}_hi95": hi, f"{tag}_pct_at_gmt": c * k,
                       f"{tag}_pct_at_gmt_lo95": lo * k, f"{tag}_pct_at_gmt_hi95": hi * k,
                       f"{tag}_weight_mod_kh": w, f"{tag}_p_positive": p})
        txt.append(rt)
        num.append(rn)
    return pd.DataFrame(txt), pd.DataFrame(num)


def table_s1() -> pd.DataFrame:
    """WRF landfall per member, from wrf_interpolated_landfall_variant.py. Crossing winds are the values recomputed from the
    3-hourly tracks; the WRF team's own values, rounded in knots, differ by at most 0.01 m/s and are left out."""
    t = pd.read_csv(REPO_ROOT / "data/outputs/wrf/wrf_interpolated_landfall_si_table.csv", dtype=str, keep_default_na=False)
    return t.drop(columns="Vmax at crossing (m/s)").rename(columns={"Vmax at crossing, recomputed (m/s)": "Vmax at crossing (m/s)"})


def table_s3(syn: pd.DataFrame, inputs: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Notation of the synthesis (docs/META_ANALYSIS_GMT_SCALED.md) with the value of each quantity."""
    ew, kh = ({t: syn.loc[(t, e)] for t in WHENS} for e in ("Equal_weight_t", "DL_HKSJ_mod"))
    k = int(ew["LMI"].k)
    two = lambda f: tuple(f(t) for t in WHENS)
    d2 = lambda g: two(lambda t: f"{g(t):.2f}")
    wstar = lambda t: 100 * inputs[t].w_star_mod_kh
    g = _method_gmt()
    gmt = ", ".join(f"{g[m]:.1f}" for m in LABELS)
    same = lambda v: (v, v)
    rows = [
        ("m, k", "Method index, number of methods", "WRF, CSI: TCs, IRIS, track-based analogs combined, SLP-based analog", same(f"k = {k}")),
        ("ΔGMT_m", "Attributable global warming", "GMT difference between method m's factual and counterfactual climates (°C, in the order above)", same(gmt)),
        ("y_m", "Per-degree change in intensity", "ΔV_max,m / ΔGMT_m (m s⁻¹ °C⁻¹)", same("Table 2")),
        ("s_m", "Per-degree uncertainty", f"σ_m / ΔGMT_m; intervals are y_m ± {Z95} s_m (m s⁻¹ °C⁻¹)", same("Table 2")),
        ("μ_synthesis", "Cross-method mean", "The estimand of both syntheses", same("—")),
        ("ŷ_EW", "Equal-weighting estimate", "Σ y_m / k", d2(lambda t: ew[t].mu_synthesis_hat)),
        ("s_y", "Spread of method values", "Sample standard deviation of the y_m", d2(lambda t: ew[t].se * np.sqrt(k))),
        ("ŝ_EW", "Standard error of ŷ_EW", "s_y / √k", d2(lambda t: ew[t].se)),
        ("θ_m", "Method-specific true effect", "Value method m would report without its random error; θ_m ~ N(μ_synthesis, τ²)", same("—")),
        ("τ̂", "Between-method spread", "DerSimonian–Laird estimate, from τ̂² = max(0, (Q − (k − 1)) / (Σ w_m − Σ w_m² / Σ w_m))", d2(lambda t: np.sqrt(kh[t].tau2))),
        ("w_m, w*_m", "Inverse-variance weights", "1/s_m² (for Q and τ̂) and 1/(s_m² + τ̂²) (for ŷ_KH); range of the normalized w*_m",
         two(lambda t: f"{wstar(t).min():.0f}–{wstar(t).max():.0f}%")),
        ("ŷ_KH", "Modified KH estimate", "Σ w*_m y_m / Σ w*_m", d2(lambda t: kh[t].mu_synthesis_hat)),
        ("ŝ_KH", "Standard error of ŷ_KH", "√(q* / Σ w*_m)", d2(lambda t: kh[t].se)),
        ("Q", "Cochran's Q", f"Σ w_m (y_m − ȳ_w)², with ȳ_w the w_m-weighted mean; about k − 1 = {k - 1} if τ = 0", two(lambda t: f"{kh[t].Q:.3g}")),
        ("q", "Scatter ratio", "Σ w*_m (y_m − ŷ_KH)² / (k − 1)", d2(lambda t: kh[t].q)),
        ("q*", "Scatter ratio, at least 1", "max(1, q)", d2(lambda t: kh[t].q_star)),
        ("t_{k−1, 0.975}", "95 % multiplier", f"97.5th percentile of Student's t with {k - 1} degrees of freedom", same(f"{sps.t(k - 1).ppf(0.975):.3f}")),
        ("P(μ_synthesis > 0), equal weight", "Sign confidence", "F_t(ŷ_EW / ŝ_EW), assuming independent method errors", d2(lambda t: ew[t].p_positive)),
        ("P(μ_synthesis > 0), modified KH", "Sign confidence", "F_t(ŷ_KH / ŝ_KH), assuming independent method errors", d2(lambda t: kh[t].p_positive)),
    ]
    return pd.DataFrame([(s, n, d, *v) for s, n, d, v in rows], columns=["Symbol", "Name", "Definition", "LMI", "Landfall"])


def write(name: str, t: pd.DataFrame) -> None:
    t.to_csv(OUT_DIR / f"{name}.csv", index=False)
    rows = [t.columns, ["---"] * len(t.columns), *t.itertuples(index=False)]
    (OUT_DIR / f"{name}.md").write_text("".join("| " + " | ".join(map(str, r)) + " |\n" for r in rows), encoding="utf-8")
    print(f"\n{name}\n{t.to_string(index=False)}")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    auth = pd.read_csv(REPO_ROOT / "data/outputs/synthesis/authoritative_records.csv").set_index("method")
    syn = pd.read_csv(REPO_ROOT / "data/outputs/synthesis/meta_analysis/small_sample_summary.csv").set_index(["timestamp", "estimator"])
    inputs = {t: pd.read_csv(REPO_ROOT / f"data/outputs/synthesis/meta_analysis/inputs_{t}.csv").set_index("method") for t in WHENS}
    t2, t2_numbers = table2(auth, syn, inputs)
    write("table1", table1())
    write("table2", t2)
    t2_numbers.to_csv(OUT_DIR / "table2_numbers.csv", index=False, float_format="%.4f")
    write("tableS1", table_s1())
    write("tableS2", table_s2())
    write("tableS3", table_s3(syn, inputs))


if __name__ == "__main__":
    main()
