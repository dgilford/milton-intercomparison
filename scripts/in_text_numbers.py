#!/usr/bin/env python3
"""
Recompute the numbers the paper quotes in its text that no figure or table script reports.

One row per number: the value from the current inputs, the value the paper prints, and whether they agree at the
paper's printed precision. Rerun after any rebuild.

Definitions (each is a choice, stated so the number can be reproduced):
  * **Error correlation.** k_eff = k / (1 + (k-1) rho) = 3 gives rho = 1/6 for k = 5. P(>0) uses the equal-weight SE
    times sqrt[(1 + (k-1) rho) / (1 - rho)]: the numerator inflates the variance of a mean of correlated errors, the
    denominator undoes the shrinkage that correlation causes in the observed spread. Reference distribution t(k-1).
  * **Share of spread.** A method's share of the sum of squared deviations of the five y_m from their mean.
  * **Heterogeneity (modified KH, supplement).** p is the chi-square(k-1) upper tail of Cochran's Q, the probability
    of a Q at least this large if tau = 0; Q/(k-1) is the scatter relative to what the stated s_m allow. Weights are
    the normalized w*_m.
  * **WRF vs observed.** Ensemble-mean hindcast wind minus IBTrACS (intra-6-hourly, interpolated to WRF's 3-hourly
    steps), from the run start through 00Z 10 Oct.
  * **Landfall at each member's own crossing (supplement).** Interpolated coastline crossings; the added part is the
    difference at the crossing minus the difference at 00 UTC 10 Oct, and the rates are mean weakening over mean hours.
  * **Undamped CSI: TCs.** nu x dPI/dSST x dSST_local / dGMT, i.e. without the tropical-mean damping term; the main
    text quotes its Monte Carlo mean over the method's own samples.
  * **CSI: TCs damping, main text.** 1 - (Monte Carlo mean damped change) / (Monte Carlo mean undamped change). The
    damped mean is the method table's value. alpha is sampled from a Normal truncated to [-1, 0], so these means sit
    slightly above the values at the fitted alpha.
  * **CSI: TCs damping, supplement.** -alpha x dSST_tropics / dSST_local at the fitted alpha, the share of the local SST
    change that the tropical-mean warming offsets; its 1-sigma carries the 1-sigma of alpha only.
  * **CSI: TCs decay.** LMI change x the observed landfall/LMI wind ratio, minus the reported landfall change.
  * **Four-catalog analog.** Equal-weight mixture of IBTrACS, CHAZ, MIT-Open and SEAS5-20C (within + between variance).
  * **Regional means.** Ocean cells in 18-30.5 N, 98-81 W (``GULF_BOX``), scaled to +1.3 C for WRF.

Output: ``data/outputs/synthesis/in_text_numbers.csv``

Usage:
  python scripts/in_text_numbers.py [--strict]     # --strict exits 1 if any number differs from the paper's
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as sps
import xarray as xr

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.constants import ASSUMED_GMT_WARMING_C, KTS_TO_MS, LANDFALL_TIME_UTC, LMI_TIME_UTC, Z95  # noqa: E402
from scripts.hazus_nsi_loss_rebuild import power_law_exponent  # noqa: E402
from scripts.method_metadata import (CLIMAMETER_CATALOG_VARIANTS, CSI_TCS_METHOD, IRIS_METHOD, PRIMARY_METHODS,  # noqa: E402
                                     SLP_BASED_METHOD, TRACK_BASED_METHOD, WRF_METHOD)
from scripts.wrf_inputs import WRF_DEFAULT  # noqa: E402
from scripts.wrf_track_offset_diagnostics import read  # noqa: E402

OUT_CSV = REPO_ROOT / "data/outputs/synthesis/in_text_numbers.csv"
AUTH_CSV = REPO_ROOT / "data/outputs/synthesis/authoritative_records.csv"
SYNTHESIS_CSV = REPO_ROOT / "data/outputs/synthesis/meta_analysis/small_sample_summary.csv"
SYNTHESIS_INPUTS = REPO_ROOT / "data/outputs/synthesis/meta_analysis/inputs_{when}.csv"   # per-method y_m, s_m, w*_m
CSI_EXPORT = REPO_ROOT / "data/outputs/csi_tcs/milton_intercomparison_export.csv"
CSI_SAMPLES = REPO_ROOT / "data/intermediate/csi_tcs/synoptic/dai_samples.csv"
CSI_MAPS = REPO_ROOT / "data/inputs/csi_tcs/csi_tcs_forcing_maps_lmi.nc"
IBTRACS_3H = REPO_ROOT / "data/inputs/observations/ibtracs_milton_intra6hourly.csv"
WRF_DSST = REPO_ROOT / "data/inputs/wrf/wrf_delta_sst_historical_minus_histnat.nc"
WRF_T500 = REPO_ROOT / "data/inputs/wrf"
IRIS_PI = REPO_ROOT / "data/inputs/iris"
TRACK_SST = REPO_ROOT / "data/outputs/wrf/track_offset_sst_summary.json"
IRIS_CURVE = REPO_ROOT / "data/inputs/iris_dm/iris_dm_damage_curve.csv"
WRF_CROSSING = REPO_ROOT / "data/outputs/wrf/wrf_interpolated_landfall_nudged.json"   # scripts/wrf_interpolated_landfall_variant.py
WRF_GEOMETRY = REPO_ROOT / "data/outputs/wrf/wrf_landfall_geometry_summary.json"      # scripts/wrf_landfall_geometry.py
HAZUS_FIT = REPO_ROOT / "data/intermediate/hazus_nsi/hazus_nsi_loss_model_fit.json"
LITERATURE = REPO_ROOT / "data/outputs/synthesis/literature_benchmarks.csv"          # scripts/literature_benchmarks.py

K_EFFECTIVE = 3
GULF_BOX = {"lat": (18.0, 30.5), "lon": (-98.0, -81.0)}
SLOW_AFTER = dt.datetime(2024, 10, 10, 3)


class Table:
    """Collects rows and compares each value with the paper's at the paper's printed precision."""

    def __init__(self):
        self.rows: list[dict] = []

    def add(self, section: str, name: str, value: float, unit: str, paper: str | None = None, note: str = "") -> None:
        agrees = ""
        if paper is not None:
            decimals = len(paper.split(".")[1]) if "." in paper else 0
            agrees = "yes" if abs(value - float(paper)) <= 0.5 * 10 ** -decimals + 1e-9 else "NO"
        self.rows.append({"section": section, "quantity": name, "value": round(float(value), 4), "unit": unit,
                          "paper": paper or "", "agrees": agrees, "note": note})


def per_c(auth: pd.DataFrame, methods: list[str], when: str) -> tuple[np.ndarray, np.ndarray]:
    a = auth.loc[methods]
    return (a[f"{when}_mean_ms"] / a.gmt_change_c).to_numpy(), (a[f"{when}_sigma_ms"] / a.gmt_change_c).to_numpy()


def gulf_mean(values: np.ndarray, lat: np.ndarray, lon: np.ndarray) -> float:
    """Cosine-latitude mean over the ocean cells (finite, nonzero) of GULF_BOX."""
    lon = np.where(lon > 180, lon - 360, lon)
    use = ((lat >= GULF_BOX["lat"][0]) & (lat <= GULF_BOX["lat"][1]) & (lon >= GULF_BOX["lon"][0])
           & (lon <= GULF_BOX["lon"][1]) & np.isfinite(values) & (np.abs(values) > 1e-6))
    return float(np.average(values[use], weights=np.cos(np.radians(lat[use]))))


def synthesis_rows(t: Table, auth: pd.DataFrame) -> None:
    s = pd.read_csv(SYNTHESIS_CSV).query("estimator == 'Equal_weight_t'").set_index("timestamp")
    k = len(PRIMARY_METHODS)
    rho = (k / K_EFFECTIVE - 1) / (k - 1)
    t.add("Synthesis", "implied error correlation rho (k_eff = 3)", rho, "", "0.17")
    for when, paper_p, paper_drop in (("LMI", None, "0.07"), ("Landfall", "0.93", "0.04")):
        r = s.loc[when]
        p = sps.t.cdf(r.mu_synthesis_hat / (r.se * np.sqrt((1 + (k - 1) * rho) / (1 - rho))), k - 1)
        t.add("Synthesis", f"P(>0) at {when} with rho", p, "", paper_p)
        t.add("Synthesis", f"drop in P(>0) at {when} from independence", r.p_positive - p, "", paper_drop)
    for when, who, paper in (("lmi", ["WRF", "Track-based analog"], "75"), ("landfall", ["WRF"], "68")):
        y = pd.Series(per_c(auth, PRIMARY_METHODS, when)[0], PRIMARY_METHODS)
        d2 = (y - y.mean()) ** 2
        t.add("Synthesis", f"share of spread at {when}: {' + '.join(who)}", 100 * d2[who].sum() / d2.sum(), "%",
              None if when == "lmi" else paper, "the paper says >75%" if when == "lmi" else "")


def modified_kh_rows(t: Table, auth: pd.DataFrame) -> None:
    """Heterogeneity and weights the supplement's modified-KH section quotes beyond Table S3."""
    s = pd.read_csv(SYNTHESIS_CSV).query("estimator == 'DL_HKSJ_mod'").set_index("timestamp")
    paper = {"LMI": {"p": "0.001", "ratio": "4.7", WRF_METHOD: "20", CSI_TCS_METHOD: "19", IRIS_METHOD: "25",
                     TRACK_BASED_METHOD: "11", SLP_BASED_METHOD: "26"},
             "Landfall": {"p": "0.09", "ratio": "2.0", WRF_METHOD: "6", CSI_TCS_METHOD: "21", IRIS_METHOD: "29",
                          TRACK_BASED_METHOD: "13", SLP_BASED_METHOD: "31"}}
    for when, quoted in paper.items():
        k = int(s.loc[when, "k"])
        Q = s.loc[when, "Q"]
        t.add("Synthesis (modified KH)", f"Cochran's Q p-value at {when}", sps.chi2.sf(Q, k - 1), "", quoted["p"])
        t.add("Synthesis (modified KH)", f"Q/(k-1) at {when}", Q / (k - 1), "", quoted["ratio"])
        w = pd.read_csv(str(SYNTHESIS_INPUTS).format(when=when)).set_index("method").w_star_mod_kh
        if set(w.index) != set(PRIMARY_METHODS):
            raise ValueError(f"modified-KH weights at {when} are for {sorted(w.index)}, not the five methods")
        for method in PRIMARY_METHODS:
            t.add("Synthesis (modified KH)", f"w*_m of {method} at {when}", 100 * w[method], "%", quoted[method])
        if when == "Landfall":
            t.add("Synthesis (modified KH)", "w*_m of SLP-based analog + IRIS at Landfall",
                  100 * (w["SLP-based analog"] + w["IRIS"]), "%", "60")


def wrf_rows(t: Table, auth: pd.DataFrame) -> None:
    times, hind = read(WRF_DEFAULT.hindcast_csv)
    _, nat = read(WRF_DEFAULT.histnat_csv)
    H, N = (np.array([x[m]["wind"] for m in sorted(x)]) * KTS_TO_MS for x in (hind, nat))   # member x time

    obs = pd.read_csv(IBTRACS_3H).dropna(subset=["usa_wind_kt"])
    ot = pd.to_datetime(obs.time_utc).dt.tz_localize(None)
    seconds = lambda ts: np.array([(pd.Timestamp(x) - pd.Timestamp(times[0])).total_seconds() for x in ts])  # noqa: E731
    err = H.mean(axis=0) - np.interp(seconds(times), seconds(ot), obs.usa_wind_kt * KTS_TO_MS)
    upto = np.array([x <= LANDFALL_TIME_UTC for x in times])
    t.add("WRF", "RMS difference from IBTrACS, start to 00Z 10 Oct", np.sqrt((err[upto] ** 2).mean()), "m/s", "2.8",
          f"over the full run {np.sqrt((err ** 2).mean()):.2f}")
    t.add("WRF", "mean bias from IBTrACS, start to 00Z 10 Oct", err[upto].mean(), "m/s")
    diff = H.mean(axis=0) - N.mean(axis=0)
    t.add("WRF", f"timesteps with hist-nat mean weaker (of {len(times)})", (diff > 0).sum(), "steps", "31",
          "stronger at " + ", ".join(x.strftime("%HZ %d %b") for x, d in zip(times, diff) if d <= 0))

    with WRF_DEFAULT.crossing_table.open(newline="") as f:
        cross = {(r["ensemble"].strip(), int(r["member"].strip().lstrip("E"))):
                 dt.datetime.strptime(r["landfall_date_time_utc"].strip(), "%Y-%m-%d %H:%M") for r in csv.DictReader(f)}
    nat_cross = {m: c for (e, m), c in cross.items() if e == "Hist-nat"}
    t.add("WRF", "hist-nat members crossing after 00Z 10 Oct", sum(c > LANDFALL_TIME_UTC for c in nat_cross.values()), "of 10")
    t.add("WRF", "hist-nat members crossing after 03Z 10 Oct", sum(c > SLOW_AFTER for c in nat_cross.values()), "of 10", "6")

    sst = json.loads(TRACK_SST.read_text())["sst_decomposition"]
    key = next(k for k in sst if "00" in k and "10" in k)
    t.add("WRF", "imposed SST change under the storm at landfall", sst[key]["imposed_K"], "K", "0.68")
    t.add("WRF", "part offset by the track displacement", -sst[key]["track_induced_K"], "K", "0.44")


def wrf_crossing_rows(t: Table, auth: pd.DataFrame) -> None:
    """The supplement's landfall-timing sensitivity: each member at its own interpolated crossing."""
    x, g = json.loads(WRF_CROSSING.read_text()), json.loads(WRF_GEOMETRY.read_text())["timing_share_of_crossing_delta"]
    at_crossing, at_00z = x["headline_all_members"], x["fixed_00z_all_members"]
    y, se = x["headline_per_c"]["delta"], x["headline_per_c"]["se"]
    added = at_crossing["delta_ms"] - at_00z["delta_ms"]
    s = "WRF landfall timing"
    t.add(s, "change at each member's own crossing", at_crossing["delta_ms"], "m/s", "10.1")
    t.add(s, "  its SE", at_crossing["delta_se_ms"], "m/s", "2.60")
    t.add(s, "change at each member's own crossing, per C", y, "m/s/C", "12.6")
    t.add(s, "  95% interval, lower", y - Z95 * se, "m/s/C", "6.3")
    t.add(s, "  95% interval, upper", y + Z95 * se, "m/s/C", "19.0")
    t.add(s, "change already present at 00 UTC 10 Oct", at_00z["delta_ms"], "m/s", "4.5")
    t.add(s, "extra hours hist-nat takes to cross", g["histnat"]["mean_hours_00z_to_crossing"] - g["hindcast"]["mean_hours_00z_to_crossing"], "h", "2.2")
    t.add(s, "weakening rate to the crossing, historical", -g["hindcast"]["change_ms_per_h"], "m/s per h", "2.8")
    t.add(s, "weakening rate to the crossing, hist-nat", -g["histnat"]["change_ms_per_h"], "m/s per h", "2.6")
    t.add(s, "change added between 00 UTC and the crossing", added, "m/s", "5.6")
    t.add(s, "  its share of the change at the crossing", 100 * added / at_crossing["delta_ms"], "%", "55")
    t.add(s, "change at the crossing with member labels shuffled", x["label_free_delta_ms"], "m/s", None, "shows the value does not rest on single members")


def csi_rows(t: Table, auth: pd.DataFrame) -> None:
    e = pd.read_csv(CSI_EXPORT)
    e = e[e.event == "lmi"].iloc[0]
    gmt = auth.gmt_change_c[CSI_TCS_METHOD]
    # Main text: Monte Carlo means over the method's own LMI samples (the damped one is the method table's value)
    s = pd.read_csv(CSI_SAMPLES)
    s = s[(s.event == "lmi") & (s.scenario == e.scenario)]
    if len(s) != e.n_samples:
        raise ValueError(f"expected {e.n_samples:.0f} CSI: TCs LMI samples, found {len(s)}")
    undamped = (s.nu * s.sens_ms_per_C * s.dSST_mod_C).mean() / gmt
    damped = s.dAI_ms.mean() / gmt
    (table_lmi,), _ = per_c(auth, [CSI_TCS_METHOD], "lmi")
    if not np.isclose(damped, table_lmi):
        raise ValueError(f"CSI: TCs sample mean {damped:.4f} differs from the method table's {table_lmi:.4f} m/s/C")
    t.add("CSI: TCs", "LMI change without atmospheric damping, Monte Carlo mean", undamped, "m/s/C", "8.51")
    t.add("CSI: TCs", "reduction of the SST forcing by damping, Monte Carlo means", 100 * (1 - damped / undamped), "%", "59",
          "1 - damped / undamped mean change")
    t.add("CSI: TCs", "LMI change with damping, Monte Carlo mean", damped, "m/s/C", "3.46", "the method table's value")
    # Supplement: nonlocal damping at the fitted alpha, dSST_NL = dSST_local + alpha x dSST_tropics, alpha in [-1, 0]
    t.add("CSI: TCs", "nonlocal damping parameter alpha at the LMI", e.alpha_mean, "", "-0.83")
    t.add("CSI: TCs", "1-sigma of alpha", e.alpha_sigma, "", "0.12", "bootstrap over the regression years")
    damping = -e.alpha_mean * e.dSST_tropics_mean_C / e.dSST_mod_mean_C
    t.add("CSI: TCs", "reduction of the SST forcing by damping, at the fitted alpha", 100 * damping, "%", "61")
    t.add("CSI: TCs", "1-sigma of that reduction", 100 * e.alpha_sigma * e.dSST_tropics_mean_C / e.dSST_mod_mean_C, "%", "9",
          "from the 1-sigma of alpha, with both SST changes held fixed")
    t.add("CSI: TCs", "local attributable SST change at the LMI", e.dSST_mod_mean_C, "C", "1.34")
    t.add("CSI: TCs", "damped attributable SST change at the LMI", e.dSST_mod_mean_C + e.alpha_mean * e.dSST_tropics_mean_C, "C", "0.52")
    obs = pd.read_csv(IBTRACS_3H, parse_dates=["time_utc"])
    wind = pd.Series(obs.usa_wind_kt.to_numpy(), obs.time_utc.dt.tz_localize(None))
    (lmi,), _ = per_c(auth, [CSI_TCS_METHOD], "lmi")
    (lf,), _ = per_c(auth, [CSI_TCS_METHOD], "landfall")
    t.add("CSI: TCs", "landfall change lost to decay stronger than observed", lmi * wind[LANDFALL_TIME_UTC] / wind[LMI_TIME_UTC] - lf,
          "m/s/C", "0.57")


def analog_rows(t: Table, auth: pd.DataFrame) -> None:
    for when, pm, ps in (("lmi", "2.09", "8.11"), ("landfall", None, None)):
        y, s = per_c(auth, CLIMAMETER_CATALOG_VARIANTS, when)
        t.add("Track-based analog", f"four-catalog mean at {when}", y.mean(), "m/s/C", pm)
        t.add("Track-based analog", f"four-catalog sigma at {when}", np.sqrt((s ** 2).mean() + y.var()), "m/s/C", ps)


def forcing_rows(t: Table, auth: pd.DataFrame) -> None:
    scale = ASSUMED_GMT_WARMING_C / auth.gmt_change_c["WRF"]
    w, c = xr.open_dataset(WRF_DSST), xr.open_dataset(CSI_MAPS)
    la, lo = np.meshgrid(c.lat, c.lon, indexing="ij")
    t.add("Regional forcing", "Gulf-mean SST change, WRF at +1.3 C", gulf_mean(w.DELTA_SST.values.squeeze() * scale, w.XLAT.values.squeeze(), w.XLONG.values.squeeze()), "C", "1.1")
    t.add("Regional forcing", "Gulf-mean SST change, CSI: TCs", gulf_mean(c.dsst_local.values, la, lo), "C", "1.4")
    t.add("Regional forcing", "Gulf-mean PI change, CSI: TCs", gulf_mean(c.dpi.values, la, lo), "m/s", "5.6")
    pi = [xr.open_dataset(IRIS_PI / f"iris_pi_{n}.nc") for n in ("factual", "counterfactual")]
    f, cf = (d[list(d.data_vars)[0]].sel(month=10) for d in pi)
    valid = (f > 0) & (f <= 120) & (cf > 0) & (cf <= 120)
    d = (f - cf).where(valid).transpose("latitude", "longitude")
    la, lo = np.meshgrid(d.latitude, d.longitude, indexing="ij")
    t.add("Regional forcing", "Gulf-mean PI change, IRIS October", gulf_mean(d.values, la, lo), "m/s", "6.0", "area-weighted; the plain grid average is 6.1")

    edge = {}
    for ens in ("hindcast", "histnat"):
        with xr.open_dataset(WRF_T500 / f"wrf_free_running_t500_{'historical' if ens == 'hindcast' else ens}_e01.nc") as ds:
            v = next(ds[n] for n in ds.data_vars if ds[n].ndim >= 3).values[0].squeeze()
            edge[ens] = np.concatenate([v[0], v[-1], v[:, 0], v[:, -1]])
    t.add("Regional forcing", "500 hPa temperature change at +1.3 C (prescribed lateral boundary)",
          np.nanmean(edge["hindcast"] - edge["histnat"]) * scale, "K", "2.2", "initial time, identical across members")


def damage_rows(t: Table) -> None:
    m = pd.read_csv(IRIS_CURVE)
    m = m[m.dVmaxPercent.between(-10, 0)]
    t.add("Damage", "IRIS-DM power-law exponent (0 to -10% wind)", power_law_exponent(-m.dVmaxPercent.to_numpy(), m.Damage.to_numpy()), "", "8.8")
    t.add("Damage", "Hazus-NSI power-law exponent (0 to -10% wind)", json.loads(HAZUS_FIT.read_text())["exponent_p"], "", "7.5")


def literature_rows(t: Table) -> None:
    """The Discussion's comparison with Knutson et al. (2020), in % per C."""
    lit = pd.read_csv(LITERATURE).set_index("row_id")
    for row, label, paper in (("knutson2020_intensity", "Knutson et al. (2020) LMI change", ("2.5", "0.5", "5")),
                              ("synthesis_lmi", "equal-weight synthesis at LMI", ("2.7", "-2.1", "7.6"))):
        r = lit.loc[row]
        t.add("Literature", f"{label}, % per C", r.pct_per_c, "%/C", paper[0])
        t.add("Literature", "  lower" + (" (min of studies)" if row.startswith("knutson") else " 95%"), r.pct_per_c_lo, "%/C", paper[1])
        t.add("Literature", "  upper" + (" (max of studies)" if row.startswith("knutson") else " 95%"), r.pct_per_c_hi, "%/C", paper[2])


def build() -> pd.DataFrame:
    auth = pd.read_csv(AUTH_CSV).set_index("method")
    t = Table()
    for rows in (synthesis_rows, modified_kh_rows, wrf_rows, wrf_crossing_rows, csi_rows, analog_rows, forcing_rows):
        rows(t, auth)
    damage_rows(t)
    literature_rows(t)
    return pd.DataFrame(t.rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--strict", action="store_true", help="exit 1 if any number differs from the paper's")
    args = ap.parse_args()
    df = build()
    df.to_csv(OUT_CSV, index=False)
    print(df.to_string(index=False))
    if args.strict and (df.agrees == "NO").any():
        raise SystemExit(1)


if __name__ == "__main__":
    main()
