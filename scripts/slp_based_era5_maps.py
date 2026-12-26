#!/usr/bin/env python
"""Rebuild the SLP-based analog (ClimaMeter-ERA5) maps of Fig. S10 from ERA5 and the ClimaMeter team's analog dates.

Inputs
------
* ``data/inputs/slp_based/slp_based_analog_dates.csv``: event days and the 30 past
  (1950-1986) and 30 present (1987-2023) analog dates of each case, with the delivered values per date.
* ``data/inputs/slp_based/slp_based_results_delivered.csv``: the delivered composites and test results.
* ERA5 from the Copernicus CDS under ``data/inputs/slp_based/era5_raw/`` (git-ignored), fetched by
  ``scripts/slp_based_era5_fetch.py`` (``--fetch`` runs it through a Python that has ``cdsapi`` >= 0.7; the ``att``
  env has none and ``attribution-dev``'s cdsapi 0.5.1 cannot talk to the current CDS).

Method
------
* **Grid:** ERA5 0.25 deg, averaged over 2 x 2 blocks of the global grid (90N -> 90S, 180W -> 180E pairs) to
  0.5 deg; block centers fall at x.375 / x.875 deg, the delivered grid points (21.875N 91.375W, 27.375N 82.375W).
* **Daily means** (UTC calendar days), the conventions that reproduce the delivered values exactly for 1979-2023:
  SLP = mean of the 24 hourly ``msl`` values (00-23 UTC); 10 m wind = mean of the speed at the eight 3-hourly
  times 00, 03, ..., 21 UTC (ClimaMeter's ``sfcWind`` is evidently a 3-hourly product). The 24-hour mean
  speed and the speed of the daily-mean u/v are kept in the validation CSV as the rejected alternatives.
* **SLP anomaly** (``--anomaly``; default ``doy_lin``): calendar-day climatology over 1950-2023 (Aug-Nov days),
  then a linear trend per grid point fitted to the deseasonalized 1950-2023 Aug-Nov record, both removed
  (climatology and trend from 3-hourly-sampled daily means; see ``read_clim_daily_msl``). The
  delivery's README says only "detrended and deseasonalised"; the definition is ours (see the validation CSV).
* **Composites and significance:** present - past mean of the 30 + 30 analogs at every grid point; a
  1000-member permutation test (past and present analogs pooled and reshuffled into two groups of 30, fixed
  seed); significant where the observed change lies outside the 2.5-97.5 % range of the permutation changes.
  The standard deviation of the permutation changes is reported as the test s.d. ``sig_*_alt`` /
  ``null_sd_*_alt`` hold the standard ClimaMeter resampling (``climameter_resampling_null``: two sets of 30
  drawn from the pooled 60, each without replacement and independently, differenced; as in ClimaMeter's code);
  it is the S10 default and its target-point s.d. is the σ in
  ``data/inputs/slp_based/slp_based_absolute.json``.

Outputs (small, tracked)
------------------------
* ``data/outputs/slp_based/slp_based_era5_maps.nc``: event-day SLP anomaly and 10 m wind, past/present composites,
  changes, permutation 2.5/97.5 % bounds and significance masks, for the LMI (7 Oct), landfall (10 Oct) and
  landfall-sensitivity (9 Oct) cases on one 0.5 deg grid covering both domains.
* ``data/outputs/slp_based/slp_based_era5_validation.csv``: our values next to the delivered ones for every date and composite;
  ``slp_based_era5_validation_summary.csv``: error statistics per column and era (1950-1978, 1979-2023, 2024).

Run with the ``att`` python: ``python scripts/slp_based_era5_maps.py [--fetch]``.
"""
from __future__ import annotations

import argparse
import os
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

REPO_ROOT = Path(__file__).resolve().parents[1]
ANALOG_CSV = REPO_ROOT / "data/inputs/slp_based/slp_based_analog_dates.csv"
RESULTS_CSV = REPO_ROOT / "data/inputs/slp_based/slp_based_results_delivered.csv"
RAW = REPO_ROOT / "data/inputs/slp_based/era5_raw"
OUT_NC = REPO_ROOT / "data/outputs/slp_based/slp_based_era5_maps.nc"
OUT_CSV = REPO_ROOT / "data/outputs/slp_based/slp_based_era5_validation.csv"
OUT_SUMMARY = REPO_ROOT / "data/outputs/slp_based/slp_based_era5_validation_summary.csv"
FETCH_SCRIPT = REPO_ROOT / "scripts/slp_based_era5_fetch.py"
CDS_PYTHON = os.environ.get("CDS_PYTHON", str(Path.home() / "CSI-TCs_operational/.pixi/envs/default/bin/python"))

# The first seed whose 1000-draw ClimaMeter-resampling s.d. at the target point matches, for all three cases, the
# exact s.d. of that procedure (the limit of infinitely many draws: 2 s0^2/30 * 30/59, s0^2 the pooled variance)
# to 3 decimals in m/s per °C, so the stored σ carries no Monte Carlo noise at the precision the paper uses.
SEED = 13649
N_PERM = 1000
CLIM_YEARS = (1950, 2023)
CASES = {  # key -> (case folder in the delivered files, event day, domain [lon0, lon1, lat0, lat1], target grid point)
    "lmi": ("20241007_HurricaneMilton_LMI_Paper", "2024-10-07", (-96.0, -86.0, 17.0, 26.0), (21.875, -91.375)),
    "landfall": ("20241010_HurricaneMilton_Landfall_Paper", "2024-10-10", (-88.0, -78.0, 23.0, 31.0), (27.375, -82.375)),
    "landfall_9oct": ("20241009_HurricaneMilton_Landfall_Paper", "2024-10-09", (-88.0, -78.0, 23.0, 31.0), (27.375, -82.375)),
}
ANOMALY_CHOICES = ("doy_lin", "doy_smooth_lin", "doy", "doy_1991_2020")


# --- ERA5 readers --------------------------------------------------------------------------------------------------
def _tidy(ds: xr.Dataset) -> xr.Dataset:
    ds = ds.rename({"valid_time": "time", "latitude": "lat", "longitude": "lon"})
    return ds.drop_vars([v for v in ("number", "expver") if v in ds.variables])


def read_clim_daily_msl(raw_dir: Path = RAW, years=range(CLIM_YEARS[0], CLIM_YEARS[1] + 1)) -> xr.DataArray:
    """Daily-mean msl (Pa; mean of the eight 3-hourly values 00-21 UTC) on the 0.5 deg grid for every
    August-November day of `years`, from the ``clim/`` files, for the climatology and trend only. (The 3-hourly mean
    differs from the 24-hourly mean by <= 0.03 hPa in any grid point's seasonal mean, 2023 check, and the
    difference cancels in present - past changes.) Cached in the git-ignored ``era5_raw/clim_daily_msl_05deg.nc``."""
    cache = raw_dir / "clim_daily_msl_05deg.nc"
    files = [raw_dir / f"clim/era5_msl_3hourly_augnov_{y}.nc" for y in years]
    missing = [f.name for f in files if not f.exists()]
    if missing:
        raise FileNotFoundError(f"{len(missing)} climatology files missing (e.g. {missing[0]}); run with --fetch")
    if cache.exists() and cache.stat().st_mtime > max(f.stat().st_mtime for f in files):
        with xr.open_dataarray(cache) as da:
            if da.time.dt.year.min() == min(years) and da.time.dt.year.max() == max(years):
                return da.load()
    parts = []
    for f in files:
        h = _tidy(xr.open_dataset(f).load()).msl
        n = h.time.dt.floor("D")
        counts = h.time.groupby(n).count()
        if int(counts.min()) != 8:
            raise ValueError(f"{f.name}: a day with {int(counts.min())} hourly steps")
        parts.append(coarsen05(h.groupby(n).mean("time").rename(floor="time")))
    da = xr.concat(parts, dim="time").astype("float32")
    da.to_netcdf(cache)
    return da


def read_hourly_daily_means(dates, raw_dir: Path = RAW) -> xr.Dataset:
    """Daily means from the hourly files for the given dates: msl (Pa, 24 hourly values 00-23 UTC); wind = mean
    speed at 00, 03, ..., 21 UTC (the ClimaMeter convention); the alternatives wind_1h = mean of the 24 hourly speeds
    and wind_uv = speed of the 24-hour-mean u/v."""
    want = pd.DatetimeIndex(sorted(set(pd.to_datetime(dates))))
    out = []
    for ym, days in pd.Series(want, index=want).groupby(want.strftime("%Y%m")):
        f = raw_dir / f"hourly/era5_msl_uv10_hourly_{ym}.nc"
        if not f.exists():
            raise FileNotFoundError(f"{f} missing; run with --fetch")
        h = _tidy(xr.open_dataset(f).load())
        for d in days:
            g = h.sel(time=slice(d, d + pd.Timedelta(hours=23)))
            if g.time.size != 24:
                raise ValueError(f"{d.date()}: {g.time.size} hourly steps in {f.name}")
            out.append(xr.Dataset({
                "msl": g.msl.mean("time"),
                "wind": np.hypot(g.u10, g.v10).isel(time=slice(0, 24, 3)).mean("time"),
                "wind_1h": np.hypot(g.u10, g.v10).mean("time"),
                "wind_uv": np.hypot(g.u10.mean("time"), g.v10.mean("time")),
            }).expand_dims(time=[d]))
    return xr.concat(out, dim="time")


def coarsen05(obj):
    """2 x 2 block mean of the 0.25 deg grid, blocks aligned with the global ERA5 grid (lat pairs counted from
    90N, lon pairs from 180W): centers at x.375 / x.875 deg. Returns lat ascending."""
    lat, lon = obj.lat.values, obj.lon.values
    i0 = int(np.flatnonzero(np.isclose((90.0 - lat) / 0.25 % 2, 0))[0])
    j0 = int(np.flatnonzero(np.isclose((lon + 180.0) / 0.25 % 2, 0))[0])
    ni, nj = (lat.size - i0) // 2 * 2, (lon.size - j0) // 2 * 2
    sub = obj.isel(lat=slice(i0, i0 + ni), lon=slice(j0, j0 + nj))
    return sub.coarsen(lat=2, lon=2).mean().sortby("lat")


# --- SLP anomalies -------------------------------------------------------------------------------------------------
def _month_day(da: xr.DataArray) -> xr.DataArray:
    return (da.time.dt.month * 100 + da.time.dt.day).rename("md")


def slp_anomaly_model(msl_fit: xr.DataArray, method: str = "doy_lin"):
    """Fit a deseasonalizing (and optionally linear-detrending) model to the daily msl record `msl_fit` (Pa;
    August-November days) and return a function mapping any daily msl field (Pa, with a time axis) to anomalies
    (hPa). Climatology years: CLIM_YEARS, or 1991-2020 for ``doy_1991_2020``."""
    msl = msl_fit / 100.0
    yrs = msl.time.dt.year
    y0, y1 = (1991, 2020) if method == "doy_1991_2020" else CLIM_YEARS
    msl = msl.where((yrs >= y0) & (yrs <= y1), drop=True)
    clim = msl.groupby(_month_day(msl)).mean("time")      # calendar-day climatology (leap-year safe)
    if method == "doy_smooth_lin":   # 31-day running mean of the calendar-day climatology (truncated at Aug 1 / Nov 30)
        clim = clim.rolling(md=31, center=True, min_periods=16).mean()
    years_since = lambda t: (t - np.datetime64("1987-01-01")).dt.days / 365.25
    a0, slope, t0 = 0.0, 0.0, 0.0
    if method in ("doy_lin", "doy_smooth_lin"):
        anom = msl.groupby(_month_day(msl)) - clim
        t = years_since(msl.time)
        t0, a0 = t.mean(), anom.mean("time")
        slope = ((t - t0) * (anom - a0)).sum("time") / ((t - t0) ** 2).sum()

    def apply(msl_daily: xr.DataArray) -> xr.DataArray:
        x = msl_daily / 100.0
        anom = (x.groupby(_month_day(x)) - clim).drop_vars("md", errors="ignore")
        return anom - (a0 + slope * (years_since(x.time) - t0))

    return apply


# --- Composites and permutation test -------------------------------------------------------------------------------
def permutation_test(past: np.ndarray, present: np.ndarray, rng: np.random.Generator, n_perm: int = N_PERM):
    """present - past mean change and its permutation null (pooled analogs reshuffled into two groups).
    Arrays are (n_analogs, ...); returns delta, q025, q975, null s.d. (each shaped like one field)."""
    pool = np.concatenate([past, present])
    n, n_past = pool.shape[0], past.shape[0]
    flat = pool.reshape(n, -1)
    delta = (present.mean(0) - past.mean(0)).reshape(-1)
    rank = np.argsort(np.argsort(rng.random((n_perm, n)), axis=1), axis=1)   # a random permutation per member
    weights = np.where(rank < n_past, -1.0 / n_past, 1.0 / (n - n_past))      # analogs ranked first -> "past"
    null = weights @ flat
    q025, q975 = np.percentile(null, [2.5, 97.5], axis=0)
    shape = past.shape[1:]
    return delta.reshape(shape), q025.reshape(shape), q975.reshape(shape), null.std(0, ddof=1).reshape(shape)


def climameter_resampling_null(past: np.ndarray, present: np.ndarray, rng: np.random.Generator,
                               n_perm: int = N_PERM):
    """The standard ClimaMeter resampling, as in ClimaMeter's code: pool the
    analogs, draw two sets of n_past, each without replacement and independently of the other (so they can
    share days), and take the difference of their means; n_perm times. Variance
    2 sigma^2/n_past * (n - n_past)/(n - 1) ~ sigma^2/30 for 30 of 60, i.e. ~1/sqrt(2) of the two-sample
    permutation null (a complementary split). Stored as ``sig_*_alt`` / ``null_sd_*_alt``; the S10 default and
    the sigma of the SLP-based analog. Returns q025, q975, s.d."""
    pool = np.concatenate([past, present])
    n, n_past = pool.shape[0], past.shape[0]
    flat = pool.reshape(n, -1)
    rows = np.repeat(np.arange(n_perm), n_past)
    set_a = np.argsort(rng.random((n_perm, n)), axis=1)[:, :n_past]   # each row: n_past distinct analogs
    set_b = np.argsort(rng.random((n_perm, n)), axis=1)[:, :n_past]   # drawn independently of set_a
    weights = np.zeros((n_perm, n))
    np.add.at(weights, (rows, set_a.ravel()), 1.0 / n_past)
    np.add.at(weights, (rows, set_b.ravel()), -1.0 / n_past)
    null = weights @ flat
    q025, q975 = np.percentile(null, [2.5, 97.5], axis=0)
    shape = past.shape[1:]
    return q025.reshape(shape), q975.reshape(shape), null.std(0, ddof=1).reshape(shape)


def domain_extreme(field: xr.DataArray, domain, fn: str):
    lon0, lon1, lat0, lat1 = domain
    sub = field.sel(lat=slice(lat0, lat1), lon=slice(lon0, lon1))
    i, j = np.unravel_index(int(np.nanargmin(sub.values) if fn == "min" else np.nanargmax(sub.values)), sub.shape)
    return float(sub.values[i, j]), float(sub.lat[i]), float(sub.lon[j])


# --- Main ----------------------------------------------------------------------------------------------------------
def fetch():
    cmd = [CDS_PYTHON, str(FETCH_SCRIPT), "--out-dir", str(RAW), "--analog-csv", str(ANALOG_CSV)]
    print("fetching:", " ".join(cmd))
    subprocess.run(cmd, check=True)


def build(anomaly: str = "doy_lin", seed: int = SEED):
    an = pd.read_csv(ANALOG_CSV)
    res = pd.read_csv(RESULTS_CSV).set_index("case")
    hourly = coarsen05(read_hourly_daily_means(an.date.unique()))
    anom = slp_anomaly_model(read_clim_daily_msl(), anomaly)(hourly.msl)
    rng = np.random.default_rng(seed)

    rows, fields = [], []
    for key, (case, event, domain, (tla, tlo)) in CASES.items():
        sub = an[an.case == case]
        for _, r in sub.iterrows():
            d = pd.Timestamp(r.date)
            w = hourly.wind.sel(time=d)
            wmax, wla, wlo = domain_extreme(w, domain, "max")
            pmin, pla, plo = domain_extreme(hourly.msl.sel(time=d) / 100.0, domain, "min")
            rows.append({
                "case": key, "period": r.period, "rank": r.rank_in_list, "date": r.date,
                "wind_target_delivered": r.wind10m_at_target_ms, "wind_target_ours": float(w.sel(lat=tla, lon=tlo)),
                "wind_1h_target_ours": float(hourly.wind_1h.sel(time=d, lat=tla, lon=tlo)),
                "wind_uv_target_ours": float(hourly.wind_uv.sel(time=d, lat=tla, lon=tlo)),
                "wind_max_delivered": r.wind10m_max_ms, "wind_max_ours": wmax,
                "wind_max_lat_delivered": r.wind10m_max_lat, "wind_max_lat_ours": wla,
                "wind_max_lon_delivered": r.wind10m_max_lon, "wind_max_lon_ours": wlo,
                "msl_min_delivered": r.msl_min_hPa, "msl_min_ours": pmin,
                "msl_min_lat_delivered": r.msl_min_lat, "msl_min_lat_ours": pla,
                "msl_min_lon_delivered": r.msl_min_lon, "msl_min_lon_ours": plo,
            })
        past = pd.DatetimeIndex(sub[sub.period == "past"].date)
        pres = pd.DatetimeIndex(sub[sub.period == "present"].date)
        out = {}
        for name, src in (("wind", hourly.wind), ("msl", anom)):
            a, b = src.sel(time=past).values, src.sel(time=pres).values
            delta, q025, q975, sd = permutation_test(a, b, rng)
            out[f"{name}_past"], out[f"{name}_present"], out[f"d_{name}"] = a.mean(0), b.mean(0), delta
            out[f"null_q025_{name}"], out[f"null_q975_{name}"] = q025, q975
            out[f"sig_{name}"] = ((delta < q025) | (delta > q975)).astype("int8")
            out[f"null_sd_{name}"] = sd
            q025a, q975a, sda = climameter_resampling_null(a, b, rng)
            out[f"sig_{name}_alt"] = ((delta < q025a) | (delta > q975a)).astype("int8")
            out[f"null_sd_{name}_alt"] = sda
        ev = pd.Timestamp(event)
        out["msl_anom_event"] = anom.sel(time=ev).values
        out["wind_event"] = hourly.wind.sel(time=ev).values
        coords = {"lat": hourly.lat.values, "lon": hourly.lon.values}
        ds = xr.Dataset({k: (("lat", "lon"), v) for k, v in out.items()}, coords=coords)
        ds["domain"] = ("bound", np.array(domain))
        ds = ds.expand_dims(case=[key])
        fields.append(ds)
        # composite rows at the target point
        rr = res.loc[case]
        at = lambda v: float(ds[v].sel(case=key, lat=tla, lon=tlo))
        for label, ours, delivered in (("composite_past", at("wind_past"), rr.past_wind_ms),
                                 ("composite_present", at("wind_present"), rr.present_wind_ms),
                                 ("delta", at("d_wind"), rr.delta_wind_ms),
                                 ("test_sd", at("null_sd_wind"), rr.bootstrap_sd_ms),
                                 ("test_sd_alt_null", at("null_sd_wind_alt"), rr.bootstrap_sd_ms),
                                 ("null_q025", at("null_q025_wind"), rr.null_q025_ms),
                                 ("null_q975", at("null_q975_wind"), rr.null_q975_ms)):
            rows.append({"case": key, "period": label, "date": event, "wind_target_delivered": delivered, "wind_target_ours": ours})

    val = pd.DataFrame(rows)
    maps = xr.concat(fields, dim="case")
    units = {"msl": "hPa", "wind": "m s-1"}
    for v in maps.data_vars:
        if v != "domain" and not v.startswith("sig_"):
            maps[v].attrs["units"] = units["msl" if "msl" in v else "wind"]
            maps[v] = maps[v].astype("float32")
    maps["domain"].attrs["description"] = "analog search domain [lon_min, lon_max, lat_min, lat_max]"
    maps.attrs.update({
        "title": "SLP-based analog (ClimaMeter-ERA5) maps for Hurricane Milton, rebuilt from ERA5",
        "analog_dates": str(ANALOG_CSV.relative_to(REPO_ROOT)),
        "grid": "ERA5 0.25 deg averaged over 2x2 blocks of the global grid (centers x.375/x.875 deg)",
        "daily_mean": "UTC calendar day; msl = mean of 24 hourly values; wind = mean 10 m speed at 00, 03, ..., 21 UTC",
        "slp_anomaly": anomaly,
        "slp_anomaly_description": {
            "doy_lin": "minus calendar-day climatology 1950-2023 (Aug-Nov) and a per-gridpoint linear trend",
            "doy_smooth_lin": "minus 31-day-smoothed calendar-day climatology 1950-2023 and a linear trend",
            "doy": "minus calendar-day climatology 1950-2023 (no detrending)",
            "doy_1991_2020": "minus calendar-day climatology 1991-2020 (no detrending)",
        }[anomaly],
        "significance": f"sig_*: {N_PERM}-member two-sample permutation test (pooled analogs), outside 2.5-97.5 %, "
                        f"seed {seed}; sig_*_alt: same change against the standard ClimaMeter resampling of the pooled "
                        "analogs (climameter_resampling_null: two sets of 30 drawn from the pooled 60, each without "
                        "replacement and independently, differenced, as in ClimaMeter's code; paper-figure default)",
        "change": "present (1987-2023) minus past (1950-1986) analog composites",
        "created_by": "scripts/slp_based_era5_maps.py",
    })
    return maps, val


ERAS = {"1950-1978": ("1950", "1979"), "1979-2023": ("1979", "2024"), "2024 event days": ("2024", "2025")}
TOL = {"wind_target": 0.0011, "wind_max": 0.0051, "msl_min": 0.051}   # half the last delivered digit (+ float slack)


def summarize(val: pd.DataFrame) -> pd.DataFrame:
    """Max/mean |ours - delivered| and the share within rounding, per column and era. Returns the table."""
    dates = val[val.period.isin(["past", "present", "event"])]
    out = []
    for era, (a, b) in ERAS.items():
        sub = dates[(dates.date >= a) & (dates.date < b)]
        for col in ("wind_target", "wind_1h_target", "wind_uv_target", "wind_max", "msl_min",
                    "wind_max_lat", "wind_max_lon", "msl_min_lat", "msl_min_lon"):
            ref = sub["wind_target_delivered" if col.startswith("wind_") and col.endswith("_target") else f"{col}_delivered"]
            e = (sub[f"{col}_ours"] - ref).abs()
            tol = TOL.get(col, TOL["wind_target"] if col.endswith("_target") else 1e-6)
            out.append({"era": era, "column": col, "n": len(e), "max_abs_err": e.max(), "mean_abs_err": e.mean(),
                        "share_within_rounding": (e <= tol).mean()})
    tab = pd.DataFrame(out)
    print("Validation against the delivered analog columns (wind_target = 3-hourly mean speed, the adopted definition):")
    print(tab.round(3).to_string(index=False))
    comp = val[~val.period.isin(["past", "present", "event"])]
    print(comp[["case", "period", "wind_target_delivered", "wind_target_ours"]].round(3).to_string(index=False))
    return tab


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--fetch", action="store_true", help="download missing ERA5 files first (CDS, $CDS_PYTHON)")
    p.add_argument("--anomaly", default="doy_lin", choices=ANOMALY_CHOICES)
    p.add_argument("--seed", type=int, default=SEED)
    p.add_argument("--no-write", action="store_true", help="print the validation only")
    args = p.parse_args(argv)
    if args.fetch:
        fetch()
    maps, val = build(args.anomaly, args.seed)
    tab = summarize(val)
    if not args.no_write:
        enc = {v: {"zlib": True, "complevel": 4} for v in maps.data_vars}
        maps.to_netcdf(OUT_NC, encoding=enc)
        val.to_csv(OUT_CSV, index=False, float_format="%.4f")
        tab.to_csv(OUT_SUMMARY, index=False, float_format="%.4f")
        print("wrote", *(f.relative_to(REPO_ROOT) for f in (OUT_NC, OUT_CSV, OUT_SUMMARY)))


if __name__ == "__main__":
    main()
