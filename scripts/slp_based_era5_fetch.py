#!/usr/bin/env python
"""Fetch the ERA5 fields behind the SLP-based analog maps (Fig. S10) from the Copernicus CDS.

Runs under a Python that has ``cdsapi`` >= 0.7 (e.g. the CSI-TCs pixi env; not ``att``, which has none, and not
``attribution-dev``, whose cdsapi 0.5.1 cannot talk to the current CDS). It uses only the standard library plus
``cdsapi`` and imports nothing from the repo, so ``scripts/slp_based_era5_maps.py --fetch`` can call it through a
subprocess. Credentials come from ``~/.cdsapirc``.

Two request sets from ``reanalysis-era5-single-levels`` (hourly), over one box that covers both analog domains
(96W-78W, 17N-31N, 0.25 deg):

* ``analogs`` -> ``hourly/``: mean sea-level pressure and 10 m u/v on every analog date and event day in the
  ClimaMeter team's analog list and on the day after each (so daily-mean windows ending at 00 UTC of the next day could be
  tested), one request per year-month (days listed). Used for the daily-mean wind and SLP of every listed date.
* ``clim`` -> ``clim/``: mean sea-level pressure at 00, 03, ..., 21 UTC on every August-November day, 1950-2023,
  one request per year. Used for the SLP climatology and trend. (The CDS daily-statistics service can queue for
  hours and a 24-hourly year request takes ~4 min; 3-hourly sampling cuts that threefold and changes seasonal-mean
  daily msl by <= 0.03 hPa at any grid point, checked on 2023.)

Existing files are skipped, so the script can be re-run to resume.
"""
import argparse
import csv
import datetime
import os
import sys
import threading
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

AREA = [31, -96, 17, -78]  # N, W, S, E
CLIM_YEARS = list(range(1950, 2024))
CLIM_MONTHS = ["08", "09", "10", "11"]
DAYS = ["%02d" % d for d in range(1, 32)]
HOURS = ["%02d:00" % h for h in range(24)]
HOURS_3H = ["%02d:00" % h for h in range(0, 24, 3)]
_lock = threading.Lock()


def log(msg):
    with _lock:
        print(msg, flush=True)


def clim_request(year):
    return {
        "product_type": ["reanalysis"],
        "variable": ["mean_sea_level_pressure"],
        "year": [str(year)],
        "month": CLIM_MONTHS,
        "day": DAYS,
        "time": HOURS_3H,
        "data_format": "netcdf",
        "download_format": "unarchived",
        "area": AREA,
    }


def hourly_request(year, month, days):
    return {
        "product_type": ["reanalysis"],
        "variable": ["mean_sea_level_pressure", "10m_u_component_of_wind", "10m_v_component_of_wind"],
        "year": [year],
        "month": [month],
        "day": sorted(days),
        "time": HOURS,
        "data_format": "netcdf",
        "download_format": "unarchived",
        "area": AREA,
    }


def analog_year_months(analog_csv):
    """{(year, month): {day, ...}} for every listed date and the day after it."""
    groups = defaultdict(set)
    with open(analog_csv, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            day = datetime.date.fromisoformat(row["date"])
            for t in (day, day + datetime.timedelta(days=1)):
                groups[("%04d" % t.year, "%02d" % t.month)].add("%02d" % t.day)
    return groups


def retrieve(client, dataset, request, target):
    if os.path.exists(target) and os.path.getsize(target) > 0:
        return "skip " + os.path.basename(target)
    tmp = target + ".part"
    client.retrieve(dataset, request, tmp)
    os.replace(tmp, target)
    return "done " + os.path.basename(target)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--out-dir", required=True, help="Raw download directory (git-ignored)")
    p.add_argument("--analog-csv", required=True, help="The delivered analog dates, data/inputs/slp_based/slp_based_analog_dates.csv")
    p.add_argument("--sets", nargs="+", default=["analogs", "clim"], choices=["analogs", "clim"])
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--years", nargs="*", type=int, help="Restrict the clim set to these years")
    args = p.parse_args(argv)

    import cdsapi  # noqa: E402  (only in the CDS env)

    os.makedirs(os.path.join(args.out_dir, "hourly"), exist_ok=True)
    os.makedirs(os.path.join(args.out_dir, "clim"), exist_ok=True)
    jobs = []
    if "analogs" in args.sets:
        for (y, m), days in sorted(analog_year_months(args.analog_csv).items(), key=lambda kv: (kv[0][0] != "2024", kv[0])):  # event month first
            target = os.path.join(args.out_dir, "hourly", "era5_msl_uv10_hourly_%s%s.nc" % (y, m))
            jobs.append(("reanalysis-era5-single-levels", hourly_request(y, m, days), target))
    if "clim" in args.sets:
        for y in args.years or CLIM_YEARS:
            target = os.path.join(args.out_dir, "clim", "era5_msl_3hourly_augnov_%d.nc" % y)
            jobs.append(("reanalysis-era5-single-levels", clim_request(y), target))

    log("%d requests" % len(jobs))
    failures = 0
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = {}
        for ds, req, tgt in jobs:
            futs[pool.submit(retrieve, cdsapi.Client(quiet=True, progress=False), ds, req, tgt)] = tgt
        for fut in as_completed(futs):
            try:
                log(fut.result())
            except Exception as exc:  # keep going; a re-run resumes
                failures += 1
                log("FAIL %s: %s" % (os.path.basename(futs[fut]), exc))
    log("finished, %d failures" % failures)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
