#!/usr/bin/env python3
"""
Hist-nat track offset and storm-centered SST for the spectral-nudged WRF ensembles (Milton).

Asks, for LMI, whether the hist-nat ensemble is displaced (southward) while the spectral nudging is active, i.e.
whether a track offset could be inflating the LMI difference.

1. **Offset by time.** Ensemble-mean lat/lon per experiment at each 3-hourly step, hist-nat − hindcast, with an
   unpaired SE, tagged by nudging phase (runs start 2024-10-06 18Z; nudging through forecast hour 27, then a
   60-min ramp-down): "nudged" (≤ 27 h), "ramp" (27–28 h), "free".
2. **Storm-centered SST.** Sampled from the *initial* met_em SST fields data/inputs/wrf/wrf_sst_{historical,histnat}.nc.
   Approximate: the runs update SST every 6 h, and the 6-hourly wrflowinp fields are not in the repo. Mean SST within
   SST_RADIUS_KM of the center is sampled at (i) each member's own LMI, (ii) the fixed 18Z 7 Oct LMI step,
   (iii) the fixed 00Z 10 Oct landfall step. The ensemble-mean difference splits exactly into

       SST_H(x_h) − SST_N(x_n) = [SST_H(x_h) − SST_N(x_h)]   imposed perturbation at hindcast positions
                               + [SST_N(x_h) − SST_N(x_n)]   track-induced (hist-nat field, position change only)

   where overbars (omitted) are ensemble means over each experiment's members.

Members whose positions duplicate a lower-numbered member (scripts.wrf_inputs.duplicate_track_members) are dropped
from every position-based quantity; with the revised tracks, none do.

Outputs:
  data/outputs/wrf/track_offset_by_time.csv
  data/outputs/wrf/lmi_member_sst.csv
  data/outputs/wrf/track_offset_sst_summary.json
  figures/diagnostics/wrf_track/wrf_nudged_track_offset.png   (untracked diagnostic)

Usage:
  python scripts/wrf_track_offset_diagnostics.py
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import xarray as xr  # noqa: E402

from scripts.constants import KTS_TO_MS, LANDFALL_TIME_UTC, LMI_TIME_UTC  # noqa: E402
from scripts.wrf_inputs import WRF_DEFAULT, duplicate_track_members  # noqa: E402

OUT_DIR = REPO_ROOT / "data/outputs/wrf"
FIG = REPO_ROOT / "figures/diagnostics/wrf_track/wrf_nudged_track_offset.png"
SST_FILES = {"hindcast": REPO_ROOT / "data/inputs/wrf/wrf_sst_historical.nc",
             "histnat": REPO_ROOT / "data/inputs/wrf/wrf_sst_histnat.nc"}

RUN_START = dt.datetime(2024, 10, 6, 18)
NUDGE_END_H = 27.0     # nudging is applied through this forecast hour
RAMP_H = 1.0           # 60-min ramp-down that follows
SST_RADIUS_KM = 100.0
FIXED_STEPS = {"lmi_18z07oct": LMI_TIME_UTC, "landfall_00z10oct": LANDFALL_TIME_UTC}
EARTH_R_KM = 6371.0


def _rel(p: Path) -> str:
    return str(Path(p).resolve().relative_to(REPO_ROOT))


def haversine_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(np.radians(lon2 - lon1) / 2) ** 2
    return 2 * EARTH_R_KM * np.arcsin(np.sqrt(a))


def phase(t: dt.datetime) -> str:
    h = (t - RUN_START).total_seconds() / 3600
    return "nudged" if h <= NUDGE_END_H else ("ramp" if h <= NUDGE_END_H + RAMP_H else "free")


def read(path: Path):
    with Path(path).open(newline="") as f:
        rows = list(csv.DictReader(f))
    times = [dt.datetime.strptime(r["datetime"].strip(), "%m/%d/%Y %H:%M") for r in rows]
    col = {k.strip(): k for k in rows[0]}
    get = lambda name: np.array([float(r[col[name]]) for r in rows])  # noqa: E731
    members = sorted(int(k[1:].split("_")[0]) for k in col if k.startswith("E") and k.endswith("_wind"))
    return times, {m: {v: get(f"E{m}_{v}") for v in ("wind", "lat", "lon")} for m in members}


class SstSampler:
    def __init__(self, path: Path):
        ds = xr.open_dataset(path)
        self.lat = ds["lat"].values.astype(float)
        self.lon = ds["lon"].values.astype(float)
        self.sst = ds["SST"].values.astype(float)
        # met_em SST over land is a fill/skin value; keep ocean-plausible values only.
        self.sst = np.where((self.sst > 270) & (self.sst < 310), self.sst, np.nan)

    def disc_mean(self, lat: float, lon: float) -> float:
        d = haversine_km(self.lat, self.lon, lat, lon)
        v = self.sst[d <= SST_RADIUS_KM]
        return float(np.nanmean(v)) if np.isfinite(v).any() else float("nan")


def unpaired(a: np.ndarray, b: np.ndarray) -> tuple[float, float]:
    """b − a and its SE."""
    return float(b.mean() - a.mean()), float(np.hypot(a.std(ddof=1) / np.sqrt(a.size), b.std(ddof=1) / np.sqrt(b.size)))


def decompose(pos_h: list[tuple[float, float]], pos_n: list[tuple[float, float]], sst: dict[str, SstSampler]) -> dict:
    H_at_h = np.array([sst["hindcast"].disc_mean(*p) for p in pos_h])
    N_at_h = np.array([sst["histnat"].disc_mean(*p) for p in pos_h])
    N_at_n = np.array([sst["histnat"].disc_mean(*p) for p in pos_n])
    total = H_at_h.mean() - N_at_n.mean()
    imposed = (H_at_h - N_at_h).mean()
    track = N_at_h.mean() - N_at_n.mean()
    return {"hindcast_sst_K": float(H_at_h.mean()), "histnat_sst_K": float(N_at_n.mean()),
            "total_K": float(total), "imposed_K": float(imposed), "track_induced_K": float(track),
            "n_hindcast": len(pos_h), "n_histnat": len(pos_n)}


def main() -> int:
    times_h, H = read(WRF_DEFAULT.hindcast_csv)
    times_n, N = read(WRF_DEFAULT.histnat_csv)
    if times_h != times_n:
        raise SystemExit("hindcast and hist-nat timesteps differ")
    times = times_h
    drop = {"hindcast": duplicate_track_members(WRF_DEFAULT.hindcast_csv),
            "histnat": duplicate_track_members(WRF_DEFAULT.histnat_csv)}
    mh = [m for m in H if m not in drop["hindcast"]]
    mn = [m for m in N if m not in drop["histnat"]]

    # 1. offset by time
    offset_rows = []
    for i, t in enumerate(times):
        lat_h = np.array([H[m]["lat"][i] for m in mh]); lat_n = np.array([N[m]["lat"][i] for m in mn])
        lon_h = np.array([H[m]["lon"][i] for m in mh]); lon_n = np.array([N[m]["lon"][i] for m in mn])
        dlat, se_lat = unpaired(lat_h, lat_n)
        dlon, se_lon = unpaired(lon_h, lon_n)
        dist = haversine_km(lat_h.mean(), lon_h.mean(), lat_n.mean(), lon_n.mean())
        offset_rows.append({
            "time_utc": t.isoformat(sep=" "), "hours_since_init": (t - RUN_START).total_seconds() / 3600,
            "nudging_phase": phase(t),
            "hindcast_mean_lat": lat_h.mean(), "histnat_mean_lat": lat_n.mean(), "dlat_histnat_minus_hindcast": dlat, "dlat_se": se_lat,
            "hindcast_mean_lon": lon_h.mean(), "histnat_mean_lon": lon_n.mean(), "dlon_histnat_minus_hindcast": dlon, "dlon_se": se_lon,
            "mean_centre_separation_km": dist,
            "hindcast_mean_wind_ms": np.mean([H[m]["wind"][i] for m in H]) * KTS_TO_MS,
            "histnat_mean_wind_ms": np.mean([N[m]["wind"][i] for m in N]) * KTS_TO_MS,
        })

    # 2. storm-centered SST
    sst = {k: SstSampler(p) for k, p in SST_FILES.items()}
    member_rows = []
    lmi_pos = {"hindcast": [], "histnat": []}
    for scen, ens, keep in (("hindcast", H, mh), ("histnat", N, mn)):
        for m, s in ens.items():
            i = int(np.argmax(s["wind"]))
            la, lo = float(s["lat"][i]), float(s["lon"][i])
            row = {"experiment": scen, "member": f"E{m}", "lmi_time_utc": times[i].isoformat(sep=" "),
                   "nudging_phase": phase(times[i]), "lmi_kt": float(s["wind"][i]), "lmi_ms": float(s["wind"][i]) * KTS_TO_MS,
                   "lat": la, "lon": lo, "duplicate_track": m not in keep,
                   "sst_own_K": sst[scen].disc_mean(la, lo),
                   "sst_hindcast_field_K": sst["hindcast"].disc_mean(la, lo),
                   "sst_histnat_field_K": sst["histnat"].disc_mean(la, lo)}
            member_rows.append(row)
            if m in keep:
                lmi_pos[scen].append((la, lo))

    decomp = {"member_lmi": decompose(lmi_pos["hindcast"], lmi_pos["histnat"], sst)}
    for key, t in FIXED_STEPS.items():
        i = times.index(t)
        decomp[key] = decompose([(H[m]["lat"][i], H[m]["lon"][i]) for m in mh],
                                [(N[m]["lat"][i], N[m]["lon"][i]) for m in mn], sst)

    by_phase = {}
    for ph in ("nudged", "free"):
        sel = [r for r in offset_rows if r["nudging_phase"] == ph and r["hours_since_init"] > 0]
        d = np.array([r["dlat_histnat_minus_hindcast"] for r in sel])
        by_phase[ph] = {"n_steps": len(sel), "dlat_min": float(d.min()), "dlat_max": float(d.max()), "dlat_mean": float(d.mean())}
    # Onset of the *sustained* southward offset: the first step from which every step through the 00Z 10 Oct landfall
    # step has dlat < -2 SE. (Isolated early negatives, e.g. the +3 h initialization transient, do not count.)
    i_lf = times.index(FIXED_STEPS["landfall_00z10oct"])
    south = [r["dlat_histnat_minus_hindcast"] < -2 * r["dlat_se"] for r in offset_rows]
    i_on = next((i for i in range(1, i_lf + 1) if all(south[i:i_lf + 1])), None)
    first_south = None if i_on is None else offset_rows[i_on]

    summary = {
        "generator": "scripts/wrf_track_offset_diagnostics.py",
        "inputs": {"hindcast_csv": _rel(WRF_DEFAULT.hindcast_csv), "histnat_csv": _rel(WRF_DEFAULT.histnat_csv),
                   **{f"sst_{k}": _rel(p) for k, p in SST_FILES.items()}},
        "nudging": {"run_start_utc": RUN_START.isoformat(sep=" "), "end_hours": NUDGE_END_H, "ramp_hours": RAMP_H},
        "dropped_duplicate_track_members": {k: sorted(f"E{m}" for m in v) for k, v in drop.items()},
        "sst_disc_radius_km": SST_RADIUS_KM,
        "dlat_by_phase_deg": by_phase,
        "sustained_southward_offset_onset": None if first_south is None else {
            "time_utc": first_south["time_utc"], "nudging_phase": first_south["nudging_phase"],
            "dlat": first_south["dlat_histnat_minus_hindcast"], "se": first_south["dlat_se"]},
        "sst_decomposition": decomp,
        "notes": ["Members are unpaired; all offsets are differences of ensemble means.",
                  "SST sampled from the initial met_em field; approximate, since the runs update SST every 6 h."],
    }

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for path, rows in ((OUT_DIR / "track_offset_by_time.csv", offset_rows), (OUT_DIR / "lmi_member_sst.csv", member_rows)):
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            for r in rows:
                w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
    (OUT_DIR / "track_offset_sst_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    hrs = np.array([r["hours_since_init"] for r in offset_rows])
    fig, ax = plt.subplots(figsize=(7, 3.2))
    ax.axvspan(0, NUDGE_END_H, color="0.9", label="nudged (winds, above level 20)")
    for key, c in (("dlat", "C0"), ("dlon", "C1")):
        y = np.array([r[f"{key}_histnat_minus_hindcast"] for r in offset_rows]); e = np.array([r[f"{key}_se"] for r in offset_rows])
        ax.plot(hrs, y, color=c, label=f"Δ{key[1:]} (hist-nat − hindcast)")
        ax.fill_between(hrs, y - e, y + e, color=c, alpha=0.25, lw=0)
    ax.axhline(0, color="k", lw=0.6)
    for key, t in FIXED_STEPS.items():
        ax.axvline((t - RUN_START).total_seconds() / 3600, color="0.4", ls=":", lw=0.8)
    ax.set_xlabel("hours since 18Z 6 Oct 2024"); ax.set_ylabel("degrees"); ax.legend(fontsize=7, frameon=False)
    ax.set_title("Nudged WRF: ensemble-mean track offset (±1 SE); dotted = 18Z 7 Oct, 00Z 10 Oct", fontsize=8)
    FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(); fig.savefig(FIG, dpi=150); plt.close(fig)

    print(json.dumps({k: summary[k] for k in ("dlat_by_phase_deg", "sustained_southward_offset_onset", "sst_decomposition")}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
