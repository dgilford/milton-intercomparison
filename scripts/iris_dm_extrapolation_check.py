#!/usr/bin/env python3
"""
Report the IRIS-DM curve extrapolation: candidate functional forms beyond the trusted curve domain (the IRIS team's
tabulated ±20 %), the sigmoid emulator's in-sample residuals, and its hold-out extrapolation error
versus distance beyond the edge. The extended curve product spans ±EXTENDED_RANGE_PERCENT (25 %): the IRIS team's
tabulated values inside ±20 %, the continuity-matched emulator with its 1σ error beyond, labeled per row.

Outputs:
  data/outputs/iris_dm/iris_dm_extrapolation_forms.csv        counterfactual / attributable damage per form at reference ΔV%
  data/intermediate/iris_dm/iris_dm_emulator_holdout_error.csv     binned hold-out error and the fitted sigma(d) model
  data/intermediate/iris_dm/iris_dm_emulator_fit.json              emulator parameters as used by scripts/iris_dm.py
  figures/IRIS_DM_Extrapolation.pdf

The curve (data/outputs/iris_dm/iris_dm_fit.json) is read only. The structural (form) error that
scripts/iris_dm.py adds is fitted to the forms CSV written here, so the model is reloaded after writing it.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.constants import ASSUMED_GMT_WARMING_C
from scripts.ibtracs_utils import observed_intensity_ms  # noqa: E402
from scripts.iris_dm import _sigmoid_damage, load_iris_dm  # noqa: E402
from scripts.method_metadata import PRIMARY_METHODS  # noqa: E402

DEFAULT_FIT_JSON = REPO_ROOT / "data/outputs/iris_dm/iris_dm_fit.json"
DEFAULT_AUTH_CSV = REPO_ROOT / "data/outputs/synthesis/authoritative_records.csv"
OUT_FORMS = REPO_ROOT / "data/outputs/iris_dm/iris_dm_extrapolation_forms.csv"
OUT_HOLDOUT = REPO_ROOT / "data/intermediate/iris_dm/iris_dm_emulator_holdout_error.csv"
OUT_EMULATOR = REPO_ROOT / "data/intermediate/iris_dm/iris_dm_emulator_fit.json"
OUT_FIG = REPO_ROOT / "figures/IRIS_DM_Extrapolation.pdf"
OUT_EXTENDED_FIG = REPO_ROOT / "figures/IRIS_DM_MiltonDamage_per_percentdAI_extended.pdf"
OUT_EXTENDED_CSV = REPO_ROOT / "data/intermediate/iris_dm/iris_dm_extended_curve.csv"
EXTENDED_RANGE_PERCENT = 25.0  # extended curve product; beyond the trusted ±20 % it is emulator, not IRIS output
LOCAL_FIT_WINDOW_PERCENT = 5.0  # alternative forms are fitted to the outermost 5 pp of the curve on each side


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fit-json", type=Path, default=DEFAULT_FIT_JSON)
    ap.add_argument("--authoritative-csv", type=Path, default=DEFAULT_AUTH_CSV)
    ap.add_argument("--targets", default="-25,-22.5,-20,-15,-10,10,15,20,22.5,25", help="reference ΔVmax %% values (the per-method means at +1.3 °C are added)")
    args = ap.parse_args()

    model = load_iris_dm(args.fit_json, extrapolation="sigmoid")
    assert model.emulator is not None
    x = np.asarray(model.x_percent, dtype=float)
    y = np.asarray(model.damage_billion_usd, dtype=float)
    base = float(model.baseline_damage_billion_usd)
    lo, hi = model.domain_percent
    m = (x >= lo) & (x <= hi)
    xs, ys = x[m], y[m]
    v0 = observed_intensity_ms()["Landfall"]

    # Per-method ΔV% at +1.3 °C from the authoritative table (landfall mean), so the table shows the real evaluation points.
    auth = pd.read_csv(args.authoritative_csv)
    targets = [(f"{t:g}%", float(t)) for t in (float(s) for s in args.targets.split(","))]
    for _, r in auth.iterrows():
        if r["method"] in PRIMARY_METHODS:
            dv = float(r["landfall_mean_ms"]) / float(r["gmt_change_c"]) * ASSUMED_GMT_WARMING_C
            targets.append((f"{r['method']} mean at +{ASSUMED_GMT_WARMING_C:g}°C", -100.0 * dv / v0))

    # Candidate extrapolation forms. Each alternative is fitted per side to the outermost
    # LOCAL_FIT_WINDOW_PERCENT of the curve and continuity-matched at the domain edge, like the emulator used, so
    # the across-form spread measures disagreement *beyond* the edge, not each form's misfit to the whole curve
    # (global fits of the exponential and power law miss the tabulated ±20 % curve by 4–7 B$ RMSE). Inside the
    # domain every form returns the curve itself. A form that is non-monotone or negative over the extended range
    # on a side is rejected there (named "rejected" so fit_structural_sigma skips it).
    E = EXTENDED_RANGE_PERCENT
    amp, c = model.emulator["amplitude_billion_usd"], model.emulator["effective_wind_at_zero_ms"]
    edge_y = {"low": float(np.interp(lo, x, y)), "high": float(np.interp(hi, x, y))}
    window = {"low": (x >= lo) & (x <= lo + LOCAL_FIT_WINDOW_PERCENT), "high": (x <= hi) & (x >= hi - LOCAL_FIT_WINDOW_PERCENT)}

    def _local(kind: str, side: str):
        xw, yw = x[window[side]], y[window[side]]
        if kind == "quadratic in ΔV%":
            pc = np.polyfit(xw, yw, 2)
            return lambda t: np.polyval(pc, t)
        if kind == "exponential in ΔV%":
            pc = np.polyfit(xw, np.log(yw), 1)
            return lambda t: np.exp(np.polyval(pc, t))
        if kind == "power law in V":
            pc = np.polyfit(np.log(v0 * (1 + xw / 100)), np.log(yw), 1)
            return lambda t: np.exp(np.polyval(pc, np.log(v0 * (1 + np.asarray(t, dtype=float) / 100))))
        raise ValueError(kind)

    side_fits: dict[str, dict[str, callable]] = {}
    local_rmse: dict[tuple[str, str], float] = {}
    rejected: dict[tuple[str, str], bool] = {}
    for kind in ("quadratic in ΔV%", "exponential in ΔV%", "power law in V"):  # the sigmoid is the USED form
        side_fits[kind] = {}
        for side, edge in (("low", lo), ("high", hi)):
            f = _local(kind, side)
            off = edge_y[side] - float(np.asarray(f(edge), dtype=float).reshape(-1)[0])
            side_fits[kind][side] = (lambda f_, o_: (lambda t: np.asarray(f_(t), dtype=float) + o_))(f, off)
            local_rmse[(kind, side)] = float(np.sqrt(np.mean((np.asarray(f(x[window[side]]), dtype=float) - y[window[side]]) ** 2)))
            tt_side = np.linspace(-E, lo, 101) if side == "low" else np.linspace(hi, E, 101)
            v = side_fits[kind][side](tt_side)
            rejected[(kind, side)] = bool(np.any(np.diff(v) <= 0) or np.any(v < 0))

    def _form(kind: str):
        def f(t):
            t = np.asarray(t, dtype=float)
            out = np.asarray(model.evaluate_damage_billion_usd(np.clip(t, lo, hi)), dtype=float)
            return np.where(t < lo, side_fits[kind]["low"](t), np.where(t > hi, side_fits[kind]["high"](t), out))
        return f

    forms: dict[str, callable] = {f"{k}, local fit, continuity-matched": _form(k) for k in side_fits}
    forms["Eberenz sigmoid, continuity-matched (USED)"] = lambda t: model.evaluate_damage_billion_usd(t)

    rows = []
    for name, f in forms.items():
        kind = name.split(", local fit")[0]
        for label, t in targets:
            cf = float(np.asarray(f(t), dtype=float).reshape(-1)[0])
            side = "low" if t < 0 else "high"
            is_rej = rejected.get((kind, side), False) and bool(model.outside_domain(t))
            rows.append(
                {
                    "form": name + (" (rejected: non-monotone or negative)" if is_rej else ""),
                    "local_fit_rmse_billion_usd": local_rmse.get((kind, side), 0.0),
                    "target": label,
                    "percent_dv": t,
                    "outside_digitized_domain": bool(model.outside_domain(t)),
                    "distance_beyond_edge_percent": float(model.distance_beyond_domain(t)),
                    "counterfactual_damage_billion_usd": cf,
                    "attributable_damage_billion_usd": base - cf,
                    "emulator_sigma_billion_usd": float(model.extrapolation_sigma_billion_usd(t)) if "USED" in name else np.nan,
                }
            )
    forms_df = pd.DataFrame(rows)
    OUT_FORMS.parent.mkdir(parents=True, exist_ok=True)
    forms_df.to_csv(OUT_FORMS, index=False)
    # Reload so the structural term comes from the forms just written (not a stale CSV), then refresh sigma.
    model = load_iris_dm(args.fit_json, extrapolation="sigmoid", structural_forms_csv=OUT_FORMS)
    used = forms_df["form"].str.contains("USED")
    forms_df.loc[used, "emulator_sigma_billion_usd"] = [
        float(model.extrapolation_sigma_billion_usd(t)) for t in forms_df.loc[used, "percent_dv"]]
    forms_df.to_csv(OUT_FORMS, index=False)

    ho = model.emulator["holdout"]
    ho_df = pd.DataFrame(ho["binned_by_distance"])
    sm = ho["sigma_model"]
    ho_df["sigma_model_billion_usd"] = sm["s0_billion_usd"] + sm["s1_billion_usd_per_percent"] * ho_df["distance_mid_percent"]
    ho_df["in_sample_rmse_billion_usd"] = ho["in_sample_rmse_billion_usd"]
    ho_df["sigma_model_s0_billion_usd"] = sm["s0_billion_usd"]
    ho_df["sigma_model_s1_billion_usd_per_percent"] = sm["s1_billion_usd_per_percent"]
    ho_df.to_csv(OUT_HOLDOUT, index=False)
    OUT_EMULATOR.write_text(json.dumps({"source_fit_json": str(args.fit_json.relative_to(REPO_ROOT)),
                                        "description": model.describe_extrapolation(), "emulator": model.emulator}, indent=2))

    # Figure: curve + forms (left), in-sample residuals (middle), hold-out error vs distance (right).
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    ax = axes[0]
    tt = np.linspace(-E, E, 500)
    ax.plot(x, y, "k.", ms=3, label=f"tabulated (IRIS team, ±{hi:g} %)")
    for name, f in forms.items():
        if name.startswith("linear"):
            continue
        ls = "-" if "USED" in name else "--"
        ax.plot(tt, np.asarray(f(tt), dtype=float), ls, lw=1.6 if "USED" in name else 1.0, label=name)
    ax.axvspan(-E, lo, color="0.9", zorder=0)
    ax.axvspan(hi, E, color="0.9", zorder=0)
    ax.axhline(0, color="0.5", lw=0.8)
    ax.set_xlim(-E, E)
    ax.set_ylim(-2, float(model.evaluate_damage_billion_usd(E)) * 1.1)
    ax.set_xlabel("ΔVmax (%)")
    ax.set_ylabel("damage (B$)")
    ax.set_title("IRIS-DM curve and extrapolation forms")
    ax.legend(fontsize=7, loc="upper left")
    ax = axes[1]
    ax.plot(xs, _sigmoid_damage(xs, amp, c) - ys, "C0-", lw=1)
    ax.axhline(0, color="0.5", lw=0.8)
    ax.set_xlabel("ΔVmax (%)")
    ax.set_ylabel("emulator − tabulated (B$)")
    ax.set_title(f"in-sample residuals (RMSE {model.emulator['fit_rmse_billion_usd']:.2f} B$)")
    ax = axes[2]
    ax.plot(ho_df["distance_mid_percent"], ho_df["rms_error_billion_usd"], "ko-", label="hold-out RMS error")
    ax.plot(ho_df["distance_mid_percent"], ho_df["max_abs_error_billion_usd"], "k^--", ms=5, label="hold-out max |error|")
    dd = np.linspace(0, float(ho_df["distance_mid_percent"].max()) * 1.1, 50)
    ax.plot(dd, sm["s0_billion_usd"] + sm["s1_billion_usd_per_percent"] * dd, "C3-", label=f"σ(d) = {sm['s0_billion_usd']:.3f} + {sm['s1_billion_usd_per_percent']:.3f}·d")
    ax.set_xlabel("distance beyond fitted edge (percentage points)")
    ax.set_ylabel("B$")
    ax.set_title("sigmoid emulator hold-out extrapolation error")
    ax.legend(fontsize=8)
    fig.tight_layout()
    OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_FIG)
    plt.close(fig)

    # Figure in the style of the delivered IRIS-DM panel: the tabulated values over the known range, the
    # continuity-matched sigmoid emulator beyond it (to ±EXTENDED_RANGE_PERCENT) with its ±2σ error band.
    step = 0.5
    x_known, y_known = xs, ys
    x_lo = np.arange(-E, lo + 1e-9, step / 5)
    x_hi = np.arange(hi, E + 1e-9, step / 5)
    ext_rows = [{"percent_dv": float(a), "damage_billion_usd": float(b), "sigma_billion_usd": 0.0,
                 "source": "tabulated (IRIS-DM output)"} for a, b in zip(x_known, y_known)]
    for xe in (np.arange(-E, lo, step), np.arange(hi + step, E + 1e-9, step)):
        for a in xe:
            ext_rows.append({"percent_dv": float(a), "damage_billion_usd": float(model.evaluate_damage_billion_usd(a)),
                             "sigma_billion_usd": float(model.extrapolation_sigma_billion_usd(a)),
                             "source": "sigmoid emulator, continuity-matched (extrapolated, not IRIS output)"})
    ext_df = pd.DataFrame(ext_rows).sort_values("percent_dv").reset_index(drop=True)
    ext_df["attributable_damage_billion_usd"] = base - ext_df["damage_billion_usd"]
    ext_df.to_csv(OUT_EXTENDED_CSV, index=False)

    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    for xe in (x_lo, x_hi):
        ym = model.evaluate_damage_billion_usd(xe)
        sg = model.extrapolation_sigma_billion_usd(xe)
        ax.fill_between(xe, np.maximum(ym - 2 * sg, 0), ym + 2 * sg, color="C0", alpha=0.25, lw=0)
        ax.plot(xe, ym, "--", color="C0", lw=1.8)
    ax.plot(x_known, y_known, "-o", color="C0", ms=3.5, lw=1.8)
    ax.axvspan(-E, lo, color="0.93", zorder=0)
    ax.axvspan(hi, E, color="0.93", zorder=0)
    wrf_pct = next((t for lbl, t in targets if lbl.startswith("WRF")), None)
    if wrf_pct is not None:
        yw = float(model.evaluate_damage_billion_usd(wrf_pct))
        sw = float(model.extrapolation_sigma_billion_usd(wrf_pct))
        ax.errorbar([wrf_pct], [yw], yerr=[2 * sw], fmt="s", color="C3", ms=5, capsize=3, zorder=5)
        wrf_txt = f"{yw:.1f} ± {2 * sw:.1f} B$ (2σ)" if sw > 0 else f"{yw:.1f} B$ (on tabulated curve)"
        ax.annotate(f"WRF at +1.3 °C\n{wrf_pct:.1f} %: {wrf_txt}", (wrf_pct, yw), xytext=(wrf_pct - 6.0, yw + 20),
                    fontsize=8, color="C3", arrowprops={"arrowstyle": "-", "color": "C3", "lw": 0.8})
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    ax.legend(handles=[
        Line2D([], [], color="C0", marker="o", ms=3.5, label=f"IRIS-DM (tabulated; ±{hi:g} %)"),
        Line2D([], [], color="C0", ls="--", label="sigmoid emulator beyond it (extrapolated)"),
        Patch(color="C0", alpha=0.25, label="±2σ emulator error (hold-out + structural)"),
    ], fontsize=8, loc="upper left")
    ax.set_xlim(-E, E)
    ax.set_ylim(0, None)
    ax.set_xlabel("ΔVmax (%)")
    ax.set_ylabel("Damage $B")
    ax.set_title("Milton damage vs ΔVmax: IRIS-DM with extrapolation", fontsize=11)
    ax.grid(True, color="0.8")
    # Inset: the low side, where the damage scale is small enough to resolve the error band.
    ins = ax.inset_axes([0.67, 0.07, 0.30, 0.26])
    ym = model.evaluate_damage_billion_usd(x_lo)
    sg = model.extrapolation_sigma_billion_usd(x_lo)
    ins.fill_between(x_lo, np.maximum(ym - 2 * sg, 0), ym + 2 * sg, color="C0", alpha=0.25, lw=0)
    ins.plot(x_lo, ym, "--", color="C0", lw=1.4)
    kk = x_known <= lo + 8
    ins.plot(x_known[kk], y_known[kk], "-o", color="C0", ms=2.5, lw=1.4)
    if wrf_pct is not None:
        ins.errorbar([wrf_pct], [yw], yerr=[2 * sw], fmt="s", color="C3", ms=4, capsize=2)
    ins.axvspan(-E, lo, color="0.93", zorder=0)
    ins.set_xlim(-E, lo + 8)
    ins.set_ylim(0, float(np.interp(lo + 8, x, y)) * 1.15)
    ins.tick_params(labelsize=7)
    ins.grid(True, color="0.85")
    ins.set_title("zoom: low-side extrapolation", fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT_EXTENDED_FIG)
    fig.savefig(OUT_EXTENDED_FIG.with_suffix(".png"), dpi=200)
    plt.close(fig)

    print(model.describe_extrapolation())
    print(forms_df.loc[forms_df["form"].str.contains("USED"), ["target", "percent_dv", "counterfactual_damage_billion_usd", "attributable_damage_billion_usd", "emulator_sigma_billion_usd"]].to_string(index=False))
    for p in (OUT_FORMS, OUT_HOLDOUT, OUT_EMULATOR, OUT_FIG, OUT_EXTENDED_CSV, OUT_EXTENDED_FIG):
        print(f"wrote {p.relative_to(REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
