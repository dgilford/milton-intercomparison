#!/usr/bin/env python3
"""GMT-normalized ΔVmax synthesis across the k = 5 methods.

Inputs: one per-°C estimate per method, y_m = ΔVmax,m / ΔGMT_m with s_m = σ_m / ΔGMT_m, from the authoritative table
(methods in ``PRIMARY_METHODS`` order: WRF, CSI: TCs, IRIS, track-based analog, SLP-based analog).

Two summaries, nothing else:

- **Equal weight (main text):** mu_synthesis_hat = mean(y_m); se = sd(y_m)/sqrt(k); 95 % interval on t(k − 1).
  It ignores the stated s_m, which are not one construct across methods, so the interval reflects only the scatter
  of the k central estimates. P(>0) = t(k − 1) CDF of mu_synthesis_hat / se: one-sided confidence that the
  equal-weight mean is positive, assuming independent method errors.
- **Modified Knapp–Hartung (supplement sensitivity):** DerSimonian–Laird τ², w*_m = 1/(s_m² + τ²),
  q* = max(1, q), t(k − 1) reference; P(>0) likewise from t(k − 1).

Outputs (``--out-data-dir``, default data/outputs/synthesis/meta_analysis/): run_config.json, inputs_{LMI,Landfall}.csv,
small_sample_summary.csv (name kept for its readers). Figure (``--out-fig-dir``): forest_{LMI,Landfall}.pdf.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats as sps

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.constants import Z95  # noqa: E402
from scripts.method_metadata import PRIMARY_METHODS, method_color, method_label  # noqa: E402

DEFAULT_INPUT = REPO_ROOT / "data/outputs/synthesis/authoritative_records.csv"
DEFAULT_OUT_DATA_DIR = REPO_ROOT / "data/outputs/synthesis/meta_analysis"
DEFAULT_OUT_FIG_DIR = REPO_ROOT / "figures/meta_analysis"
TIMESTAMPS = {"LMI": "lmi", "Landfall": "landfall"}
EQUAL_WEIGHT = "Equal_weight_t"   # main-text synthesis
MOD_KH = "DL_HKSJ_mod"            # supplement sensitivity (estimator name kept for its readers)


def method_inputs(df: pd.DataFrame, timestamp: str, methods: list[str]) -> pd.DataFrame:
    """y_m, s_m (m/s per °C) for each method, in ``methods`` order."""
    col = TIMESTAMPS[timestamp]
    rows = []
    for m in methods:
        r = df.loc[df["method"].astype(str).str.strip() == m]
        if len(r) != 1:
            raise ValueError(f"Expected exactly one record for method={m!r}, found {len(r)}")
        r = r.iloc[0]
        g = float(r["gmt_change_c"])
        if not np.isfinite(g) or g == 0:
            raise ValueError(f"Invalid gmt_change_c={g} for {m!r}")
        y, s = float(r[f"{col}_mean_ms"]) / g, float(r[f"{col}_sigma_ms"]) / g
        rows.append({"timestamp": timestamp, "method": m, "label": method_label(m), "y_m": y, "s_m": s,
                     "lo95": y - Z95 * s, "hi95": y + Z95 * s})
    return pd.DataFrame(rows)


def equal_weight(y: np.ndarray) -> dict:
    """Equal-weight synthesis of the y_m, with t(k − 1) intervals from their spread. One row of the summary table."""
    k = len(y)
    mu = float(np.mean(y))
    se = float(np.std(y, ddof=1) / math.sqrt(k))
    t = sps.t(k - 1)
    return {"estimator": EQUAL_WEIGHT, "mu_synthesis_hat": mu, "se": se,
            "lo95": mu + t.ppf(0.025) * se, "hi95": mu + t.ppf(0.975) * se,
            "lo68": mu + t.ppf(0.16) * se, "hi68": mu + t.ppf(0.84) * se,
            "p_positive": float(t.cdf(mu / se)) if se > 0 else float("nan"),
            "tau2": float("nan"), "Q": float("nan"), "q": float("nan"), "q_star": float("nan"),
            "reference": f"t({k - 1})", "k": k,
            "note": "equal-weight mean of the y_m; interval from their observed spread only (ignores the stated s_m)"}


def modified_kh(y: np.ndarray, s: np.ndarray) -> tuple[dict, np.ndarray]:
    """Modified Knapp–Hartung synthesis of y_m ± s_m: (row of the summary table, normalized weights w*_m)."""
    k = len(y)
    s2 = s ** 2
    w = 1.0 / s2
    mu_fe = float(np.sum(w * y) / np.sum(w))
    Q = float(np.sum(w * (y - mu_fe) ** 2))                                   # Cochran's Q
    tau2 = max(0.0, (Q - (k - 1)) / (np.sum(w) - np.sum(w ** 2) / np.sum(w)))  # DerSimonian–Laird
    w_star = 1.0 / (s2 + tau2)
    mu = float(np.sum(w_star * y) / np.sum(w_star))
    q = float(np.sum(w_star * (y - mu) ** 2) / (k - 1))
    q_star = max(1.0, q)
    se = float(math.sqrt(q_star / np.sum(w_star)))
    t = sps.t(k - 1)
    row = {"estimator": MOD_KH, "mu_synthesis_hat": mu, "se": se,
           "lo95": mu + t.ppf(0.025) * se, "hi95": mu + t.ppf(0.975) * se,
           "lo68": mu + t.ppf(0.16) * se, "hi68": mu + t.ppf(0.84) * se,
           "p_positive": float(t.cdf(mu / se)) if se > 0 else float("nan"),
           "tau2": tau2, "Q": Q, "q": q, "q_star": q_star, "reference": f"t({k - 1})", "k": k,
           "note": "modified Knapp-Hartung: DL tau2, w*_m = 1/(s_m^2 + tau2), q* = max(1, q), t(k-1)"}
    return row, w_star / np.sum(w_star)


def forest(inputs: pd.DataFrame, summaries: list[dict], outpath: Path, title: str) -> None:
    """Forest plot of the methods and the syntheses, with 95 % intervals."""
    n = len(inputs) + len(summaries)
    fig, ax = plt.subplots(figsize=(7.0, 0.55 * n + 1.2))
    yy = np.arange(n)[::-1]
    for i, r in enumerate(summaries):
        ax.plot([r["lo95"], r["hi95"]], [yy[i]] * 2, color="black", lw=3, solid_capstyle="butt")
        ax.plot(r["mu_synthesis_hat"], yy[i], "D", mfc="white", mec="black", ms=8)
    for j, r in enumerate(inputs.itertuples()):
        i = len(summaries) + j
        ax.plot([r.lo95, r.hi95], [yy[i]] * 2, color=method_color(r.method), lw=3, solid_capstyle="butt")
        ax.plot(r.y_m, yy[i], "D", color="black", ms=7)
    labels = [{"Equal_weight_t": "Equal weight (t)", MOD_KH: "Modified KH (t)"}[r["estimator"]] for r in summaries]
    ax.set_yticks(yy)
    ax.set_yticklabels(labels + list(inputs["label"]))
    ax.axvline(0, color="0.5", lw=0.8)
    ax.set_xlabel("ΔV$_{max}$ per °C ΔGMT (m s$^{-1}$ °C$^{-1}$), 95 %")
    ax.set_title(title)
    fig.tight_layout()
    outpath.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(outpath)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description="k = 5 ΔVmax-per-°C synthesis: equal weight (main) and modified "
                                             "Knapp–Hartung (supplement).")
    ap.add_argument("--in-csv", type=Path, default=DEFAULT_INPUT, help="Input authoritative records CSV")
    ap.add_argument("--out-data-dir", type=Path, default=DEFAULT_OUT_DATA_DIR)
    ap.add_argument("--out-fig-dir", type=Path, default=DEFAULT_OUT_FIG_DIR)
    args = ap.parse_args()

    df = pd.read_csv(args.in_csv)
    methods = list(PRIMARY_METHODS)
    out_dir = Path(args.out_data_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    in_csv = Path(args.in_csv).resolve()
    (out_dir / "run_config.json").write_text(json.dumps({
        "input_csv": str(in_csv.relative_to(REPO_ROOT)) if in_csv.is_relative_to(REPO_ROOT) else str(in_csv),
        "methods": methods,
        "estimators": {EQUAL_WEIGHT: "main text", MOD_KH: "supplement sensitivity"},
    }, indent=2) + "\n")

    summary_rows = []
    for ts in TIMESTAMPS:
        inp = method_inputs(df, ts, methods)
        y, s = inp["y_m"].to_numpy(), inp["s_m"].to_numpy()
        ew = equal_weight(y)
        kh, w_star = modified_kh(y, s)
        inp["w_equal"] = 1.0 / len(y)
        inp["w_star_mod_kh"] = w_star
        inp.to_csv(out_dir / f"inputs_{ts}.csv", index=False)
        for r in (ew, kh):
            summary_rows.append({"timestamp": ts, **r})
        forest(inp, [ew, kh], Path(args.out_fig_dir) / f"forest_{ts}.pdf", f"k = {len(y)} synthesis — {ts}")
        print(f"{ts:8s} equal weight {ew['mu_synthesis_hat']:.2f} [{ew['lo95']:.2f}, {ew['hi95']:.2f}] "
              f"P>0 {ew['p_positive']:.3f} | modified KH {kh['mu_synthesis_hat']:.2f} [{kh['lo95']:.2f}, "
              f"{kh['hi95']:.2f}] P>0 {kh['p_positive']:.3f}")
    pd.DataFrame(summary_rows).to_csv(out_dir / "small_sample_summary.csv", index=False)
    print(f"Wrote {out_dir}")


if __name__ == "__main__":
    main()
