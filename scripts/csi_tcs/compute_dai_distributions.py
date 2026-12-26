"""CSI: TCs Monte Carlo: distributions of the attributable intensity change (dAI, m/s) at LMI and landfall.

For each draw at LMI:
    dSST = dSST_mod + alpha * dSST_tropics     local attributable warming, damped by tropical-mean warming (alpha in [-1, 0])
    dAI  = nu * sensitivity * dSST             nu: observed intensity / potential intensity; sensitivity: dPI/dSST
Landfall dAI is the LMI draw times the fraction that survives decay. Means and standard deviations come from the config
(data/inputs/csi_tcs/csi_tcs_config_synoptic.json). Writes dai_samples.csv, dai_summary.csv and config_snapshot.json to ``--outdir``.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import random
import warnings
from pathlib import Path

from path_safety import ensure_within_dir
from legacy_paths import normalize_repo_path


def _require_number(value: object, field: str) -> float:
    """``value`` as a float, or an error naming the config field."""
    if isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(float(value)):
        return float(value)
    raise ValueError(f"Expected finite number for {field}, got {value!r}")


def _compute_nu(ai_mod_ms: float | None, pi_mod_ms: float | None, nu: float | None, cap: float) -> float:
    """Observed / potential intensity. Values between 1 and ``cap`` are set to 1 (small excesses are treated as noise)."""
    if nu is not None:
        nu_value = _require_number(nu, "nu")
    else:
        if ai_mod_ms is None or pi_mod_ms is None:
            raise ValueError("Provide either nu, or both ai_mod_ms and pi_mod_ms to compute nu.")
        ai_value = _require_number(ai_mod_ms, "ai_mod_ms")
        pi_value = _require_number(pi_mod_ms, "pi_mod_ms")
        if pi_value <= 0:
            raise ValueError("pi_mod_ms must be > 0 to compute nu.")
        nu_value = ai_value / pi_value

    if 1.0 < nu_value < cap:
        return 1.0
    return nu_value


def _normal(rng: random.Random, mean: float, sigma: float) -> float:
    """One draw from Normal(mean, sigma)."""
    if sigma < 0:
        raise ValueError("sigma must be >= 0")
    if sigma == 0:
        return mean
    return rng.gauss(mean, sigma)


def _truncated_normal(
    rng: random.Random,
    mean: float,
    sigma: float,
    lo: float,
    hi: float,
    *,
    max_tries: int = 10_000,
) -> float:
    """One draw from Normal(mean, sigma) restricted to [lo, hi], by rejection."""
    if lo > hi:
        raise ValueError("lo must be <= hi")
    if sigma < 0:
        raise ValueError("sigma must be >= 0")
    if sigma == 0:
        if mean < lo or mean > hi:
            warnings.warn(
                f"Truncated normal with sigma=0 but mean={mean:.4f} outside [{lo}, {hi}]; clamping.",
                RuntimeWarning,
            )
        return min(max(mean, lo), hi)

    for _ in range(max_tries):
        v = rng.gauss(mean, sigma)
        if lo <= v <= hi:
            return v

    warnings.warn(
        f"Failed to draw from truncated normal within {max_tries} tries; clamping to [{lo}, {hi}].",
        RuntimeWarning,
    )
    return min(max(rng.gauss(mean, sigma), lo), hi)


def _sample_dsst(rng: random.Random, scenario_cfg: dict[str, object]) -> tuple[float, dict[str, float | None]]:
    """One draw of the attributable SST change (°C), and the parts it was built from."""
    scenario_type = scenario_cfg.get("scenario_type", "direct_dsst")
    if scenario_type == "direct_dsst":
        dsst_mean = _require_number(scenario_cfg.get("dSST_mean_C", None), "dSST_mean_C")
        dsst_sigma = _require_number(scenario_cfg.get("dSST_sigma_C", None), "dSST_sigma_C")
        dsst = _normal(rng, dsst_mean, dsst_sigma)
        return dsst, {"dSST_mod_C": None, "dSST_tropics_C": None, "alpha": None}

    if scenario_type == "nonlocal_damped":
        dsst_mod_mean = _require_number(scenario_cfg.get("dSST_mod_mean_C", None), "dSST_mod_mean_C")
        dsst_mod_sigma = _require_number(scenario_cfg.get("dSST_mod_sigma_C", None), "dSST_mod_sigma_C")
        dsst_trop_mean = _require_number(scenario_cfg.get("dSST_tropics_mean_C", None), "dSST_tropics_mean_C")
        dsst_trop_sigma = _require_number(scenario_cfg.get("dSST_tropics_sigma_C", None), "dSST_tropics_sigma_C")
        alpha_mean = _require_number(scenario_cfg.get("alpha_mean", None), "alpha_mean")
        alpha_sigma = _require_number(scenario_cfg.get("alpha_sigma", 0.0), "alpha_sigma")

        # Convention note: attribution.hurricanes.main expects alpha in [-1, 0]. If the configured
        # regression mean violates that range, flag it explicitly.
        if alpha_mean < -1.0 or alpha_mean > 0.0:
            warnings.warn(
                f"Configured alpha_mean outside expected [-1, 0] (alpha_mean={alpha_mean:.4f}); "
                "Monte Carlo draws will be truncated/clamped.",
                RuntimeWarning,
            )

        dsst_mod = _normal(rng, dsst_mod_mean, dsst_mod_sigma)
        dsst_trop = _normal(rng, dsst_trop_mean, dsst_trop_sigma)
        # Mirror attribution.hurricanes.main convention: alpha is expected in [-1, 0].
        # Use a truncated normal to respect physical bounds without per-sample warnings.
        alpha = _truncated_normal(rng, alpha_mean, alpha_sigma, -1.0, 0.0)
        dsst = dsst_mod + alpha * dsst_trop
        return dsst, {"dSST_mod_C": dsst_mod, "dSST_tropics_C": dsst_trop, "alpha": alpha}

    raise ValueError(f"Unknown scenario_type: {scenario_type!r}")


def _quantile(sorted_values: list[float], q: float) -> float:
    """Linearly interpolated quantile of sorted values."""
    if not sorted_values:
        raise ValueError("No values for quantile")
    if q <= 0:
        return sorted_values[0]
    if q >= 1:
        return sorted_values[-1]
    idx = (len(sorted_values) - 1) * q
    lo = int(math.floor(idx))
    hi = int(math.ceil(idx))
    if lo == hi:
        return sorted_values[lo]
    w = idx - lo
    return sorted_values[lo] * (1 - w) + sorted_values[hi] * w


def _summarize(values: list[float], *, include_quantiles: bool) -> dict[str, float]:
    """Mean, sample standard deviation and, if asked, the median and 95 % range."""
    values_sorted = sorted(values)
    mean = sum(values_sorted) / len(values_sorted)
    variance = (
        sum((x - mean) ** 2 for x in values_sorted) / (len(values_sorted) - 1)
        if len(values_sorted) > 1
        else 0.0
    )
    sigma = math.sqrt(variance)
    out: dict[str, float] = {
        "n_samples": len(values_sorted),
        "dAI_mean_ms": mean,
        "dAI_sigma_ms": sigma,
    }
    if include_quantiles:
        out.update(
            {
                "dAI_median_ms": _quantile(values_sorted, 0.5),
                "dAI_p02p5_ms": _quantile(values_sorted, 0.025),
                "dAI_p97p5_ms": _quantile(values_sorted, 0.975),
            }
        )
    return out


def _sample_decay_fraction(rng: random.Random, mean: float, sigma: float) -> float:
    """One draw of the fraction of dAI left at landfall, kept within [0, 1]."""
    fraction = _normal(rng, mean, sigma)
    if fraction < 0.0:
        warnings.warn(
            f"Sampled decay_fraction < 0.0 (decay_fraction={fraction:.4f}); clipping to 0.0",
            RuntimeWarning,
        )
        return 0.0
    if fraction > 1.0:
        warnings.warn(
            f"Sampled decay_fraction > 1.0 (decay_fraction={fraction:.4f}); clipping to 1.0",
            RuntimeWarning,
        )
        return 1.0
    return fraction


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute dAI distributions via Monte Carlo sampling of dSST and PI sensitivity."
    )
    parser.add_argument(
        "--config",
        default=Path("data/inputs/csi_tcs/csi_tcs_config_synoptic.json"),
        type=Path,
        help="JSON config describing events and scenario parameters.",
    )
    parser.add_argument(
        "--outdir",
        default=None,
        type=Path,
        help=(
            "Output directory. If relative, it is interpreted under --root. "
            "Defaults to <root>/outputs."
        ),
    )
    parser.add_argument(
        "--root",
        default=Path("."),
        type=Path,
        help="Repo-local root for CSI workflow.",
    )
    parser.add_argument("--n-samples", type=int, default=None, help="Override n_samples in config.")
    parser.add_argument("--seed", type=int, default=None, help="Override seed in config.")
    parser.add_argument(
        "--include-quantiles",
        action="store_true",
        help="Include p02.5/median/p97.5 columns in the summary CSV (otherwise summary is mean+1σ only).",
    )
    args = parser.parse_args()

    root: Path = normalize_repo_path(args.root)

    config_path: Path = normalize_repo_path(args.config)
    if not config_path.exists():
        raise SystemExit(
            f"Missing config file: {config_path}\n"
            f"Start from: data/inputs/csi_tcs/csi_tcs_config_example.json"
        )

    config = json.loads(config_path.read_text())
    n_samples = int(args.n_samples) if args.n_samples is not None else int(config.get("n_samples", 10000))
    if n_samples <= 0:
        raise SystemExit("--n-samples (or config n_samples) must be > 0")
    seed = args.seed if args.seed is not None else config.get("seed", None)
    rng = random.Random(seed)

    nu_cap = float(config.get("nu_superintensity_cap", 1.2))
    if nu_cap <= 1.0:
        raise SystemExit("nu_superintensity_cap must be > 1.0")

    allow_direct_dsst = bool(config.get("allow_direct_dsst", False))

    outdir = args.outdir
    outputs_dir = root / "outputs" if outdir is None else (root / outdir if not outdir.is_absolute() else outdir)
    outputs_dir.mkdir(parents=True, exist_ok=True)
    _ = ensure_within_dir(outputs_dir, root)

    samples_path = ensure_within_dir(outputs_dir / "dai_samples.csv", root)
    summary_path = ensure_within_dir(outputs_dir / "dai_summary.csv", root)
    config_snapshot_path = ensure_within_dir(outputs_dir / "config_snapshot.json", root)
    config_snapshot_path.write_text(json.dumps(config, indent=2, sort_keys=True) + "\n")

    sample_rows: list[dict[str, object]] = []
    summary_rows: list[dict[str, object]] = []
    include_quantiles = bool(args.include_quantiles)

    events = config.get("events", [])
    if not isinstance(events, list) or not events:
        raise SystemExit("Config must include a non-empty list: events")

    # First pass: compute any "direct" events, store dAI samples for downstream propagation.
    dai_samples_by_key: dict[tuple[str, str], list[float]] = {}

    for event_cfg in events:
        event_name = event_cfg.get("event", None)
        if not isinstance(event_name, str) or not event_name:
            raise SystemExit("Each event must include a non-empty string field: event")

        event_type = event_cfg.get("event_type", "direct")
        if event_type not in {"direct", "decay_from_event"}:
            raise SystemExit(f"Unknown event_type for {event_name!r}: {event_type!r}")

        if event_type == "decay_from_event":
            continue

        nu_value = _compute_nu(
            ai_mod_ms=event_cfg.get("ai_mod_ms", None),
            pi_mod_ms=event_cfg.get("pi_mod_ms", None),
            nu=event_cfg.get("nu", None),
            cap=nu_cap,
        )

        scenarios = event_cfg.get("scenarios", [])
        if not isinstance(scenarios, list) or not scenarios:
            raise SystemExit(f"Event {event_name!r} must include a non-empty list: scenarios")

        for scenario_cfg in scenarios:
            scenario_name = scenario_cfg.get("scenario", None)
            if not isinstance(scenario_name, str) or not scenario_name:
                raise SystemExit(f"Event {event_name!r} scenario missing non-empty string: scenario")

            scenario_type = scenario_cfg.get("scenario_type", "direct_dsst")
            if scenario_type == "direct_dsst" and not allow_direct_dsst:
                raise SystemExit(
                    f"Refusing scenario_type='direct_dsst' for {event_name}/{scenario_name} "
                    f"(set allow_direct_dsst=true in config to override)."
                )

            sens_mean = _require_number(scenario_cfg.get("sens_mean_ms_per_C", None), "sens_mean_ms_per_C")
            sens_sigma = _require_number(scenario_cfg.get("sens_sigma_ms_per_C", None), "sens_sigma_ms_per_C")

            dai_values: list[float] = []
            for sample_id in range(n_samples):
                dsst, dsst_parts = _sample_dsst(rng, scenario_cfg)
                sens = _normal(rng, sens_mean, sens_sigma)
                dpi = sens * dsst
                dai = nu_value * dpi
                dai_values.append(dai)
                sample_rows.append(
                    {
                        "event": event_name,
                        "scenario": scenario_name,
                        "scenario_type": scenario_type,
                        "event_type": event_type,
                        "sample_id": sample_id,
                        "nu": nu_value,
                        "dSST_C": dsst,
                        **dsst_parts,
                        "sens_ms_per_C": sens,
                        "dPI_ms": dpi,
                        "dAI_ms": dai,
                    }
                )

            dai_samples_by_key[(event_name, scenario_name)] = list(dai_values)
            stats = _summarize(dai_values, include_quantiles=include_quantiles)

            summary_rows.append(
                {
                    "event": event_name,
                    "scenario": scenario_name,
                    "scenario_type": scenario_type,
                    "event_type": event_type,
                    **stats,
                }
            )

    # Second pass: compute derived landfall events by propagating dAI from a source event using decay_fraction.
    for event_cfg in events:
        event_name = event_cfg.get("event", None)
        if not isinstance(event_name, str) or not event_name:
            continue

        event_type = event_cfg.get("event_type", "direct")
        if event_type != "decay_from_event":
            continue

        source_event = event_cfg.get("source_event", None)
        if not isinstance(source_event, str) or not source_event:
            raise SystemExit(f"Event {event_name!r} missing non-empty string: source_event")

        source_scenario = event_cfg.get("source_scenario", None)
        if source_scenario is not None and not isinstance(source_scenario, str):
            raise SystemExit(f"Event {event_name!r} source_scenario must be string or null")

        matching = [
            (ev, sc) for (ev, sc) in dai_samples_by_key.keys() if ev == source_event
        ]
        if not matching:
            raise SystemExit(
                f"Event {event_name!r} references source_event={source_event!r} "
                f"but no direct-event samples were computed for it."
            )
        if source_scenario is None:
            if len(matching) != 1:
                raise SystemExit(
                    f"Event {event_name!r} needs source_scenario because source_event={source_event!r} "
                    f"has multiple scenarios: {[sc for _, sc in matching]}"
                )
            source_scenario = matching[0][1]

        source_key = (source_event, source_scenario)
        if source_key not in dai_samples_by_key:
            raise SystemExit(
                f"Event {event_name!r} references source_scenario={source_scenario!r} "
                f"but it was not computed under source_event={source_event!r}."
            )

        decay_fraction_mean = _require_number(
            event_cfg.get("decay_fraction_mean", None), "decay_fraction_mean"
        )
        decay_fraction_sigma = _require_number(
            event_cfg.get("decay_fraction_sigma", 0.0), "decay_fraction_sigma"
        )

        # Deterministic propagation
        deterministic_values = [
            dai * decay_fraction_mean for dai in dai_samples_by_key[source_key]
        ]
        for sample_id, dai in enumerate(deterministic_values):
            sample_rows.append(
                {
                    "event": event_name,
                    "scenario": source_scenario,
                    "scenario_type": "decay_from_event",
                    "event_type": event_type,
                    "sample_id": sample_id,
                    "decay_mode": "deterministic",
                    "decay_fraction": decay_fraction_mean,
                    "source_event": source_event,
                    "source_scenario": source_scenario,
                    "dAI_ms": dai,
                }
            )
        summary_rows.append(
            {
                "event": event_name,
                "scenario": source_scenario,
                "scenario_type": "decay_from_event",
                "event_type": event_type,
                "decay_mode": "deterministic",
                "decay_fraction_mean": decay_fraction_mean,
                "decay_fraction_sigma": decay_fraction_sigma,
                "source_event": source_event,
                "source_scenario": source_scenario,
                **_summarize(deterministic_values, include_quantiles=include_quantiles),
            }
        )

        # Sampled propagation
        sampled_values: list[float] = []
        for sample_id, dai_lmi in enumerate(dai_samples_by_key[source_key]):
            decay_fraction = _sample_decay_fraction(
                rng, decay_fraction_mean, decay_fraction_sigma
            )
            dai = dai_lmi * decay_fraction
            sampled_values.append(dai)
            sample_rows.append(
                {
                    "event": event_name,
                    "scenario": source_scenario,
                    "scenario_type": "decay_from_event",
                    "event_type": event_type,
                    "sample_id": sample_id,
                    "decay_mode": "sampled",
                    "decay_fraction": decay_fraction,
                    "source_event": source_event,
                    "source_scenario": source_scenario,
                    "dAI_ms": dai,
                }
            )

        summary_rows.append(
            {
                "event": event_name,
                "scenario": source_scenario,
                "scenario_type": "decay_from_event",
                "event_type": event_type,
                "decay_mode": "sampled",
                "decay_fraction_mean": decay_fraction_mean,
                "decay_fraction_sigma": decay_fraction_sigma,
                "source_event": source_event,
                "source_scenario": source_scenario,
                **_summarize(sampled_values, include_quantiles=include_quantiles),
            }
        )

    with samples_path.open("w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "event",
                "scenario",
                "scenario_type",
                "event_type",
                "source_event",
                "source_scenario",
                "decay_mode",
                "sample_id",
                "nu",
                "decay_fraction",
                "dSST_C",
                "dSST_mod_C",
                "dSST_tropics_C",
                "alpha",
                "sens_ms_per_C",
                "dPI_ms",
                "dAI_ms",
            ],
        )
        writer.writeheader()
        writer.writerows(sample_rows)

    with summary_path.open("w", newline="") as f:
        summary_fields = [
            "event",
            "scenario",
            "scenario_type",
            "event_type",
            "source_event",
            "source_scenario",
            "decay_mode",
            "decay_fraction_mean",
            "decay_fraction_sigma",
            "n_samples",
            "dAI_mean_ms",
            "dAI_sigma_ms",
        ]
        if include_quantiles:
            summary_fields.extend(["dAI_median_ms", "dAI_p02p5_ms", "dAI_p97p5_ms"])
        writer = csv.DictWriter(
            f,
            fieldnames=summary_fields,
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(summary_rows)

    print(f"Wrote samples -> {samples_path}")
    print(f"Wrote summary -> {summary_path}")
    print(f"Wrote config snapshot -> {config_snapshot_path}")


if __name__ == "__main__":
    main()
