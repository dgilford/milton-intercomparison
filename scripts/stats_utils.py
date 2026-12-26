"""Summary statistics that ignore missing values, and a nearest-time lookup."""
from __future__ import annotations

import datetime as dt
import math
from collections.abc import Iterable, Sequence

import numpy as np


def finite_array(values: Iterable[float] | np.ndarray) -> np.ndarray:
    x = np.asarray(list(values) if not isinstance(values, np.ndarray) else values, dtype=float)
    return x[np.isfinite(x)]


def sample_sigma(values: Iterable[float] | np.ndarray) -> float:
    x = finite_array(values)
    if x.size <= 1:
        return 0.0
    return float(np.std(x, ddof=1))


def mean_sd_se(values: Iterable[float] | np.ndarray) -> tuple[float, float, float]:
    """Mean, sample standard deviation and standard error of the finite values."""
    x = finite_array(values)
    if x.size == 0:
        return float("nan"), float("nan"), float("nan")
    sd = sample_sigma(x)
    return float(np.mean(x)), sd, float(sd / math.sqrt(x.size))


def probability_positive(values: Iterable[float] | np.ndarray) -> float:
    x = finite_array(values)
    if x.size == 0:
        return float("nan")
    return float(np.mean(x > 0.0))


def sample_summary(
    values: Iterable[float] | np.ndarray,
    *,
    empty_message: str = "No finite samples",
    quantiles: dict[str, float] | None = None,
) -> dict[str, float]:
    """Mean, sample standard deviation and quantiles of the finite values."""
    x = finite_array(values)
    if x.size == 0:
        raise ValueError(empty_message)
    qs = quantiles or {
        "median": 0.5,
        "p16": 0.16,
        "p84": 0.84,
        "p02p5": 0.025,
        "p97p5": 0.975,
    }
    out = {
        "n": float(x.size),
        "mean": float(np.mean(x)),
        "sigma": sample_sigma(x),
    }
    out.update({name: float(np.quantile(x, q)) for name, q in qs.items()})
    return out


def nearest_datetime_index(times: Sequence[dt.datetime], target: dt.datetime) -> int:
    """Index of the time closest to ``target``."""
    deltas = [abs((t - target).total_seconds()) for t in times]
    return int(np.argmin(deltas))
